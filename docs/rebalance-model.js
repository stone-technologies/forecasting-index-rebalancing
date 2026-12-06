import {randomGenerator} from './model.js';

export const REBALANCE_DEFAULTS=Object.freeze({
  seed:20261206,stockCount:24,indexSize:10,trainingDays:126,referenceDays:20,
  announcementLag:5,effectiveLag:10,postDays:10,aumMillions:5000,
  annualVol:0.35,correlation:0.55,annualLogDrift:0.04,simulationDraws:2000,
  impactAmplitude:0.03,selectedStock:14,rho:0.65,lambda:1,eta0:1,eta1:1,
  liquidation:2,inventorySd:1,branch:'steep',
});

const DAYS=252;
const sum=values=>values.reduce((a,b)=>a+b,0);
const finite=(...values)=>values.every(Number.isFinite);

function settings(input={}) {
  const p={...REBALANCE_DEFAULTS,...input};
  for(const key of ['seed','stockCount','indexSize','trainingDays','referenceDays','announcementLag','effectiveLag','postDays','simulationDraws','selectedStock']) p[key]=Math.round(p[key]);
  if(!finite(...Object.entries(p).filter(([key])=>key!=='branch').map(([,value])=>value))) throw new RangeError('Rebalance inputs must be finite.');
  if(p.stockCount<4||p.stockCount>60||p.indexSize<1||p.indexSize>=p.stockCount||p.trainingDays<64||p.trainingDays>756||
    p.referenceDays<1||p.referenceDays>126||p.announcementLag<0||p.announcementLag>40||p.effectiveLag<1||p.effectiveLag>60||
    p.postDays<0||p.postDays>60||p.simulationDraws<100||p.simulationDraws>20000||p.aumMillions<=0||
    p.annualVol<=0||p.annualVol>2||p.correlation<0||p.correlation>=1||Math.abs(p.annualLogDrift)>3||
    p.impactAmplitude<0||p.impactAmplitude>0.2||p.rho<0||p.rho>1||p.lambda<=0||p.eta0<=0||p.eta1<=0||
    p.liquidation<0||p.inventorySd<=0||!['steep','shallow'].includes(p.branch)) throw new RangeError('Rebalance settings are outside the illustrated model domain.');
  p.selectedStock=Math.min(p.stockCount-1,Math.max(0,p.selectedStock));
  return p;
}

function rankedIndices(caps) {return caps.map((cap,index)=>({cap,index})).sort((a,b)=>b.cap-a.cap||a.index-b.index).map(row=>row.index);}
function membership(caps,size) {const chosen=new Set(rankedIndices(caps).slice(0,size));return caps.map((_,index)=>chosen.has(index));}
function weights(caps,floats,selected) {
  const values=caps.map((cap,index)=>selected[index]?cap*floats[index]:0),total=sum(values);
  return values.map(value=>value/total);
}

/** Independent synthetic history; no evaluation observations enter calibration. */
export function buildRebalanceUniverse(input={}) {
  const p=settings(input),rng=randomGenerator((p.seed>>>0)^0xC8013EA4),n=p.stockCount;
  const rawMultipliers=Array.from({length:n},(_,i)=>0.75+0.5*i/(n-1));
  const rms=Math.sqrt(sum(rawMultipliers.map(x=>x*x))/n);
  const multipliers=rawMultipliers.map(x=>x/rms),volatilities=multipliers.map(x=>x*p.annualVol);
  const stocks=Array.from({length:n},(_,i)=>{
    const startCap=24e9*Math.exp(-0.046*i),startPrice=25+125*rng.uniform();
    return {id:`SYN${String(i+1).padStart(2,'0')}`,name:`Synthetic Company ${String(i+1).padStart(2,'0')}`,
      sharesOutstanding:startCap/startPrice,floatFactor:0.55+0.4*rng.uniform(),startPrice,startCap,
      dailyTurnover:(0.65+1.2*rng.uniform())/DAYS,volatilityMultiplier:multipliers[i]};
  });
  const prices=[stocks.map(s=>s.startPrice)],volumes=[stocks.map(s=>s.sharesOutstanding*s.dailyTurnover)],logReturns=[];
  for(let t=1;t<=p.trainingDays;t++) {
    const market=rng.normal();
    const row=stocks.map((_,i)=>p.annualLogDrift/DAYS+volatilities[i]/Math.sqrt(DAYS)*
      (Math.sqrt(p.correlation)*market+Math.sqrt(1-p.correlation)*rng.normal()));
    logReturns.push(row);prices.push(row.map((ret,i)=>prices[t-1][i]*Math.exp(ret)));
    volumes.push(stocks.map(s=>s.sharesOutstanding*s.dailyTurnover*Math.exp(0.35*rng.normal()-0.35**2/2)));
  }
  const previousOffset=Math.min(63,Math.floor(p.trainingDays/2)),previousIndex=p.trainingDays-previousOffset;
  const previousCaps=stocks.map((s,i)=>s.sharesOutstanding*prices[previousIndex][i]);
  const currentMembers=membership(previousCaps,p.indexSize),currentCaps=stocks.map((s,i)=>s.sharesOutstanding*prices.at(-1)[i]);
  const currentWeights=weights(currentCaps,stocks.map(s=>s.floatFactor),currentMembers);
  stocks.forEach((s,i)=>Object.assign(s,{price0:prices.at(-1)[i],cap0:currentCaps[i],currentMember:currentMembers[i],
    currentWeight:currentWeights[i],advShares:sum(volumes.slice(-20).map(row=>row[i]))/20,
    advDollars:sum(volumes.slice(-20).map((row,j)=>row[i]*prices[prices.length-20+j][i]))/20}));
  const truth={annualVol:p.annualVol,volatilities,volatilityMultipliers:multipliers,correlation:p.correlation,annualLogDrift:p.annualLogDrift};
  const training={days:Array.from({length:p.trainingDays+1},(_,i)=>i-p.trainingDays),prices,logReturns,volumes,
    assetIds:stocks.map(s=>s.id),truth};
  return {params:p,stocks,training,previousReview:-previousOffset};
}

function forecastAssumptions(p,universe,calibration) {
  const supplied=calibration?.params||calibration?.estimates||calibration||{};
  const assumed={};
  for(const key of ['annualVol','correlation','annualLogDrift','rho','lambda','eta0','eta1']) assumed[key]=supplied[key]??p[key];
  assumed.liquidation=p.liquidation;
  if(!finite(...Object.values(assumed))||assumed.annualVol<=0||assumed.annualVol>5||assumed.correlation<0||assumed.correlation>=1||
    Math.abs(assumed.annualLogDrift)>10||assumed.rho<0||assumed.rho>1||assumed.lambda<=0||assumed.eta0<=0||assumed.eta1<=0) {
    throw new RangeError('The assumed calibration must have positive costs and volatility, 0 ≤ correlation < 1, and 0 ≤ retention ≤ 1.');
  }
  const suppliedVols=calibration?.perAssetVolatilities||supplied.perAssetVolatilities;
  assumed.volatilities=suppliedVols?.length===p.stockCount?suppliedVols.slice():universe.training.truth.volatilityMultipliers.map(x=>x*assumed.annualVol);
  if(assumed.volatilities.some(x=>!Number.isFinite(x)||x<=0||x>10)) throw new RangeError('Per-company forecast volatilities must be positive and finite.');
  assumed.calibrated=Boolean(calibration);
  return assumed;
}

/** Every Monte Carlo draw ranks the entire universe and fills exactly K places. */
export function simulateRankProbabilities({caps,floats,indexSize,days,volatilities,correlation,annualLogDrift,draws,seed}) {
  const n=caps.length;
  if(n!==floats.length||n!==volatilities.length||indexSize<1||indexSize>=n||days<0||draws<1||
    !Number.isInteger(draws)||correlation<0||correlation>=1||caps.some(x=>x<=0)||volatilities.some(x=>x<=0)) throw new RangeError('Invalid joint rank experiment.');
  if(days===0) {
    const selection=membership(caps,indexSize),ranking=rankedIndices(caps),w=weights(caps,floats,selection);
    return {probabilities:selection.map(Number),counts:selection.map(x=>x?draws:0),standardErrors:Array(n).fill(0),
      expectedRanks:caps.map((_,i)=>ranking.indexOf(i)+1),expectedWeights:w,draws,probabilitySum:indexSize};
  }
  const rng=randomGenerator(seed),counts=Array(n).fill(0),rankSum=Array(n).fill(0),weightSum=Array(n).fill(0);
  const tau=days/DAYS,root=Math.sqrt(tau),marketScale=Math.sqrt(correlation),ownScale=Math.sqrt(1-correlation);
  for(let sample=0;sample<draws;sample++) {
    const market=rng.normal(),terminal=caps.map((cap,i)=>cap*Math.exp(annualLogDrift*tau+
      volatilities[i]*root*(marketScale*market+ownScale*rng.normal())));
    const order=rankedIndices(terminal);
    let denominator=0;
    for(let place=0;place<indexSize;place++) denominator+=terminal[order[place]]*floats[order[place]];
    order.forEach((index,place)=>{
      rankSum[index]+=place+1;
      if(place<indexSize){counts[index]++;weightSum[index]+=terminal[index]*floats[index]/denominator;}
    });
  }
  const probabilities=counts.map(value=>value/draws);
  return {probabilities,counts,standardErrors:probabilities.map(q=>Math.sqrt(q*(1-q)/draws)),
    expectedRanks:rankSum.map(value=>value/draws),expectedWeights:weightSum.map(value=>value/draws),draws,
    probabilitySum:sum(probabilities)};
}

function realizedMarket(p,universe,end) {
  const rng=randomGenerator((p.seed>>>0)^0xAD90777D),vols=universe.training.truth.volatilities;
  const prices=[universe.stocks.map(s=>s.price0)],caps=[universe.stocks.map(s=>s.cap0)];
  for(let t=1;t<=end;t++) {
    const market=rng.normal();
    const next=prices.at(-1).map((price,i)=>price*Math.exp(p.annualLogDrift/DAYS+vols[i]/Math.sqrt(DAYS)*
      (Math.sqrt(p.correlation)*market+Math.sqrt(1-p.correlation)*rng.normal())));
    prices.push(next);caps.push(next.map((price,i)=>price*universe.stocks[i].sharesOutstanding));
  }
  return {days:Array.from({length:end+1},(_,i)=>i),prices,caps};
}

/** The general symmetric game retains the paper's exact verification conditions. */
export function rebalanceGameCoefficients({rho,lambda:lam,eta0,eta1,liquidation:L},s) {
  if(!finite(rho,lam,eta0,eta1,L,s)||rho<0||rho>1||lam<=0||eta0<=0||eta1<=0||L<0||s===0) throw new RangeError('Invalid separating-game coefficients.');
  const b=1-rho,c=lam*b,h=eta1+L+2*c,d=L+c,den=h*h-c*c;
  const k=-(h*d-c*lam/2)/den,ell=-(h*lam/2-c*d)/den,g=-b/(h+c),beta=1/(h+c);
  const r=ell*(1+1/s)+g*rho*lam,f=lam*(0.5-rho)*r-lam*rho*rho,tau=(d+c*(r+rho))/h,Q0=L+lam;
  const A=Q0+f-tau*d,H=eta0+lam+Q0+2*f-h*tau*tau;
  const C=lam*(0.5-rho)-tau*c,D=-rho-tau*b,P=A+C*ell,Q=lam*(1-tau)/2+C*k,R=rho*lam*(D+C*g),F=tau-1+C*beta;
  const mean_diag=eta0+lam+P+R,mean_off=lam/2+Q+R;
  return {rho,lambda:lam,eta0,eta1,liquidation:L,s,b,c,h,d,k,ell,g,beta,r,f,tau,Q0,A,H,C,D,P,Q,R,F,
    mean_diag,mean_off,Mplus:mean_diag+mean_off,Mminus:mean_diag-mean_off,psi:s*H+A};
}

export function solveRebalanceGame(costs,branch='steep') {
  const {rho,lambda:lam,eta0,eta1,liquidation:L}=costs;
  const b=1-rho,c=lam*b,h=eta1+L+2*c,d=L+c,den=h*h-c*c;
  const ell=-(h*lam/2-c*d)/den,g=-b/(h+c),rp=ell+g*rho*lam;
  const fp=lam*(0.5-rho)*rp-lam*rho*rho,tp=(d+c*(rp+rho))/h;
  const Hp=eta0+lam+(L+lam)+2*fp-h*tp*tp,Ap=L+lam+fp-tp*d;
  const h1=2*ell*(lam*(0.5-rho)-c*tp),h2=-c*c*ell*ell/h,a1=ell*(lam*(0.5-rho)-c*d/h);
  const quadratic=[Hp,h1+Ap,h2+a1],discriminant=quadratic[1]**2-4*quadratic[0]*quadratic[2];
  if(!finite(...quadratic,discriminant)||discriminant<0||Math.abs(Hp)<1e-12) return {valid:false,status:'No verified candidate',reason:'This parameter point has no separated quadratic roots in the illustrated family.',branch};
  const q=-0.5*(quadratic[1]+(quadratic[1]>=0?1:-1)*Math.sqrt(discriminant));
  const roots=[q/quadratic[0],q===0?0:quadratic[2]/q].sort((a,b)=>Math.abs(b)-Math.abs(a));
  const s=roots[branch==='steep'?0:1];
  if(Math.abs(s)<1e-12) return {valid:false,status:'Excluded zero slope',reason:'A zero slope cannot reveal private inventory.',branch,s,roots};
  const cf=rebalanceGameCoefficients(costs,s),residual=Math.abs(cf.psi)/(1+Math.abs(cf.s*cf.H)+Math.abs(cf.A));
  const boundary=Math.abs(cf.H)<1e-10&&Math.abs(cf.A)<1e-10;
  const valid=residual<1e-9&&(cf.H>0||boundary)&&Math.abs(cf.Mplus*cf.Mminus)>1e-10;
  return {...cf,branch,roots,residual,valid,status:valid?(boundary?'Non-strict equilibrium':'Strict equilibrium'):'Stationary candidate only',
    reason:valid?'The slope equation, nonnegative curvature and nonsingular mean equations hold.':'Negative curvature or singular mean equations prevent equilibrium verification.',boundary};
}

function eventProfile(day,timeline) {
  if(day<=timeline.reference) return 0.35*day/timeline.reference;
  if(day<=timeline.effective) return 0.35+0.65*(day-timeline.reference)/(timeline.effective-timeline.reference);
  return timeline.end===timeline.effective?1:1-0.75*(day-timeline.effective)/(timeline.end-timeline.effective);
}

function tradingExperiment({p,assumed,stock,index,eventProbability,realizedEvent,amplitude,quantityUnit,priceUnit,timeline}) {
  const assumedCosts={rho:assumed.rho,lambda:assumed.lambda,eta0:assumed.eta0,eta1:assumed.eta1,liquidation:p.liquidation};
  const generatingCosts={rho:p.rho,lambda:p.lambda,eta0:p.eta0,eta1:p.eta1,liquidation:p.liquidation};
  const cf=solveRebalanceGame(assumedCosts,p.branch),q0=0.35*amplitude/priceUnit,q1=0.65*amplitude/priceUnit;
  const alpha0=q0*eventProbability,meanAlpha1=q1*eventProbability,alpha1=q1*Number(realizedEvent);
  const typeRng=randomGenerator(((p.seed>>>0)^0x7E95761E)^Math.imul(index+1,0x9E3779B1));
  const inventoryMeans=[0.3,-0.2],types=inventoryMeans.map(mean=>mean+p.inventorySd*typeRng.normal());
  const common={...cf,assumedCosts,generatingCosts,calibrated:assumed.calibrated,alpha0,meanAlpha1,alpha1,q0,q1,
    inventoryMeans,initialInventories:types,quantityUnit,priceUnit,orders:[],pressure:[]};
  if(!cf.valid) return common;
  const rhs=inventoryMeans.map((mean,i)=>alpha0-cf.F*meanAlpha1-cf.P*mean-cf.Q*inventoryMeans[1-i]);
  const meanOrders=rhs.map((value,i)=>(cf.mean_diag*value-cf.mean_off*rhs[1-i])/(cf.Mplus*cf.Mminus));
  const first=types.map((theta,i)=>meanOrders[i]+cf.s*(theta-inventoryMeans[i]));
  const afterFirst=types.map((theta,i)=>theta+first[i]);
  const pressure1=p.rho*p.lambda*sum(first);
  const second=types.map((_,i)=>cf.k*afterFirst[i]+cf.ell*afterFirst[1-i]+cf.g*pressure1+cf.beta*alpha1);
  const afterSecond=afterFirst.map((inventory,i)=>inventory+second[i]);
  const pressure2=p.rho*(pressure1+p.lambda*sum(second));
  const alpha0Realized=q0*Number(realizedEvent);
  const orders=types.map((theta,i)=>{
    const initialCost=p.eta0*first[i]**2/2+p.lambda*first[i]*sum(first)/2-alpha0Realized*afterFirst[i];
    const secondCost=p.eta1*second[i]**2/2+second[i]*pressure1+p.lambda*second[i]*sum(second)/2-alpha1*afterSecond[i];
    const terminalCost=-afterSecond[i]*pressure2+p.lambda*afterSecond[i]*sum(afterSecond)/2+p.liquidation*afterSecond[i]**2/2;
    return {trader:i+1,initialInventory:theta,firstOrder:first[i],inventoryAfterFirst:afterFirst[i],secondOrder:second[i],
      inventoryAfterSecond:afterSecond[i],liquidation:-afterSecond[i],finalInventory:0,
      firstShares:first[i]*quantityUnit,secondShares:second[i]*quantityUnit,liquidationShares:-afterSecond[i]*quantityUnit,
      realizedCost:initialCost+secondCost+terminalCost,realizedCostDollars:(initialCost+secondCost+terminalCost)*quantityUnit*priceUnit,
      executionCostDollars:(initialCost+secondCost+terminalCost+alpha0Realized*afterFirst[i]+alpha1*afterSecond[i])*quantityUnit*priceUnit,
      benchmarkCreditDollars:(alpha0Realized*afterFirst[i]+alpha1*afterSecond[i])*quantityUnit*priceUnit};
  });
  return {...common,meanOrders,orders,pressure:[{day:0,pressure:0},{day:timeline.reference,pressure:pressure1},{day:timeline.effective,pressure:pressure2}],
    meanResidual:Math.max(...rhs.map((value,i)=>Math.abs(cf.mean_diag*meanOrders[i]+cf.mean_off*meanOrders[1-i]-value))),
    orderDates:[0,timeline.reference,timeline.effective],stockId:stock.id};
}

let universeCache=null,marketCache=null,rankCache=null,pathCache=null;

/** Complete synthetic review, with fitted assumptions kept separate from generated outcomes. */
export function simulateRebalance({params={},universe,calibration=null}={}) {
  const p=settings(params);
  const historyKey=JSON.stringify([p.seed,p.stockCount,p.indexSize,p.trainingDays,p.annualVol,p.correlation,p.annualLogDrift]);
  if(!universe) {
    if(!universeCache||universeCache.key!==historyKey) universeCache={key:historyKey,value:buildRebalanceUniverse(p)};
    universe=universeCache.value;
  }
  if(universe.stocks.length!==p.stockCount) throw new RangeError('The supplied training universe has the wrong number of stocks.');
  const assumed=forecastAssumptions(p,universe,calibration);
  const timeline={reference:p.referenceDays,announcement:p.referenceDays+p.announcementLag,
    effective:p.referenceDays+p.announcementLag+p.effectiveLag,
    end:p.referenceDays+p.announcementLag+p.effectiveLag+p.postDays,previousReview:universe.previousReview};
  const marketKey=JSON.stringify([historyKey,timeline.end]);
  if(!marketCache||marketCache.key!==marketKey) marketCache={key:marketKey,value:realizedMarket(p,universe,timeline.end)};
  const market=marketCache.value,floats=universe.stocks.map(s=>s.floatFactor);
  const rankKey=JSON.stringify([historyKey,p.referenceDays,p.indexSize,p.simulationDraws,assumed.volatilities,assumed.correlation,assumed.annualLogDrift]);
  if(!rankCache||rankCache.key!==rankKey) rankCache={key:rankKey,value:simulateRankProbabilities({caps:universe.stocks.map(s=>s.cap0),floats,indexSize:p.indexSize,
    days:p.referenceDays,volatilities:assumed.volatilities,correlation:assumed.correlation,annualLogDrift:assumed.annualLogDrift,
    draws:p.simulationDraws,seed:(p.seed>>>0)^0x9E3779B9})};
  const rank=rankCache.value,selection=membership(market.caps[timeline.reference],p.indexSize),oldMembers=universe.stocks.map(s=>s.currentMember);
  const before=weights(market.caps[timeline.effective],floats,oldMembers),target=weights(market.caps[timeline.effective],floats,selection),aum=p.aumMillions*1e6;
  const stocks=universe.stocks.map((stock,i)=>({...stock,inclusionProbability:rank.probabilities[i],probabilitySE:rank.standardErrors[i],
    expectedRank:rank.expectedRanks[i],forecastWeight:rank.expectedWeights[i],forecastFlowDollars:aum*(rank.expectedWeights[i]-stock.currentWeight)}));
  const flows=stocks.map((stock,i)=>{
    const deltaWeight=target[i]-before[i],flowDollars=aum*deltaWeight,price=market.prices[timeline.effective][i];
    const tradeShares=flowDollars/price;
    return {id:stock.id,name:stock.name,currentMember:stock.currentMember,targetMember:selection[i],
      action:!stock.currentMember&&selection[i]?'Add':stock.currentMember&&!selection[i]?'Delete':
        stock.currentMember&&selection[i]?(Math.abs(deltaWeight)<=1e-12?'Unchanged':deltaWeight>0?'Reweight buy':'Reweight sell'):'Outside index',
      price,oldWeight:before[i],targetWeight:target[i],deltaWeight,flowDollars,tradeShares,advShares:stock.advShares,
      flowADV:Math.abs(tradeShares)/stock.advShares};
  });
  const pathKey=JSON.stringify([rankKey,timeline.end]);
  if(!pathCache||pathCache.key!==pathKey) {
    const posteriorDraws=Math.min(512,p.simulationDraws),rows=[];
    for(let day=0;day<=timeline.end;day++) {
      if(day===0) rows.push({day,probabilities:rank.probabilities,draws:p.simulationDraws});
      else if(day>=timeline.reference) rows.push({day,probabilities:selection.map(Number),draws:0});
      else {
        const r=simulateRankProbabilities({caps:market.caps[day],floats,indexSize:p.indexSize,days:timeline.reference-day,
          volatilities:assumed.volatilities,correlation:assumed.correlation,annualLogDrift:assumed.annualLogDrift,
          draws:posteriorDraws,seed:(p.seed>>>0)^0xD2511F53});
        rows.push({day,probabilities:r.probabilities,draws:posteriorDraws});
      }
    }
    pathCache={key:pathKey,value:rows};
  }
  const index=p.selectedStock,stock=stocks[index],isDelete=stock.currentMember,event=isDelete?'deletion':'addition';
  const eventProbability=isDelete?1-rank.probabilities[index]:rank.probabilities[index];
  const realizedEvent=isDelete?!selection[index]:selection[index];
  const candidateSet=membership(stocks.map(s=>s.cap0),p.indexSize);
  const referenceDenominator=sum(stocks.filter((_,i)=>candidateSet[i]).map(s=>s.cap0*s.floatFactor));
  const potentialWeight=isDelete?stock.currentWeight:stock.cap0*stock.floatFactor/referenceDenominator;
  const potentialFlowDollars=(isDelete?-1:1)*aum*potentialWeight;
  const quantityUnit=stock.advShares,priceUnit=0.01*stock.price0;
  const potentialFlowADV=Math.abs(potentialFlowDollars)/(stock.price0*stock.advShares);
  const amplitude=(isDelete?-1:1)*p.impactAmplitude*stock.price0*Math.sqrt(potentialFlowADV);
  const probabilityPath=pathCache.value.map(row=>({day:row.day,inclusionProbability:row.probabilities[index],
    eventProbability:isDelete?1-row.probabilities[index]:row.probabilities[index],mcDraws:row.draws}));
  const selected={id:stock.id,index,name:stock.name,event,eventProbability,realizedEvent,potentialFlowDollars,potentialFlowADV,
    priceUnit,quantityUnit,benchmarkAmplitudeDollars:amplitude,benchmarkAmplitudeReturn:amplitude/stock.price0,probabilityPath,
    pricePath:market.days.map(day=>({day,price:market.prices[day][index],cap:market.caps[day][index]})),
    benchmarkPath:probabilityPath.map(row=>({day:row.day,profile:eventProfile(row.day,timeline),probability:row.eventProbability,
      componentDollars:amplitude*eventProfile(row.day,timeline)*row.eventProbability})),
    game:tradingExperiment({p,assumed,stock,index,eventProbability,realizedEvent,amplitude,quantityUnit,priceUnit,timeline})};
  const totalBuys=sum(flows.map(row=>Math.max(0,row.flowDollars))),totalSells=Math.max(0,-sum(flows.map(row=>Math.min(0,row.flowDollars))));
  const realized={...market,selection,selectionIds:stocks.filter((_,i)=>selection[i]).map(s=>s.id),flows,totalBuys,totalSells,
    netFlow:sum(flows.map(row=>row.flowDollars)),oldWeightSum:sum(before),targetWeightSum:sum(target)};
  const checks={filledPlaces:sum(selection.map(Number)),requiredPlaces:p.indexSize,
    monteCarloMembershipTotal:sum(rank.counts),requiredMonteCarloMembershipTotal:p.indexSize*p.simulationDraws,
    probabilitySum:rank.probabilitySum,forecastWeightSum:sum(rank.expectedWeights),
    forecastNetFlow:sum(stocks.map(s=>s.forecastFlowDollars)),oldWeightSum:sum(before),targetWeightSum:sum(target),
    netFlow:realized.netFlow,flowDollarIdentityError:Math.max(...flows.map(row=>Math.abs(row.tradeShares*row.price-row.flowDollars))),
    maximumFinalInventory:Math.max(0,...selected.game.orders.map(row=>Math.abs(row.finalInventory))),
    finitePrices:market.prices.every(row=>row.every(value=>Number.isFinite(value)&&value>0)),
    nonnegativeWeights:before.every(x=>x>=0)&&target.every(x=>x>=0),trainingLastDay:0,firstEvaluationDay:1};
  return {params:p,assumptions:assumed,stocks,timeline,training:universe.training,
    probabilities:rank.probabilities,terminalInclusionCounts:rank.counts,probabilitySum:rank.probabilitySum,
    realized,selected,checks,
    conventions:{selection:'Top K full-capitalization companies at R; fixed shares and float factors; all names satisfy eligibility.',
      weights:'Float-capitalization weights using effective-date prices; old membership remains fixed from the previous synthetic review.',
      forecasts:'Joint Monte Carlo ranks the entire synthetic universe. Weights in the forecast table are expected reference-date weights, marked at current AUM.',
      quantities:'One game quantity unit equals the selected company’s trailing 20-session synthetic ADV in shares; one price unit equals 1% of its current price.',
      amplitude:'Signed pre-review potential flow divided by current ADV determines an illustrative square-root benchmark amplitude. Realized effective-date flows are never used in the prior.',
      prices:'Capitalization prices are exogenous. Benchmark and execution-pressure components remain separate; index flow is not also inserted as an outside strategic order.',
      information:'Public rank inputs reveal the fixed review event at R. A is the official announcement. Decisions occur at 0 and R, with compulsory liquidation at E.',
      calibration:'Training returns and separate execution observations may estimate planning inputs. Applying estimates does not regenerate evaluation market paths or private inventory draws.'}};
}
