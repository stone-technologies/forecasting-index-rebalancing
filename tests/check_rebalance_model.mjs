import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';

const baseSource=await readFile(new URL('../docs/model.js',import.meta.url),'utf8');
const baseURL=`data:text/javascript;base64,${Buffer.from(baseSource).toString('base64')}`;
const base=await import(baseURL);
const source=(await readFile(new URL('../docs/rebalance-model.js',import.meta.url),'utf8')).replace("'./model.js'",JSON.stringify(baseURL));
const model=await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`);
let checks=0;
function close(actual,expected,label,tolerance=1e-9) {
  assert.ok(Number.isFinite(actual),`${label}: nonfinite value`);
  assert.ok(Math.abs(actual-expected)<=tolerance*(1+Math.abs(expected)),`${label}: ${actual} differs from ${expected}`);
  checks++;
}

const initial=model.simulateRebalance();
assert.equal(initial.stocks.length,24);
assert.equal(initial.training.logReturns.length,126);
assert.equal(initial.training.prices.length,127);
assert.equal(initial.training.days.at(-1),0);
assert.equal(initial.timeline.previousReview,-63);
assert.equal(initial.timeline.reference,20);
assert.equal(initial.timeline.announcement,25);
assert.equal(initial.timeline.effective,35);
assert.equal(initial.timeline.end,45);
assert.equal(initial.realized.selection.filter(Boolean).length,10);
assert.equal(initial.terminalInclusionCounts.reduce((a,b)=>a+b,0),20000);
close(initial.probabilitySum,10,'Every joint rank draw fills exactly ten places');
close(initial.checks.forecastWeightSum,1,'Expected reference weights sum to one');
close(initial.realized.oldWeightSum,1,'Old portfolio weights sum to one at the effective date');
close(initial.realized.targetWeightSum,1,'New index weights sum to one at the effective date');
close(initial.realized.netFlow,0,'The self-financed index rebalance has zero net dollars',1e-5);
close(initial.checks.forecastNetFlow,0,'Forecast rebalance is self-financed',1e-5);
close(initial.realized.totalBuys,initial.realized.totalSells,'Buy and sell dollars match');
close(Math.sqrt(initial.training.truth.volatilities.reduce((s,x)=>s+x*x,0)/24),initial.params.annualVol,
  'Heterogeneous annual volatilities preserve the calibrated RMS scale');
assert.ok(initial.checks.nonnegativeWeights&&initial.checks.finitePrices);
for(const stock of initial.stocks) {
  close(stock.cap0,stock.price0*stock.sharesOutstanding,'Capitalization matches fixed shares and price');
  assert.ok(stock.inclusionProbability>=0&&stock.inclusionProbability<=1);
  assert.ok(stock.expectedRank>=1&&stock.expectedRank<=24);
  assert.ok(stock.advShares>0&&stock.advDollars>0);
}
for(const row of initial.realized.flows) {
  close(row.flowDollars,row.deltaWeight*initial.params.aumMillions*1e6,'Flow equals AUM times weight change');
  close(row.tradeShares*row.price,row.flowDollars,'Share order equals dollar flow at the execution price');
  close(row.flowADV,Math.abs(row.tradeShares)/row.advShares,'Flow in ADV uses training-only share volume');
  if(row.action==='Add') assert.ok(!row.currentMember&&row.targetMember&&row.flowDollars>0);
  if(row.action==='Delete') assert.ok(row.currentMember&&!row.targetMember&&row.flowDollars<0);
}
const expectedMembers=initial.realized.caps[initial.timeline.reference].map((cap,index)=>({cap,index}))
  .sort((a,b)=>b.cap-a.cap).slice(0,10).map(row=>row.index).sort((a,b)=>a-b);
assert.deepEqual(initial.realized.selection.flatMap((chosen,index)=>chosen?[index]:[]),expectedMembers,
  'Membership uses reference-date full caps, not effective prices or predicted probabilities');
for(const point of initial.selected.probabilityPath.filter(row=>row.day>=initial.timeline.reference)) {
  assert.equal(point.inclusionProbability,Number(initial.realized.selection[initial.selected.index]));
  assert.equal(point.eventProbability,Number(initial.selected.realizedEvent));
  assert.equal(point.mcDraws,0,'There is no unresolved selection simulation after the public reference date');
}
assert.equal(initial.selected.probabilityPath[0].eventProbability,initial.selected.eventProbability);
close(initial.selected.priceUnit,initial.stocks[initial.selected.index].price0*0.01,'Declared physical price unit');
close(initial.selected.quantityUnit,initial.stocks[initial.selected.index].advShares,'Declared physical quantity unit');
close(Math.abs(initial.selected.benchmarkAmplitudeReturn),initial.params.impactAmplitude*Math.sqrt(initial.selected.potentialFlowADV),
  'Illustrative benchmark amplitude uses pre-review potential flow only');
checks+=18;

// Applying fitted assumptions changes decisions, but cannot rewrite held-out observations or private draws.
const assumed={annualVol:0.55,correlation:0.25,annualLogDrift:0.12,rho:0.5,lambda:1.3,eta0:0.85,eta1:1.15};
const changed=model.simulateRebalance({calibration:assumed});
assert.deepEqual(changed.training,initial.training);
assert.deepEqual(changed.realized.prices,initial.realized.prices);
assert.deepEqual(changed.realized.caps,initial.realized.caps);
assert.deepEqual(changed.realized.flows,initial.realized.flows);
assert.deepEqual(changed.selected.game.initialInventories,initial.selected.game.initialInventories);
assert.deepEqual(changed.selected.game.generatingCosts,initial.selected.game.generatingCosts);
assert.notDeepEqual(changed.probabilities,initial.probabilities);
assert.notDeepEqual(changed.selected.game.orders,initial.selected.game.orders);
close(changed.selected.benchmarkAmplitudeReturn,initial.selected.benchmarkAmplitudeReturn,
  'Calibration cannot use realized flows to rescale the benchmark opportunity');
for(const [key,value] of Object.entries(assumed)) close(changed.assumptions[key],value,`Applied assumed ${key}`);
assert.equal(changed.selected.game.valid,true);
assert.equal(changed.selected.game.calibrated,true);
const selectedChanged=model.simulateRebalance({params:{selectedStock:6}});
assert.deepEqual(selectedChanged.realized.prices,initial.realized.prices);
assert.deepEqual(selectedChanged.probabilities,initial.probabilities);
assert.equal(selectedChanged.selected.event,'deletion');
close(selectedChanged.selected.eventProbability,1-selectedChanged.stocks[6].inclusionProbability,'Incumbent uses the deletion event');
assert.ok(selectedChanged.selected.benchmarkAmplitudeReturn<0);
const distantEffective=model.simulateRebalance({params:{effectiveLag:20}});
close(distantEffective.selected.benchmarkAmplitudeReturn,initial.selected.benchmarkAmplitudeReturn,
  'Future implementation prices cannot leak into the forecast amplitude');
assert.deepEqual(distantEffective.probabilities,initial.probabilities);
const doubledAUM=model.simulateRebalance({params:{aumMillions:10000}});
initial.realized.flows.forEach((flow,i)=>close(doubledAUM.realized.flows[i].flowDollars,2*flow.flowDollars,'Dollar flow scales with index AUM'));
close(doubledAUM.selected.benchmarkAmplitudeReturn,Math.SQRT2*initial.selected.benchmarkAmplitudeReturn,
  'Declared square-root amplitude scales with square root of AUM');
checks+=17;

const rankInput={caps:[100,95,90,85,80],floats:[0.8,0.7,0.9,1,0.75],indexSize:2,days:20,
  volatilities:[0.25,0.3,0.35,0.4,0.45],correlation:0.5,annualLogDrift:0.04,draws:1000,seed:6311};
const rank=model.simulateRankProbabilities(rankInput);
const increased=model.simulateRankProbabilities({...rankInput,caps:[100,95,120,85,80]});
assert.ok(increased.probabilities[2]>=rank.probabilities[2],
  'Raising a candidate capitalization cannot reduce inclusion under common random draws');
close(rank.probabilitySum,2,'Joint probability sum in an independent small universe');
const revealed=model.simulateRankProbabilities({...rankInput,days:0});
assert.deepEqual(revealed.probabilities,[1,1,0,0,0]);
close(revealed.expectedWeights.reduce((a,b)=>a+b,0),1,'Deterministic reference weights sum to one');
const commonDrift=model.simulateRankProbabilities({...rankInput,annualLogDrift:0.8});
assert.deepEqual(commonDrift.probabilities,rank.probabilities,'A common log drift cancels from relative capitalization ranks');
checks+=3;

// General-cost root solver agrees with the paper's independently stored reference solution.
for(const rho of [0,0.25,0.6,0.65,0.9,1]) for(const branch of ['steep','shallow']) {
  const cf=model.solveRebalanceGame({rho,lambda:1,eta0:1,eta1:1,liquidation:2},branch);
  const reference=base.equilibrium({rho,branch});
  assert.equal(cf.valid,reference.valid);
  for(const field of ['s','H','h','tau','F','Mplus','Mminus']) close(cf[field],reference[field],`Reference ${branch} ${field}`);
}

function originalProfileCost(costs,cf,alpha0,alpha1,theta,a,centers,means) {
  let expected=0;
  for(const rivalTheta of [means[1]-0.9,means[1]+0.9]) {
    const aj=centers[1]+cf.s*(rivalTheta-means[1]),x=theta+a,xj=rivalTheta+aj;
    const inferred=means[0]+(a-centers[0])/cf.s+a,Y=costs.rho*costs.lambda*(a+aj);
    const uj=cf.k*xj+cf.ell*inferred+cf.g*Y+cf.beta*alpha1;
    const u=-(cf.d*x+costs.lambda*xj/2+cf.c*uj+cf.b*Y-alpha1)/cf.h;
    const xf=x+u,xjf=xj+uj,Yf=costs.rho*(Y+costs.lambda*(u+uj));
    const initial=costs.eta0*a*a/2+costs.lambda*a*(a+aj)/2-alpha0*x;
    const later=costs.eta1*u*u/2+u*Y+costs.lambda*u*(u+uj)/2-alpha1*xf;
    const terminal=-xf*Yf+costs.lambda*xf*(xf+xjf)/2+costs.liquidation*xf*xf/2;
    expected+=(initial+later+terminal)/2;
  }
  return expected;
}
for(const costs of [
  {rho:0.7,lambda:0.8,eta0:1.2,eta1:0.9,liquidation:2.2},
  {rho:0.4,lambda:1.3,eta0:0.7,eta1:1.4,liquidation:1.5},
  {rho:0.95,lambda:1.1,eta0:1.05,eta1:1.15,liquidation:2},
]) for(const branch of ['steep','shallow']) {
  const cf=model.solveRebalanceGame(costs,branch);
  if(!cf.valid) continue;
  const means=[0.3,-0.2],theta=0.6,alpha0=0.9,alpha1=0.7;
  const rhs=means.map((mean,i)=>alpha0-cf.F*alpha1-cf.P*mean-cf.Q*means[1-i]);
  const centers=rhs.map((value,i)=>(cf.mean_diag*value-cf.mean_off*rhs[1-i])/(cf.Mplus*cf.Mminus));
  const a=centers[0]+cf.s*(theta-means[0]);
  const baseline=originalProfileCost(costs,cf,alpha0,alpha1,theta,a,centers,means);
  for(const delta of [-0.7,-0.2,0.1,0.6]) {
    const actual=originalProfileCost(costs,cf,alpha0,alpha1,theta,a+delta,centers,means)-baseline;
    close(actual,cf.H*delta*delta/2,'General-cost equilibrium against original unilateral trading costs',2e-9);
  }
}
for(const result of [initial,changed,selectedChanged]) {
  const game=result.selected.game;
  assert.ok(game.valid);
  for(const order of game.orders) {
    close(order.initialInventory+order.firstOrder,order.inventoryAfterFirst,'First inventory balance');
    close(order.inventoryAfterFirst+order.secondOrder,order.inventoryAfterSecond,'Second inventory balance');
    close(order.inventoryAfterSecond+order.liquidation,0,'Compulsory liquidation clears inventory');
    close(order.realizedCostDollars,order.executionCostDollars-order.benchmarkCreditDollars,
      'Realized cost charges execution once and credits the event benchmark once');
  }
  const [pressure1,pressure2]=game.pressure.slice(1).map(row=>row.pressure);
  close(pressure1,result.params.rho*result.params.lambda*game.orders.reduce((total,row)=>total+row.firstOrder,0),
    'Actual first pressure uses generating execution coefficients');
  close(pressure2,result.params.rho*(pressure1+result.params.lambda*game.orders.reduce((total,row)=>total+row.secondOrder,0)),
    'Actual second pressure uses generating execution coefficients');
}
const invalid=model.simulateRebalance({params:{rho:0.4,branch:'shallow'}});
assert.equal(invalid.selected.game.valid,false,'Invalid stationary profiles are not shown as equilibrium trades');
assert.deepEqual(invalid.selected.game.orders,[]);
const unchanged=model.simulateRebalance({params:{annualVol:0.001}});
assert.equal(unchanged.realized.flows.filter(row=>row.action==='Unchanged').length,unchanged.params.indexSize,
  'An unchanged membership set must not label zero-weight changes as buy orders');
assert.ok(unchanged.realized.flows.every(row=>Math.abs(row.deltaWeight)<=1e-12));
assert.equal(unchanged.realized.totalBuys,0);
assert.equal(unchanged.realized.totalSells,0);
assert.throws(()=>model.simulateRebalance({calibration:{rho:1.1}}),RangeError,'An inadmissible fit is rejected rather than clamped');
assert.deepEqual(model.simulateRebalance().realized,initial.realized,'Seed reproduces the complete held-out review');
checks+=11;

console.log(`${checks} synthetic-rebalance checks passed: joint selection, accounting, calibration isolation, general-cost equilibria and held-out reproducibility.`);
