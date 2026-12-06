/** Parameter estimates from a synthetic training panel and separate execution observations. */
const YEAR = 252;
const Z95 = 1.959963984540054;
const finite = values => values.every(Number.isFinite);
const mean = values => values.reduce((sum, value) => sum + value, 0) / values.length;
const variance = values => {
  const center = mean(values);
  return values.reduce((sum, value) => sum + (value - center) ** 2, 0) / (values.length - 1);
};

function seededNormals(seed) {
  let state = seed >>> 0, spare = null;
  function uniform() {
    state = (state + 0x6D2B79F5) >>> 0;
    let value = state;
    value = Math.imul(value ^ (value >>> 15), value | 1);
    value ^= value + Math.imul(value ^ (value >>> 7), value | 61);
    return ((value ^ (value >>> 14)) >>> 0) / 4294967296;
  }
  return () => {
    if (spare !== null) { const value = spare; spare = null; return value; }
    const radius = Math.sqrt(-2 * Math.log(Math.max(uniform(), 1e-15)));
    const angle = 2 * Math.PI * uniform();
    spare = radius * Math.sin(angle);
    return radius * Math.cos(angle);
  };
}

function estimateRow(key, label, estimate, se, unit, source, {truth=null, identified=true,
  admissible=true, note=''}={}) {
  const hasEstimate = Number.isFinite(estimate), hasSE = Number.isFinite(se) && se >= 0;
  return {key, label, estimate:hasEstimate ? estimate : null, se:hasSE ? se : null,
    ci:hasEstimate && hasSE ? [estimate-Z95*se, estimate+Z95*se] : null,
    truth:Number.isFinite(truth) ? truth : null, unit, source,
    identified:identified && hasEstimate, admissible:admissible && hasEstimate, note};
}

/** Ordinary least squares, with an intercept supplied explicitly in the design. */
export function ordinaryLeastSquares(design, response) {
  const n=design.length, p=design[0]?.length || 0;
  if (!p || n <= p || response.length !== n || !finite(response)
    || design.some(row => row.length !== p || !finite(row))) {
    throw new RangeError('Regression needs finite observations and more rows than coefficients.');
  }
  const gram=Array.from({length:p},()=>Array(p).fill(0)), rhs=Array(p).fill(0);
  for (let i=0;i<n;i++) for(let j=0;j<p;j++) {
    rhs[j]+=design[i][j]*response[i];
    for(let k=0;k<p;k++) gram[j][k]+=design[i][j]*design[i][k];
  }
  const augmented=gram.map((row,i)=>[...row,...Array.from({length:p},(_,j)=>Number(i===j))]);
  const magnitude=Math.max(...gram.flat().map(Math.abs),1);
  for(let column=0;column<p;column++) {
    let pivot=column;
    for(let i=column+1;i<p;i++) if(Math.abs(augmented[i][column])>Math.abs(augmented[pivot][column])) pivot=i;
    if(Math.abs(augmented[pivot][column]) < magnitude*1e-12) {
      throw new RangeError('The calibration design is singular; its coefficients are not identified.');
    }
    [augmented[column],augmented[pivot]]=[augmented[pivot],augmented[column]];
    const divisor=augmented[column][column];
    for(let j=0;j<2*p;j++) augmented[column][j]/=divisor;
    for(let i=0;i<p;i++) if(i!==column) {
      const factor=augmented[i][column];
      for(let j=0;j<2*p;j++) augmented[i][j]-=factor*augmented[column][j];
    }
  }
  const inverse=augmented.map(row=>row.slice(p));
  const coefficients=inverse.map(row=>row.reduce((sum,value,j)=>sum+value*rhs[j],0));
  const fitted=design.map(row=>row.reduce((sum,value,j)=>sum+value*coefficients[j],0));
  const residuals=response.map((value,i)=>value-fitted[i]);
  const sse=residuals.reduce((sum,value)=>sum+value*value,0), responseMean=mean(response);
  const total=response.reduce((sum,value)=>sum+(value-responseMean)**2,0), residualVariance=sse/(n-p);
  const covariance=inverse.map(row=>row.map(value=>value*residualVariance));
  return {coefficients,standardErrors:covariance.map((row,i)=>Math.sqrt(Math.max(0,row[i]))),
    covariance,fitted,residuals,n,coefficientCount:p,rmse:Math.sqrt(sse/n),
    residualSE:Math.sqrt(residualVariance),r2:total>0 ? 1-sse/total : null};
}

/** These are additional synthetic observations; daily stock prices do not supply them. */
export function generateCalibrationData(seed=20261206,params={}) {
  if (typeof seed==='object') { params=seed;seed=params.seed ?? 20261206; }
  const truth={rho:params.rho ?? 0.65,lambda:params.lambda ?? 1,
    eta0:params.eta0 ?? 1,eta1:params.eta1 ?? 1};
  const samples=Math.round(params.executionSamples ?? 600);
  const pressureNoise=params.pressureNoise ?? 0.06,slippageNoise=params.slippageNoise ?? 0.04;
  if(!finite([seed,...Object.values(truth),samples,pressureNoise,slippageNoise]) || samples<24
    || samples>20000 || truth.rho<0 || truth.rho>1 || truth.lambda<=0 || truth.eta0<=0
    || truth.eta1<=0 || pressureNoise<0 || slippageNoise<0) {
    throw new RangeError('Execution calibration requires positive costs, 0 ≤ retention ≤ 1, and 24–20,000 observations.');
  }
  const normal=seededNormals((seed>>>0)^0xC6A4A793);
  const observations=Array.from({length:samples},(_,sample)=>{
    const block=sample%2,pressurePrev=normal(),ownQty=normal(),rivalQty=normal(),netQty=ownQty+rivalQty;
    const pressureNext=truth.rho*pressurePrev+truth.rho*truth.lambda*netQty+pressureNoise*normal();
    // Average execution price: dividing the quadratic block cost by the signed order.
    const slippage=pressurePrev+0.5*truth.lambda*netQty+0.5*truth[`eta${block}`]*ownQty+slippageNoise*normal();
    return {sample,time:sample-samples,block,pressurePrev,ownQty,rivalQty,netQty,pressureNext,slippage};
  });
  return {observations,truth,samples,seed,pressureNoise,slippageNoise,
    source:'Separate synthetic execution observations, generated before the forecast origin.',
    pressureEquation:'pressureNext = rho × pressurePrev + rho × lambda × netQty + independent noise',
    slippageEquation:'average execution slippage = pressurePrev + (lambda / 2) × netQty + (eta_block / 2) × ownQty + independent noise',
    observationNote:'Pressure, signed orders, and average execution prices are explicitly observed in this experiment. They are not inferred from daily prices.'};
}

/** Equal-weight market estimates. Uncertainty preserves dependence across stocks on a date. */
export function fitMarketParameters(training) {
  const returns=Array.isArray(training) ? training : training?.logReturns || training?.returns;
  const n=returns?.length || 0, assets=returns?.[0]?.length || 0;
  if(n<10 || assets<2 || returns.some(row=>row.length!==assets || !finite(row))) {
    throw new RangeError('Market calibration requires at least ten finite daily return rows and two stocks.');
  }
  if(Array.isArray(training?.days) && training.days.some(day=>day>0)) {
    throw new RangeError('Market calibration cannot include observations after the forecast origin.');
  }
  const truth=Array.isArray(training) ? {} : training.truth || {};
  const columns=Array.from({length:assets},(_,j)=>returns.map(row=>row[j]));
  const means=columns.map(mean),variances=columns.map(variance),sds=variances.map(Math.sqrt);
  const pooledVariance=mean(variances),annualVol=Math.sqrt(YEAR*pooledVariance);
  const equalReturns=returns.map(row=>mean(row)),annualLogDrift=YEAR*mean(equalReturns);
  const driftSE=YEAR*Math.sqrt(variance(equalReturns)/n);
  const varianceScores=returns.map(row=>row.reduce((sum,value,j)=>sum+(value-means[j])**2,0)/assets*n/(n-1));
  const varianceSE=Math.sqrt(variance(varianceScores)/n);
  const volSE=annualVol>0 ? YEAR*varianceSE/(2*annualVol) : null;
  const standardized=returns.map(row=>row.map((value,j)=>sds[j]>0 ? (value-means[j])/sds[j] : 0));
  const pairCorrelations=[],influence=Array(n).fill(0);
  for(let i=0;i<assets;i++) for(let j=i+1;j<assets;j++) {
    if(sds[i]===0 || sds[j]===0) continue;
    const rawCorrelation=standardized.reduce((sum,row)=>sum+row[i]*row[j],0)/(n-1);
    const correlation=Math.min(1,Math.max(-1,rawCorrelation));
    pairCorrelations.push(correlation);
    for(let t=0;t<n;t++) {
      const zi=standardized[t][i],zj=standardized[t][j];
      influence[t]+=zi*zj-0.5*correlation*(zi*zi+zj*zj);
    }
  }
  const correlation=pairCorrelations.length ? mean(pairCorrelations) : null;
  const correlationSE=pairCorrelations.length ? Math.sqrt(variance(influence.map(value=>value/pairCorrelations.length))/n) : null;
  const truthVol=Array.isArray(truth.volatilities) && truth.volatilities.length
    ? Math.sqrt(mean(truth.volatilities.map(value=>value*value))) : truth.annualVol;
  const rows=[
    estimateRow('annualVol','Annual volatility',annualVol,volSE,'annual decimal volatility','Training log returns',
      {truth:truthVol,identified:annualVol>0,admissible:annualVol>0,
        note:'Square root of the average annualized stock variance; not the volatility of an equal-weight basket.'}),
    estimateRow('correlation','Common return correlation',correlation,correlationSE,'correlation','Training log returns',
      {truth:truth.correlation,identified:correlation!==null,admissible:correlation!==null && correlation>=0 && correlation<=1,
        note:'Average pairwise sample correlation. The forward simulation uses a nonnegative common factor.'}),
    estimateRow('annualLogDrift','Annual log drift',annualLogDrift,driftSE,'annual log return','Training log returns',
      {truth:truth.annualLogDrift,note:'Cross-sectional dependence is included in its standard error; a short sample estimates drift imprecisely.'}),
  ];
  const perAssetVolatilities=variances.map(value=>Math.sqrt(YEAR*value));
  return {rows,params:{annualVol,correlation,annualLogDrift},perAssetVolatilities,
    diagnostics:{days:n,assets,pairs:pairCorrelations.length,perAssetVolatilities,
      annualMeanLogReturns:means.map(value=>YEAR*value),sourceEnd:0,
      intervalMethod:'Approximate 95% normal intervals. Date-level delta-method scores preserve cross-stock dependence; independent training dates are assumed.'}};
}

export function fitExecutionParameters(execution) {
  const observations=Array.isArray(execution) ? execution : execution?.observations;
  const truth=Array.isArray(execution) ? {} : execution?.truth || {};
  if(!observations || observations.length<12 || observations.some(row=>!finite([
    row.pressurePrev,row.netQty,row.pressureNext,row.ownQty,row.slippage,row.block]) || ![0,1].includes(row.block))) {
    throw new RangeError('Execution calibration requires observed pressure, signed quantities, block, and average execution slippage.');
  }
  if(observations.some(row=>Number.isFinite(row.time) && row.time>0)) {
    throw new RangeError('Execution calibration cannot include observations after the forecast origin.');
  }
  const impact=ordinaryLeastSquares(observations.map(row=>[1,row.pressurePrev,row.netQty]),
    observations.map(row=>row.pressureNext));
  const rho=impact.coefficients[1],flowCoefficient=impact.coefficients[2],rhoSE=impact.standardErrors[1];
  const lambdaIdentified=rho>Math.max(1e-6,Z95*rhoSE);
  const lambda=lambdaIdentified ? flowCoefficient/rho : null;
  const lambdaVariance=lambdaIdentified ? impact.covariance[2][2]/rho**2
    +flowCoefficient**2*impact.covariance[1][1]/rho**4
    -2*flowCoefficient*impact.covariance[1][2]/rho**3 : null;
  const lambdaSE=lambdaIdentified ? Math.sqrt(Math.max(0,lambdaVariance)) : null;
  const rows=[
    estimateRow('rho','Impact retention',rho,rhoSE,'retained fraction','Execution pressure regression',
      {truth:truth.rho,admissible:rho>=0 && rho<=1,note:'Coefficient on the previously observed pressure.'}),
    estimateRow('lambda','Price impact',lambda,lambdaSE,'price displacement / quantity','Execution pressure regression',
      {truth:truth.lambda,identified:lambdaIdentified,admissible:lambdaIdentified && lambda>0,
        note:lambdaIdentified ? 'Net-flow coefficient divided by retention; standard error uses the joint regression covariance.'
          : 'Not identified reliably: retention is too close to zero. The product rho × lambda can be estimated, but this ratio cannot.'}),
  ];
  const temporary={};
  for(let block=0;block<2;block++) {
    const subset=observations.filter(row=>row.block===block);
    const fit=ordinaryLeastSquares(subset.map(row=>[1,row.pressurePrev,row.netQty,row.ownQty]),subset.map(row=>row.slippage));
    const estimate=2*fit.coefficients[3],key=`eta${block}`;
    rows.push(estimateRow(key,`Temporary cost, block ${block}`,estimate,2*fit.standardErrors[3],
      'quadratic cost coefficient','Observed average execution prices',
      {truth:truth[key],admissible:estimate>0,note:'Twice the own-order coefficient after controlling for observed pressure and aggregate signed flow.'}));
    temporary[key]={n:fit.n,r2:fit.r2,rmse:fit.rmse,intercept:fit.coefficients[0],
      pressureCoefficient:fit.coefficients[1],flowCoefficient:fit.coefficients[2],ownOrderCoefficient:fit.coefficients[3]};
  }
  const params=Object.fromEntries(rows.filter(row=>row.identified).map(row=>[row.key,row.estimate]));
  return {rows,params,diagnostics:{impact:{n:impact.n,r2:impact.r2,rmse:impact.rmse,
    intercept:impact.coefficients[0],interceptSE:impact.standardErrors[0],flowCoefficient,
    flowCoefficientSE:impact.standardErrors[2],lambdaIdentified,
    points:observations.map((row,i)=>({observed:row.pressureNext,fitted:impact.fitted[i],residual:impact.residuals[i]}))},temporary,
    intervalMethod:'Approximate 95% normal intervals under the independent, constant-variance execution shocks used to generate these observations.'}};
}

/** Estimation never reads future returns, realized membership, or the generating parameters. */
export function fitCalibration({training,execution}={}) {
  try {
    const market=fitMarketParameters(training),costs=fitExecutionParameters(execution);
    const rows=[...market.rows,...costs.rows],params={...market.params,...costs.params};
    const canApply=rows.every(row=>row.identified && row.admissible);
    return {valid:true,canApply,rows,params,estimates:{...params},perAssetVolatilities:market.perAssetVolatilities,
      diagnostics:{market:market.diagnostics,...costs.diagnostics},
      warnings:rows.filter(row=>!row.identified || !row.admissible).map(row=>
        `${row.label}: ${row.identified ? 'estimate outside the model domain' : 'not identified'}. ${row.note}`),
      assumptions:['Liquidation cost and inventory dispersion remain declared model inputs.',
        'Execution costs use additional synthetic pressure, flow, and execution-price observations. Daily prices alone do not identify them.',
        'All fitted observations precede the forecast origin. Evaluation paths and realized membership are excluded.'],
      intervalLabel:'Approximate 95% intervals; generating values are displayed for comparison only.'};
  } catch(error) {
    return {valid:false,canApply:false,rows:[],params:{},estimates:{},perAssetVolatilities:[],
      diagnostics:{},warnings:[error.message],reason:error.message};
  }
}
