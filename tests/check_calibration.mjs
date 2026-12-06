import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';

const source=await readFile(new URL('../docs/calibration.js',import.meta.url),'utf8');
const model=await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`);
const close=(actual,expected,tolerance=1e-10)=>assert.ok(
  Math.abs(actual-expected)<=tolerance,`${actual} differs from ${expected}`);

// Orthogonal periodic factors give independently known finite-sample moments.
const n=800,sigmas=[0.2,0.25,0.3,0.35],correlation=0.4,drift=0.05;
const amplitude=Math.sqrt(2*(n-1)/n);
const training={logReturns:Array.from({length:n},(_,t)=>sigmas.map((sigma,j)=>{
  const angle=2*Math.PI*t/n;
  const common=amplitude*Math.sin(angle),individual=amplitude*Math.sin((j+2)*angle);
  return drift/252+sigma/Math.sqrt(252)*(Math.sqrt(correlation)*common+Math.sqrt(1-correlation)*individual);
})),truth:{volatilities:sigmas,correlation,annualLogDrift:drift}};
const market=model.fitMarketParameters(training);
close(market.params.annualVol,Math.sqrt(sigmas.reduce((sum,sigma)=>sum+sigma*sigma,0)/sigmas.length));
close(market.params.correlation,correlation);
close(market.params.annualLogDrift,drift);
market.perAssetVolatilities.forEach((sigma,j)=>close(sigma,sigmas[j]));
const expectedDriftSE=Math.sqrt(252/n)*Math.sqrt(
  correlation*(sigmas.reduce((a,b)=>a+b,0)/sigmas.length)**2
  +(1-correlation)*sigmas.reduce((a,b)=>a+b*b,0)/sigmas.length**2);
close(market.rows.find(row=>row.key==='annualLogDrift').se,expectedDriftSE);
assert.ok(market.rows.find(row=>row.key==='correlation').se>0);

// Execution coefficients are recovered from a full-rank design independent of the generator.
const truth={rho:0.72,lambda:1.4,eta0:0.7,eta1:0.9};
const observations=Array.from({length:400},(_,t)=>{
  const angle=2*Math.PI*t/400,block=t%2;
  const pressurePrev=Math.sin(angle),ownQty=Math.cos(3*angle)+0.3*Math.sin(5*angle),rivalQty=Math.sin(7*angle);
  const netQty=ownQty+rivalQty;
  return {block,pressurePrev,ownQty,netQty,
    pressureNext:truth.rho*pressurePrev+truth.rho*truth.lambda*netQty,
    slippage:pressurePrev+0.5*truth.lambda*netQty+0.5*truth[`eta${block}`]*ownQty};
});
const execution={observations,truth};
const exact=model.fitCalibration({training,execution});
assert.equal(exact.valid,true);
assert.equal(exact.canApply,true);
for(const key of Object.keys(truth)) close(exact.params[key],truth[key]);
close(exact.diagnostics.impact.r2,1);
assert.equal(exact.rows.length,7);
assert.ok(exact.rows.every(row=>row.identified && row.ci && Number.isFinite(row.se)));

// Generating values and future information are display-only or absent from estimation.
const misleadingTraining={...training,truth:{volatilities:[3,4,5,6],correlation:0.99,annualLogDrift:100},
  futureLogReturns:[[999,-999]],realizedMembership:[1,0,1,0]};
const misleadingExecution={...execution,truth:{rho:0.01,lambda:50,eta0:100,eta1:200}};
const blinded=model.fitCalibration({training:misleadingTraining,execution:misleadingExecution});
assert.deepEqual(blinded.params,exact.params);
assert.notDeepEqual(blinded.rows.map(row=>row.truth),exact.rows.map(row=>row.truth));

// Repeatability and identification checks under noisy synthetic observations.
const noisy=model.generateCalibrationData(918273,{rho:0.65,lambda:1,eta0:0.8,eta1:1.2,executionSamples:2000});
assert.deepEqual(model.generateCalibrationData(918273,{rho:0.65,lambda:1,eta0:0.8,eta1:1.2,executionSamples:2000}),noisy);
assert.notDeepEqual(model.generateCalibrationData(918274,{rho:0.65,lambda:1,eta0:0.8,eta1:1.2,executionSamples:2000}).observations,noisy.observations);
const fitted=model.fitExecutionParameters(noisy);
for(const key of ['rho','lambda','eta0','eta1']) {
  const row=fitted.rows.find(item=>item.key===key);
  assert.ok(Math.abs(row.estimate-noisy.truth[key])<6*row.se+1e-10,`${key} not recovered within sampling tolerance`);
}
const zeroRetention={observations:observations.map(row=>({...row,pressureNext:0})),truth:{...truth,rho:0}};
const weak=model.fitExecutionParameters(zeroRetention);
assert.equal(weak.rows.find(row=>row.key==='lambda').identified,false);
assert.equal(weak.rows.find(row=>row.key==='lambda').estimate,null);
assert.equal(Object.hasOwn(weak.params,'lambda'),false);
assert.equal(model.fitCalibration({training,execution:zeroRetention}).canApply,false);
assert.throws(()=>model.fitMarketParameters({...training,days:[-2,-1,0,1]}),/after the forecast origin/);
assert.throws(()=>model.fitExecutionParameters({observations:observations.map(row=>({...row,time:1}))}),/after the forecast origin/);

// An inadmissible estimate is reported, never silently projected into the model domain.
const negativeEta={observations:observations.map(row=>({...row,
  slippage:row.pressurePrev+0.5*truth.lambda*row.netQty-0.5*row.ownQty})),truth};
const rejected=model.fitCalibration({training,execution:negativeEta});
assert.equal(rejected.valid,true);
assert.equal(rejected.canApply,false);
close(rejected.params.eta0,-1);
close(rejected.params.eta1,-1);
assert.equal(rejected.rows.find(row=>row.key==='eta0').admissible,false);

const singular=model.fitCalibration({training,execution:{observations:observations.map(row=>({...row,netQty:row.pressurePrev}))}});
assert.equal(singular.valid,false);
assert.match(singular.reason,/singular|identified/);
const flat=model.fitMarketParameters(Array.from({length:20},()=>[0,0]));
assert.equal(flat.rows.find(row=>row.key==='annualVol').identified,false);
assert.equal(flat.rows.find(row=>row.key==='correlation').identified,false);
assert.throws(()=>model.fitMarketParameters([[1,2],[3,4]]),/ten/);

function assertFinite(value) {
  if(typeof value==='number')assert.ok(Number.isFinite(value));
  else if(Array.isArray(value))value.forEach(assertFinite);
  else if(value && typeof value==='object')Object.values(value).forEach(assertFinite);
}
[market,exact,blinded,fitted,weak,rejected,singular,flat].forEach(assertFinite);
console.log('Calibration checks passed: known market moments, correlated drift uncertainty, independent execution recovery, source isolation, weak identification, and invalid-fit handling.');
