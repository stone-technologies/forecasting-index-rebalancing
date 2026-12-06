import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';

const source=await readFile(new URL('../docs/model.js',import.meta.url),'utf8');
const model=await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`);
let checks=0;
function close(actual,expected,label,tolerance=1e-10) {
  assert.ok(Number.isFinite(actual),`${label}: result must be finite`);
  assert.ok(Math.abs(actual-expected)<=tolerance*(1+Math.abs(expected)),
    `${label}: ${actual} differs from ${expected}`);
  checks++;
}

// Evaluate the original stage and liquidation costs, independently of the loss certificate.
// Two rival-type nodes match the mean and variance of a full-support Gaussian prior;
// the optimized costs are quadratic, so the conditional expectation is exact.
function originalExpectedCost({cf,p,pHat,q0,q1,firstOrder}) {
  const means=[0.3,-0.2],theta=0.7;
  const centers=model.meanOrders(cf,q0*pHat,q1*pHat,means);
  let result=0;
  for(const thetaRival of [means[1]-0.8,means[1]+0.8]) {
    const a=firstOrder,aj=centers[1]+cf.s*(thetaRival-means[1]);
    const x=theta+a,xj=thetaRival+aj,Y=cf.rho*(a+aj);
    const inferred=means[0]+(a-centers[0])/cf.s+a;
    for(const outcome of [0,1]) {
      const alpha=q1*outcome,probability=outcome?p:1-p;
      const uj=cf.k*xj+cf.ell*inferred+cf.g*Y+cf.beta*alpha;
      const u=-(cf.d*x+xj/2+cf.c*uj+cf.b*Y-alpha)/cf.h;
      const xFinal=x+u,xjFinal=xj+uj,YFinal=cf.rho*(Y+u+uj);
      const initial=a*a/2+a*(a+aj)/2-q0*p*x;
      const later=u*u/2+u*Y+u*(u+uj)/2-alpha*xFinal;
      const terminal=-xFinal*YFinal+xFinal*(xFinal+xjFinal)/2+xFinal*xFinal;
      result+=0.5*probability*(initial+later+terminal);
    }
  }
  return result;
}

for(const [rho,branch] of [[1,'steep'],[1,'shallow'],[0.6,'shallow'],[model.RHO_C,'shallow']]) {
  const cf=model.equilibrium({rho,branch});
  const input={cf,gap:0.02,days:20,vol:0.3,q0:1,q1:0.5,gapError:0.01,cap:0.25};
  const experiment=model.capitalizationExperiment(input);
  assert.equal(experiment.valid,true);
  close(experiment.meanOrderChange,-experiment.chi*experiment.deltaP/cf.Mplus,
    'Public forecast shifts both means regularly');
  close(experiment.exactMeanOrders[1]-experiment.estimatedMeanOrders[1],experiment.meanOrderChange,
    'Both mean orders have the same probability sensitivity');
  const prescribed=experiment.estimatedMeanOrders[0]+cf.s*(0.7-0.3);
  const original={cf,p:experiment.p,pHat:experiment.pHat,q0:input.q0,q1:input.q1};
  const cost=originalExpectedCost({...original,firstOrder:prescribed});
  const boundedCost=originalExpectedCost({...original,firstOrder:prescribed+experiment.cappedCorrection});
  close(cost-boundedCost,experiment.boundedGain,'Coupled probability gain from original trading costs',3e-9);
  if(experiment.correction!==null) {
    const correctedCost=originalExpectedCost({...original,firstOrder:prescribed+experiment.correction});
    close(cost-correctedCost,experiment.coupledGain,'Unrestricted gain from original trading costs',3e-9);
  }
  const sharp=model.capitalizationExperiment({...input,gap:-input.gapError/2});
  close(Math.abs(sharp.deltaP),sharp.sharpProbabilityError,'Sharp capitalization error attained at midpoint');
  close(sharp.boundedGain,sharp.sharpBoundedGain,'Sharp bounded capitalization bound attained');
  for(const row of experiment.curve) assert.ok(row.bounded<=experiment.sharpBoundedGain+1e-11);
  const cancellation=model.capitalizationExperiment({...input,q0:cf.F*input.q1});
  close(cancellation.chi,0,'Opposite forecast effects can cancel');
  close(cancellation.boundedGain,0,'A cancelled loading has zero correction gain');
  checks+=3;
}

for(const noise of [false,true]) {
  const cf=model.equilibrium({rho:model.RHO_C,branch:'shallow',noisy:noise,noiseRatio:0.1});
  const result=model.loss({cf,delta0:0.03,delta1:0,cap:0.2});
  assert.equal(result.valid,true);
  assert.equal(result.boundary,true);
  assert.equal(result.unrestricted,null);
  assert.equal(result.correction,null);
  close(result.bounded,0.006,'Exact boundary finite-correction gain');
  close(result.cappedCorrection,0.2,'Boundary correction takes the beneficial cap');
  for(const row of model.samplingCurve({cf,p:0.35,cap:0.2})) {
    close(row.expectedBounded,row.worstBranch,'Boundary binomial risk equals the sharp supremum');
    assert.equal(row.unrestricted,null);
  }
  checks+=4;
}

const positivePartitions=(sum,length,prefix=[])=> {
  if(length===1) return [[...prefix,sum]];
  const result=[];
  for(let value=1;value<=sum-length+1;value++) result.push(...positivePartitions(sum-value,length-1,[...prefix,value]));
  return result;
};
for(const budget of [6,7,10,14,6144]) {
  const result=model.robustAllocation({budget,cap:0.25});
  assert.equal(result.valid,true);
  assert.equal(result.states.reduce((sum,s)=>sum+s.optimal,0),budget);
  assert.equal(result.states.reduce((sum,s)=>sum+s.equal,0),budget);
  close(result.states.reduce((sum,s)=>sum+s.continuous,0),budget,'Continuous allocation conserves budget');
  assert.ok(result.totals.oracle<=result.totals.uniform+1e-12);
  assert.ok(result.continuousBound<=result.totals.oracle+1e-12);
  const [first,second]=result.states;
  close(first.continuous/second.continuous,(first.a/second.a)**(2/3),'Uniform-envelope exponent');
  if(budget<=14) {
    const objective=counts=>result.states.reduce((sum,state,j)=>sum+state.a/Math.sqrt(counts[j]),0);
    const bruteForce=Math.min(...positivePartitions(budget,6).map(objective));
    close(result.totals.oracle,bruteForce,'Integer allocation agrees with exhaustive enumeration');
  }
  checks+=5;
}
const noCorrection=model.robustAllocation({budget:100,cap:0});
close(noCorrection.totals.oracle,0,'Zero correction cap has zero envelope');
assert.equal(noCorrection.ratio,null);

const tracking=model.trackingExperiment();
assert.equal(tracking.paths.length,400);
assert.equal(tracking.representative.points.length,61);
assert.ok(tracking.identityError<1e-11,'Finite-window filter identity must hold numerically');
assert.ok(tracking.metrics.dailyRmse.sequential>tracking.metrics.dailyRmse.zero,
  'The declared seeded null must not be described as predictive improvement');
assert.ok(tracking.metrics.pathRmse.sequential<tracking.metrics.pathRmse.zero,
  'The null illustration must display cumulative tracking despite worse daily forecasts');
assert.ok(tracking.metrics.endpointCorrelation>0.9);
assert.ok(tracking.metrics.endpointRmse.fixed>tracking.metrics.endpointRmse.zero);
let variance=tracking.filterGain**2,varianceSum=0;
for(let t=1;t<=tracking.days;t++) {
  varianceSum+=variance;
  variance=(1-tracking.filterGain)**2*variance+tracking.filterGain**2;
}
close(tracking.expectedDailyRmse.sequential**2,1+tracking.scale**2*varianceSum/tracking.days,
  'Expected daily error from an independent state-variance recursion');
for(const path of tracking.paths.slice(0,8)) {
  close(path.points[0].realized,0,'Return path starts at the forecast origin');
  close(path.originState,tracking.filterGain*path.originReturn,'Origin state uses only the origin return');
  for(let t=1;t<=tracking.days;t++) {
    const previous=path.points[t-1],point=path.points[t];
    close(point.forecast,tracking.scale*previous.state,'Sequential forecast precedes this return');
    close(point.fixedForecast,tracking.scale*path.originState,'Fixed-origin forecast never updates');
    close(point.sequential,tracking.scale*(point.realized-(point.state-path.originState)/tracking.filterGain),
      'Cumulative tracking identity');
  }
}
const lag=model.trackingExperiment({filterGain:1,trackingScale:1,trackingDays:15,trackingReplications:20});
close(lag.expectedDailyRmse.sequential,Math.SQRT2,'Unit-gain filter is a one-return lag under the null');
for(const path of lag.paths) for(let t=2;t<=lag.days;t++) close(path.points[t].forecast,path.points[t-1].return,
  'Unit-gain forecast uses the previous return only');
const zero=model.trackingExperiment({trackingScale:0,trackingReplications:20});
for(const name of ['dailyRmse','pathRmse','endpointRmse']) {
  close(zero.metrics[name].sequential,zero.metrics[name].zero,'Zero scale recovers the zero benchmark');
  close(zero.metrics[name].fixed,zero.metrics[name].zero,'Zero frozen scale recovers the zero benchmark');
}
assert.equal(zero.metrics.endpointCorrelation,null,'A constant forecast has no defined correlation');
const seedInput={seed:9821,filterGain:0.4,trackingScale:1.2,trackingDays:25,trackingReplications:20};
assert.deepEqual(model.trackingExperiment(seedInput),model.trackingExperiment(seedInput),
  'Every synthetic observation must be reproducible from its seed and settings');
checks+=11;

console.log(`${checks} paper-experiment checks passed, including original trading costs, exact bounds, causal forecasts, and integer optima.`);
