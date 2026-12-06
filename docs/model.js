/** Numerical counterpart of the paper's normalized two-date game. */
export const RHO_C = 2 - Math.SQRT2;
export const S_C = (163 - 116 * Math.SQRT2) / 49;
export const EPS_STAR = S_C * S_C / 4;
export const DEFAULTS = Object.freeze({
  gap: 0.02, days: 20, vol: 0.30, rho: 0.65, branch: 'shallow',
  noise: false, noiseFraction: 0.02, rhoGap: 0.001,
  error0: 0.02, error1: 0, omega: 0, cap: 0.25,
  budget: 6144, pilot: 32, seed: 20261202, draws: 4000,
  q0: 1, q1: 1, gapError: 0.01, allocationMode: 'fixed',
  filterGain: 0.2, trackingScale: 1, trackingDays: 60, trackingReplications: 400,
});

const RANK_GAPS = [-1.2, -0.75, -0.3, 0.15, 0.6, 1.05];
// 256-node Gauss-Hermite integration of the paper's constructed rank event.
const RANK_PROBABILITIES = [0.06363283675044162, 0.1775377562966785,
  0.37309274744378695, 0.6095587855284265, 0.8107272452612552, 0.9310197325008697];
const clamp = (value, low, high) => Math.min(high, Math.max(low, value));

function requireFinite(...values) {
  if (!values.every(Number.isFinite)) throw new RangeError('Inputs must be finite numbers.');
}

export function normalCdf(x) {
  if (x === Infinity) return 1;
  if (x === -Infinity) return 0;
  if (Number.isNaN(x)) return NaN;
  if (x === 0) return 0.5;
  // Hart's rational tail approximation, with a continued fraction past 7.07.
  const z = Math.abs(x);
  if (z > 38) return x > 0 ? 1 : 0;
  let tail;
  if (z < 7.0710678118654755) {
    const num = ((((((0.0352624965998911 * z + 0.700383064443688) * z
      + 6.37396220353165) * z + 33.912866078383) * z
      + 112.079291497871) * z + 221.213596169931) * z + 220.206867912376);
    const den = (((((((0.0883883476483184 * z + 1.75566716318264) * z
      + 16.064177579207) * z + 86.7807322029461) * z
      + 296.564248779674) * z + 637.333633378831) * z
      + 793.826512519948) * z + 440.413735824752);
    tail = Math.exp(-z * z / 2) * num / den;
  } else {
    const den = z + 1 / (z + 2 / (z + 3 / (z + 4 / (z + 0.65))));
    tail = Math.exp(-z * z / 2) / (Math.sqrt(2 * Math.PI) * den);
  }
  return x > 0 ? 1 - tail : tail;
}

export function inclusionProbability(gap, days, vol, drift = 0) {
  requireFinite(gap, days, vol, drift);
  if (days < 0 || vol < 0) throw new RangeError('Horizon and volatility must be nonnegative.');
  const time = days / 252;
  if (days === 0 || vol === 0) return gap + drift * time >= 0 ? 1 : 0;
  return normalCdf((gap + drift * time) / (vol * Math.sqrt(time)));
}

/** Mulberry32 and Box-Muller give a repeatable, browser-local experiment. */
export function randomGenerator(seed) {
  let state = seed >>> 0;
  let spare = null;
  const uniform = () => {
    state = (state + 0x6D2B79F5) >>> 0;
    let value = state;
    value = Math.imul(value ^ (value >>> 15), value | 1);
    value ^= value + Math.imul(value ^ (value >>> 7), value | 61);
    return ((value ^ (value >>> 14)) >>> 0) / 4294967296;
  };
  const normal = () => {
    if (spare !== null) { const result = spare; spare = null; return result; }
    const radius = Math.sqrt(-2 * Math.log(Math.max(uniform(), 1e-15)));
    const angle = 2 * Math.PI * uniform();
    spare = radius * Math.sin(angle);
    return radius * Math.cos(angle);
  };
  return {uniform, normal};
}

export function simulateCapitalization({gap, days, vol, seed, draws = 4000, pathCount = 20}) {
  requireFinite(gap, days, vol, seed, draws, pathCount);
  draws = Math.floor(draws);
  if (draws < 1 || draws > 100000 || days < 0 || vol < 0) throw new RangeError('Invalid simulation dimensions.');
  const rng = randomGenerator(seed);
  const scale = vol * Math.sqrt(days / 252);
  const terminals = [], estimateCurve = [];
  let successes = 0;
  const checkpoints = new Set([10, 20, 50, 100, 200, 500, 1000, 2000, draws]);
  for (let i = 1; i <= draws; i++) {
    const terminal = gap + scale * rng.normal();
    terminals.push(terminal);
    successes += Number(terminal >= 0);
    if (checkpoints.has(i)) estimateCurve.push({n: i, estimate: successes / i});
  }
  const exact = inclusionProbability(gap, days, vol);
  const estimate = successes / draws;
  const se = Math.sqrt(exact * (1 - exact) / draws);
  const z = 1.959963984540054;
  const denominator = 1 + z * z / draws;
  const center = (estimate + z * z / (2 * draws)) / denominator;
  const half = z * Math.sqrt(estimate * (1 - estimate) / draws + z * z / (4 * draws * draws)) / denominator;
  const pathRng = randomGenerator((seed >>> 0) ^ 0x9E3779B9);
  const steps = Math.max(1, Math.round(days));
  const paths = Array.from({length: pathCount}, () => {
    let value = gap;
    const path = [{x: 0, y: value, t: 0, gap: value}];
    for (let step = 1; step <= steps; step++) {
      value += vol * Math.sqrt(days / (252 * steps)) * pathRng.normal();
      path.push({x: step * days / steps, y: value, t: step * days / steps, gap: value});
    }
    return path;
  });
  const extent = Math.max(0.01, 4 * scale);
  const histogram = Array.from({length: 32}, (_, i) => ({x: gap - extent + (i + 0.5) * 2 * extent / 32, count: 0}));
  for (const value of terminals) histogram[clamp(Math.floor((value - gap + extent) / (2 * extent) * 32), 0, 31)].count++;
  return {exact, estimate, se, ci: [center - half, center + half], paths, terminals, histogram, draws, estimateCurve};
}

export function normalizedSlopes(rho) {
  requireFinite(rho);
  if (rho < 0 || rho > 1) throw new RangeError('Retention must lie in [0,1].');
  const r = rho;
  const a2 = 8*r**7 - 116*r**6 + 652*r**5 - 1572*r**4 + 250*r**3 + 6641*r**2 - 12632*r + 7363;
  const a1 = -4*r**6 + 58*r**5 - 222*r**4 - 88*r**3 + 2165*r**2 - 4362*r + 2750;
  const a0 = -(2*r*r - 6*r + 1) * (2*r**3 - 14*r*r + 16*r + 5);
  const steep = (-a1 - Math.sqrt(a1*a1 - 4*a2*a0)) / (2*a2);
  return [steep, a0 / (a2 * steep)];
}

export function coefficients(rho, s, {epsilon = 0, noisy = false} = {}) {
  requireFinite(rho, s, epsilon);
  if (rho < 0 || rho > 1 || epsilon < 0 || (!noisy && s === 0) || s*s + epsilon === 0) {
    throw new RangeError('The selected candidate has no defined inventory-inference rule.');
  }
  const K = noisy ? s / (s*s + epsilon) : 1 / s;
  const b = 1-rho, c = b, h = 3 + 2*c, d = 2+c;
  const denominator = h*h-c*c;
  const k = -(h*d-c/2) / denominator;
  const ell = -(h/2-c*d) / denominator;
  const g = -b/(h+c), beta = 1/(h+c);
  const r = ell*(1+K)+g*rho;
  const f = (0.5-rho)*r-rho*rho;
  const tau = (d+c*(r+rho))/h;
  const Q0 = 3, A = Q0+f-tau*d;
  const H = 2+Q0+2*f-h*tau*tau;
  const C = 0.5-rho-tau*c, D = -rho-tau*b;
  const P = A+C*ell, Q = (1-tau)/2+C*k;
  const R = rho*(D+C*g), F = tau-1+C*beta;
  const mean_diag = 2+P+R, mean_off = 0.5+Q+R;
  return {rho, s, epsilon, K, b,c,h,d,k,ell,g,beta,r,f,tau,Q0,A,H,H_s:H,C,D,P,Q,R,Rm:R,F,
    mean_diag,mean_off,Mplus:mean_diag+mean_off,Mminus:mean_diag-mean_off,psi:s*H+A,
    posteriorFraction: noisy ? epsilon/(s*s+epsilon) : 0};
}

function noisySlope(rho, epsilon) {
  if (epsilon === 0) return normalizedSlopes(rho)[1];
  let s = (S_C - Math.sqrt(S_C*S_C-4*epsilon))/2;
  const steps = Math.max(8, Math.ceil((rho-RHO_C)/0.00025));
  for (let j = 1; j <= steps; j++) {
    const retention = RHO_C+(rho-RHO_C)*j/steps;
    const start = s;
    let converged = false;
    for (let k = 0; k < 30; k++) {
      const value = coefficients(retention,s,{epsilon,noisy:true}).psi;
      if (Math.abs(value)<2e-13) {converged=true; break;}
      const dx = Math.max(1e-9,Math.abs(s)*1e-5);
      const derivative = (coefficients(retention,s+dx,{epsilon,noisy:true}).psi
        -coefficients(retention,s-dx,{epsilon,noisy:true}).psi)/(2*dx);
      if (!Number.isFinite(derivative) || Math.abs(derivative)<1e-10) break;
      s -= clamp(value/derivative,-0.1*Math.abs(s),0.1*Math.abs(s));
    }
    if (!converged || Math.abs(s-start)>0.15*Math.abs(start)) throw new Error('Local noisy continuation did not converge.');
  }
  return s;
}

export function equilibrium({rho,branch='shallow',noiseRatio=0,noisy=false}) {
  requireFinite(rho,noiseRatio);
  if (!['shallow','steep'].includes(branch)) throw new RangeError('Unknown equilibrium branch.');
  if (noisy && (branch !== 'shallow' || noiseRatio<0 || noiseRatio>0.100000000001 || rho<RHO_C-1e-12 || rho>RHO_C+0.020000000001)) {
    return {valid:false,status:'Outside local noise experiment',reason:'Use the shallow continuation, noise fraction at most 0.10, and a retention gap from 0 to 0.02.',rho,branch};
  }
  const epsilon = noisy ? noiseRatio*EPS_STAR : 0;
  let cf;
  try {
    const s = noisy ? noisySlope(rho,epsilon) : normalizedSlopes(rho)[branch==='steep'?0:1];
    if (Math.abs(s)<1e-12) return {valid:false,status:'Excluded zero slope',reason:'A zero first-order slope cannot separate private inventories.',rho,branch,s};
    cf = coefficients(rho,s,{epsilon,noisy});
  } catch (error) {
    return {valid:false,status:'Unavailable',reason:error.message,rho,branch};
  }
  const residual = Math.abs(cf.psi)/(1+Math.abs(cf.s*cf.H)+Math.abs(cf.A));
  const boundary = branch==='shallow' && Math.abs(rho-RHO_C)<1e-11;
  const valid = residual<1e-9 && cf.Mplus>1e-10 && cf.Mminus>1e-10
    && (cf.H>0 || boundary) && (branch==='steep' || rho>=RHO_C-1e-11);
  let status = 'Strict equilibrium';
  let reason = 'Positive curvature and nonsingular mean equations.';
  if (boundary) {status='Non-strict boundary';reason='The initial optimized objective is flat. Formulas dividing by H are unavailable.';}
  else if (!valid) {status='Stationary candidate only';reason='Negative first-date curvature prevents this candidate from being an equilibrium.';}
  const means = [0.3,-0.2], rhs = means.map((m,i)=>0.6-cf.F*0.4-cf.P*m-cf.Q*means[1-i]);
  const meanOrders = rhs.map((value,i)=>(cf.mean_diag*value-cf.mean_off*rhs[1-i])/(cf.Mplus*cf.Mminus));
  return {...cf,valid,status,reason,branch,noisy,residual,meanOrders,noiseRatio,
    rhoCritical:RHO_C,noiseEpsilon:epsilon,retainedVariance:cf.posteriorFraction,
    signalGain:valid && !boundary ? 1/cf.H : null};
}

export function equilibriumCurve({branch='shallow',noisy=false,noiseRatio=0,points=140}={}) {
  return Array.from({length:points},(_,i)=>equilibrium({
    rho:noisy ? RHO_C+1e-6*(20000**(i/(points-1))) : i/(points-1),branch,noisy,noiseRatio,
  }));
}

export function boundedGain(error,H,cap) {
  requireFinite(error,H,cap);
  if (H<0 || cap<0) throw new RangeError('Curvature and correction limit must be nonnegative.');
  const magnitude = Math.abs(error);
  if (H===0) return cap*magnitude;
  const correction = Math.min(magnitude/H,cap);
  return magnitude*correction-H*correction*correction/2;
}

export function loss({cf,delta0,delta1,omega=0,cap}) {
  requireFinite(delta0,delta1,omega,cap);
  if (cap<0) throw new RangeError('Correction limit must be nonnegative.');
  if (cf.noisy && (delta1!==0 || omega!==0)) return {valid:false,reason:'The noisy experiment holds later inputs exact.'};
  if (!cf.valid || (cf.H<0 && cf.status!=='Non-strict boundary')) return {valid:false};
  const e0=-delta0+(cf.tau-1)*delta1+cf.F*omega;
  const later=delta1*delta1/(2*cf.h);
  const boundary=cf.status==='Non-strict boundary';
  const H=boundary?0:cf.H;
  const correction=H>0?-e0/H:e0===0?0:null;
  return {valid:true,boundary,e0,later,correction,
    cappedCorrection:H>0?clamp(correction,-cap,cap):-Math.sign(e0)*cap,
    unrestricted:H>0?e0*e0/(2*H)+later:e0===0?later:null,
    bounded:boundedGain(e0,H,cap)+later,capBound:cap*Math.abs(e0)+later};
}

export function lossCurve({cf,delta0,delta1,omega=0,cap,points=101}) {
  const result=loss({cf,delta0,delta1,omega,cap});
  if (!result.valid) return [];
  const span=Math.max(cap*1.5,Math.min(100,Math.abs(result.correction)*1.2),0.01);
  return Array.from({length:points},(_,i)=>{
    const x=-span+2*span*i/(points-1);
    return {x,y:-result.e0*x-(result.boundary?0:cf.H)*x*x/2+result.later};
  });
}

function logGamma(z) {
  const c=[676.5203681218851,-1259.1392167224028,771.32342877765313,-176.61502916214059,
    12.507343278686905,-0.13857109526572012,9.9843695780195716e-6,1.5056327351493116e-7];
  if (z<0.5) return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*z))-logGamma(1-z);
  z-=1;
  let x=0.99999999999980993;
  for(let i=0;i<c.length;i++) x+=c[i]/(z+i+1);
  const t=z+c.length-0.5;
  return 0.5*Math.log(2*Math.PI)+(z+0.5)*Math.log(t)-t+Math.log(x);
}

function binomialMass(n,k,p) {
  if(p===0) return k===0 ? 1:0;
  if(p===1) return k===n ? 1:0;
  return Math.exp(logGamma(n+1)-logGamma(k+1)-logGamma(n-k+1)+k*Math.log(p)+(n-k)*Math.log1p(-p));
}

export function binomialAbsoluteError(n,p) {
  if(!Number.isInteger(n) || n<1 || p<0 || p>1) throw new RangeError('Invalid binomial parameters.');
  if(p===0 || p===1) return 0;
  return 2*p*(1-p)*binomialMass(n-1,Math.floor(n*p),p);
}

export function expectedBoundedGain(n,p,loading,cap,H) {
  if(!Number.isInteger(n) || n<1 || p<0 || p>1) throw new RangeError('Invalid binomial parameters.');
  if(p===0 || p===1 || loading===0) return 0;
  const mode=Math.floor((n+1)*p), modeMass=binomialMass(n,mode,p);
  let value=modeMass*boundedGain(loading*(p-mode/n),H,cap), total=modeMass;
  let mass=modeMass;
  for(let k=mode;k>0;k--) {
    mass*=k/(n-k+1)*(1-p)/p;
    value+=mass*boundedGain(loading*(p-(k-1)/n),H,cap); total+=mass;
  }
  mass=modeMass;
  for(let k=mode;k<n;k++) {
    mass*=(n-k)/(k+1)*p/(1-p);
    value+=mass*boundedGain(loading*(p-(k+1)/n),H,cap); total+=mass;
  }
  return value/total;
}

export function samplingCurve({cf,p,cap,loading=1}) {
  if(!cf.valid || (cf.H<0 && cf.status!=='Non-strict boundary')) return [];
  const H=cf.status==='Non-strict boundary'?0:cf.H;
  const counts=[4,8,16,32,64,128,256,512,1024,2048,4096,8192,16384];
  return counts.map(n=>({n,expectedBounded:expectedBoundedGain(n,p,loading,cap,H),
    unrestricted:H>0?loading*loading*p*(1-p)/(2*H*n):null,
    worstBranch:cap*Math.abs(loading)*binomialAbsoluteError(n,p),
    envelope:cap*Math.abs(loading)*Math.sqrt(p*(1-p)/n)}));
}

/** Exact greedy allocation for the separable convex integer objective. */
export function integerAllocation(weights,budget,minimum=1) {
  if(!Number.isInteger(budget) || !Number.isInteger(minimum) || minimum<1 || budget<weights.length*minimum
    || weights.some(w=>!Number.isFinite(w) || w<=0)) throw new RangeError('Positive weights and a feasible integer budget are required.');
  const n=weights.map(()=>minimum);
  for(let draw=weights.length*minimum;draw<budget;draw++) {
    let best=0,maximum=-Infinity;
    for(let j=0;j<weights.length;j++) {
      const gain=weights[j]/(n[j]*(n[j]+1));
      if(gain>maximum) {maximum=gain;best=j;}
    }
    n[best]++;
  }
  return n;
}

export function allocation({cf,budget=6144,pilot=32,seed=20261202}) {
  if(cf.noisy) return {valid:false,states:[],reason:'The mixed-date allocation experiment uses the noiseless separating game. Turn off execution noise to explore it.'};
  if(!cf.valid || cf.H<=1e-12) return {valid:false,states:[]};
  budget=Math.round(budget);pilot=Math.round(pilot);
  const pilotBudget=12*pilot, productionBudget=budget-pilotBudget;
  if(pilot<1 || productionBudget<12 || budget>200000) return {valid:false,states:[],reason:'The pilot must leave at least one production draw per state.'};
  const rng=randomGenerator(seed), states=[];
  for(let j=0;j<12;j++) {
    const group=j<6?'current':'later',p=RANK_PROBABILITIES[j%6];
    const a=group==='current'?1:0,b=1-a;
    const multiplier=(a+(1-cf.tau)*b)**2/(2*cf.H)+b*b/(2*cf.h);
    let successes=0;
    for(let i=0;i<pilot;i++) successes+=Number(rng.uniform()<p);
    const estimate=(successes+0.5)/(pilot+1);
    states.push({name:`${group==='current'?'C':'L'}${j%6+1}`,group,gap:RANK_GAPS[j%6],p,estimate,multiplier,
      weight:p*(1-p)*multiplier/12,pilotWeight:estimate*(1-estimate)*multiplier/12,pilotCount:pilot});
  }
  const uniform=integerAllocation(states.map(()=>1),budget);
  const oracle=integerAllocation(states.map(s=>s.weight),budget);
  const minimum=Math.max(1,Math.floor(0.1*productionBudget/12));
  const estimated=integerAllocation(states.map(s=>s.pilotWeight),productionBudget,minimum);
  states.forEach((s,j)=>Object.assign(s,{uniform:uniform[j],oracle:oracle[j],allocated:estimated[j]}));
  const risk=counts=>states.reduce((sum,s,j)=>sum+s.weight/counts[j],0);
  const totals={uniform:risk(uniform),oracle:risk(oracle),pilot:risk(estimated)};
  return {valid:true,states,totals,ratios:{oracle:totals.oracle/totals.uniform,pilot:totals.pilot/totals.uniform},
    budget,pilotBudget,productionBudget,currentShare:oracle.slice(0,6).reduce((a,b)=>a+b,0)/budget,
    continuousCurrentShare:1/(1+Math.sqrt((1-cf.tau)**2+cf.H/cf.h))};
}

/** Mean orders solve the public two-by-two system, without division by H. */
export function meanOrders(cf,alpha0,meanAlpha1,means=[0.3,-0.2]) {
  requireFinite(alpha0,meanAlpha1,...means);
  if(means.length!==2 || !cf.valid || Math.abs(cf.Mplus*cf.Mminus)<1e-14) {
    throw new RangeError('Mean orders require a verified nonsingular assessment and two inventory means.');
  }
  const rhs=means.map((m,i)=>alpha0-cf.F*meanAlpha1-cf.P*m-cf.Q*means[1-i]);
  return rhs.map((value,i)=>(cf.mean_diag*value-cf.mean_off*rhs[1-i])/(cf.Mplus*cf.Mminus));
}

/** A stored gap error changes the current coefficient and the later mean together. */
export function capitalizationExperiment({cf,gap,days,vol,q0=1,q1=1,gapError=0.01,cap=0.25}) {
  requireFinite(gap,days,vol,q0,q1,gapError,cap);
  const p=inclusionProbability(gap,days,vol),pHat=inclusionProbability(gap+gapError,days,vol);
  const base={p,pHat,deltaP:p-pHat,q0,q1,gapError,inventoryMeans:[0.3,-0.2]};
  if(!cf.valid || cf.noisy) return {...base,valid:false,
    reason:cf.noisy?'The coupled current and conditional-mean correction is demonstrated in the noiseless separating game.':'Choose a verified equilibrium to translate this probability error into trading costs.',
    meanCurves:[],curve:[]};
  const chi=cf.F*q1-q0;
  const gainFor=(probability,estimate)=>loss({cf,delta0:q0*(probability-estimate),delta1:0,
    omega:q1*(probability-estimate),cap});
  const gain=gainFor(p,pHat);
  const exactMeanOrders=meanOrders(cf,q0*p,q1*p);
  const estimatedMeanOrders=meanOrders(cf,q0*pHat,q1*pHat);
  const scale=vol*Math.sqrt(days/252);
  const sharpProbabilityError=scale>0?2*normalCdf(Math.abs(gapError)/(2*scale))-1:Number(gapError!==0);
  const sharp=gainFor(sharpProbabilityError,0);
  return {...base,valid:true,chi,exactMeanOrders,estimatedMeanOrders,
    meanOrderChange:exactMeanOrders[0]-estimatedMeanOrders[0],
    meanCurves:Array.from({length:101},(_,i)=>{const probability=i/100;
      const [c1,c2]=meanOrders(cf,q0*probability,q1*probability);return {p:probability,c1,c2};}),
    coupledGain:gain.unrestricted,boundedGain:gain.bounded,correction:gain.correction,
    cappedCorrection:gain.cappedCorrection,residual:gain.e0,boundary:gain.boundary,
    sharpProbabilityError,sharpBoundedGain:sharp.bounded,sharpUnrestrictedGain:sharp.unrestricted,
    curve:Array.from({length:161},(_,i)=>{const D=-0.3+0.6*i/160;
      const probability=inclusionProbability(D,days,vol),estimate=inclusionProbability(D+gapError,days,vol);
      const result=gainFor(probability,estimate);
      return {gap:D,p:probability,probabilityError:probability-estimate,gain:result.unrestricted,bounded:result.bounded};})};
}

/** Convex integer allocation for the variance-based near-critical envelope. */
export function robustAllocation({budget=6144,cap=0.25}={}) {
  requireFinite(budget,cap);
  budget=Math.round(budget);
  if(budget<6 || budget>200000 || cap<0) return {valid:false,states:[],reason:'At least six draws and a nonnegative correction cap are required.'};
  const loadings=[0.25,0.5,1,1,2,3],states=RANK_PROBABILITIES.map((p,j)=>({
    name:`R${j+1}`,p,loading:loadings[j],mass:1/6,cap,
    a:cap*Math.abs(loadings[j])*Math.sqrt(p*(1-p))/6,
  }));
  const uniform=integerAllocation(states.map(()=>1),budget);
  const optimum=states.map(()=>1);
  if(cap===0) optimum.splice(0,optimum.length,...uniform);
  else for(let draw=6;draw<budget;draw++) {
    let best=0,maximum=-Infinity;
    for(let j=0;j<states.length;j++) {
      const marginal=states[j].a*(1/Math.sqrt(optimum[j])-1/Math.sqrt(optimum[j]+1));
      if(marginal>maximum){maximum=marginal;best=j;}
    }
    optimum[best]++;
  }
  const totalPower=states.reduce((sum,s)=>sum+s.a**(2/3),0);
  states.forEach((s,j)=>Object.assign(s,{equal:uniform[j],optimal:optimum[j],
    continuous:totalPower>0?budget*s.a**(2/3)/totalPower:budget/6}));
  const bound=counts=>states.reduce((sum,s,j)=>sum+s.a/Math.sqrt(counts[j]),0);
  const totals={uniform:bound(uniform),oracle:bound(optimum)};
  return {valid:true,states,totals,ratio:totals.uniform>0?totals.oracle/totals.uniform:null,
    continuousBound:totalPower**1.5/Math.sqrt(budget),budget,exponent:2/3,
    objective:'Known-probability uniform near-critical upper bound; current-only errors, independent state draws.'};
}

function correlation(xs,ys) {
  const mx=xs.reduce((a,b)=>a+b,0)/xs.length,my=ys.reduce((a,b)=>a+b,0)/ys.length;
  let xx=0,yy=0,xy=0;
  for(let i=0;i<xs.length;i++){const x=xs[i]-mx,y=ys[i]-my;xx+=x*x;yy+=y*y;xy+=x*y;}
  return xx>0&&yy>0?xy/Math.sqrt(xx*yy):null;
}

/** An IID martingale null separates cumulative tracking from advance prediction. */
export function trackingExperiment({seed=20261202,filterGain=0.2,trackingScale=1,
  trackingDays=60,trackingReplications=400}={}) {
  requireFinite(seed,filterGain,trackingScale,trackingDays,trackingReplications);
  const days=Math.round(trackingDays),replications=Math.round(trackingReplications);
  if(filterGain<=0 || filterGain>1 || trackingScale<0 || days<2 || days>252 || replications<2 || replications>2000) {
    throw new RangeError('Tracking requires 0 < filter gain ≤ 1, nonnegative scale, 2–252 sessions, and 2–2,000 independent cycles.');
  }
  const rng=randomGenerator((seed>>>0)^0xA341316C),k=filterGain,g=trackingScale;
  const daily={zero:0,sequential:0,fixed:0},path={zero:0,sequential:0,fixed:0},endpoint={zero:0,sequential:0,fixed:0};
  const paths=[],endReal=[],endSequential=[],endFixed=[];
  let identityError=0;
  for(let cycle=0;cycle<replications;cycle++) {
    const originReturn=rng.normal(),originState=k*originReturn;
    let state=originState,realized=0,sequential=0,fixed=0;
    const points=[{t:0,return:null,forecast:null,fixedForecast:null,realized:0,sequential:0,fixed:0,zero:0,state}];
    for(let t=1;t<=days;t++) {
      // Form both forecasts before sampling this return. Only the sequential state updates afterward.
      const forecast=g*state,fixedForecast=g*originState,ret=rng.normal();
      realized+=ret;sequential+=forecast;fixed+=fixedForecast;
      daily.zero+=ret*ret;daily.sequential+=(ret-forecast)**2;daily.fixed+=(ret-fixedForecast)**2;
      path.zero+=realized*realized;path.sequential+=(realized-sequential)**2;path.fixed+=(realized-fixed)**2;
      state=(1-k)*state+k*ret;
      identityError=Math.max(identityError,Math.abs(sequential-g*(realized-(state-originState)/k)));
      points.push({t,return:ret,forecast,fixedForecast,realized,sequential,fixed,zero:0,state});
    }
    endpoint.zero+=realized*realized;endpoint.sequential+=(realized-sequential)**2;endpoint.fixed+=(realized-fixed)**2;
    endReal.push(realized);endSequential.push(sequential);endFixed.push(fixed);
    paths.push({cycle,originReturn,originState,points});
  }
  const rmse=(sums,denominator)=>Object.fromEntries(Object.entries(sums).map(([name,sum])=>[name,Math.sqrt(sum/denominator)]));
  let varianceSum=0;
  for(let t=1;t<=days;t++) varianceSum+=k/(2-k)*(1-(1-k)**(2*t));
  const metrics={dailyRmse:rmse(daily,days*replications),pathRmse:rmse(path,days*replications),
    endpointRmse:rmse(endpoint,replications),endpointCorrelation:correlation(endReal,endSequential),
    fixedEndpointCorrelation:correlation(endReal,endFixed),dailyR2:1-daily.sequential/daily.zero,
    pathR2:1-path.sequential/path.zero};
  return {paths,representative:paths[0],metrics,
    expectedDailyRmse:{zero:1,sequential:Math.sqrt(1+g*g*varianceSum/days),fixed:Math.sqrt(1+g*g*k*k)},
    identityError,filterGain:k,scale:g,days,replications,seed,
    fixedOriginRule:'Constant origin state: every future forecast equals scale × filterGain × the observed origin return.',
    returnLaw:'Independent standard Gaussian returns; the true conditional mean of every future return is zero.',
    endpointPairs:endReal.map((realized,i)=>({realized,sequential:endSequential[i],fixed:endFixed[i]}))};
}

let probabilityCache=null;
let curveCache=null;
let trackingCache=null;
let robustCache=null;

/** Assemble view data. Every stochastic series is synthetic and seed-controlled. */
export function computeScenario(input={}) {
  const state={...DEFAULTS,...input};
  if(state.noise) {state.error1=0;state.omega=0;}
  const key=JSON.stringify([state.gap,state.days,state.vol,state.seed,state.draws]);
  if(!probabilityCache || probabilityCache.key!==key) {
    probabilityCache={key,value:simulateCapitalization({gap:state.gap,days:state.days,vol:state.vol,seed:state.seed,draws:state.draws})};
  }
  const sim=probabilityCache.value;
  const scale=state.vol*Math.sqrt(state.days/252);
  const probability={p:sim.exact,mc:sim.estimate,se:sim.se,ci:sim.ci,scale,paths:sim.paths,
    estimateCurve:sim.estimateCurve,terminals:sim.terminals,histogram:sim.histogram,draws:sim.draws,
    curve:Array.from({length:201},(_,i)=>{const gap=-0.3+0.6*i/200;const p=inclusionProbability(gap,state.days,state.vol);return {gap,p,variance:p*(1-p)};})};
  const rho=state.noise ? RHO_C+state.rhoGap : state.rho;
  const cf=equilibrium({rho,branch:state.noise?'shallow':state.branch,noisy:state.noise,noiseRatio:state.noiseFraction});
  const coefficientDescriptions=[['s','Private-inventory slope'],['H','First-date optimized curvature'],['h','Last-date curvature'],
    ['tau','Cross-date response'],['F','Conditional-mean error loading'],['K','Inventory-inference coefficient'],
    ['Mplus','Common mean-system eigenvalue'],['Mminus','Opposite mean-system eigenvalue']];
  const coefficientsTable=coefficientDescriptions.map(([name,description])=>({name,value:cf[name]??null,description}));
  if(cf.valid) coefficientsTable.push({name:'1/M+',value:1/cf.Mplus,description:'Joint recalculation sensitivity'});
  const curveKey=JSON.stringify([state.noise,state.noiseFraction]);
  if(!curveCache || curveCache.key!==curveKey) {
    const curves=Array.from({length:151},(_,i)=>{
      const r=state.noise ? RHO_C+1e-6*20000**(i/150) : i/150;
      const shallow=equilibrium({rho:r,branch:'shallow',noisy:state.noise,noiseRatio:state.noiseFraction});
      const steep=state.noise?null:equilibrium({rho:r,branch:'steep'});
      return {rho:r,steep:steep?.s??null,shallow:shallow.s??null,steepH:steep?.H??null,shallowH:shallow.H??null,
        shallowValid:shallow.valid,steepValid:steep?.valid??false};
    });
    curveCache={key:curveKey,value:curves};
  }
  const equilibriumView={...cf,coefficients:coefficientsTable,curves:curveCache.value};
  const rawLoss=loss({cf,delta0:state.error0,delta1:state.error1,omega:state.omega,cap:state.cap});
  let forecast={...rawLoss,unbounded:rawLoss.unrestricted,lambda:rawLoss.valid&&!rawLoss.boundary?1/(2*cf.H):null,curve:[],sensitivity:[],sampling:[]};
  if(rawLoss.valid) {
    forecast.curve=Array.from({length:121},(_,i)=>{
      const error=-0.20+0.40*i/120;
      const l=loss({cf,delta0:error,delta1:state.error1,omega:state.omega,cap:state.cap});
      return {error,unbounded:l.unrestricted,bounded:l.bounded};
    });
    forecast.sensitivity=Array.from({length:91},(_,i)=>{
      const r=RHO_C+1e-6*(state.noise?20000:400000)**(i/90);
      const comparison=equilibrium({rho:r,branch:state.noise?'shallow':state.branch,noisy:state.noise,noiseRatio:state.noiseFraction});
      const l=loss({cf:comparison,delta0:state.error0,delta1:state.error1,omega:state.omega,cap:state.cap});
      return {rho:r,gap:r-RHO_C,unbounded:l.unrestricted??null,bounded:l.bounded??null};
    });
    forecast.sampling=samplingCurve({cf,p:sim.exact,cap:state.cap,loading:1});
  }
  const rawAllocation=allocation({cf,budget:state.budget,pilot:state.pilot,seed:state.seed});
  const allocationView={...rawAllocation,rows:rawAllocation.states.map(s=>({state:s.name,gap:s.gap,group:s.group,p:s.p,weight:s.weight,
    equal:s.uniform,optimal:s.oracle,pilot:s.allocated,pilotProbability:s.estimate})),
    equalLoss:rawAllocation.totals?.uniform??null,optimalLoss:rawAllocation.totals?.oracle??null,pilotLoss:rawAllocation.totals?.pilot??null,
    saving:rawAllocation.valid?1-rawAllocation.ratios.pilot:null,pilotCost:rawAllocation.pilotBudget??12*state.pilot};
  const capitalization=capitalizationExperiment({cf,gap:state.gap,days:state.days,vol:state.vol,
    q0:state.q0,q1:state.q1,gapError:state.gapError,cap:state.cap});
  const trackingKey=JSON.stringify([state.seed,state.filterGain,state.trackingScale,state.trackingDays,state.trackingReplications]);
  if(!trackingCache || trackingCache.key!==trackingKey) trackingCache={key:trackingKey,value:trackingExperiment(state)};
  const robustKey=JSON.stringify([state.budget,state.cap]);
  if(!robustCache || robustCache.key!==robustKey) robustCache={key:robustKey,value:robustAllocation(state)};
  return {state,probability,equilibrium:equilibriumView,forecast,allocation:allocationView,
    capitalization,tracking:trackingCache.value,robustAllocation:robustCache.value};
}
