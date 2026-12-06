import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';

const fixture = JSON.parse(await readFile(new URL('./fixtures.json', import.meta.url), 'utf8'));
const source = await readFile(new URL('../docs/model.js', import.meta.url), 'utf8');
const model = await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`);
let checks = 0;

function close(actual, expected, label, relative = 2e-9, absolute = 2e-11) {
  assert.equal(typeof actual, 'number', `${label}: expected a number`);
  assert.ok(Number.isFinite(actual), `${label}: non-finite result`);
  const tolerance = absolute + relative * Math.abs(expected);
  assert.ok(Math.abs(actual - expected) <= tolerance,
    `${label}: ${actual} differs from reference ${expected} (tolerance ${tolerance})`);
  checks += 1;
}

function compareFields(actual, expected, label, relative, absolute) {
  for (const [field, value] of Object.entries(expected)) {
    close(actual[field], value, `${label}.${field}`, relative, absolute);
  }
}

for (const name of ['coefficients', 'normalizedSlopes', 'equilibrium', 'loss',
  'boundedGain', 'binomialAbsoluteError', 'integerAllocation', 'inclusionProbability']) {
  assert.equal(typeof model[name], 'function', `Missing export ${name}`);
  checks += 1;
}

for (const name of ['RHO_C', 'S_C', 'EPS_STAR']) {
  close(model[name], fixture.constants[name], name, 1e-12, 1e-14);
}

for (const item of fixture.equilibria) {
  const { rho, branch } = item.input;
  const slopes = model.normalizedSlopes(rho);
  const slope = slopes[branch === 'steep' ? 0 : 1];
  close(slope, item.expected.s, `${branch} slope at rho=${rho}`);
  const cf = model.coefficients(rho, slope);
  compareFields(cf, item.expected, `${branch} coefficients at rho=${rho}`);
  const eq = model.equilibrium(item.input);
  assert.equal(eq.valid, item.valid, `Incorrect ${branch} validity at rho=${rho}`);
  checks += 1;
}

for (const item of fixture.noisyEquilibria) {
  const eq = model.equilibrium(item.input);
  assert.equal(eq.valid, true, `Noisy reference point rejected: ${JSON.stringify(item.input)}`);
  compareFields(eq, item.expected,
    `Noisy ratio=${item.input.noiseRatio}, gap=${item.gap}`, 2e-8, 2e-10);
  assert.ok(Math.abs(eq.psi) < 1e-9, 'Noisy slope equation is not solved');
  assert.ok(eq.Mplus > 0 && eq.Mminus > 0, 'Noisy mean system failed verification');
  if (item.gap > 0) assert.ok(eq.H > 0, 'A strict noisy point needs positive curvature');
  close(eq.K, eq.s / (eq.s ** 2 + item.input.noiseRatio * model.EPS_STAR),
    'Joint noisy posterior coefficient');
  checks += 3;
}

for (const item of fixture.losses) {
  const { rho, branch, ...errors } = item.input;
  const result = model.loss({ cf: model.equilibrium({ rho, branch }), ...errors });
  assert.equal(result.valid, true, 'A verified positive-curvature loss was rejected');
  compareFields(result, item.expected, `Forecast loss ${JSON.stringify(item.input)}`);
  assert.ok(result.bounded <= result.unrestricted + 1e-12,
    'A correction limit cannot increase the optimum');
  assert.ok(result.bounded <= result.capBound + 1e-12,
    'Bounded gain exceeds its linear envelope');
  checks += 3;
}

for (const item of fixture.boundedGains) {
  const { error, H, cap } = item.input;
  close(model.boundedGain(error, H, cap), item.expected, 'Bounded scalar gain');
}

for (const item of fixture.binomialAbsoluteErrors) {
  const { n, p } = item.input;
  close(model.binomialAbsoluteError(n, p), item.expected,
    `Binomial absolute error n=${n}, p=${p}`, 2e-8, 2e-12);
}

for (const item of fixture.integerAllocations) {
  const { weights, budget, minimum } = item.input;
  const counts = model.integerAllocation(weights, budget, minimum);
  assert.equal(counts.length, weights.length, 'Wrong allocation length');
  assert.equal(counts.reduce((sum, n) => sum + n, 0), budget, 'Budget not conserved');
  assert.ok(counts.every(n => Number.isInteger(n) && n >= minimum),
    'Allocation violates its integer minimum');
  const objective = weights.reduce((sum, w, j) => sum + w / counts[j], 0);
  close(objective, item.expected.objective, 'Integer allocation objective');
  checks += 3;
}

for (const item of fixture.inclusionProbabilities) {
  const { gap, days, vol, drift } = item.input;
  close(model.inclusionProbability(gap, days, vol, drift), item.expected,
    'Capitalization crossing probability', 0, 8e-8);
}

for (const item of fixture.allocationWeights) {
  const cf = model.equilibrium(item.input);
  const probabilities = [...fixture.rank.probabilities, ...fixture.rank.probabilities];
  const weights = probabilities.map((p, j) => {
    const a = j < 6 ? 1 : 0;
    const b = 1 - a;
    return p * (1 - p) / 12 * ((a + (1 - cf.tau) * b) ** 2 / (2 * cf.H)
      + b ** 2 / (2 * cf.h));
  });
  weights.forEach((w, j) => close(w, item.weights[j], `Rank-state weight ${j}`));
  const counts = model.integerAllocation(weights, item.input.budget);
  const objective = weights.reduce((sum, w, j) => sum + w / counts[j], 0);
  close(objective, item.oracleLoss, 'Rank-state oracle objective');
}

const excluded = model.equilibrium({ rho: (3 - Math.sqrt(7)) / 2, branch: 'shallow' });
assert.equal(excluded.valid, false, 'The zero-slope artifact must be excluded');
const invalid = model.equilibrium({ rho: 0.4, branch: 'shallow' });
assert.equal(model.loss({ cf: invalid, delta0: 0.01, delta1: 0, cap: 0.25 }).valid,
  false, 'Negative-curvature candidates cannot produce an equilibrium loss');
checks += 2;

const critical = model.equilibrium({ rho: model.RHO_C, branch: 'shallow' });
const criticalLoss = model.loss({ cf: critical, delta0: 0.01, delta1: 0, cap: 0.25 });
assert.equal(critical.valid, true, 'The non-strict critical profile is an equilibrium');
assert.equal(criticalLoss.valid, true, 'Bounded loss remains defined at the critical profile');
assert.equal(criticalLoss.unrestricted, null, 'Unrestricted gain is unbounded for a nonzero critical residual');
close(criticalLoss.bounded,0.0025,'Critical bounded result');
close(model.boundedGain(-0.01, 0, 0.25), 0.0025, 'Critical bounded gain', 1e-10, 1e-12);
close(model.boundedGain(0, 0, 0.25), 0, 'Zero bounded loss at the boundary');
checks += 2;

for (const noise of [false, true]) {
  const boundary = model.computeScenario({
    rho: model.RHO_C, branch: 'shallow', noise, rhoGap: 0,
    noiseFraction: 0.10, draws: 400,
  });
  assert.equal(boundary.equilibrium.status, 'Non-strict boundary');
  assert.equal(boundary.forecast.valid, true);
  assert.equal(boundary.forecast.lambda, null,
    'Rounding at zero curvature must not produce a spurious finite sensitivity');
  assert.equal(boundary.equilibrium.signalGain, null);
  assert.equal(boundary.forecast.unbounded, null);
  assert.ok(boundary.forecast.curve.length>0);
  close(boundary.forecast.bounded,boundary.state.cap*Math.abs(boundary.state.error0),
    'Boundary view exposes the exact finite-correction envelope');
  checks += 6;
}

for (const item of fixture.allocationWeights) {
  const cf = model.equilibrium(item.input);
  const result = model.allocation({ cf, budget: item.input.budget, pilot: 32, seed: 20261202 });
  assert.equal(result.valid, true, 'A feasible allocation was rejected');
  assert.equal(result.pilotBudget + result.productionBudget, item.input.budget,
    'Total budget must include pilot costs');
  assert.equal(result.states.reduce((sum, state) => sum + state.allocated, 0),
    result.productionBudget, 'Production counts exceed the budget after pilot costs');
  result.states.forEach((state, j) => {
    close(state.p, fixture.rank.probabilities[j % 6], 'Stored rank probability');
    close(state.weight, item.weights[j], 'Allocation state weight');
  });
  close(result.totals.oracle, item.oracleLoss, 'Full allocation oracle objective');
  close(result.totals.uniform, item.uniformLoss, 'Full allocation uniform objective');
  assert.ok(result.totals.oracle <= result.totals.uniform + 1e-12,
    'The known-weight optimum must not lose to uniform');
  checks += 4;
}

function allFinite(value, path = 'scenario') {
  if (typeof value === 'number') {
    assert.ok(Number.isFinite(value), `${path} contains a non-finite number`);
    return;
  }
  if (value && typeof value === 'object') {
    for (const [key, child] of Object.entries(value)) allFinite(child, `${path}.${key}`);
  }
}

const scenarios = [
  {}, { rho: 0, branch: 'steep' }, { rho: 1, branch: 'steep' },
  { rho: 1, branch: 'shallow' }, { rho: 0.4, branch: 'shallow' },
  { rho: (3 - Math.sqrt(7)) / 2, branch: 'shallow' },
  { rho: model.RHO_C, branch: 'shallow' },
  { noise: true, noiseFraction: 0, rhoGap: 0.001 },
  { noise: true, noiseFraction: 0.02, rhoGap: 0.000001 },
  { noise: true, noiseFraction: 0.10, rhoGap: 0.02 },
  { cap: 0 }, { days: 0, vol: 0, gap: 0 },
  { gap: -0.15, days: 1, vol: 0.1 },
  { gap: 0.15, days: 1, vol: 0.1 },
  { budget: 480 }, { budget: 384 },
];
for (const input of scenarios) {
  const result = model.computeScenario({ draws: 400, ...input });
  allFinite(result);
  const successes = result.probability.terminals.filter(x => x >= 0).length;
  close(result.probability.mc, successes / result.probability.draws,
    'Simulated probability matches the crossing event');
  checks += 1;
}

const repeated = { draws: 400, seed: 7127, rho: 0.6 };
assert.deepEqual(model.computeScenario(repeated), model.computeScenario(repeated),
  'The same seed and parameters must reproduce the same scenario');
checks += 1;

const noisyScenario = model.computeScenario({noise:true,error1:0.03,omega:0.04,draws:400});
assert.equal(noisyScenario.state.error1,0,'Later input must stay exact in the noisy illustration');
assert.equal(noisyScenario.state.omega,0,'The noisy illustration retains the exact later conditional mean');
assert.equal(noisyScenario.allocation.valid,false,'The mixed-date allocation is outside the demonstrated noisy scope');
checks += 3;

console.log(`${checks} browser-model reference checks passed.`);
