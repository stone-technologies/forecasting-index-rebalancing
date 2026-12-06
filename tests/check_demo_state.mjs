import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import vm from 'node:vm';

const modelSource = await readFile(new URL('../docs/model.js', import.meta.url), 'utf8');
const model = await import(`data:text/javascript;base64,${Buffer.from(modelSource).toString('base64')}`);
const appSource = (await readFile(new URL('../docs/app.js', import.meta.url), 'utf8'))
  .replace(/^import .*;\r?\n/gm, '');
let checks = 0;

// Capture the real application state and plot data without a browser dependency.
// Rendering and interaction geometry are checked separately in a browser.
function load(search = '') {
  const elements = new Map();
  const plots = new Map();
  const location = new URL(`https://example.test/forecasting-index-rebalancing/${search}`);
  function element(id) {
    if (!elements.has(id)) elements.set(id, {
      id, innerHTML: '', textContent: '', value: '', hidden: false, dataset: {},
      attributes: {}, listeners: {}, classList: { add() {}, remove() {} },
      setAttribute(name, value) { this.attributes[name] = value; },
      insertAdjacentHTML(position, html) {
        assert.equal(position, 'beforeend');
        this.innerHTML += html;
      },
      addEventListener(name, callback) { this.listeners[name] = callback; },
      focus() {},
    });
    return elements.get(id);
  }
  const document = {
    getElementById: element,
    querySelector: selector => element(selector),
    querySelectorAll: () => [],
    addEventListener() {},
  };
  const context = vm.createContext({
    ...model, document, location, URL, URLSearchParams, console,
    history: { replaceState(_state, _title, url) { location.href = String(url); } },
    window: { scrollTo() {}, addEventListener() {} },
    matchMedia: () => ({ matches: true }),
    setTimeout: () => 0, clearTimeout() {},
    C: { teal: '#13746b', coral: '#cf735c', slate: '#8b9ca3', ink: '#243d46' },
    num: n => Number.isFinite(n) ? String(n) : '—',
    pct: n => Number.isFinite(n) ? `${100 * n}%` : '—',
    lineChart: (id, options) => plots.set(id, options),
    barChart: (id, options) => plots.set(id, options),
    histogram: (id, bins) => plots.set(id, bins),
  });
  vm.runInContext(appSource, context, { filename: 'docs/app.js' });
  return {
    evaluate: source => vm.runInContext(source, context),
    read: () => vm.runInContext('({state, scenario, tab})', context),
    element, plots, location,
  };
}

const noisy = load('?tab=forecast&noise=true&branch=steep&error1=.2&omega=-.1&rhoGap=.001');
assert.equal(noisy.read().state.branch, 'shallow');
assert.equal(noisy.read().state.error1, 0);
assert.equal(noisy.read().state.omega, 0);
assert.equal(noisy.location.searchParams.get('branch'), null,
  'Canonical default branch should not be serialized as the unused steep branch');
assert.equal(noisy.location.searchParams.get('error1'), null);
assert.equal(noisy.location.searchParams.get('omega'), null);
assert.equal(noisy.read().scenario.allocation.valid, false);
checks += 7;

assert.match(noisy.element('app').innerHTML, /Limits the intended initial correction/);
noisy.evaluate("go('equilibrium', {focus:false, scroll:false})");
assert.match(noisy.element('app').innerHTML, /bᵢ − cᵢ = s\(θᵢ − mᵢ\)/);
assert.match(noisy.element('app').innerHTML, /aᵢ = bᵢ \+ Zᵢ/);
checks += 3;

for (const [tab, key, value] of [['probability', 'draws', 500], ['allocation', 'budget', 50000]]) {
  const custom = load(`?tab=${tab}&${key}=${value}`);
  assert.equal(custom.read().state[key], value);
  assert.match(custom.element('app').innerHTML,
    new RegExp(`<option value="${value}" selected>`),
    'The selected option must agree with the accepted shared-link parameter');
  checks += 2;
}

const sanitized = load('?tab=probability&gap=Infinity&vol=-1&days=9999&seed=-3');
assert.equal(sanitized.read().state.gap, model.DEFAULTS.gap);
assert.equal(sanitized.read().state.vol, 0);
assert.equal(sanitized.read().state.days, 126);
assert.equal(sanitized.read().state.seed, 0);
checks += 4;

for (const error of [-0.2, 0.2]) {
  const app = load(`?tab=forecast&error0=${error}`);
  const plot = app.plots.get('forecast-errors');
  const bounded = plot.series.find(s => s.name === 'Initial cap');
  const selected = plot.series.find(s => s.name === 'Selected current error').data[0];
  assert.equal(bounded.data[0].x, -0.2);
  assert.equal(bounded.data.at(-1).x, 0.2);
  const endpoint = error < 0 ? bounded.data[0] : bounded.data.at(-1);
  assert.ok(Math.abs(endpoint.y - selected.y) < 1e-12,
    'The selected end-of-range error must lie on the displayed loss curve');
  checks += 3;
}

const boundary = load(`?tab=forecast&rho=${model.RHO_C}&branch=shallow`);
assert.equal(boundary.read().scenario.equilibrium.valid, true);
assert.equal(boundary.read().scenario.forecast.valid, true);
assert.equal(boundary.read().scenario.forecast.boundary, true);
assert.equal(boundary.read().scenario.forecast.unrestricted, null);
assert.ok(Number.isFinite(boundary.read().scenario.forecast.bounded));
assert.equal(boundary.read().scenario.forecast.lambda, null);
assert.match(boundary.element('results').innerHTML, /non-strict boundary/);
assert.equal(boundary.plots.has('forecast-errors'), true);
assert.match(boundary.element('results').innerHTML, /Unbounded/);
checks += 9;

const deterministic = load('?tab=forecast&days=0&gap=0');
assert.equal(deterministic.read().scenario.probability.p, 1);
assert.match(deterministic.element('forecast-sampling').innerHTML,
  /simulation error and its associated loss are exactly zero/);
assert.equal(deterministic.plots.has('forecast-sampling'), false);
checks += 3;

const allocation = load('?tab=allocation&rho=1&branch=steep&seed=1');
const risk = allocation.read().scenario.allocation;
assert.ok(risk.ratios.pilot > 1);
assert.match(allocation.element('results').innerHTML, /PILOT OVERHEAD MATTERS/);
assert.equal(risk.pilotBudget + risk.productionBudget, risk.budget);
assert.equal(risk.states.reduce((sum, row) => sum + row.allocated, 0), risk.productionBudget);
checks += 4;

const infeasible = load('?tab=allocation&budget=768&pilot=256');
assert.equal(infeasible.read().scenario.allocation.valid, false);
assert.match(infeasible.element('results').innerHTML,
  /pilot must leave at least one production draw/);
assert.equal(infeasible.plots.has('allocation-risk'), false);
checks += 3;

const invalid = load('?tab=equilibrium&rho=.4&branch=shallow');
assert.equal(invalid.read().scenario.equilibrium.valid, false);
assert.match(invalid.element('equilibrium-inference').innerHTML,
  /Select an admissible equilibrium/);
assert.equal(invalid.plots.has('equilibrium-inference'), false);
checks += 3;

const capitalization = load('?tab=probability&q0=1.5&q1=-.5&gapError=.03');
assert.equal(capitalization.read().state.q0, 1.5);
assert.equal(capitalization.read().state.q1, -.5);
assert.equal(capitalization.read().state.gapError, .03);
assert.ok(capitalization.plots.has('capitalization-orders'));
assert.ok(capitalization.plots.has('capitalization-loss'));
assert.equal(capitalization.location.searchParams.get('gapError'), '0.03');
checks += 6;

const robust = load(`?tab=allocation&allocationMode=uniform&rho=${model.RHO_C}&branch=shallow&budget=768`);
assert.equal(robust.read().state.allocationMode, 'uniform');
assert.equal(robust.read().scenario.allocation.valid, false);
assert.equal(robust.read().scenario.robustAllocation.valid, true);
assert.ok(robust.plots.has('allocation-uniform-counts'));
assert.ok(robust.plots.has('allocation-uniform-bound'));
assert.equal(robust.location.searchParams.get('allocationMode'), 'uniform');
assert.equal(robust.read().scenario.robustAllocation.states.reduce((sum, s) => sum + s.optimal, 0), 768);
checks += 7;

const zeroCap = load('?tab=allocation&allocationMode=uniform&cap=0');
assert.equal(zeroCap.read().scenario.robustAllocation.totals.uniform, 0);
assert.equal(zeroCap.read().scenario.robustAllocation.totals.oracle, 0);
assert.doesNotMatch(zeroCap.element('results').innerHTML, /(?:NaN|Infinity)/);
checks += 3;

const tracking = load('?tab=tracking&filterGain=.4&trackingScale=1.2&trackingDays=120&trackingReplications=100&seed=23');
assert.equal(tracking.read().tab, 'tracking');
assert.equal(tracking.read().state.filterGain, .4);
assert.equal(tracking.read().state.trackingDays, 120);
assert.equal(tracking.read().scenario.tracking.replications, 100);
assert.equal(tracking.location.searchParams.get('trackingScale'), '1.2');
for (const chart of ['tracking-paths','tracking-daily','tracking-metrics','tracking-endpoints']) {
  assert.ok(tracking.plots.has(chart), `${chart}: state must produce chart data`);
  checks++;
}
for (const series of tracking.plots.get('tracking-paths').series) {
  assert.equal(series.data[0].x, 0, 'Cumulative paths share a fixed-origin anchor');
  assert.equal(series.data[0].y, 0);
  checks += 2;
}
checks += 5;

const sanitizedTracking = load('?tab=tracking&filterGain=0&trackingScale=-1&trackingDays=Infinity&trackingReplications=1');
assert.equal(sanitizedTracking.read().state.filterGain, .02);
assert.equal(sanitizedTracking.read().state.trackingScale, 0);
assert.equal(sanitizedTracking.read().state.trackingDays, model.DEFAULTS.trackingDays);
assert.equal(sanitizedTracking.read().state.trackingReplications, 50);
assert.equal(sanitizedTracking.read().scenario.tracking.metrics.dailyRmse.sequential,
  sanitizedTracking.read().scenario.tracking.metrics.dailyRmse.zero,
  'At zero scale the forecast agrees exactly with the zero benchmark');
assert.doesNotMatch(sanitizedTracking.element('results').innerHTML, /(?:NaN|Infinity)/);
checks += 6;

console.log(`${checks} application-state and plotted-data checks passed.`);
