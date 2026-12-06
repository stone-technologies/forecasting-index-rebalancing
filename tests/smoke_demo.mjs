import assert from 'node:assert/strict';
import { spawn } from 'node:child_process';
import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { resolve } from 'node:path';
import { chromium } from 'playwright';

const root = fileURLToPath(new URL('../', import.meta.url));
const output = process.env.DEMO_OUTPUT
  ? pathToFileURL(`${resolve(root, process.env.DEMO_OUTPUT)}/`)
  : new URL('../build/browser/', import.meta.url);
await mkdir(output, { recursive: true });
const base = process.env.DEMO_URL || 'http://127.0.0.1:8000';
const server = process.env.DEMO_URL ? null : spawn('python3', [
  '-m', 'http.server', '8000', '--bind', '127.0.0.1', '--directory', 'docs',
], { cwd: root, stdio: ['ignore', 'pipe', 'pipe'] });
let serverLog = '';
server?.stdout.on('data', chunk => { serverLog += chunk; });
server?.stderr.on('data', chunk => { serverLog += chunk; });
let browser, activePage;
const errors = [], completed = [];
const tabs = ['rebalance', 'calibration', 'probability', 'equilibrium', 'forecast', 'allocation', 'tracking', 'methods'];

async function ready(page, tab) {
  await page.waitForFunction(expected => document.querySelector('#app')?.dataset.panel === expected, tab);
  assert.equal(await page.locator('#app-error').isHidden(), true, `Application error on ${tab}`);
}

function captureErrors(page) {
  page.on('pageerror', error => errors.push(error.message));
  page.on('response', response => {
    if (response.status() >= 400 && new URL(response.url()).origin === new URL(base).origin)
      errors.push(`HTTP ${response.status()}: ${response.url()}`);
  });
  page.on('console', message => { if (message.type() === 'error') errors.push(message.text()); });
}

async function inspect(page, label, screenshot = true) {
  if (screenshot) await page.screenshot({ path: fileURLToPath(new URL(`${label}.png`, output)), fullPage: true });
  const geometry = await page.evaluate(() => ({
    viewport: document.documentElement.clientWidth,
    width: Math.max(document.documentElement.scrollWidth, document.body.scrollWidth),
    invalid: [...document.querySelectorAll('#app svg *')].flatMap(element =>
      [...element.attributes].filter(attribute => /(?:NaN|Infinity)/.test(attribute.value))
        .map(attribute => `${element.tagName}.${attribute.name}=${attribute.value}`)),
  }));
  if (geometry.width > geometry.viewport + 1) {
    const overflow = await page.evaluate(() => {
      const viewport = document.documentElement.clientWidth;
      const label = element => element ? `${element.tagName.toLowerCase()}${element.id ? `#${element.id}` : ''}${[...element.classList].map(name => `.${name}`).join('')}` : null;
      return [...document.querySelectorAll('body *')].flatMap(element => {
        const rect = element.getBoundingClientRect();
        if (rect.right <= viewport + 1 && rect.left >= -1) return [];
        const style = getComputedStyle(element);
        const clips = [];
        for (let parent = element.parentElement; parent; parent = parent.parentElement) {
          const parentStyle = getComputedStyle(parent);
          if (parentStyle.overflowX !== 'visible') clips.push({ element: label(parent), overflowX: parentStyle.overflowX });
        }
        return [{ element: label(element), left: rect.left, right: rect.right, width: rect.width,
          position: style.position, offsetParent: label(element.offsetParent), clips }];
      });
    });
    await writeFile(new URL(`${label}-overflow.json`, output), JSON.stringify({ ...geometry, overflow }, null, 2));
  }
  assert.ok(geometry.width <= geometry.viewport + 1,
    `${label}: body overflows horizontally (${geometry.width} > ${geometry.viewport})`);
  assert.deepEqual(geometry.invalid, [], `${label}: invalid SVG geometry`);
  assert.deepEqual(errors, [], `${label}: browser errors`);
  completed.push(label);
}

async function selectTab(page, tab) {
  await page.locator(`#tab-${tab}`).click();
  await ready(page, tab);
}

try {
  let served = false;
  const attempts = process.env.DEMO_URL ? 60 : 50;
  for (let i = 0; i < attempts; i++) {
    try {
      const response = await fetch(base);
      if (response.ok) {
        if (!process.env.DEMO_REVISION) { served = true; break; }
        const revisionURL = new URL('deployment.json', base.endsWith('/') ? base : `${base}/`);
        revisionURL.searchParams.set('revision', process.env.DEMO_REVISION);
        const deployed = await fetch(revisionURL);
        if (deployed.ok && (await deployed.json()).revision === process.env.DEMO_REVISION) {
          served = true; break;
        }
      }
    } catch {}
    await new Promise(resolve => setTimeout(resolve, process.env.DEMO_URL ? 1000 : 100));
  }
  assert.ok(served, `The requested deployment did not become available. ${serverLog}`);
  browser = await chromium.launch();
  const desktop = await browser.newContext({ viewport: { width: 1440, height: 1000 }, reducedMotion: 'reduce' });
  await desktop.grantPermissions(['clipboard-read', 'clipboard-write'], { origin: new URL(base).origin });
  const page = activePage = await desktop.newPage();
  page.setDefaultTimeout(15000);
  captureErrors(page);
  await page.goto(base, { waitUntil: 'networkidle' });
  await ready(page, 'rebalance');
  for (const tab of tabs) {
    await selectTab(page, tab);
    if (!['methods', 'calibration'].includes(tab)) assert.ok(await page.locator('#app svg').count(), `${tab}: missing chart`);
    await inspect(page, `desktop-${tab}`);
  }

  await selectTab(page, 'rebalance');
  for (const id of ['rebalance-cap','rebalance-probability','rebalance-price','rebalance-flows','rebalance-inventories'])
    assert.ok(await page.locator(`#${id} svg`).count(), `${id}: missing rebalance calculation`);
  assert.equal(await page.locator('#rebalance-stock-table tbody tr').count(), 24);
  assert.equal(await page.locator('[data-stock="14"]').getAttribute('aria-pressed'), 'true');
  const originalTable = await page.locator('#rebalance-stock-table').innerText();
  await page.locator('#control-rbAum').fill('10000');
  await page.locator('#control-rbAum').press('Tab');
  await page.waitForFunction(() => new URL(location.href).searchParams.get('rbAum') === '10000');
  assert.notEqual(await page.locator('#rebalance-stock-table').innerText(), originalTable,
    'Changing AUM must update the share and flow calculations');
  await page.locator('[data-stock="11"]').click();
  await page.waitForFunction(() => new URL(location.href).searchParams.get('rbSelected') === '11');
  assert.equal(await page.locator('[data-stock="11"]').getAttribute('aria-pressed'), 'true');
  await page.locator('summary').filter({hasText: 'Generated market'}).click();
  await page.locator('#control-rbVol').fill('40');
  await page.locator('#control-rbVol').press('Tab');
  await page.waitForFunction(() => new URL(location.href).searchParams.get('rbVol') === '0.4');
  await inspect(page, 'rebalance-adjusted-parameters', false);
  const reviewURL = page.url();
  const reviewTable = await page.locator('#rebalance-stock-table').innerText();
  const reviewRoundtrip = await desktop.newPage();
  captureErrors(reviewRoundtrip);
  await reviewRoundtrip.goto(reviewURL);
  await ready(reviewRoundtrip, 'rebalance');
  assert.equal(await reviewRoundtrip.locator('#rebalance-stock-table').innerText(), reviewTable);
  assert.equal(await reviewRoundtrip.locator('#control-rbAum').inputValue(), '10000');
  await reviewRoundtrip.close();
  await page.locator('#reset').click();

  await selectTab(page, 'calibration');
  assert.equal(await page.locator('[data-action="apply-estimates"]').isDisabled(), true);
  await page.locator('[data-action="estimate-parameters"]').click();
  await page.waitForFunction(() => new URL(location.href).searchParams.get('calibrationShown') === 'true');
  assert.ok(await page.locator('#calibration-volatility svg').count());
  assert.ok(await page.locator('#calibration-pressure svg').count());
  assert.equal(await page.locator('#calibration-table tbody tr').count(), 7);
  assert.equal(await page.locator('[data-action="apply-estimates"]').isEnabled(), true);
  await page.locator('[data-action="apply-estimates"]').click();
  await page.waitForFunction(() => Number(new URL(location.href).searchParams.get('fitVol')) > 0);
  assert.equal(await page.locator('#control-fitProfile').isChecked(), true);
  await inspect(page, 'desktop-calibrated-parameters');
  await page.locator('#control-fitVol').fill('40');
  await page.locator('#control-fitVol').press('Tab');
  await page.waitForFunction(() => new URL(location.href).searchParams.get('fitVol') === '0.4');
  await selectTab(page, 'rebalance');
  assert.equal(await page.locator('[data-stock="14"]').getAttribute('aria-pressed'), 'true');
  await inspect(page, 'rebalance-estimated-assumptions', false);
  const reviewDownloadPromise = page.waitForEvent('download');
  await page.locator('#export').click();
  const reviewDownload = await reviewDownloadPromise;
  const reviewCSVPath = fileURLToPath(new URL('rebalance-scenario.csv', output));
  await reviewDownload.saveAs(reviewCSVPath);
  const reviewCSV = await readFile(reviewCSVPath, 'utf8');
  for (const section of ['rebalance','rebalance_path','rebalance_orders','calibration','calibration_training','calibration_execution'])
    assert.match(reviewCSV, new RegExp(`(?:^|\\n)${section},`), `${section}: missing exported calculations`);
  assert.doesNotMatch(reviewCSV, /(?:NaN|Infinity)/);
  await selectTab(page, 'calibration');
  await page.locator('[data-action="use-generating-values"]').click();
  assert.equal(await page.locator('#control-fitVol').inputValue(), '35');
  assert.equal(await page.locator('#control-fitProfile').isChecked(), false);
  await inspect(page, 'calibration-generating-values', false);

  const legacyURL = new URL(base);
  legacyURL.searchParams.set('tab', 'overview');
  const legacyPage = await desktop.newPage();
  captureErrors(legacyPage);
  await legacyPage.goto(legacyURL.href);
  await ready(legacyPage, 'rebalance');
  await legacyPage.close();
  completed.push('legacy-overview-link');
  await page.locator('#reset').click();

  await selectTab(page, 'probability');
  assert.ok(await page.locator('#capitalization-orders svg').count(), 'Capitalization-to-orders diagram is calculated');
  assert.ok(await page.locator('#capitalization-loss svg').count(), 'Capitalization-error gain is calculated');
  const probabilityBefore = await page.locator('#results .metric-grid').first().innerText();
  await page.locator('#control-gap').focus();
  await page.locator('#control-gap').press('End');
  await page.waitForFunction(() => new URL(location.href).searchParams.get('gap') === '0.3');
  assert.notEqual(await page.locator('#results .metric-grid').first().innerText(), probabilityBefore,
    'A user changing the capitalization gap must update the experiment');
  await page.locator('#reset').click();

  await selectTab(page, 'forecast');
  const winners = await page.locator('.ranking-card .winner').allTextContents();
  assert.equal(winners.length, 2);
  assert.match(winners[0], /Forecast A/);
  assert.match(winners[1], /Forecast B/);

  await selectTab(page, 'equilibrium');
  await page.locator('#control-noise').check();
  assert.equal(await page.locator('[data-branch="steep"]').isDisabled(), true);
  assert.match(await page.locator('#results').innerText(), /Local noisy-execution experiment/);
  await inspect(page, 'desktop-noisy');
  await selectTab(page, 'forecast');
  assert.equal(await page.locator('#control-error1, #control-omega').count(), 0);
  await inspect(page, 'noisy-forecast', false);
  await selectTab(page, 'allocation');
  assert.match(await page.locator('#results').innerText(), /strict, noiseless assessment/);
  await page.locator('[data-action="disable-noise"]').click();

  await selectTab(page, 'equilibrium');
  await page.locator('[data-preset="boundary"]').click();
  assert.match(await page.locator('#results').innerText(), /Non-strict boundary/);
  await inspect(page, 'boundary-equilibrium', false);
  await selectTab(page, 'forecast');
  assert.match(await page.locator('#results').innerText(), /Unbounded/);
  assert.ok(await page.locator('#forecast-errors svg').count(), 'The finite-cap boundary calculation remains available');
  await inspect(page, 'boundary-forecast', false);
  await selectTab(page, 'allocation');
  await page.locator('#control-allocationMode').selectOption('uniform');
  assert.ok(await page.locator('#results svg').count(), 'Uniform near-boundary allocation remains available at H=0');
  await inspect(page, 'boundary-uniform-allocation', false);
  await page.locator('#control-allocationMode').selectOption('fixed');
  await selectTab(page, 'equilibrium');
  await page.locator('[data-preset="inadmissible"]').click();
  assert.match(await page.locator('#equilibrium-inference').innerText(), /Select an admissible equilibrium/);
  await inspect(page, 'excluded-candidate', false);

  await selectTab(page, 'allocation');
  await page.locator('.controls [data-preset="pilot-overhead"]').click();
  const ratio = await page.locator('.metric').filter({ has: page.locator('.metric-label', { hasText: 'Pilot / uniform loss' }) })
    .locator('.metric-value').innerText();
  assert.ok(Number(ratio) > 1, 'Pilot overhead scenario must display loss above uniform');
  await inspect(page, 'desktop-pilot-overhead');

  await page.locator('#reset').click();
  await selectTab(page, 'tracking');
  for (const id of ['tracking-paths', 'tracking-daily', 'tracking-metrics', 'tracking-endpoints'])
    assert.ok(await page.locator(`#${id} svg`).count(), `${id}: missing tracking calculation`);
  await page.locator('#control-filterGain').focus();
  await page.locator('#control-filterGain').press('Home');
  await page.waitForFunction(() => new URL(location.href).searchParams.get('filterGain') === '0.02');
  await inspect(page, 'tracking-slow-filter', false);
  await page.locator('#control-filterGain').press('End');
  await page.waitForFunction(() => new URL(location.href).searchParams.get('filterGain') === '1');
  await inspect(page, 'tracking-maximum-gain', false);
  await page.locator('#control-trackingScale').focus();
  await page.locator('#control-trackingScale').press('Home');
  await page.waitForFunction(() => new URL(location.href).searchParams.get('trackingScale') === '0');
  await inspect(page, 'tracking-zero-scale', false);
  await page.locator('#reset').click();
  await page.locator('#control-trackingDays').selectOption('120');
  const trackingMetrics = await page.locator('#results .metric-grid').first().innerText();
  const trackingURL = page.url();
  const trackingRoundtrip = await desktop.newPage();
  captureErrors(trackingRoundtrip);
  await trackingRoundtrip.goto(trackingURL);
  await ready(trackingRoundtrip, 'tracking');
  assert.equal(await trackingRoundtrip.locator('#control-trackingDays').inputValue(), '120');
  assert.equal(await trackingRoundtrip.locator('#results .metric-grid').first().innerText(), trackingMetrics);
  await trackingRoundtrip.close();
  const trackingDownloadPromise = page.waitForEvent('download');
  await page.locator('#export').click();
  const trackingDownload = await trackingDownloadPromise;
  const trackingCSVPath = fileURLToPath(new URL('tracking-scenario.csv', output));
  await trackingDownload.saveAs(trackingCSVPath);
  const trackingCSV = await readFile(trackingCSVPath, 'utf8');
  assert.match(trackingCSV, /tracking,/);
  assert.doesNotMatch(trackingCSV, /(?:NaN|Infinity)/);
  await inspect(page, 'tracking-shared-export', false);

  await page.locator('#reset').click();
  await selectTab(page, 'probability');
  await page.locator('#seed').fill('424242');
  await page.locator('#seed').press('Tab');
  await page.locator('#control-draws').selectOption('1000');
  await page.locator('#share').click();
  await page.waitForFunction(() => document.querySelector('#toast').textContent.startsWith('Copied'));
  const shared = await page.evaluate(() => navigator.clipboard.readText());
  assert.equal(shared, page.url());
  assert.equal(new URL(shared).searchParams.get('seed'), '424242');
  assert.equal(new URL(shared).searchParams.get('draws'), '1000');
  const metrics = await page.locator('#results .metric-grid').first().innerText();
  const roundtrip = await desktop.newPage();
  captureErrors(roundtrip);
  await roundtrip.goto(shared);
  await ready(roundtrip, 'probability');
  assert.equal(await roundtrip.locator('#seed').inputValue(), '424242');
  assert.equal(await roundtrip.locator('#results .metric-grid').first().innerText(), metrics);
  await roundtrip.close();
  const downloadPromise = page.waitForEvent('download');
  await page.locator('#export').click();
  const download = await downloadPromise;
  assert.equal(download.suggestedFilename(), 'index-rebalancing-probability-424242.csv');
  const csvPath = fileURLToPath(new URL('scenario.csv', output));
  await download.saveAs(csvPath);
  const csv = await readFile(csvPath, 'utf8');
  assert.ok(csv.startsWith('section,series,x,y,detail\r\n'));
  assert.match(csv, /parameters,seed,,424242,Synthetic model input/);
  assert.match(csv, /parameters,active_experiment,,probability,All data generated or constructed; no market observations/);
  assert.match(csv, /probability,terminal_gap,1000,/);
  assert.doesNotMatch(csv, /(?:NaN|Infinity)/);
  await inspect(page, 'shared-synthetic-scenario', false);
  const failedLoad = await desktop.newPage();
  await failedLoad.route('**/app.js', route => route.abort());
  await failedLoad.goto(base);
  await failedLoad.locator('#app-error').waitFor({ state: 'visible' });
  assert.ok((await failedLoad.locator('#app-error').innerText()).trim().length > 30,
    'A failed application download must provide a useful recovery message');
  await failedLoad.unroute('**/app.js');
  await failedLoad.reload();
  await ready(failedLoad, 'rebalance');
  completed.push('startup-failure-recovery');
  await failedLoad.close();
  await desktop.close();

  const mobile = await browser.newContext({ viewport: { width: 390, height: 844 }, isMobile: true,
    hasTouch: true, deviceScaleFactor: 1, reducedMotion: 'reduce' });
  const phone = activePage = await mobile.newPage();
  phone.setDefaultTimeout(15000);
  captureErrors(phone);
  await phone.goto(base, { waitUntil: 'networkidle' });
  await ready(phone, 'rebalance');
  for (const tab of tabs) {
    await selectTab(phone, tab);
    if (tab === 'calibration') await phone.locator('[data-action="estimate-parameters"]').click();
    await inspect(phone, `mobile-${tab}`, ['rebalance', 'calibration', 'forecast', 'tracking'].includes(tab));
  }
  await mobile.close();
  await writeFile(new URL('report.json', output), JSON.stringify({ status: 'passed', checks: completed, browserErrors: errors }, null, 2));
  console.log(`Browser smoke checks passed: ${completed.length} views, responsive layout, safe boundaries, controls, startup recovery, scenario roundtrips, and CSV exports.`);
} catch (error) {
  if (activePage && !activePage.isClosed()) {
    await activePage.screenshot({ path: fileURLToPath(new URL('failure.png', output)), fullPage: true }).catch(() => {});
  }
  await writeFile(new URL('report.json', output), JSON.stringify({ status: 'failed', error: String(error), checks: completed, browserErrors: errors, serverLog }, null, 2));
  throw error;
} finally {
  await browser?.close();
  server?.kill('SIGTERM');
}
