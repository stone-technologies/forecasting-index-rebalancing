import assert from 'node:assert/strict';
import { spawn } from 'node:child_process';
import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { chromium } from 'playwright';

const root = fileURLToPath(new URL('../', import.meta.url));
const output = new URL('../build/browser/', import.meta.url);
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
const tabs = ['overview', 'probability', 'equilibrium', 'forecast', 'allocation', 'methods'];

async function ready(page, tab) {
  await page.waitForFunction(expected => document.querySelector('#app')?.dataset.panel === expected, tab);
  assert.equal(await page.locator('#app-error').isHidden(), true, `Application error on ${tab}`);
}

function captureErrors(page) {
  page.on('pageerror', error => errors.push(error.message));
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
  for (let i = 0; i < 50; i++) {
    try { if ((await fetch(base)).ok) { served = true; break; } } catch {}
    await new Promise(resolve => setTimeout(resolve, 100));
  }
  assert.ok(served, `Demo server did not start. ${serverLog}`);
  browser = await chromium.launch();
  const desktop = await browser.newContext({ viewport: { width: 1440, height: 1000 }, reducedMotion: 'reduce' });
  await desktop.grantPermissions(['clipboard-read', 'clipboard-write'], { origin: new URL(base).origin });
  const page = activePage = await desktop.newPage();
  page.setDefaultTimeout(15000);
  captureErrors(page);
  await page.goto(base, { waitUntil: 'networkidle' });
  await ready(page, 'overview');
  for (const tab of tabs) {
    await selectTab(page, tab);
    if (tab !== 'methods') assert.ok(await page.locator('#app svg').count(), `${tab}: missing chart`);
    await inspect(page, `desktop-${tab}`);
  }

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
  assert.match(await page.locator('#results').innerText(), /Choose a strict equilibrium/);
  await inspect(page, 'boundary-forecast', false);
  await selectTab(page, 'equilibrium');
  await page.locator('[data-preset="inadmissible"]').click();
  assert.match(await page.locator('#equilibrium-inference').innerText(), /Select an admissible equilibrium/);
  await inspect(page, 'excluded-candidate', false);

  await selectTab(page, 'allocation');
  await page.locator('.controls [data-preset="pilot-overhead"]').click();
  assert.match(await page.locator('#results').innerText(), /PILOT OVERHEAD MATTERS/);
  const ratio = await page.locator('.metric').filter({ has: page.locator('.metric-label', { hasText: 'Pilot / uniform loss' }) })
    .locator('.metric-value').innerText();
  assert.ok(Number(ratio) > 1, 'Pilot overhead scenario must display loss above uniform');
  await inspect(page, 'desktop-pilot-overhead');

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
  const metrics = await page.locator('#results .metric-grid').innerText();
  const roundtrip = await desktop.newPage();
  captureErrors(roundtrip);
  await roundtrip.goto(shared);
  await ready(roundtrip, 'probability');
  assert.equal(await roundtrip.locator('#seed').inputValue(), '424242');
  assert.equal(await roundtrip.locator('#results .metric-grid').innerText(), metrics);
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
  await desktop.close();

  const mobile = await browser.newContext({ viewport: { width: 390, height: 844 }, isMobile: true,
    hasTouch: true, deviceScaleFactor: 1, reducedMotion: 'reduce' });
  const phone = activePage = await mobile.newPage();
  phone.setDefaultTimeout(15000);
  captureErrors(phone);
  await phone.goto(base, { waitUntil: 'networkidle' });
  await ready(phone, 'overview');
  for (const tab of tabs) {
    await selectTab(phone, tab);
    await inspect(phone, `mobile-${tab}`, ['overview', 'forecast'].includes(tab));
  }
  await mobile.close();
  await writeFile(new URL('report.json', output), JSON.stringify({ status: 'passed', checks: completed, browserErrors: errors }, null, 2));
  console.log(`Browser smoke checks passed: ${completed.length} views, responsive layout, safe boundaries, share roundtrip, and CSV export.`);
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
