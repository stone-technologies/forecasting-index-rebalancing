// Keep a missing or failed module from leaving the page on an endless loader.
try {
  await import('./app.js');
} catch (error) {
  const panel = document.getElementById('app');
  const notice = document.getElementById('app-error');
  notice.hidden = false;
  notice.textContent = 'The simulation could not start. Reload this page to fetch the latest version, or open the model notes below.';
  panel.innerHTML = '<section class="empty-state"><h1>The research companion is temporarily unavailable.</h1><p>The complete mathematical description and reproduction code remain available.</p><p><a class="button primary" href="./">Reload the demo</a> <a class="button secondary" href="https://github.com/stone-technologies/forecasting-index-rebalancing/blob/main/docs/methodology.md">Read the model notes</a></p></section>';
  console.error('Simulation startup failed:', error);
}
