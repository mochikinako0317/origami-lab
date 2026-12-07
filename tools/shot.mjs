import { chromium } from 'playwright';
const url = 'file://' + process.cwd() + '/web/dist/index.html' + (process.argv[2] || '');
const b = await chromium.launch();
for (const [name, vp] of [['desktop', { width: 1280, height: 900 }], ['mobile', { width: 390, height: 844 }]]) {
  const p = await b.newPage({ viewport: vp });
  const errs = []; p.on('pageerror', e => errs.push(e.message));
  await p.goto(url); await p.waitForTimeout(300);
  await p.screenshot({ path: `results/shot-${name}.png`, fullPage: true });
  console.log(name, 'errors:', errs);
}
await b.close();
