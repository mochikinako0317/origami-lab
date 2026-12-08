import { chromium } from 'playwright';
const b = await chromium.launch();
for (const [name, vp] of [['desktop', { width: 1280, height: 900 }], ['mobile', { width: 390, height: 844 }]]) {
  const p = await b.newPage({ viewport: vp });
  const errs = []; p.on('pageerror', e => errs.push(e.message));
  await p.goto('file://' + process.argv[2]); await p.waitForTimeout(300);
  for (const k of process.argv.slice(3)) { await p.locator(`#agroups button[data-k="${k}"]`).click(); await p.waitForTimeout(100); }
  await p.locator('#alg').screenshot({ path: `/tmp/claude-1000/s/869418562218/alg-${name}.png` });
  console.log(name, 'errors:', errs);
}
await b.close();
