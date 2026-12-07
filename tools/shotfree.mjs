import { chromium } from 'playwright';
const url = 'file://' + process.argv[2];
const b = await chromium.launch();
for (const [name, vp] of [['desktop', { width: 1280, height: 900 }], ['mobile', { width: 390, height: 844 }]]) {
  const p = await b.newPage({ viewport: vp });
  const errs = []; p.on('pageerror', e => errs.push(e.message));
  await p.goto(url); await p.waitForTimeout(300);
  const pk = p.locator('#picker'); await pk.scrollIntoViewIfNeeded(); const bb = await pk.boundingBox();
  await p.mouse.click(bb.x + bb.width * 0.81, bb.y + bb.height * 0.23);  // a point outside the folded-in triangle
  await p.waitForTimeout(200);
  await p.locator('#free').screenshot({ path: `/tmp/claude-1000/s/869418562218/free-${name}.png` });
  await p.locator('#vs').screenshot({ path: `/tmp/claude-1000/s/869418562218/vs-${name}.png` });
  console.log(name, 'errors:', errs, await p.locator('#fans .err').textContent());
}
await b.close();
