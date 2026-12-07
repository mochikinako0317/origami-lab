// E2E: hero stepper, modes, steps vs data, grid navigation, mobile layout. Usage: node tools/e2e.mjs [--shots]
import { chromium } from 'playwright';
const url = 'file://' + process.cwd() + '/web/dist/index.html';
const b = await chromium.launch();
let fails = 0;
const ok = (c, m) => { if (!c) { fails++; console.log('FAIL', m); } else console.log('ok', m); };
for (const [name, vp, dark] of [['desktop', { width: 1280, height: 900 }, false], ['mobile', { width: 390, height: 844 }, true]]) {
  const p = await b.newPage({ viewport: vp, colorScheme: dark ? 'dark' : 'light' });
  const errs = []; p.on('pageerror', e => errs.push(e.message));
  await p.goto(url);
  const D = await p.evaluate(() => DATA);
  ok((await p.textContent('#q')).includes('5'), `${name}: default asks about 5`);
  const n5 = D.crease['1/5'].n;
  ok((await p.textContent('.answer .big')).startsWith(String(n5)), `${name}: answer for 1/5 line is ${n5}`);
  ok(await p.locator('#steps li').count() === n5, `${name}: one card per fold`);
  await p.click('#plus');
  ok((await p.textContent('#q')).includes('6'), `${name}: plus goes to 6`);
  ok(await p.locator('#steps li').count() === D.crease['1/6'].n, `${name}: steps for 1/6`);
  await p.click('#modes button:has-text("印をつけるだけ")');
  ok(await p.locator('#steps li').count() === D.mark['1/6'].n, `${name}: mark mode for 1/6`);
  await p.click('#modes button:has-text("等分の線を全部")');
  const sp = D.split['1/6'];
  ok(sp ? await p.locator('#steps li').count() === sp.n : (await p.textContent('#answer')).includes('折れませんでした'), `${name}: split mode for 6`);
  await p.goto(url + '#crease/3');
  await p.click('#grid button[data-p="2"][data-q="5"]');
  ok((await p.textContent('#q')).includes('2/5'), `${name}: grid opens 2/5`);
  ok(await p.locator('#steps li').count() === D.crease['2/5'].n, `${name}: steps for 2/5`);
  ok((await p.textContent('#steps li.final .res')).includes('5'), `${name}: result names the fifth`);
  const sw = await p.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1);
  ok(sw, `${name}: no horizontal page scroll`);
  ok(errs.length === 0, `${name}: no page errors ${errs.join(';')}`);
  if (process.argv.includes('--shots')) {
    await p.goto(url + '#crease/7'); await p.waitForTimeout(200);
    await p.screenshot({ path: `results/shot-${name}.png`, fullPage: true });
  }
  await p.close();
}
await b.close();
console.log(fails ? `${fails} failed` : 'all passed');
process.exit(fails ? 1 : 0);
