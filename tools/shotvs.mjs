import { chromium } from 'playwright';
const b = await chromium.launch();
const p = await b.newPage({ viewport: { width: 1280, height: 900 } });
const errs = []; p.on('pageerror', e => errs.push(e.message));
await p.goto('file://' + process.argv[2]); await p.waitForTimeout(300);
await p.locator('#vsmode button[data-v="lines"]').click(); await p.waitForTimeout(100);
await p.locator('#vs').screenshot({ path: process.argv[3] });
console.log('errors:', errs);
await b.close();
