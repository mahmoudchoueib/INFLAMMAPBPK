// Use the Node runtime shipped with the optional Playwright QA installation.
const {chromium}=require('../.venv/Lib/site-packages/playwright/driver/package');
const fs=require('fs');
(async()=>{
 const browser=await chromium.launch({channel:'msedge',headless:true});
 const page=await browser.newPage({viewport:{width:1440,height:1080}});
 const errors=[],badAssets=[];
 page.on('pageerror',e=>errors.push(String(e)));
 page.on('response',r=>{if(r.url().includes('/static/js/') && !r.headers()['content-type']?.includes('javascript'))badAssets.push(r.url());});
 await page.goto(process.argv[2]||'http://127.0.0.1:8765');
 await page.getByText('Configuration fingerprint:',{exact:false}).waitFor({timeout:45000});
 await page.locator('canvas[aria-label="Rotatable ADME compartment simulation"]').waitFor();
 await page.waitForTimeout(1500);
 const css=await page.locator('.research-hero').evaluate(el=>getComputedStyle(el).backgroundImage);
 if(!css.includes('linear-gradient'))throw Error('Hero stylesheet not applied');
 const canvas=page.locator('canvas[aria-label="Rotatable ADME compartment simulation"]');
 const before=await canvas.screenshot();
 await canvas.focus();await page.keyboard.press('ArrowRight');await page.waitForTimeout(200);
 if(before.equals(await canvas.screenshot()))throw Error('Canvas failed to rotate/animate');
 if(!await page.locator('[data-testid="stPlotlyChart"]').count())throw Error('Missing charts');
 for(const title of ['ADME transport pathway','Schematic tissue exposure map']){
   const svg=page.frameLocator(`iframe[title="${title}"]`).locator('svg');
   await svg.waitFor();
   if(!await svg.evaluate(el=>el.getBoundingClientRect().width>100))throw Error('Blank SVG frame');
 }
 await page.getByRole('button',{name:'Play timeline',exact:true}).click();
 await page.waitForTimeout(1800);
 await page.getByRole('button',{name:'Pause timeline',exact:true}).click();
 if(await page.locator('[data-testid="stException"]').count())throw Error('Timeline playback failed');
 await page.screenshot({path:'results/quality/dashboard_scene.png',fullPage:true});
 const pages=await page.getByRole('radiogroup',{name:'Research page'}).locator('label').allTextContents();
 const checks=[];
 for(const raw of pages){
   const label=raw.trim();
   await page.getByRole('radiogroup',{name:'Research page'}).getByText(label,{exact:true}).click();
   await page.waitForTimeout(1200);
   const exception=await page.locator('[data-testid="stException"]').count();
   checks.push({page:label,exception});
   if(exception)throw Error(`Page failed: ${label}`);
 }
 await page.getByRole('radiogroup',{name:'Research page'}).getByText('ADME journey',{exact:true}).click();
 await page.getByRole('tab',{name:'Scenario',exact:true}).click();
 await page.getByRole('radiogroup',{name:'Chart display',exact:true}).getByText('Static images',{exact:true}).click();
 await page.locator('[data-testid="stImage"]').first().waitFor({timeout:30000});
 await page.waitForFunction(()=>{const imgs=[...document.querySelectorAll('[data-testid="stImage"] img')];return imgs.length>=3&&imgs.every(i=>i.complete&&i.naturalWidth>0);});
 await page.screenshot({path:'results/quality/dashboard_static.png',fullPage:true});
 await page.setViewportSize({width:430,height:900});
 await page.screenshot({path:'results/quality/dashboard_mobile.png',fullPage:true});
 await browser.close();
 const record={status:errors.length||badAssets.length?'failed':'passed',url:process.argv[2]||'http://127.0.0.1:8765',css,errors,badAssets,checks};
 fs.writeFileSync('results/quality/browser_audit.json',JSON.stringify(record,null,2));
 console.log(JSON.stringify(record,null,2));
 if(record.status!=='passed')process.exitCode=1;
})().catch(e=>{console.error(e);process.exit(1)});
