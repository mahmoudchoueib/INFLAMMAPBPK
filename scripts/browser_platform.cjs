const {chromium}=require('../.venv/Lib/site-packages/playwright/driver/package');
const fs=require('fs');
(async()=>{
 const browser=await chromium.launch({channel:'msedge',headless:true});
 try{
  const page=await browser.newPage({viewport:{width:1440,height:1080}});
  const errors=[];page.on('pageerror',e=>errors.push(String(e)));
  await page.goto(process.argv[2]||'http://127.0.0.1:8501');
  await page.getByRole('button',{name:'Open systemic-to-tissue platform',exact:true}).click({timeout:45000});
  await page.getByRole('heading',{name:'Systemic-to-tissue platform',exact:true}).waitFor();
  const verify=async()=>{
   await page.waitForTimeout(750);
   if(await page.locator('[data-testid="stException"]').count())throw Error('Platform exception');
  };
  for(const name of ['adalimumab','ustekinumab','risankizumab','vedolizumab']){
   await page.getByRole('combobox',{name:'Platform biologic',exact:true}).click();
   await page.getByRole('option',{name,exact:true}).click();
   await page.locator('[data-testid="stPlotlyChart"]').nth(1).waitFor({timeout:45000});
   await verify();
   if(await page.locator('[data-testid="stPlotlyChart"]').count()!==2)throw Error('Missing coupled charts '+name);
  }
  await page.getByText('How the platform works together',{exact:true}).click();
  await page.waitForTimeout(1500);
  const diagram=page.frameLocator('iframe[title="Systemic-to-tissue research workflow"]').locator('svg');
  await diagram.waitFor();
  if(!await diagram.evaluate(el=>el.getBoundingClientRect().width>100))throw Error('Blank workflow SVG');
  await page.screenshot({path:'results/quality/platform_simulation.png',fullPage:true});
  const download=page.waitForEvent('download');
  await page.getByRole('button',{name:'Download coupled simulation',exact:true}).click();
  const file=await download;await file.saveAs('results/quality/browser_coupled.csv');
  if(!fs.readFileSync('results/quality/browser_coupled.csv','utf8').includes('systemic_balance_error_mg'))throw Error('Wrong CSV');
  await page.getByText('Measurement design',{exact:true}).click();
  await page.getByText('Compatible candidate models',{exact:true}).waitFor();
  await verify();
  await page.getByRole('button',{name:'Download measurement design',exact:true}).waitFor();
  await page.screenshot({path:'results/quality/platform_design.png',fullPage:true});
  await page.getByText('Measured plasma CSV',{exact:true}).click();
  await page.locator('[data-testid="stFileUploader"] input[type="file"]').first().setInputFiles('data/templates/synthetic_measured_plasma.csv');
  await page.getByText('Compatible candidate models',{exact:true}).waitFor({timeout:45000});
  await verify();
  await page.getByText('Observed assay CSV',{exact:true}).click();
  await page.locator('[data-testid="stFileUploader"] input[type="file"]').nth(1).setInputFiles('data/templates/synthetic_assay_observations.csv');
  await page.getByText('Compatible candidate models',{exact:true}).waitFor({timeout:45000});
  await verify();
  await page.getByText('Evidence',{exact:true}).click();
  await page.getByText('Fitted-model external endpoints inside exploratory limits',{exact:true}).waitFor();
  await verify();
  await page.screenshot({path:'results/quality/platform_evidence.png',fullPage:true});
  await page.getByText('ML surrogate',{exact:true}).click();
  await page.getByRole('button',{name:'Compare with exact solver',exact:true}).click();
  await verify();
  await page.screenshot({path:'results/quality/platform_surrogate.png',fullPage:true});
  const mobile=await browser.newPage({viewport:{width:430,height:900}});
  mobile.on('pageerror',e=>errors.push(String(e)));
  await mobile.goto((process.argv[2]||'http://127.0.0.1:8501')+'/?page=Systemic-to-tissue+platform');
  await mobile.getByRole('heading',{name:'Systemic-to-tissue platform',exact:true}).waitFor({timeout:45000});
  await mobile.getByText('ML surrogate',{exact:true}).click();
  await mobile.getByRole('button',{name:'Compare with exact solver',exact:true}).waitFor();
  await mobile.getByText('Fast surrogate for the fixed vedolizumab 168-day research schedule',{exact:true}).scrollIntoViewIfNeeded();
  await mobile.waitForTimeout(1000);
  await mobile.screenshot({path:'results/quality/platform_mobile.png',fullPage:true});
  if(await mobile.locator('[data-testid="stException"]').count())throw Error('Mobile exception');
  if(errors.length)throw Error(errors.join('\n'));
  const report={status:'passed',url:page.url(),page_errors:errors,
   checks:['ADME shortcut','four systemic models','coupled charts','workflow diagram',
   'CSV download contents','assay selector','measured plasma upload','observed assay upload',
   'reserved evidence','surrogate exact comparison','mobile rendering']};
  fs.writeFileSync('results/quality/platform_browser.json',JSON.stringify(report,null,2));
  console.log(JSON.stringify(report,null,2));
 }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
