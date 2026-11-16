const {chromium}=require('../.venv/Lib/site-packages/playwright/driver/package');
const fs=require('fs');
(async()=>{
 const browser=await chromium.launch({channel:'msedge',headless:true});
 try{
  const page=await browser.newPage({viewport:{width:1440,height:1080}});
  const errors=[];page.on('pageerror',e=>errors.push(String(e)));
  await page.goto(process.argv[2]||'http://127.0.0.1:8501');
  await page.getByRole('button',{name:'Open tissue-exposure research lab',exact:true}).click({timeout:45000});
  await page.getByRole('heading',{name:'Tissue-exposure research lab',exact:true}).waitFor();
  await page.getByRole('heading',{name:'Which measurement resolves the ambiguity?',exact:true}).waitFor();
  if(await page.locator('[data-testid="stException"]').count())throw Error('Lab exception');
  const chartCount=await page.locator('[data-testid="stPlotlyChart"]').count();
  if(chartCount<3)throw Error('Missing research charts');
  const slider=page.getByRole('slider',{name:'Assay detection of bound relative to free drug'});
  await slider.focus();await page.keyboard.press('ArrowLeft');
  await page.waitForTimeout(1500);
  if(await page.locator('[data-testid="stException"]').count())throw Error('Slider rerun failed');
  await page.screenshot({path:'results/quality/tissue_lab.png',fullPage:true});
  await page.getByText('New published systemic PK benchmarks and data template',{exact:true}).click();
  await page.getByRole('button',{name:'Download attributed systemic benchmarks',exact:true}).waitFor();
  if(errors.length)throw Error(errors.join('\n'));
  const report={status:'passed',url:page.url(),charts:chartCount,page_errors:errors,
    checks:['ADME shortcut','lab charts','assay slider rerun','source data download visible']};
  fs.writeFileSync('results/quality/tissue_lab_browser.json',JSON.stringify(report,null,2));
  console.log(JSON.stringify(report,null,2));
 }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
