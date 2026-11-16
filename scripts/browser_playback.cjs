const {chromium}=require('../.venv/Lib/site-packages/playwright/driver/package');
const fs=require('fs');
(async()=>{
 const browser=await chromium.launch({channel:'msedge',headless:true});
 try{
  const page=await browser.newPage({viewport:{width:1440,height:1080}});
  const errors=[];page.on('pageerror',e=>errors.push(String(e)));
  let sent=0;page.on('websocket',socket=>socket.on('framesent',()=>sent++));
  await page.goto(process.argv[2]||'http://127.0.0.1:8765');
  const canvas=page.locator('canvas[aria-label="Rotatable ADME compartment simulation"]');
  await canvas.waitFor();await page.waitForTimeout(1000);
  const handle=await canvas.elementHandle();
  const start=Number(await canvas.getAttribute('data-animation-day'));
  const sentBefore=sent;
  await page.getByRole('button',{name:'Play timeline',exact:true}).click();
  await page.waitForTimeout(3500);
  const end=Number(await canvas.getAttribute('data-animation-day'));
  const same=await canvas.evaluate((el,original)=>el===original,handle);
  if(!same||end<=start||sent!==sentBefore)throw Error(`Playback reran or stalled: ${same} ${start} ${end} ${sent-sentBefore}`);
  await page.getByRole('button',{name:'Pause timeline',exact:true}).click();
  await page.waitForTimeout(1800);
  if(await page.locator('[data-testid="stException"]').count())throw Error('Pause callback failed');
  const paused=Number(await canvas.getAttribute('data-animation-day'));
  await page.waitForTimeout(800);
  if(Number(await canvas.getAttribute('data-animation-day'))!==paused)throw Error('Pause did not stop time');
  await page.getByRole('radiogroup',{name:'Research page'}).getByText('Biologic selection',{exact:true}).click();
  await page.getByRole('heading',{name:'UC and Crohn’s biologics',exact:true}).waitFor();
  await page.locator('[data-testid="stPlotlyChart"]').waitFor();
  await page.screenshot({path:'results/quality/biologic_comparison.png',fullPage:true});
  if(errors.length)throw Error(errors.join('\n'));
  const result={status:'passed',same_canvas_during_playback:same,
   websocket_messages_during_playback:0,start_day:start,end_day:end,paused_day:paused,
   page_errors:errors};
  fs.writeFileSync('results/quality/smooth_playback.json',JSON.stringify(result,null,2));
  console.log(JSON.stringify(result,null,2));
 }finally{await browser.close();}
})().catch(e=>{console.error(e);process.exitCode=1;});
