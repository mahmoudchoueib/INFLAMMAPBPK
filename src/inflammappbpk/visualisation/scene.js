export default function ({parentElement, data, setTriggerValue}) {
  const canvas = parentElement.querySelector('canvas');
  const ctx = canvas.getContext('2d');
  const hint = parentElement.querySelector('.hint');
  hint.textContent = 'Drag or use arrow keys to rotate · Colours encode free tissue concentration on one fixed scale. Values interpolate solver samples; dose jumps are held until administration. Particle motion shows routes only. Pause updates the detailed snapshot.';
  const saved=canvas._admeView || {};
  let angle = saved.angle ?? -0.18, drag = false, lastX = 0, frame;
  let position=data.times[data.index], playing=false, previous=null, speed=1;
  const play=parentElement.querySelector('.play');
  const slider=parentElement.querySelector('.time');
  const speedInput=parentElement.querySelector('.speed');
  slider.max=String(data.times.at(-1)); slider.value=String(position);
  const commit=()=>{
    const index=data.times.reduce((best,t,i)=>Math.abs(t-position)<Math.abs(data.times[best]-position)?i:best,0);
    position=data.times[index];slider.value=String(position);
    setTriggerValue('selected',index);
  };
  play.onclick=()=>{playing=!playing;previous=null;
    if(playing && position>=data.times.at(-1))position=data.times[0];
    play.textContent=playing?'Pause timeline':'Play timeline';if(!playing)commit();};
  slider.oninput=()=>{playing=false;play.textContent='Play timeline';position=Number(slider.value);};
  slider.onchange=commit;
  speedInput.onchange=()=>{speed=Number(speedInput.value);};
  const sample=()=>{
    let right=data.times.findIndex(t=>t>=position);if(right<0)right=data.times.length-1;
    const left=Math.max(0,right-1), span=data.times[right]-data.times[left];
    let f=span>0?(position-data.times[left])/span:0;
    // Do not smear a bolus/depot jump into times before its administration.
    if(data.dose_times.some(t=>Math.abs(t-data.times[right])<1e-8)&&f<1)f=0;
    const lerp=(a,b)=>a+(b-a)*f;
    return {day:position,plasma:lerp(data.plasma[left],data.plasma[right]),
      remaining:lerp(data.remaining[left],data.remaining[right]),
      values:Object.fromEntries(data.organs.map((name,i)=>[name,lerp(data.values[left][i],data.values[right][i])]))};
  };
  const reduced = matchMedia('(prefers-reduced-motion: reduce)').matches;
  const nodes = [
    ['Venous',-1.9,0,0],['Lung',0,-1.5,0],['Arterial',1.9,0,0],
    ['Liver',-.8,.1,.9],['Spleen',.9,.1,.9],['Kidney',1.2,.7,-.8],
    ['Small intestine',-.65,1.1,1],['Colon',.65,1.6,1],
    ['Muscle',1.3,1.7,-1],['Skin',-1.4,.5,-1],['Adipose',-1.3,1.5,-.5],
    ['Remaining',0,2,-1.2],['Lymph',-2.2,1.7,.2]
  ];
  const organKey = n => n.toLowerCase().replaceAll(' ','_');
  const edges = [[0,1],[1,2],...nodes.slice(3,12).map((_,i)=>[2,i+3]),
    ...[3,5,8,9,10,11].map(i=>[i,0]),[4,3],[6,3],[7,3],
    ...nodes.slice(3,12).map((_,i)=>[i+3,12]),[12,0]];
  canvas.onpointerdown = e => {drag=true;lastX=e.clientX;canvas.setPointerCapture(e.pointerId);};
  canvas.onpointerup = () => {drag=false;};
  canvas.onpointercancel = () => {drag=false;};
  canvas.onpointermove = e => {if(drag){angle+=(e.clientX-lastX)*.008;lastX=e.clientX;}};
  canvas.onkeydown = e => {if(['ArrowLeft','ArrowRight'].includes(e.key)){e.preventDefault();angle+=e.key==='ArrowLeft'?-.15:.15;}};
  function draw(t) {
    if(playing && previous!==null){
      position=Math.min(data.times.at(-1),position+Math.min(t-previous,100)*data.times.at(-1)/60000*speed);
      slider.value=String(position);
      if(position>=data.times.at(-1)){playing=false;play.textContent='Play timeline';commit();}
    }
    previous=t;
    const current=sample();
    canvas.dataset.animationDay=String(position);
    canvas.dataset.playing=String(playing);
    const w=canvas.clientWidth, h=440, dpr=Math.min(devicePixelRatio||1,2);
    if(canvas.width!==Math.round(w*dpr)){canvas.width=Math.round(w*dpr);canvas.height=h*dpr;}
    ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);
    ctx.fillStyle='#d4eff4';ctx.font='600 15px sans-serif';
    ctx.fillText(`SIMULATION PLAYBACK · DAY ${current.day.toFixed(2)}`,20,30);
    ctx.font='12px sans-serif';ctx.fillStyle='#9fbfce';
    ctx.fillText(`${data.route.toUpperCase()} · Venous plasma ${current.plasma.toFixed(2)} nmol/L`,20,51);
    const scale=Math.min(w/6.4,83);
    const projected=nodes.map(([label,x,y,z])=>{
      const rx=x*Math.cos(angle)+z*Math.sin(angle), rz=-x*Math.sin(angle)+z*Math.cos(angle);
      const perspective=6/(6-rz*.3);
      return {label,x:w/2+rx*scale*perspective,y:180+y*scale*perspective,z:rz};
    });
    edges.forEach(([a,b],i)=>{
      const p=projected[a],q=projected[b];ctx.strokeStyle=b===12?'#44755f':'#2e566e';ctx.lineWidth=1;
      ctx.beginPath();ctx.moveTo(p.x,p.y);ctx.lineTo(q.x,q.y);ctx.stroke();
      const f=reduced?.55:((t*.00016+i*.137)%1);
      ctx.fillStyle=b===12?'#87d5ac':'#64cbdc';ctx.beginPath();
      ctx.arc(p.x+(q.x-p.x)*f,p.y+(q.y-p.y)*f,2,0,Math.PI*2);ctx.fill();
    });
    [...projected].sort((a,b)=>a.z-b.z).forEach(p=>{
      const value=current.values[organKey(p.label)], intensity=value===undefined?0:Math.max(0,Math.min(1,value/data.maximum));
      const color=value===undefined?'#479bad':`hsl(${185-30*intensity} 65% ${78-40*intensity}%)`;
      const glow=ctx.createRadialGradient(p.x,p.y,3,p.x,p.y,25);
      glow.addColorStop(0,color);glow.addColorStop(1,'transparent');
      ctx.fillStyle=glow;ctx.beginPath();ctx.arc(p.x,p.y,25,0,Math.PI*2);ctx.fill();
      ctx.fillStyle=color;ctx.beginPath();ctx.arc(p.x,p.y,8,0,Math.PI*2);ctx.fill();
      ctx.textAlign='center';ctx.font='600 11px sans-serif';ctx.fillStyle='#effbff';ctx.fillText(p.label,p.x,p.y+24);
      if(value!==undefined){ctx.font='10px sans-serif';ctx.fillStyle='#b5d5df';ctx.fillText(value.toFixed(2),p.x,p.y+37);}
    });
    ctx.textAlign='left';ctx.fillStyle='#b5d5df';ctx.font='11px sans-serif';
    ctx.fillText(`Tissue scale: 0 – ${data.maximum.toFixed(2)} nmol/L · Schematic anatomy`,20,423);
    frame=requestAnimationFrame(draw);
  }
  frame=requestAnimationFrame(draw);
  return () => {canvas._admeView={angle};cancelAnimationFrame(frame);play.onclick=slider.oninput=slider.onchange=speedInput.onchange=null;canvas.onpointerdown=canvas.onpointerup=canvas.onpointermove=canvas.onpointercancel=canvas.onkeydown=null;};
}
