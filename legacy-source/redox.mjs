import {dist,centroid,CPK} from './model.mjs';
const $=x=>document.getElementById(x);
const sub=(a,b)=>a.map((x,i)=>x-b[i]),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),norm=a=>Math.hypot(...a),unit=a=>{let l=norm(a)||1;return a.map(x=>x/l)},add=(a,b)=>a.map((x,i)=>x+b[i]),mul=(a,k)=>a.map(x=>x*k),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],lerp=(a,b,t)=>a.map((x,i)=>x+(b[i]-x)*t),clamp=(x,a,b)=>Math.max(a,Math.min(x,b)),ease=t=>t*t*(3-2*t);
const xyz=a=>a.slice(0,3),F_RING=new Set(['N1','C2','O2','N3','C4','O4','C4X','N5','C5X','C6','C7','C7M','C8','C8M','C9','C9A','N10','C10']),COV={C:.76,N:.71,O:.66,S:1.05,P:1.07};
export function transferPoint(from,to,phase){return lerp(from,to,ease(clamp((phase-.18)/.54,0,1)))}
export function redoxStage(phase){return phase<.18?'ready':phase<.72?'transfer':'product'}
export function makeRedox(){
 let data=null,model=null,site=null,fad=null,quin=null,scene=null,phase=0,playing=false,raf=0,last=0,lastPaint=0,cam={ yaw:-.65,pitch:.20,zoom:1},drag=null,paintCount=0;
 function reset(){cam={yaw:-.65,pitch:.20,zoom:1};draw()}
 function setup(){
  model=data.find(x=>x.id==='1DXO-AC');site=model.sites.find(x=>x.chain===$('rxSite').value)||model.sites[0];
  fad=model.ligands.find(l=>l.chain===site.chain&&l.name==='FAD');quin=model.ligands.find(l=>l.chain===site.ligandChain&&l.name==='DQN');
  const start=xyz(site.n5),end=xyz(site.target),axis=unit(sub(end,start)),ring=fad.atoms.filter(a=>F_RING.has(a[4])).map(xyz),center=mul(add(start,end),.5);
  // Make the measured atom-atom vector horizontal on first view, using real ring geometry to fix the vertical plane.
  let v=sub(centroid(ring),start),up=unit(sub(v,mul(axis,dot(v,axis))));if(norm(up)<.001)up=unit(cross(axis,[0,0,1]));
  scene={start,end,axis,up,depth:unit(cross(axis,up)),center};$('rxMeasured').textContent=site.distance.toFixed(2)+' Å · FAD '+site.chain+' N5 to DQN '+site.target[4]+' · PDB 1DXO';
  $('rxLocation').textContent='Experimental atom arrangement · '+site.chain+' site';phase=0;$('rxPhase').value=0;reset();
 }
 function sphere(ctx,x,y,r,c,alpha=1){ctx.globalAlpha=alpha;let g=ctx.createRadialGradient(x-r*.28,y-r*.32,0,x,y,r);g.addColorStop(0,'#f5ffff');g.addColorStop(.22,c);g.addColorStop(.72,c);g.addColorStop(1,'#081829');ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);ctx.fill();ctx.globalAlpha=1}
 function draw(){if(!scene||!$('rxCanvas').clientWidth)return;let canvas=$('rxCanvas'),w=canvas.clientWidth,h=canvas.clientHeight,dpr=Math.min(devicePixelRatio||1,1.5);if(canvas.width!==Math.round(w*dpr)||canvas.height!==Math.round(h*dpr)){canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr)}let ctx=canvas.getContext('2d');ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);
  let stage=redoxStage(phase),full=$('rxView').value==='full',showProtein=$('rxProtein').checked,center=full?centroid([...fad.atoms,...quin.atoms].map(xyz)):scene.center,extent=full?Math.max(10,...[...fad.atoms,...quin.atoms].map(a=>dist(a,center))):5.5,scale=Math.min(w,h)*.43/extent*cam.zoom,cy=Math.cos(cam.yaw),sy=Math.sin(cam.yaw),cp=Math.cos(cam.pitch),sp=Math.sin(cam.pitch);
  function project(a){let q=sub(xyz(a),center),x=dot(q,scene.axis),y=dot(q,scene.up),z=dot(q,scene.depth),u=cy*x+sy*z,v=-sy*x+cy*z,k=cp*y-sp*v,l=sp*y+cp*v;return [w*.5+u*scale,h*.52-k*scale,l]}
  const start=project(scene.start),end=project(scene.end);let o=[];
  function line(a,b,c,width,alpha=1){ctx.globalAlpha=alpha;ctx.strokeStyle=c;ctx.lineWidth=width;ctx.lineCap='round';ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();ctx.globalAlpha=1}
  // Nearby actual protein atoms are ghosted; no synthetic pocket surface or changed bond coordinates.
  if(showProtein){let set=new Set(site.contacts.map(a=>a.key));model.atoms.forEach((a,i)=>{if(!set.has(model.labels[i].key)||dist(a,scene.center)>8)return;let p=project(a);o.push({z:p[2],kind:'atom',p,r:Math.max(2,scale*.24),c:'#607f94',alpha:.27})})}
  const fAtoms=full?fad.atoms:fad.atoms.filter(a=>F_RING.has(a[4])),groups=[[fAtoms,'FAD'],[quin.atoms,'DQN']];
  let color=(a,which)=>a[3]==='C'?(which==='FAD'?'#efc461':'#7fd5ce'):CPK[a[3]]||'#b1c5d8';
  for(let [ats,g] of groups){for(let i=0;i<ats.length;i++){let a=ats[i],p=project(a),isKey=g==='FAD'&&a[4]==='N5'||g==='DQN'&&a[4]===site.target[4];o.push({z:p[2],kind:'atom',p,r:clamp(scale*(isKey?.33:.25),3,15),c:color(a,g),alpha:1});for(let j=i+1;j<ats.length;j++){let b=ats[j],d=dist(a,b);if(d<.65||d>(COV[a[3]]||.8)+(COV[b[3]]||.8)+.30)continue;let q=project(b),m=lerp(p,q,.5);o.push({z:(p[2]+m[2])/2,kind:'bond',p,q:m,c:color(a,g)},{z:(q[2]+m[2])/2,kind:'bond',p:m,q,c:color(b,g)})}}}
  // Color field is a bookkeeping cue, not a computed density/orbital.
  function glow(p,r,c){let g=ctx.createRadialGradient(p[0],p[1],0,p[0],p[1],r);g.addColorStop(0,c);g.addColorStop(1,'transparent');ctx.fillStyle=g;ctx.beginPath();ctx.arc(p[0],p[1],r,0,Math.PI*2);ctx.fill()}
  glow(start,Math.max(28,scale*1.4),stage==='product'?'#e2be5c11':'#ffe39a72');glow(end,Math.max(28,scale*1.4),stage==='product'?'#69fedc85':'#56bfc51a');
  o.sort((a,b)=>a.z-b.z);for(let a of o){if(a.kind==='bond'){line(a.p,a.q,'#07131f',Math.max(4,scale*.2)+2);line(a.p,a.q,a.c,Math.max(3,scale*.16));line([a.p[0],a.p[1]-.7],[a.q[0],a.q[1]-.7],'#ffffff',1,.4)}else sphere(ctx,a.p[0],a.p[1],a.r,a.c,a.alpha)}
  ctx.setLineDash([5,5]);line(start,end,'#f9dc96',2,.75);ctx.setLineDash([]);
  // Paired reducing equivalents are one symbolic packet: not two emitted free electrons.
  if(stage!=='ready'&&stage!=='product'){
   let p=project(transferPoint(scene.start,scene.end,phase));let dx=end[0]-start[0],dy=end[1]-start[1],ln=Math.hypot(dx,dy)||1,px=-dy/ln,py=dx/ln,sep=clamp(scale*.11,4,8);
   glow(p,36,'#a8edffa0');sphere(ctx,p[0]+px*sep,p[1]+py*sep,6,'#c2efff');sphere(ctx,p[0]-px*sep,p[1]-py*sep,6,'#c2efff');ctx.font='bold 13px system-ui';ctx.textAlign='center';ctx.fillStyle='#fff';ctx.fillText('2e⁻ equivalents',p[0],p[1]-24);
  }
  function label(p,t,c,dx,dy){ctx.font='600 13px system-ui';let wid=ctx.measureText(t).width+16,x=clamp(p[0]+dx,5,w-wid-5),y=clamp(p[1]+dy,26,h-25);line(p,[x+wid/2,y-5],c,1,.6);ctx.fillStyle='#081727ed';ctx.fillRect(x,y-18,wid,24);ctx.fillStyle=c;ctx.textAlign='left';ctx.fillText(t,x+8,y-2)}
  label(start,'FAD N5','#ffe2a0',-108,-27);label(end,'Quinone '+site.target[4],'#a6f5dc',12,38);
  if(!full){for(let a of fad.atoms.filter(a=>['O2','O4','N10'].includes(a[4])))label(project(a),'FAD '+a[4],'#d8e2e9',-45,30);for(let a of quin.atoms.filter(a=>a[3]==='O'))label(project(a),a[4]+(stage==='product'?' · OH*':' · C=O'),'#fcb1a5',9,-15)}
  ctx.font='bold 15px system-ui';ctx.textAlign='left';ctx.fillStyle='#ffe2a0';ctx.fillText(stage==='product'?'FAD regenerated':'Reduced FADH⁻ / FADH₂',14,25);ctx.textAlign='right';ctx.fillStyle='#9decd8';ctx.fillText(stage==='product'?'Quinol product*':'Oxidized quinone',w-14,25);
  ctx.font='11px system-ui';ctx.fillStyle='#bacbd6';ctx.textAlign='left';ctx.fillText('1 Å',14,h-22);line([14,h-15],[14+scale,h-15],'#dce9ef',1.5);
  $('rxState').textContent=stage==='ready'?'1 · Reduced flavin holds two reducing equivalents':stage==='transfer'?'2 · Formal transfer of reducing equivalents across the N5–quinone gap':'3 · Oxidized FAD regenerated; quinol formed';
  $('rxFAD').textContent=stage==='product'?'FAD (oxidized)':'FADH⁻ / FADH₂ (reduced)';$('rxQ').textContent=stage==='product'?'QH₂ · quinol':'Q · quinone';$('rxProgress').textContent=Math.round(phase*100)+'% · illustrative reaction coordinate';$('rxCanvas').dataset.stage=stage;$('rxCanvas').dataset.paints=++paintCount;
 }
 function frame(t){if(!playing){raf=0;return}raf=requestAnimationFrame(frame);if(last&&t-last<32)return;let dt=last?Math.min(.14,(t-last)/1000):0;last=t;phase=(phase+dt*.17*Number($('rxSpeed').value))%1;$('rxPhase').value=phase;draw()}
 function setPlay(p){playing=p;$('rxPlay').textContent=p?'Pause transfer':'Play transfer';if(p&&!raf){last=0;raf=requestAnimationFrame(frame)}else if(!p&&raf){cancelAnimationFrame(raf);raf=0}}
 function init(d){if(data)return;data=d;$('rxSite').innerHTML=data.find(m=>m.id==='1DXO-AC').sites.map(s=>'<option value="'+s.chain+'">Active site '+s.chain+' · '+s.distance.toFixed(2)+' Å</option>').join('');$('rxSite').onchange=setup;for(let id of ['rxView','rxProtein'])$(id).onchange=()=>{cam.zoom=1;draw()};$('rxPlay').onclick=()=>setPlay(!playing);$('rxReplay').onclick=()=>{phase=0;$('rxPhase').value=0;draw();setPlay(true)};$('rxPhase').oninput=e=>{setPlay(false);phase=Number(e.target.value);draw()};$('rxReset').onclick=reset;let cn=$('rxCanvas');cn.onpointerdown=e=>{drag=[e.clientX,e.clientY];cn.setPointerCapture(e.pointerId)};cn.onpointermove=e=>{if(!drag)return;cam.yaw+=(e.clientX-drag[0])*.012;cam.pitch+=(e.clientY-drag[1])*.012;drag=[e.clientX,e.clientY];draw()};cn.onpointerup=cn.onpointercancel=()=>drag=null;cn.addEventListener('wheel',e=>{e.preventDefault();cam.zoom=clamp(cam.zoom*Math.exp(-e.deltaY*.001),.35,4);draw()},{passive:false});new ResizeObserver(draw).observe(cn);setup();setPlay(!matchMedia('(prefers-reduced-motion: reduce)').matches)}
 return {init,stop(){setPlay(false)},resume(){draw()},draw};
}
