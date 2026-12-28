import {dist,centroid,fmt,CPK} from './model.mjs';
const $=x=>document.getElementById(x),esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c])),clamp=(x,a,b)=>Math.min(b,Math.max(a,x)),colorA='#70e3cd',colorB='#f0a0c4',colorF='#f6c367',colorQ='#8db9ff';
const metric=(x,label)=>'<div class="metric"><b>'+esc(x)+'</b><span>'+esc(label)+'</span></div>', pg=(a,b)=>Math.abs(a-b)<1e-10;
export function makeTwoSite(){
 let db,leads,archive,ifx,initPromise,byKey,index,pairMap,selected=null,yaw=.8,pitch=-.35,zoom=1,playing=false,raf=0,last=0,drag=null;
 let active=true,heatLastWidth=0;
 const keyPair=(i,j)=>Math.min(i,j)+','+Math.max(i,j);
 const leadA=()=>byKey.get($('tsLeadA').value),leadB=()=>byKey.get($('tsLeadB').value);
 const getPair=(a,b)=>a&&b?pairMap.get(keyPair(index.get(a.key),index.get(b.key))):null;
 const pd=()=>getPair(leadA(),leadB());
 function select(a,b){$('tsLeadA').value=a;$('tsLeadB').value=b;selected=null;if(!leadA()||!leadB())return;show()}
 function pickNames(a,b){let x=db.leads.find(z=>z.id===a),y=db.leads.find(z=>z.id===b);if(x&&y)select(x.key,y.key)}
 async function init(){active=true;if(db){draw();drawHeat(true);return}if(!initPromise)initPromise=setup();await initPromise}
 async function setup(){
  [db,leads,archive,ifx]=await Promise.all(['two-site','leads','structure-archive','interference'].map(x=>fetch('data/'+x+'.json').then(r=>{if(!r.ok)throw Error(x+' unavailable');return r.json()})));
  byKey=new Map(leads.map(x=>[x.key,x]));index=new Map(db.leads.map((r,i)=>[r.key,i]));pairMap=new Map(db.pairs.map(p=>[keyPair(p.i,p.j),p]));
  for(let id of ['tsLeadA','tsLeadB'])$(id).innerHTML=db.leads.map(r=>'<option value="'+esc(r.key)+'">'+esc(r.id+' · '+r.site+' · '+r.n+' heavy atoms')+'</option>').join('');
  $('tsFrame').innerHTML='<option value="native">Original archived FAD positions</option>'+ifx.frames.map(f=>'<option value="'+esc(f.id)+'">'+esc(f.label+' · '+f.orientation)+'</option>').join('');
  $('tsLeadA').onchange=$('tsLeadB').onchange=()=>{selected=null;show()};
  $('tsDefault').onclick=()=>pickNames('RA608','CAT_DE_014');$('tsFactorPair').onclick=()=>pickNames('RA608','DE05');$('tsSwapControl').onclick=()=>pickNames('R501','DE05');
  $('tsReset').onclick=()=>{yaw=.8;pitch=-.35;zoom=1;draw()};$('tsPlay').onclick=()=>play(!playing);
  for(let k of ['tsFocus','tsProtein','tsCofactor','tsPairs','tsSphere','tsFrame'])$(k).onchange=()=>{if(k==='tsFocus')zoom=1;draw();renderFrame()};
  $('tsScope').onchange=$('tsMode').onchange=()=>drawHeat(true);
  $('tsProxy').innerHTML=[...new Set(db.factorial.contrasts.map(x=>x.proxy))].map(x=>'<option>'+esc(x)+'</option>').join('');
  $('tsProxy').onchange=drawFactor;
  $('tsCompatibilitySource').href=db.factorial.compatibilitySource;$('tsReport').href=db.factorial.report;$('tsFactorSource').href=db.factorial.source;
  $('tsMethod').textContent=Object.values(db.method).join(' · ')+' · '+db.factorial.identitiesNote;
  let cross=scopeData('cross'),valid=db.pairs.filter(p=>cross.r.includes(p.i)&&cross.c.includes(p.j)||cross.r.includes(p.j)&&cross.c.includes(p.i));$('tsCoverage').innerHTML=metric(db.leads.length,'Exact admitted poses')+metric(db.pairs.length,'Unique unordered pair overlays')+metric(valid.length,'Remote × distal exact pairs')+metric(valid.filter(p=>p.hardPairs>0).length,'Remote/distal hard overlaps')+metric('2','Matched factorial velocity seeds');
  renderArchive();for(let k of ['tsCanvas','tsClose'])bindCanvas($(k));
  new ResizeObserver(()=>{if(active){draw();drawHeat(false)}}).observe($('tsHeat').parentElement);new ResizeObserver(()=>{if(active)draw()}).observe($('tsCanvas').parentElement);
  pickNames('RA608','CAT_DE_014');
 }
 function atomRows(a,b){let rows=[];for(let i=0;i<a.pose.atoms.length;i++)for(let j=0;j<b.pose.atoms.length;j++){let x=a.pose.atoms[i],y=b.pose.atoms[j],d=dist(x,y),o=db.radii[x[3].toUpperCase()]+db.radii[y[3].toUpperCase()]-d;rows.push({i,j,d,o})}return rows.sort((u,v)=>v.o-u.o||u.d-v.d)}
 function show(){if(!db||!active)return;let a=leadA(),b=leadB(),p=pd();if(!a||!b)return;
  $('tsPoseInfo').textContent=a.id+' · '+a.key+' · '+a.pose.source+' · '+a.pose.label+'  |  '+b.id+' · '+b.key+' · '+b.pose.source+' · '+b.pose.label;
  if(!p){$('tsStats').innerHTML=metric('—','Same exact pose selected twice');$('tsVerdict').textContent='Choose two different exact states; two copies of one recorded identical pose are not an evaluated assembly.';$('tsAtomRows').innerHTML='';$('tsContacts').textContent='';}
  else {
   let r=atomRows(a,b);if(!selected)selected=r.reduce((u,v)=>u.d<v.d?u:v);$('tsStats').innerHTML=metric(fmt(p.minDist)+' Å','Minimum interligand heavy-atom distance')+metric(fmt(p.maxOverlap)+' Å','Largest vdW overlap (positive = intersection)')+metric(p.hardPairs,'Hard-overlap atom pairs (≥0.60 Å)')+metric(p.contactPairs,'Pairs within 4.50 Å')+metric(p.sharedResidues.length,'Shared receptor contacts (≤4 Å)')+metric(p.substrate.flagged+' / '+p.substrate.evaluated,'Deposited substrate reference maps flagged')+metric(p.loop.flagged+' / '+p.loop.evaluated,'Entrance-loop reference maps flagged')+metric(p.fad.flagged+' / '+p.fad.evaluated,'Public FAD maps flagged');
   $('tsVerdict').textContent=p.hardPairs?'Rigid collision flagged: at least one interligand pair overlaps approximate heavy-atom van der Waals spheres by ≥0.60 Å. This placement pair may need rearrangement, and neither binding nor energy has been tested.':p.softPairs?'No hard overlap at the stated cutoff; soft van der Waals overlap is present. Geometry alone cannot establish co-occupancy.':'No static interligand hard or soft overlap in these two retained coordinates. This is geometric separation, not proof of simultaneous binding, thermodynamic linkage, catalytic function or synergy.';
   $('tsAtomRows').innerHTML=r.slice(0,16).map(x=>'<tr><td><button data-ts-atom="'+x.i+','+x.j+'">'+(x.i+1)+' '+esc(a.pose.atoms[x.i][3])+'</button></td><td>'+(x.j+1)+' '+esc(b.pose.atoms[x.j][3])+'</td><td>'+fmt(x.d)+'</td><td class="'+(x.o>=db.hardThreshold?'tsBad':'')+'">'+fmt(x.o)+'</td></tr>').join('');
   $('tsAtomRows').querySelectorAll('button').forEach(bt=>bt.onclick=()=>{const [i,j]=bt.dataset.tsAtom.split(',').map(Number);selected=r.find(v=>v.i===i&&v.j===j);draw()});
   $('tsContacts').textContent='Shared receptor-contact residue labels: '+(p.sharedResidues.join(', ')||'none')+'. Each source contact lies within 4 Å of its individual archived pose; this is not a simultaneous contact occupancy measurement.';
  }
  draw();renderFrame();drawHeat(true);drawFactor();
 }
 function renderFrame(){if(!db||!active)return;let a=leadA(),b=leadB(),id=$('tsFrame').value;
  if(id==='native'){$('tsFrameNote').textContent='Native coordinate overlay uses two individually recovered FADs in the original archive. Reference distances: ligand 1 → any FAD '+fmt(a?.pose.min_FAD_A)+' Å; ligand 2 → any FAD '+fmt(b?.pose.min_FAD_A)+' Å. No docked substrate in this native frame.';return}
  let f=ifx.frames.find(x=>x.id===id),u=ifx.leads[a.key].frames[id],v=ifx.leads[b.key].frames[id];let txt='Public '+f.pdb+' · '+f.orientation+' · identity-matched core alignment RMSD '+fmt(f.fitRMSD)+' Å. Approximate hard overlaps for either ligand: FAD '+(u.fad.hardOverlapPairs+v.fad.hardOverlapPairs)+'; entrance loop '+(u.loop.hardOverlapPairs+v.loop.hardOverlapPairs)+'; ';
  txt+=u.substrate&&v.substrate?'deposited substrate '+(u.substrate.hardOverlapPairs+v.substrate.hardOverlapPairs)+' (nearest '+fmt(Math.min(u.substrate.minDistance,v.substrate.minDistance))+' Å).':'no deposited substrate geometry.';
  $('tsFrameNote').textContent=txt+' Cross-template placement is a static comparison, not a jointly observed ternary complex.';
 }
 function bindCanvas(cv){cv.tabIndex=0;cv.addEventListener('pointerdown',e=>{drag={id:cv.id,x:e.clientX,y:e.clientY};cv.setPointerCapture(e.pointerId)});cv.addEventListener('pointermove',e=>{if(!drag||drag.id!==cv.id)return;let dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;yaw+=dx*.012;pitch=clamp(pitch+dy*.012,-1.55,1.55);draw()});cv.addEventListener('pointerup',()=>drag=null);cv.addEventListener('pointercancel',()=>drag=null);cv.addEventListener('wheel',e=>{e.preventDefault();zoom=clamp(zoom*Math.exp(-e.deltaY*.001),.45,4);draw()},{passive:false});cv.addEventListener('keydown',e=>{if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','-'].includes(e.key))return;e.preventDefault();if(e.key==='ArrowLeft')yaw-=.15;if(e.key==='ArrowRight')yaw+=.15;if(e.key==='ArrowUp')pitch-=.15;if(e.key==='ArrowDown')pitch+=.15;if(e.key==='+')zoom*=1.1;if(e.key==='-')zoom/=1.1;draw()})}
 function play(v){playing=v;$('tsPlay').textContent=v?'Pause rotation':'Rotate both views';if(v&&!raf){last=0;raf=requestAnimationFrame(step)}if(!v&&raf){cancelAnimationFrame(raf);raf=0}}
 function step(t){if(!playing||!active){raf=0;return}raf=requestAnimationFrame(step);if(last&&t-last<31)return;last=t;yaw+=.012;draw()}
 function draw(){if(!active||!db||!$('tsCanvas').clientWidth)return;let a=leadA(),b=leadB();if(!a?.pose||!b?.pose)return;let A=a.pose.atoms,B=b.pose.atoms,focusChoice=$('tsFocus').value,ps=focusChoice==='a'?A:focusChoice==='b'?B:focusChoice==='pair'?[...A,...B]:ifx.native.ca;let center=centroid(ps),rad=Math.max(7,...ps.map(p=>dist(p,center)))*1.13;
  let q=pd(),ar=selected||q&&{i:q.nearest[0],j:q.nearest[1]},focusPair=ar?[A[ar.i],B[ar.j]]:[...A,...B];let mid=centroid(focusPair),r2=Math.max(7,...A.map(p=>dist(p,mid)),...B.map(p=>dist(p,mid)))*1.08;
  renderScene($('tsCanvas'),a,b,center,rad,false);renderScene($('tsClose'),a,b,mid,r2,true);
 }
 function renderScene(cv,a,b,c,radius,close){let w=cv.clientWidth,h=cv.clientHeight;if(!w||!h)return;let dpr=Math.min(devicePixelRatio||1,1.5);if(cv.width!==Math.round(w*dpr)||cv.height!==Math.round(h*dpr)){cv.width=w*dpr;cv.height=h*dpr}
  let ctx=cv.getContext('2d'),scale=Math.min(w,h)*.44/radius*zoom,sy=Math.sin(yaw),cy=Math.cos(yaw),sx=Math.sin(pitch),cx=Math.cos(pitch),items=[];
  ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);
  const project=p=>{let dx=p[0]-c[0],dy=p[1]-c[1],dz=p[2]-c[2],x=dx*cy+dz*sy,z=dz*cy-dx*sy;return [w/2+x*scale,h/2-(dy*cx-z*sx)*scale,dy*sx+z*cx]};
  function bond(p,q,col,rad=.14,alpha=1){let u=project(p),v=project(q);items.push({kind:'line',u,v,z:(u[2]+v[2])/2,col,alpha,r:Math.max(.8,rad*scale)})}
  function atom(p,col,rad,alpha=1){let u=project(p),r=clamp(rad*scale,1.8,25);if(u[0]<-r||u[0]>w+r||u[1]<-r||u[1]>h+r)return;items.push({kind:'atom',u,r,z:u[2],col,alpha})}
  function mol(p,bonds,col){for(let e of bonds||[]){let x=p[e[0]],y=p[e[1]];if(x&&y)bond(x,y,col,.19,.95)}for(let x of p)atom(x,col,$('tsSphere').checked?(db.radii[x[3]?.toUpperCase()]||1.7):.38,.94)}
  if($('tsProtein').checked){let prev;for(let x of ifx.native.ca){if(prev&&x[4]===prev[4]&&x[5]===prev[5]+1&&dist(x,prev)<5.5)bond(prev,x,x[4]==='A'?'#4b7897':'#736e99',.18,close?.18:.46);prev=x}}
  if($('tsCofactor').checked){let f=$('tsFrame').value;if(f==='native'){for(let m of archive.ligands)mol(m.atoms,m.bonds,colorF)}else{let frame=ifx.frames.find(x=>x.id===f);mol(frame.fad,frame.fadBonds,colorF);mol(frame.substrate,frame.substrateBonds,colorQ)}}
  mol(a.pose.atoms,a.pose.bonds,colorA);mol(b.pose.atoms,b.pose.bonds,colorB);items.sort((a,b)=>a.z-b.z);
  for(let o of items){ctx.globalAlpha=o.alpha;if(o.kind==='line'){ctx.strokeStyle=o.col;ctx.lineWidth=o.r;ctx.lineCap='round';ctx.beginPath();ctx.moveTo(o.u[0],o.u[1]);ctx.lineTo(o.v[0],o.v[1]);ctx.stroke()}else{let [x,y]=o.u,g=ctx.createRadialGradient(x-.25*o.r,y-.28*o.r,0,x,y,o.r);g.addColorStop(0,'#f7fbff');g.addColorStop(.2,o.col);g.addColorStop(1,'#102636');ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,o.r,0,Math.PI*2);ctx.fill()}}ctx.globalAlpha=1;
  function line(u,v,col,label,dashed=true){ctx.strokeStyle=col;ctx.lineWidth=1.6;ctx.setLineDash(dashed?[5,4]:[]);ctx.beginPath();ctx.moveTo(u[0],u[1]);ctx.lineTo(v[0],v[1]);ctx.stroke();ctx.setLineDash([]);if(label){ctx.font='bold 11px system-ui';ctx.textAlign='center';let x=(u[0]+v[0])/2,y=(u[1]+v[1])/2;ctx.fillStyle='#07131ee6';ctx.fillRect(x-42,y-12,84,18);ctx.fillStyle=col;ctx.fillText(label,x,y+1)}}
  let ar=selected;if(ar&&$('tsPairs').checked){let p=project(a.pose.atoms[ar.i]),q=project(b.pose.atoms[ar.j]),col=ar.o>=db.hardThreshold?'#ff718d':'#a6e9d7';line(p,q,col,fmt(ar.d)+' Å');for(let v of [p,q]){ctx.strokeStyle=col;ctx.lineWidth=1.7;ctx.beginPath();ctx.arc(v[0],v[1],7,0,2*Math.PI);ctx.stroke()}if(close){let rows=atomRows(a,b).filter(x=>x.o>=db.hardThreshold&&!(x.i===ar.i&&x.j===ar.j)).slice(0,8);for(let x of rows)line(project(a.pose.atoms[x.i]),project(b.pose.atoms[x.j]),'#fd6988',null)}}
  function tag(p,col,s){let z=project(p);if(z[0]<0||z[0]>w||z[1]<0||z[1]>h)return;ctx.font='bold 12px system-ui';ctx.textAlign='center';let W=ctx.measureText(s).width;ctx.fillStyle='#08121ee0';ctx.fillRect(z[0]-W/2-4,z[1]-24,W+8,17);ctx.fillStyle=col;ctx.fillText(s,z[0],z[1]-12)}
  tag(centroid(a.pose.atoms),colorA,a.id);tag(centroid(b.pose.atoms),colorB,b.id);
  ctx.strokeStyle='#a7c5d2';ctx.lineWidth=1.3;ctx.beginPath();ctx.moveTo(14,h-17);ctx.lineTo(14+5*scale,h-17);ctx.stroke();ctx.fillStyle='#bfd4df';ctx.font='10px system-ui';ctx.textAlign='left';ctx.fillText('5 Å',14,h-22);
 }
 function scopeData(s){let all=db.leads.map((_,i)=>i),r=all.filter(i=>db.leads[i].site==='RA');return s==='cross'?{r,c:all.filter(i=>db.leads[i].site==='DE')}:s==='seam'?{r,c:all.filter(i=>db.leads[i].site==='CS')}:{r:all,c:all}}
 function drawHeat(force){if(!active||!db||!$('tsHeat').clientWidth)return;let cv=$('tsHeat'),w=cv.clientWidth;if(!force&&heatLastWidth===w)return;heatLastWidth=w;let {r,c}=scopeData($('tsScope').value),mode=$('tsMode').value,left=122,top=108,cw=(w-left-8)/c.length,ch=17,h=top+r.length*ch+7,dpr=Math.min(devicePixelRatio||1,1.5);cv.width=w*dpr;cv.height=h*dpr;cv.style.height=h+'px';let CT=cv.getContext('2d');CT.setTransform(dpr,0,0,dpr,0,0);CT.clearRect(0,0,w,h);
  let val=p=>!p?null:mode==='hard'?p.hardPairs:mode==='loop'?p.loop.flagged:mode==='shared'?p.sharedResidues.length:p.minDist,seen=[];
  for(let i of r)for(let j of c){let p=pairMap.get(keyPair(i,j));if(p)seen.push(p)}let unique=[...new Set(seen)],values=unique.map(val),max=Math.max(1,...values),min=values.length?Math.min(...values):0;
  $('tsHeatStats').textContent=unique.length+' unique pair overlays · '+unique.filter(p=>p.hardPairs>0).length+' hard interligand conflicts · '+(mode==='distance'?'distance span '+fmt(min)+'–'+fmt(max)+' Å':'max '+max+' · zero is a calculated zero')+'.';
  CT.font='10px system-ui';c.forEach((j,k)=>{CT.save();CT.translate(left+(k+.5)*cw,top-5);CT.rotate(-Math.PI/2.55);CT.fillStyle='#a9c5d6';CT.textAlign='left';CT.fillText(db.leads[j].id+' · '+db.leads[j].site,0,0);CT.restore()});
  r.forEach((i,k)=>{CT.textAlign='right';CT.fillStyle='#b8cbd8';CT.fillText(db.leads[i].id,left-4,top+(k+.67)*ch);c.forEach((j,m)=>{let p=pairMap.get(keyPair(i,j)),v=val(p);let t=clamp((v-min)/(max-min||1),0,1);CT.fillStyle=!p?'#344255':mode==='distance'?'rgb('+Math.round(222-150*t)+','+Math.round(92+115*t)+','+Math.round(105+80*t)+')':v===0?'#266269':'rgb('+Math.round(165+86*t)+','+Math.round(112-55*t)+','+Math.round(138-55*t)+')';CT.fillRect(left+m*cw,top+k*ch,cw-.65,ch-.65);let a=index.get($('tsLeadA').value),b=index.get($('tsLeadB').value);if(i===a&&j===b||i===b&&j===a){CT.strokeStyle='#fff';CT.lineWidth=1.2;CT.strokeRect(left+m*cw+.6,top+k*ch+.6,cw-1.5,ch-1.5)}})});
  function hit(e){let R=cv.getBoundingClientRect(),row=Math.floor((e.clientY-R.top-top)/ch),col=Math.floor((e.clientX-R.left-left)/cw);return row>=0&&row<r.length&&col>=0&&col<c.length?[r[row],c[col]]:null}
  cv.onpointermove=e=>{let q=hit(e);if(!q)return;let P=pairMap.get(keyPair(...q));$('tsHeatRead').textContent=db.leads[q[0]].id+' + '+db.leads[q[1]].id+' · '+(P?('nearest '+fmt(P.minDist)+' Å · hard pairs '+P.hardPairs+' · loop mappings '+P.loop.flagged):'same pose excluded')};
  cv.onclick=e=>{let q=hit(e);if(q&&q[0]!==q[1]){select(db.leads[q[0]].key,db.leads[q[1]].key);$('tsCanvas').scrollIntoView({block:'center',behavior:'smooth'})}};
  $('tsRankRows').innerHTML=unique.sort((u,v)=>u.minDist-v.minDist).slice(0,12).map(p=>'<tr><td><button data-ts-pair="'+p.i+','+p.j+'">'+esc(db.leads[p.i].id)+'</button></td><td>'+esc(db.leads[p.j].id)+'</td><td>'+fmt(p.minDist)+'</td><td>'+p.hardPairs+'</td><td>'+p.loop.flagged+' / '+p.loop.evaluated+'</td></tr>').join('');
  $('tsRankRows').querySelectorAll('button').forEach(btn=>btn.onclick=()=>{let [i,j]=btn.dataset.tsPair.split(',').map(Number);select(db.leads[i].key,db.leads[j].key)});
 }
 function renderArchive(){ $('tsArchiveRows').innerHTML=db.compatibility.map((x,i)=>{let ok=x.exactLabelJoin&&index.has(x.key1)&&index.has(x.key2);return '<tr><td>'+(ok?'<button data-ts-hist="'+i+'">'+esc(x.ligand_1+' + '+x.ligand_2)+'</button>':esc(x.ligand_1+' + '+x.ligand_2))+'<small class="tsMuted"> · '+esc(x.panel)+'</small></td><td>'+esc(x.both_clear)+' / '+esc(x.poses)+'</td><td>'+esc(x.both_clear_strain_under12)+' / '+esc(x.poses)+'</td><td>'+fmt(x.min_interligand_A)+'</td><td>'+esc(ok?'exact label joins; separate geometry':!x.exactLabelJoin?'unresolved stereochemical label':'one or both exact pose coordinates absent')+'</td></tr>'}).join('');
  $('tsArchiveRows').querySelectorAll('button').forEach(b=>b.onclick=()=>{let q=db.compatibility[Number(b.dataset.tsHist)];select(q.key1,q.key2);$('tsCanvas').scrollIntoView({block:'center',behavior:'smooth'})});
 }
 function drawFactor(){if(!db||!active)return;let a=leadA(),b=leadB(),activePair=[a?.key,b?.key].includes(db.factorial.keyA)&&[a?.key,b?.key].includes(db.factorial.keyB);
  $('tsFactorNotice').textContent=activePair?'Selected identities match the source RA608 + DE05 factorial. These values come from separate paired-relaxed configurations, not the independent single-pose overlay above.':'No matched factorial for the selected pair. The panel below remains the separate RA608 + DE05 comparator; do not attribute these values to '+(a?.id||'?')+' + '+(b?.id||'?')+'.';
  let proxy=$('tsProxy').value,rows=db.factorial.contrasts.filter(r=>r.proxy===proxy),unit=proxy.endsWith('_A2')?'Å²':'fraction';$('tsFactorGrid').innerHTML=rows.map(r=>{let vals=['empty','RA','DE','both'].map(k=>Number(r[k])),pred=vals[1]+vals[2]-vals[0],delta=vals[3]-pred,max=Math.max(.01,...vals,pred),labels=['Empty','RA608','DE05','Both','Additive'];return '<div class="tsFactorCard"><h3>Seed '+esc(r.seed)+' · '+esc(unit)+'</h3>'+[...vals,pred].map((v,i)=>'<div class="tsFactorBar"><span>'+labels[i]+'</span><div class="tsBarRail"><div class="tsBarFill '+(i===3?'alt':'')+'" style="width:'+100*clamp(v/max,0,1)+'%"></div></div><b>'+fmt(v,unit==='fraction'?4:2)+'</b></div>').join('')+'<div class="tsFactorDelta">Δ interaction = '+(delta>=0?'+':'')+fmt(delta,unit==='fraction'?4:2)+' '+unit+'</div><p class="source">Both − RA608 − DE05 + empty. Both minus DE05 = '+fmt(r.both_minus_DE,unit==='fraction'?4:2)+' '+unit+'.</p></div>'}).join('');$('tsFactorNote').textContent=db.factorial.experiment+' Positive interaction is not universally favorable; for exposed area, more exposure may be unfavorable. No clinical claim.';
 }
 return {init,stop(){active=false;if(db)play(false)},draw,choose:async(a,b)=>{await init();if(index.has(a)&&index.has(b))select(a,b)}};
}
