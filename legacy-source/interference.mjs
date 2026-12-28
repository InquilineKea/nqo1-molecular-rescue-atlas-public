/* The coordinates remain in exact native archive frame; only camera/overlay opacity animates. */
const $=id=>document.getElementById(id);
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=v=>Number.isFinite(v)?v.toFixed(2):'—';
const dist=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
const center=a=>a.length?[0,1,2].map(i=>a.reduce((s,p)=>s+p[i],0)/a.length):[0,0,0];
const clip=(x,a,b)=>Math.max(a,Math.min(b,x));
const COL={lead:'#f39bc8',fad:'#ffc56b',sub:'#68e5d1',loop:'#7593b8',native:'#8d9eae',clash:'#ff5a7b',soft:'#f2bc72'};
const ELC={O:'#ff8e8a',N:'#82abff',S:'#f8dc80',P:'#fea76b',F:'#a2e2a0',CL:'#a2e2a0',BR:'#ce9477'};
const label=(a,kind)=>kind==='loop'?a[4]+':'+a[5]+' '+a[6]+' '+a[7]:a[4]||kind;
const item=(x,title)=>'<div class="ifxMetric"><b>'+esc(x)+'</b><span>'+esc(title)+'</span></div>';
export function makeInterference({jumpLead}={}){
 let db=null,leads=null,lead=null,frame=null,stats=null,selected=-1,selectedTarget='substrate',playing=false,cycling=false,cycleTimer=0,raf=0,alpha=1,yaw=.77,pitch=-.25,zoom=1,last=0,paint=0,drag=null;
 async function init(){
  if(db){draw();return}
  [db,leads]=await Promise.all(['data/interference.json','data/leads.json'].map(p=>fetch(p).then(r=>{if(!r.ok)throw Error(p);return r.json()})));
  const posed=leads.filter(x=>db.leads[x.key]);$('ifxLead').innerHTML=posed.map(x=>'<option value="'+esc(x.key)+'">'+esc(x.id)+' · '+esc(x.pose.site||'archived pose')+'</option>').join('');
  $('ifxLead').value=posed.find(x=>x.id==='RA608')?.key||posed[0].key;
  $('ifxFrame').innerHTML=db.frames.map(x=>'<option value="'+x.id+'">'+esc(x.label+' · '+x.orientation+' ('+Object.entries(x.mapping).map(q=>q.join('→')).join(', ')+')')+'</option>').join('');
  $('ifxFrame').value='1DXO-AC-direct';
  $('ifxCoverage').textContent=db.method.poseCoverage+' exact mapped poses / '+db.method.allLeads+' catalogued leads · '+db.frames.length+' rigid overlays each · '+db.frames.length*db.method.poseCoverage+' total comparisons';
  $('ifxLead').onchange=()=>{selected=-1;load();};$('ifxFrame').onchange=()=>{alpha=1;load();};
  for(let id of ['ifxFocus','ifxProtein','ifxLoop','ifxLines','ifxVdw','ifxSub'])$(id).onchange=()=>{zoom=1;draw()};
  $('ifxTarget').onchange=()=>{selectedTarget=$('ifxTarget').value;draw();renderAtom()};
  $('ifxAtom').onchange=e=>{selected=Number(e.target.value);draw();renderAtom()};
  $('ifxReset').onclick=()=>{yaw=.77;pitch=-.25;zoom=1;draw()};
  $('ifxPlay').onclick=()=>setPlay(!playing);
  $('ifxCycle').onclick=()=>setCycle(!cycling);
  $('ifxOpacity').oninput=e=>{setPlay(false);alpha=Number(e.target.value);draw()};
  $('ifxOpenLead').onclick=()=>jumpLead?.(lead.key);
  $('ifxMethod').textContent=db.method.reference+' '+db.method.overlap+' '+db.method.hydrogen+' '+db.method.loop;
  for(let id of ['ifxNativeCanvas','ifxPublicCanvas']){
   let c=$(id);new ResizeObserver(draw).observe(c);c.addEventListener('pointerdown',e=>{drag={id,x:e.clientX,y:e.clientY,d:0};c.setPointerCapture(e.pointerId)});
   c.addEventListener('pointermove',e=>{if(drag?.id!==id)return;let dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.x=e.clientX;drag.y=e.clientY;drag.d+=Math.abs(dx)+Math.abs(dy);yaw+=dx*.012;pitch=clip(pitch+dy*.012,-1.5,1.5);draw()});
   c.addEventListener('pointerup',e=>{if(drag?.id===id&&drag.d<5){let r=c.getBoundingClientRect(),hit=(c.ifxHits||[]).slice().reverse().find(h=>Math.hypot(h.x-(e.clientX-r.left),h.y-(e.clientY-r.top))<Math.max(h.radius,8));if(hit){selected=hit.i;$('ifxAtom').value=selected;draw();renderAtom()}}drag=null});
   c.addEventListener('pointercancel',()=>drag=null);c.addEventListener('wheel',e=>{e.preventDefault();zoom=clip(zoom*Math.exp(-e.deltaY*.001),.35,6);draw()},{passive:false});
   c.tabIndex=0;c.addEventListener('keydown',e=>{if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','-'].includes(e.key))return;e.preventDefault();if(e.key==='ArrowLeft')yaw-=.15;if(e.key==='ArrowRight')yaw+=.15;if(e.key==='ArrowUp')pitch-=.15;if(e.key==='ArrowDown')pitch+=.15;if(e.key==='+')zoom*=1.1;if(e.key==='-')zoom/=1.1;draw()});
  }
  load();
 }
 function load(){
  lead=leads.find(x=>x.key===$('ifxLead').value);frame=db.frames.find(x=>x.id===$('ifxFrame').value);stats=db.leads[lead.key].frames[frame.id];
  let native=db.leads[lead.key];$('ifxNativeName').textContent='Archive P187S · '+lead.id;
  $('ifxPublicName').textContent=frame.label+' · '+frame.orientation;
  $('ifxSource').href=frame.source;$('ifxSource').textContent='Public reference '+frame.pdb;
  $('ifxPoseSource').textContent='Exact archived lead graph/pose '+lead.key+' · '+native.source+' · '+native.label+' · '+native.atomCount+' heavy atoms';
  $('ifxFit').textContent=frame.fitCount+' identity-matched core Cα · '+fmt(frame.fitRMSD)+' Å RMSD · '+Object.entries(frame.mapping).map(x=>x.join('→')).join(', ')+' · exact rigid transformation';
  $('ifxStats').innerHTML=item(fmt(native.archiveFad.minDistance)+' Å','Archive FAD min distance')+item(fmt(stats.fad.minDistance)+' Å','Public FAD min distance')+item(stats.fad.hardOverlapLeadAtoms,'Lead atoms with FAD hard overlap')+item(stats.substrate?fmt(stats.substrate.minDistance)+' Å':'Unoccupied','Substrate coordinate min distance')+item(stats.substrate?stats.substrate.hardOverlapLeadAtoms:'—','Lead atoms with substrate hard overlap')+item(fmt(frame.loopRMSD)+' Å','Entrance-loop Cα RMS displacement')+item(stats.loop.hardOverlapLeadAtoms,'Lead atoms with loop hard overlap');
  let target=$('ifxSub');target.innerHTML='<option value="all">All deposited substrate geometries</option>'+frame.substrateConformers.map((q,i)=>'<option value="'+i+'">'+esc(frame.target+' chain '+q.chain+(q.altloc!=='.'?' alt '+q.altloc:'')+' · occupancy '+q.occupancy)+'</option>').join('');
  $('ifxAtom').innerHTML='<option value="-1">Inspect worst pairs / all atoms</option>'+lead.pose.atoms.map((a,i)=>'<option value="'+i+'">Atom '+(i+1)+' · '+esc(a[3])+'</option>').join('');if(selected>=lead.pose.atoms.length)selected=-1;$('ifxAtom').value=selected;
  $('ifxConformerRows').innerHTML=stats.substrateConformers.length?stats.substrateConformers.map(q=>'<tr><td>'+esc(frame.target+' '+q.chain+' → '+q.mappedChain)+'</td><td>'+esc(q.altloc)+'</td><td>'+fmt(q.occupancy)+'</td><td>'+fmt(q.minDistance)+' Å</td><td>'+q.hardOverlapLeadAtoms+'</td><td>'+q.hardOverlapPairs+'</td></tr>').join(''):'<tr><td colspan="6">No deposited substrate in this coordinate model. This is missing geometry, not demonstrated catalytic clearance.</td></tr>';
  const frows=db.frames.map(f=>{let m=native.frames[f.id];return '<tr><td><button type="button" data-ifx-frame="'+f.id+'">'+esc(f.pdb+' '+f.label.split('·').slice(-1)[0].trim()+' · '+f.orientation)+'</button></td><td>'+fmt(f.fitRMSD)+'</td><td>'+m.fad.hardOverlapLeadAtoms+'</td><td>'+ (m.substrate?m.substrate.hardOverlapLeadAtoms:'—')+'</td><td>'+(m.substrate?fmt(m.substrate.minDistance):'—')+'</td><td>'+m.loop.hardOverlapLeadAtoms+'</td></tr>'});
  $('ifxFrameRows').innerHTML=frows.join('');$('ifxFrameRows').querySelectorAll('button').forEach(b=>b.onclick=()=>{$('ifxFrame').value=b.dataset.ifxFrame;load();});
  renderAtom();draw();
 }
 function renderAtom(){
  let target=selectedTarget,m=stats[target],ats=target==='substrate'?frame.substrate:target==='fad'?frame.fad:frame.loop;
  if(!m){$('ifxAtomRows').innerHTML='<tr><td colspan="5">No deposited substrate coordinates in selected frame.</td></tr>';$('ifxAtomInfo').textContent='No target geometry available; choose FAD or entrance loop.';return}
  let p=lead.pose.atoms;let rows=m.nearest.map((n,i)=>({i,near:n[0],d:n[1],worst:n[2],o:n[3]}));
  rows.sort((a,b)=>b.o-a.o);
  if(selected>=0){let n=rows.find(a=>a.i===selected);$('ifxAtomInfo').textContent='Lead atom '+(selected+1)+' ('+p[selected][3]+') · nearest '+label(ats[n.near],target)+' '+fmt(n.d)+' Å · largest vdW overlap '+fmt(n.o)+' Å with '+label(ats[n.worst],target)}else $('ifxAtomInfo').textContent='All '+rows.length+' exact pose atoms; sorted by largest van der Waals overlap. Click any atom to inspect its geometry in both views.';
  $('ifxAtomRows').innerHTML=rows.map(q=>'<tr class="'+(q.i===selected?'ifxSel':'')+'"><td><button data-ifx-atom="'+q.i+'">'+(q.i+1)+' · '+esc(p[q.i][3])+'</button></td><td>'+esc(label(ats[q.near],target))+'</td><td>'+fmt(q.d)+'</td><td>'+esc(label(ats[q.worst],target))+'</td><td class="'+(q.o>=.6?'ifxBad':q.o>=.25?'ifxWarn':'')+'">'+fmt(q.o)+'</td></tr>').join('');
  $('ifxAtomRows').querySelectorAll('button').forEach(b=>b.onclick=()=>{selected=Number(b.dataset.ifxAtom);$('ifxAtom').value=selected;draw();renderAtom()});
 }
 function setPlay(p){playing=p;$('ifxPlay').textContent=p?'Pause overlay fade':'Animate overlay fade';if(p&&!raf){last=0;raf=requestAnimationFrame(tick)}else if(!p&&raf){cancelAnimationFrame(raf);raf=0}}
 function tick(t){if(!playing){raf=0;return}raf=requestAnimationFrame(tick);if(last&&t-last<32)return;last=t;alpha=.16+.84*(.5+.5*Math.sin(t/950));$('ifxOpacity').value=alpha;draw()}
 function setCycle(p){cycling=p;$('ifxCycle').textContent=p?'Stop state cycle':'Cycle crystal states';if(cycleTimer)clearInterval(cycleTimer);if(p)cycleTimer=setInterval(()=>{let seq=db.frames.filter(f=>f.orientation===frame.orientation);let i=seq.findIndex(x=>x.id===frame.id);$('ifxFrame').value=seq[(i+1)%seq.length].id;load()},3000)}
 function render(canvas,pub,focus,scale){
  let w=canvas.clientWidth,h=canvas.clientHeight;if(!w||!h)return;let dpr=Math.min(devicePixelRatio||1,1.5);if(canvas.width!==Math.round(w*dpr)||canvas.height!==Math.round(h*dpr)){canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr)}
  let ctx=canvas.getContext('2d');ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,w,h);let sy=Math.sin(yaw),cy=Math.cos(yaw),sx=Math.sin(pitch),cx=Math.cos(pitch),o=[],hits=[],s=Math.min(w,h)*.43/scale*zoom;
  const proj=a=>{let x=a[0]-focus[0],y=a[1]-focus[1],z=a[2]-focus[2],u=x*cy+z*sy,v=-x*sy+z*cy;return [w/2+u*s,h/2-(y*cx-v*sx)*s,y*sx+v*cx]};
  function atom(a,col,r,op=1,idx=null){let p=proj(a);r=clip(r*s,2,32);if(p[0]<-r||p[0]>w+r||p[1]<-r||p[1]>h+r)return;o.push({kind:'atom',p,z:p[2],col,r,op,idx})}
  function bond(a,b,col,rad=.15,op=1){let p=proj(a),q=proj(b);o.push({kind:'line',p,q,z:(p[2]+q[2])/2,col,r:Math.max(1.2,rad*s),op})}
  let pose=lead.pose.atoms,ca=pub?frame.ca:db.native.ca,loop=pub?frame.loop:db.native.loop;
  if($('ifxProtein').checked){let prev=null;for(let a of ca){if(prev&&a[4]===prev[4]&&a[5]===prev[5]+1&&dist(a,prev)<5.5)bond(a,prev,a[4]==='A'?'#406d85':'#635e88',.22,.44);prev=a}}
  if($('ifxLoop').checked){for(let a of loop)if(dist(a,focus)<scale*1.4)atom(a,ELC[a[3]]||COL.loop,.26,.38)}
  function molecule(a,b,kind,col,op=1){
   let size=$('ifxVdw').checked?1.35:.34;
   for(let q of b){let p=a[q[0]],t=a[q[1]];if(p&&t){let m=p.slice(0,3).map((v,i)=>(v+t[i])/2);bond(p,m,ELC[p[3]]||col,.13,op);bond(m,t,ELC[t[3]]||col,.13,op)}}
   a.forEach((p,i)=>atom(p,kind==='lead'&&i===selected?'#fff5df':ELC[p[3]]||col,kind==='lead'&&i===selected?.56:size,op,kind==='lead'?i:null))
  }
  molecule(pub?frame.fad:db.native.fad,pub?frame.fadBonds:db.native.fadBonds,'fad',COL.fad,pub?alpha:1);
  if(pub){let choice=$('ifxSub').value,sub=frame.substrate,bonds=frame.substrateBonds;if(choice!=='all'){let a=stats.substrateConformers[Number(choice)];if(a){sub=sub.slice(a.offset,a.offset+a.atomCount);bonds=bonds.filter(b=>b[0]>=a.offset&&b[1]<a.offset+a.atomCount).map(b=>b.map(i=>i-a.offset))}}molecule(sub,bonds,'sub',COL.sub,alpha)}
  molecule(pose,lead.pose.bonds,'lead',COL.lead,1);
  o.sort((a,b)=>a.z-b.z);
  for(let d of o){ctx.globalAlpha=d.op;if(d.kind==='line'){ctx.strokeStyle='#101b27';ctx.lineWidth=d.r+1.5;ctx.lineCap='round';ctx.beginPath();ctx.moveTo(d.p[0],d.p[1]);ctx.lineTo(d.q[0],d.q[1]);ctx.stroke();ctx.strokeStyle=d.col;ctx.lineWidth=d.r;ctx.stroke()}else{let [x,y]=d.p,g=ctx.createRadialGradient(x-d.r*.27,y-d.r*.3,0,x,y,d.r);g.addColorStop(0,'#f4f8ff');g.addColorStop(.2,d.col);g.addColorStop(1,'#122638');ctx.fillStyle=g;ctx.beginPath();ctx.arc(x,y,d.r,0,2*Math.PI);ctx.fill();if(d.idx!==null)hits.push({i:d.idx,x,y,radius:d.r})}}
  ctx.globalAlpha=1;canvas.ifxHits=hits;
  function overlayLine(a,b,col,text=null,arrow=false){let p=proj(a),q=proj(b);ctx.strokeStyle=col;ctx.globalAlpha=.88;ctx.lineWidth=arrow?1.2:2;ctx.setLineDash(arrow?[3,3]:[4,3]);ctx.beginPath();ctx.moveTo(p[0],p[1]);ctx.lineTo(q[0],q[1]);ctx.stroke();ctx.setLineDash([]);if(arrow){let theta=Math.atan2(q[1]-p[1],q[0]-p[0]);ctx.beginPath();ctx.moveTo(q[0],q[1]);ctx.lineTo(q[0]-7*Math.cos(theta-.5),q[1]-7*Math.sin(theta-.5));ctx.moveTo(q[0],q[1]);ctx.lineTo(q[0]-7*Math.cos(theta+.5),q[1]-7*Math.sin(theta+.5));ctx.stroke()}else{for(let pt of [p,q]){ctx.beginPath();ctx.arc(pt[0],pt[1],5,0,2*Math.PI);ctx.stroke()}}if(text){let x=(p[0]+q[0])/2,y=(p[1]+q[1])/2;ctx.font='10px system-ui';ctx.fillStyle='#071421e4';ctx.fillRect(x-30,y-11,60,16);ctx.fillStyle=col;ctx.textAlign='center';ctx.fillText(text,x,y)}ctx.globalAlpha=1}
  let native=db.leads[lead.key],target=selectedTarget,m=pub?stats[target]:target==='fad'?native.archiveFad:target==='loop'?native.archiveLoop:null,a=pub?(target==='substrate'?frame.substrate:target==='fad'?frame.fad:frame.loop):(target==='fad'?db.native.fad:db.native.loop);
  if($('ifxLines').checked&&m){if(selected>=0){let n=m.nearest[selected];overlayLine(pose[selected],a[n[2]],n[3]>=.6?COL.clash:n[3]>=.25?COL.soft:'#9de5d7',fmt(n[3])+' Å overlap')}else{for(let [i,j,d,v] of m.clashes.slice(0,10))overlayLine(pose[i],a[j],COL.clash,null)}}
  if(pub&&$('ifxLoop').checked)for(let ar of frame.loopArrows.filter(a=>a.delta>.2))overlayLine(ar.native,ar.public,'#8bb8ef',null,true);
  if(selected>=0){let p=proj(pose[selected]);ctx.beginPath();ctx.arc(p[0],p[1],10,0,Math.PI*2);ctx.strokeStyle='#fff';ctx.lineWidth=1.8;ctx.stroke();ctx.fillStyle='#fff';ctx.textAlign='left';ctx.font='bold 11px system-ui';ctx.fillText('Lead '+(selected+1),p[0]+10,p[1]-10)}
  let len=s*5;ctx.strokeStyle='#a9c6dc';ctx.lineWidth=1.5;ctx.beginPath();ctx.moveTo(14,h-19);ctx.lineTo(14+len,h-19);ctx.stroke();ctx.fillStyle='#c9dbe6';ctx.font='11px system-ui';ctx.textAlign='left';ctx.fillText('5 Å',14,h-24);
  if(pub){ctx.textAlign='right';ctx.fillStyle='#a8d5d0';ctx.fillText('Public overlay '+Math.round(alpha*100)+'% · static geometry',w-10,h-13)}
  canvas.dataset.paint=++paint;
 }
 function draw(){if(!lead||!frame||!$('ifxPublicCanvas').clientWidth)return;let p=lead.pose.atoms,focusChoice=$('ifxFocus').value,pts=focusChoice==='lead'?p:focusChoice==='substrate'?frame.substrate:focusChoice==='dimer'?db.native.ca:focusChoice==='loop'?frame.loop:[...p,...frame.fad,...frame.substrate];if(!pts.length)pts=p;let focus=center(pts),rad=Math.max(6,...pts.map(a=>dist(a,focus)))*1.12;render($('ifxNativeCanvas'),false,focus,rad);render($('ifxPublicCanvas'),true,focus,rad)}
 return {init,stop(){setPlay(false);setCycle(false)},resume(){draw()},async choose(key){await init();if(db.leads[key]){$('ifxLead').value=key;selected=-1;load()}},draw}
}
