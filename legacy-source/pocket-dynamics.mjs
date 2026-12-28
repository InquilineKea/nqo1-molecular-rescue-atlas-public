/* Geometric pocket map on recovered heavy-atom snapshots. No simulation. */
const $=id=>document.getElementById(id),esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c])),f=(x,n=1)=>Number.isFinite(x)?x.toFixed(n):'—';
const palette=['#64b6ff','#62dcb1','#df99f1','#e7c178','#ff9bbc','#79d5dd','#a8b6f4','#faa56f'],colors={oxWT:'#6ad4e5',oxP:'#f18daa',redWT:'#72dc9e',redP:'#e8ba7f'},clip=(x,a,b)=>Math.max(a,Math.min(b,x));
const read=async f=>{let r=await fetch('data/'+f);if(!r.ok)throw Error('Missing '+f);return r.json()};
function prep(canvas){let w=canvas.clientWidth,h=canvas.clientHeight;if(w<4||h<4)return null;let d=Math.min(devicePixelRatio||1,1.5);canvas.width=Math.round(w*d);canvas.height=Math.round(h*d);let ctx=canvas.getContext('2d');ctx.setTransform(d,0,0,d,0,0);ctx.clearRect(0,0,w,h);return {ctx,w,h}}
function metric(a,b){return '<div class="pdMetric"><b>'+esc(a)+'</b><span>'+esc(b)+'</span></div>'}
export function makePocketDynamics(){
 let d=null,leads=null,G=null,groupResults=null,frame=0,probe='1.4',site=-1,raw=null,cache=new Map,loading=null,version=0,playing=false,tm=0,rot={x:.25,y:-.6,z:1},drag=null,resize=null,bound=false;
 const selectedSite=()=>d.sites[site],row=()=>groupResults?.frames[frame]?.probes[probe],isRec=()=> $('pdMode')?.value==='comparison',recRow=()=>d.recurrence[G.key.startsWith('ox')?'oxP':'redP'][probe],leadItem=()=>d.ligands.find(l=>l.key===$('pdLigand').value),lead=()=>leads.find(l=>l.key===$('pdLigand').value);
 function native(i){const j=(frame*G.nAtoms+i)*3, t=G.frames[frame].fit.t,r=G.frames[frame].fit.R,x=raw[j],y=raw[j+1],z=raw[j+2];return [x*r[0][0]+y*r[1][0]+z*r[2][0]+t[0],x*r[0][1]+y*r[1][1]+z*r[2][1]+t[1],x*r[0][2]+y*r[1][2]+z*r[2][2]+t[2]]}
 function voxel(i){let [nx,ny,nz]=d.grid.shape,[x0,y0,z0]=d.grid.origin_A,s=d.grid.spacing_A;return [x0+s*Math.floor(i/(ny*nz)),y0+s*Math.floor(i/nz)%ny,z0+s*(i%nz)]}
 function isInside(bits){return site<0||Boolean((bits>>>site)&1)}
 function play(v){playing=Boolean(v)&&!isRec();clearInterval(tm);if($('pdPlay'))$('pdPlay').textContent=playing?'Pause':'Play actual checkpoints';if(playing)tm=setInterval(()=>changeFrame((frame+1)%G.nFrames),900)}
 function changeFrame(v){frame=clip(Number(v),0,G.nFrames-1);$('pdFrame').value=frame;renderFrame()}
 async function chooseGroup(key){let ver=++version;play(false);$('pdTime').textContent='Loading exact frames…';let g=d.groups.find(x=>x.key===key)||d.groups[0], a=cache.get(g.key);if(!a){let r=await fetch('data/'+g.coordinateFile);a=new Float32Array(await r.arrayBuffer());if(a.length!==3*g.nAtoms*g.nFrames)throw Error('Bad recovered frame binary');cache.set(g.key,a)}if(ver!==version)return;G=g;raw=a;groupResults=d.results.find(x=>x.key===G.key);frame=0;$('pdFrame').max=G.nFrames-1;$('pdFrame').value=0;renderAll()}
 function renderAll(){renderFrame();renderChart();renderSummaries();renderConnections()}
 function renderFrame(){
   if(!G||!row())return;let r=row(),s=selectedSite(),m=site<0?{volume_A3:r.totalCandidateVolume_A3,sealed_A3:r.sealedVolume_A3,solventConnected_A3:r.totalCandidateVolume_A3-r.sealedVolume_A3,components:r.components.map(c=>c.id),largestFragment_A3:r.components[0]?.volume_A3??0,span_A:null}:r.siteMetrics[site],ft=G.frames[frame].fit,li=leadItem(),g=G.frames[frame];
   $('pdTime').textContent=G.label+' · '+g.time_ps+' ps · '+(frame+1)+'/'+G.nFrames;
   $('pdMetrics').innerHTML=[metric(m.volume_A3+' Å³','candidate probe-center volume'),metric(m.solventConnected_A3+' Å³','boundary-connected part'),metric(m.sealed_A3+' Å³','sealed part'),metric(m.components.length,'global components touched'),metric(m.largestFragment_A3+' Å³','largest local fragment'),metric(m.span_A?m.span_A.join(' × ')+' Å':'—','axis-aligned local span')].join('');
   $('pdSiteNote').textContent=s?s.name+' · '+s.method+' '+s.note+(s.siteMapReportedVolume_A3!=null?' Source reported SiteMap volume '+s.siteMapReportedVolume_A3+' Å³ (different method, not numerically interchangeable).':''):'All qualifying geometric candidate components across the full dimer; overlapping masks are not added.';
   $('pdFit').innerHTML='Native source: <a href="'+esc(g.source)+'" target="_blank" rel="noopener noreferrer">checkpoint '+esc(g.time_ps)+' ps</a> · '+ft.nCA+' identity-matched core Cα · '+f(ft.rmsd_A,3)+' Å fit RMSD · grid 1 Å.';
   if(li){let c=li.alignedClearance[G.key][frame];$('pdLigandNote').textContent=li.id+' · '+li.nHeavy+' heavy atoms · '+li.volume_A3_approx+' Å³ approximate ligand van der Waals footprint (different from probe-center volume) · minimum fixed-pose vdW surface gap '+f(c.minGap_A,2)+' Å · '+c.hardOverlapAtoms+' ligand atoms with ≥0.60 Å overlap against frame protein/FAD. Overlay only; not a bound-state simulation.'}
   else $('pdLigandNote').textContent='No ligand overlay. Select an exact saved ligand pose for size and fixed-coordinate steric context.';
   if(isRec()){$('pdHud').textContent='P-only pink / WT-only blue · protein backdrop: '+G.label+', '+g.time_ps+' ps · recurrence overlay from all six frames per group';$('pdPlay').disabled=true}
   else {$('pdHud').textContent='Native checkpoint '+g.time_ps+' ps · drag to rotate · scroll to zoom · exact saved geometry';$('pdPlay').disabled=false}
   renderRecurrence();renderConnections();draw();
 }
 function renderRecurrence(){let r=recRow();if(!r)return;let np=site<0?r.pOnly.length:r.regionPOne[site],nw=site<0?r.wOnly.length:r.regionWOne[site];$('pdRecurrence').innerHTML=metric(np+' Å³','P187S-only sampled points')+metric(nw+' Å³','WT-only sampled points')+(site>=0?metric(r.pPersistentByRegion[site]+' Å³','P187S candidate in all 6')+metric(r.wPersistentByRegion[site]+' Å³','WT candidate in all 6'):'')}
 function renderConnections(){let r=row();if(!r)return;if(site<0){$('pdConnections').innerHTML='<p class="source">Select a fixed region to inspect connected components touching neighboring masks.</p>';return}
  let cs=r.connections.filter(x=>x[0]===site||x[1]===site).sort((a,b)=>b[2]-a[2]);$('pdConnections').innerHTML=cs.length?cs.map(v=>{let j=v[0]===site?v[1]:v[0];return '<button data-pd-site="'+j+'">'+esc(d.sites[j].name)+'<span>'+v[2]+' shared component'+(v[2]===1?'':'s')+'</span></button>'}).join(''):'<p class="source">No qualifying shared-component connection for this region at the selected frame and probe.</p>';
  $('pdConnections').querySelectorAll('button').forEach(b=>b.onclick=()=>{site=Number(b.dataset.pdSite);$('pdSite').value=site;rot.z=1;renderAll()})
 }
 function renderSummaries(){
  if(!d)return;
  let records=d.results.map(g=>{let a=g.frames.map(x=>site<0?x.probes[probe].totalCandidateVolume_A3:x.probes[probe].siteMetrics[site].volume_A3),b=[...a].sort((x,y)=>x-y),med=(b[2]+b[3])/2;return [g.key,med,Math.min(...a),Math.max(...a),a.filter(x=>x>=5).length]});
  $('pdSummaryTable').innerHTML='<table><thead><tr><th>Actual condition</th><th>Median Å³</th><th>Min Å³</th><th>Max Å³</th><th>≥5 Å³ frames</th></tr></thead><tbody>'+records.map(q=>'<tr><td><b style="color:'+colors[q[0]]+'">'+esc(d.groups.find(g=>g.key===q[0]).label)+'</b></td><td>'+f(q[1])+'</td><td>'+q[2]+'</td><td>'+q[3]+'</td><td>'+q[4]+'/6</td></tr>').join('')+'</tbody></table>';
 }
 function renderChart(){
  if(!d)return;let c=prep($('pdChart'));if(!c)return;let {ctx,w,h}=c;
  let lines=d.results.map(g=>({key:g.key,pts:g.frames.map(x=>[x.time_ps,site<0?x.probes[probe].totalCandidateVolume_A3:x.probes[probe].siteMetrics[site].volume_A3])})),all=lines.flatMap(l=>l.pts), xmin=Math.min(...all.map(x=>x[0])),xmax=Math.max(...all.map(x=>x[0])),ymax=Math.max(5,...all.map(x=>x[1]))*1.13,p={l:57,r:16,t:25,b:38},x=t=>p.l+(w-p.l-p.r)*(t-xmin)/(xmax-xmin),y=v=>h-p.b-(h-p.t-p.b)*v/ymax;
  ctx.font='12px system-ui';ctx.strokeStyle='#294b60';ctx.fillStyle='#9fc1d0';ctx.textAlign='right';for(let i=0;i<=4;i++){let v=ymax*i/4,yy=y(v);ctx.beginPath();ctx.moveTo(p.l,yy);ctx.lineTo(w-p.r,yy);ctx.stroke();ctx.fillText(f(v,0),p.l-6,yy+4)}ctx.textAlign='center';for(let i=0;i<=4;i++){let t=xmin+(xmax-xmin)*i/4;ctx.fillText(f(t,0)+' ps',x(t),h-12)}
  for(let l of lines){ctx.strokeStyle=colors[l.key];ctx.lineWidth=2;ctx.beginPath();l.pts.forEach((v,i)=>{if(i)ctx.lineTo(x(v[0]),y(v[1]));else ctx.moveTo(x(v[0]),y(v[1]))});ctx.stroke();ctx.fillStyle=colors[l.key];for(let v of l.pts){ctx.beginPath();ctx.arc(x(v[0]),y(v[1]),4,0,6.283);ctx.fill()}}
  $('pdChartLegend').innerHTML=d.groups.map(g=>'<span><i style="background:'+colors[g.key]+'"></i>'+esc(g.label)+'</span>').join('');
 }
 function draw(){
  if(!raw||!G)return;let c=prep($('pdCanvas'));if(!c)return;let {ctx,w,h}=c,r=row(),s=selectedSite(),focus=$('pdFocus').value==='region'&&s,c0=focus?s.center_A:[0,0,0];
  let ca=G.caIndices.map(i=>native(i)),fad=G.fadIndices.map(i=>native(i));
  if(!focus){for(let p of ca)for(let j=0;j<3;j++)c0[j]+=p[j]/ca.length}
  let span=focus?15:38,scale=Math.min(w,h)*.45/span*rot.z,cy=Math.cos(rot.y),sy=Math.sin(rot.y),cx=Math.cos(rot.x),sx=Math.sin(rot.x);
  const proj=p=>{let [a,b,c]=p.map((v,i)=>v-c0[i]),u=a*cy+c*sy,z=c*cy-a*sy;return [w/2+u*scale,h/2+(b*cx-z*sx)*scale,z*cx+b*sx]};
  let pc=ca.map(proj),objects=[],near=p=>!focus||Math.hypot(p[0]-c0[0],p[1]-c0[1],p[2]-c0[2])<22;
  for(let [i,j] of G.caBonds){if(!near(ca[i])&&!near(ca[j]))continue;let a=pc[i],b=pc[j];objects.push({k:'line',z:(a[2]+b[2])/2,a,b,col:G.caKeys[i].startsWith('A:')?'#55dcca':'#a99dfa',width:clip(scale*.28,1.1,3),alpha:.49})}
  fad.forEach(p=>{if(!near(p))return;let a=proj(p);objects.push({k:'dot',a,z:a[2],col:'#ffcc79',rad:clip(scale*.25,1.5,4),alpha:.76})});
  const mode=$('pdVoxels').value;
  if(isRec()){
   let z=recRow();
   for(let [ia,bits,counts,col] of [[z.pOnly,z.pBits,z.pOnlyCount,'#fc8bb1'],[z.wOnly,z.wBits,z.wOnlyCount,'#7ad6fa']])for(let j=0;j<ia.length;j++){if(mode!=='all'&&!isInside(bits[j]))continue;let p=voxel(ia[j]);if(!near(p))continue;let a=proj(p);objects.push({k:'vox',a,z:a[2],col,rad:clip(scale*.38,1.3,8),alpha:.30+.60*counts[j]/6})}
  }else{
   let touched=new Set(site<0?[]:r.siteMetrics[site].components);
   for(let j=0;j<r.candidateVoxels.length;j++){
    let cp=r.componentIds[j],inMask=isInside(r.siteBits[j]);if(site>=0&&mode!=='all'&&(mode==='local'?!inMask:!touched.has(cp)))continue;
    let p=voxel(r.candidateVoxels[j]);if(!near(p))continue;let a=proj(p),sealed=Boolean(r.sealedFlags[j]);
    objects.push({k:'vox',a,z:a[2],col:sealed?'#ffce79':palette[(cp-1)%palette.length],rad:clip(scale*.37,1.4,7),alpha:inMask?.7:.23,sealed})
   }
  }
  let l=lead();if(l&&l.pose){let lp=l.pose.atoms.map(a=>proj(a.slice(0,3)));for(let b of l.pose.bonds||[]){let i=b[0],j=b[1];if(!lp[i]||!lp[j])continue;objects.push({k:'line',z:(lp[i][2]+lp[j][2])/2,a:lp[i],b:lp[j],col:'#ffbdad',width:clip(scale*.25,1.2,3),alpha:.95})}
   lp.forEach((a,i)=>objects.push({k:'dot',a,z:a[2],col:({N:'#79adff',O:'#ff8e85',S:'#ffda7a',P:'#dd93ee'})[l.pose.atoms[i][3]]||'#ffae9c',rad:clip(scale*.49,2.6,8),alpha:.96,lig:true}))}
  objects.sort((a,b)=>a.z-b.z);for(let q of objects){ctx.globalAlpha=q.alpha;ctx.lineCap='round';if(q.k==='line'){ctx.strokeStyle=q.col;ctx.lineWidth=q.width;ctx.beginPath();ctx.moveTo(q.a[0],q.a[1]);ctx.lineTo(q.b[0],q.b[1]);ctx.stroke()}else if(q.k==='vox'){ctx.fillStyle=q.col;ctx.beginPath();ctx.arc(q.a[0],q.a[1],q.rad,0,6.283);ctx.fill();if(q.sealed){ctx.strokeStyle='#ffeeaa';ctx.lineWidth=.7;ctx.stroke()}}else{if(q.lig){let g=ctx.createRadialGradient(q.a[0]-1,q.a[1]-1,0,q.a[0],q.a[1],q.rad);g.addColorStop(0,'#ffffff');g.addColorStop(.35,q.col);g.addColorStop(1,'#70404a');ctx.fillStyle=g}else ctx.fillStyle=q.col;ctx.beginPath();ctx.arc(q.a[0],q.a[1],q.rad,0,6.283);ctx.fill()}}ctx.globalAlpha=1;
  ctx.font='12px system-ui';ctx.fillStyle='#c0d8e2';ctx.fillText(f(5*scale,0)+' px ≈ 5 Å',18,25);ctx.strokeStyle='#a9c9d5';ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(18,33);ctx.lineTo(18+5*scale,33);ctx.stroke();
  if(s){let k=proj(s.center_A);ctx.strokeStyle='#e4ffec';ctx.setLineDash([4,4]);ctx.beginPath();ctx.arc(k[0],k[1],8,0,6.283);ctx.stroke();ctx.setLineDash([])}
 }
 async function init(){
   if(d&&G){renderAll();return}
   if(loading)return loading;loading=(async()=>{
    [d,leads]=await Promise.all([read('pocket-dynamics.json'),read('leads.json')]);
    $('pdSummary').textContent=d.groups.reduce((s,g)=>s+g.nFrames,0)+' genuine frames · '+d.sites.length+' fixed regions · '+d.method.probes_A.length+' probes · '+d.ligands.length+' exact pose overlays';
    $('pdGroup').innerHTML=d.groups.map(g=>'<option value="'+esc(g.key)+'">'+esc(g.label)+'</option>').join('');
    $('pdSite').innerHTML='<option value="-1">All candidate components</option>'+d.sites.map((s,i)=>'<option value="'+i+'">'+esc(s.name)+'</option>').join('');
    $('pdLigand').innerHTML='<option value="">No ligand</option>'+d.ligands.map(l=>'<option value="'+esc(l.key)+'">'+esc(l.id)+' · '+esc(l.family)+'</option>').join('');
    $('pdMethods').innerHTML=Object.entries(d.method).map(([k,v])=>'<p class="pdMethod"><b>'+esc(k)+': </b>'+esc(typeof v==='object'?JSON.stringify(v):v)+'</p>').join('');
    if(!bound){bound=true;$('pdGroup').onchange=e=>chooseGroup(e.target.value).catch(e=>{$('pdTime').textContent=e.message});$('pdProbe').onchange=e=>{probe=e.target.value;renderAll()};$('pdSite').onchange=e=>{site=Number(e.target.value);rot.z=1;renderAll()};$('pdMode').onchange=()=>{play(false);renderFrame()};$('pdFrame').oninput=e=>changeFrame(e.target.value);$('pdPlay').onclick=()=>play(!playing);$('pdPrev').onclick=()=>{play(false);changeFrame((frame+G.nFrames-1)%G.nFrames)};$('pdNext').onclick=()=>{play(false);changeFrame((frame+1)%G.nFrames)};$('pdReset').onclick=()=>{rot={x:.25,y:-.6,z:1};draw()};$('pdVoxels').onchange=draw;$('pdFocus').onchange=()=>{rot.z=1;draw()};$('pdLigand').onchange=renderFrame;
      let c=$('pdCanvas');c.addEventListener('pointerdown',e=>{drag={x:e.clientX,y:e.clientY};c.setPointerCapture(e.pointerId)});c.addEventListener('pointermove',e=>{if(!drag)return;rot.y+=(e.clientX-drag.x)*.009;rot.x+=(e.clientY-drag.y)*.009;drag={x:e.clientX,y:e.clientY};draw()});c.addEventListener('pointerup',()=>drag=null);c.addEventListener('pointercancel',()=>drag=null);c.addEventListener('wheel',e=>{e.preventDefault();rot.z=clip(rot.z*Math.exp(-e.deltaY*.001),.35,4);draw()},{passive:false});resize=new ResizeObserver(()=>{if(document.getElementById('pocketdynamics')?.hidden)return;draw();renderChart()});resize.observe(c);resize.observe($('pdChart'))}
    site=d.sites.findIndex(s=>s.id==='pose-RA608');$('pdSite').value=site;let l=d.ligands.find(l=>l.id==='RA608');if(l)$('pdLigand').value=l.key;$('pdGroup').value='oxP';await chooseGroup('oxP')
   })().catch(e=>{$('pdTime').textContent='Pocket map unavailable: '+e.message;loading=null;throw e});return loading
 }
 return {init,stop(){play(false)},draw,chooseSite(id){if(!d)return;site=d.sites.findIndex(s=>s.id===id);$('pdSite').value=site;renderAll()}}
}
