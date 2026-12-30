import {createStructureViewport} from './workbench-renderer.mjs';
import {createSoftwareViewport} from './workbench-software.mjs';
import {nativeScene,staticScene,frameContacts,nearestContacts,targetOf,contactStats,fixedPairTrace,center,distance,dashLine,key} from './atomic-contact-core.mjs';
const $=id=>document.getElementById(id),esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c])),fmt=(x,n=2)=>Number.isFinite(x)?x.toFixed(n):'—';
const get=async(path,bin=false)=>{const r=await fetch('data/'+path);if(!r.ok)throw Error('Missing '+path+' ('+r.status+')');return bin?r.arrayBuffer():r.json()};
let manifest,ccd,leads,base,reference,view,software=false,mode='md',repCache=null,scenes=[],series,site='C',region=true,frame=0,selected=null,colors={},currentScene,playing=false,loading=false,recording=false,spinning=false,timer=null,generation=0,renderGeneration=0,renderQueue=Promise.resolve(),nativeMeta=null,activeLead=null;
const label=a=>a.redox.toUpperCase()+' · '+a.genotype.replace('_5EA2','').replace('_holo','').replaceAll('_',' + ')+' · seed '+a.seed;
const name=(a,j)=>a[4]||a[3]+(j+1);
function fail(e){console.error(e);$('engine').textContent='Viewer error: '+e.message;$('engine').classList.add('ac-error')}
function inform(t){$('engine').textContent=t;$('engine').classList.remove('ac-error')}
const pause=ms=>new Promise(r=>setTimeout(r,ms));
function stop(){playing=false;clearTimeout(timer);$('play').textContent='▶ Play archive'}
function spin(on){spinning=!!on;view?.stage?.setSpin?.(spinning);$('orbit').textContent=spinning?'Stop orbit':'Orbit camera'}
async function init(force=false){
 try{view?.dispose()}catch{};$('viewport').replaceChildren();software=force;
 try{
  const opts={quality:$('quality').value,lighting:'cinematic',background:'#020507',onPick:p=>{const who=p.kind==='protein'?p.key+' '+p.resName+' '+p.atomName:(p.ligand||p.resName||'Ligand')+' '+p.atomName;$('picked').textContent=who+' · '+(p.position||[]).map(x=>fmt(x)).join(', ')+' Å';if(p.kind==='protein'&&series?.by[frame]?.has(p.key)){stop();lock(p.key);draw()}} ,onStatus:inform,onContextLost:()=>{if(!software){stop();init(true).then(()=>draw(true)).catch(fail)}}};
  view=force?await createSoftwareViewport($('viewport'),opts):await createStructureViewport($('viewport'),opts);
  view.setColorMode('custom');view.setRepresentation('cartoon');view.setCartoonStyle?.({opacity:+$('ribbonOpacity').value/100,width:+$('ribbonWidth').value/100});view.setLabels?.(false);
  $('orbit').disabled=!view.stage?.setSpin;$('quality').disabled=software;$('sideStyle').disabled=software;
  $('record').disabled=typeof MediaRecorder==='undefined'||!document.querySelector('#viewport canvas')?.captureStream;
 }catch(e){if(force)throw e;await init(true)}
}
function displayMode(){
 $('record').disabled=typeof MediaRecorder==='undefined'||!document.querySelector('#viewport canvas')?.captureStream||(software&&mode==='pose');
 $('mdMode').setAttribute('aria-pressed',mode==='md');$('poseMode').setAttribute('aria-pressed',mode==='pose');
 for(const k of ['repLabel','siteLabel','regionLabel','timeline'])$(k).hidden=mode!=='md';
 $('leadLabel').hidden=mode==='md';
 $('kind').textContent=mode==='md'?'NATIVE ARCHIVED MD · EXPLORATORY':'ARCHIVED COMPUTATIONAL POSE · STATIC';
 $('contactHelp').textContent=mode==='md'?'Click a row to lock the exact nearest atom pair at this frame. It then follows those same atom identities across saved times, while the cyan trace follows the nearest pair of that residue.':'Click a row to inspect the exact closest atom pair on this single archived pose. No time series or occupancy inference is available.';
}
async function load(){
 const tok=++generation;stop();spin(false);loading=true;selected=null;frame=0;displayMode();if(mode==='pose'&&+$('ribbonOpacity').value===90){$('ribbonOpacity').value=65;view.setCartoonStyle?.({opacity:.65,width:+$('ribbonWidth').value/100})}inform('Loading verified archive or native pose…');
 try{
  if(mode==='md'){
   const k=$('rep').value;if(!repCache||repCache.key!==k){
    const meta=await get('full-replicas/'+k+'.json');const raw=new Float32Array(await get('full-replicas/'+meta.coordinates.split('/').at(-1),true));
    if(tok!==generation)return;
    if(meta.key!==k||meta.productionFrames!==40||meta.frames.some((f,j)=>f.time_ps!==155+5*j||f.nativeComparisonMaxError_A!==0))throw Error('Archive identity or timestamps do not match manifest');
    repCache={key:k,meta,scenes:Array.from({length:meta.productionFrames},(_,i)=>nativeScene(meta,raw,i,ccd))};
   }
   nativeMeta=repCache.meta;activeLead=null;scenes=repCache.scenes;site=$('site').value;region=$('region').value==='ring';$('frame').max=String(scenes.length-1);
   $('scope').textContent=label(nativeMeta.archive)+' · 40 saved frames · 155–350 ps production coordinates · no interpolation.';
  }else{
   activeLead=leads.find(l=>l.key===$('lead').value);nativeMeta=null;scenes=[staticScene(base,reference,activeLead)];site='lead';region=false;
   $('scope').textContent=activeLead.pose.source+' · archived '+(activeLead.pose.site||'unassigned')+' site · camera orbit only, not MD.';
  }
  if(tok!==generation)return;
  colors=Object.fromEntries(scenes[0].atoms.map(a=>[key(a),a[4]==='A'?'#e3d650':'#73d35b']));
  series=frameContacts(scenes,site,region);const nearest=series.rows[0][0];if(nearest)selected={key:nearest.key,pi:nearest.pi,li:nearest.li};
  renderHeat();await draw(true);if(tok!==generation)return;loading=false;
 }catch(e){if(tok===generation){loading=false;fail(e)}}
}
function currentRows(){const cutoff=+$('cutoff').value;return series.rows[frame].map(row=>({...row,stat:contactStats(series,row.key,cutoff)})).filter(r=>r.stat.inside>0||r.key===selected?.key)}
function lock(k){const r=series?.by[frame].get(k);if(r)selected={key:k,pi:r.pi,li:r.li}}
function targetNow(){return targetOf(scenes[frame],site,region)}
const vdw={C:1.70,N:1.55,O:1.52,S:1.80,P:1.80,F:1.47,CL:1.75,BR:1.85,I:1.98};
function closestOverlap(s,r){const a=s.atoms[r.pi],b=targetOf(s,site,region).ligand.atoms[r.li],x=vdw[String(a[3]).toUpperCase()],y=vdw[String(b[3]).toUpperCase()];return x&&y?x+y-r.d:null}
function fmtPair(s,r){const {ligand}=targetOf(s,site,region);return name(ligand.atoms[r.li],r.li)+' ↔ '+s.atoms[r.pi][7]}
function ensureChoice(){if(!selected){const r=series.rows[frame][0];if(r)lock(r.key)}}
function overlays(){
 const s=scenes[frame],cut=+$('cutoff').value,{ligand}=targetNow(),out=[];
 if(!$('lines').checked)return out;
 const rows=visibleRows().filter(r=>r.key!==selected?.key).slice(0,12);
 for(const r of rows){let a=s.atoms[r.pi],b=ligand.atoms[r.li];out.push(...dashLine(a,b,catColors[category(s,r)],r.key+' '+fmt(r.d)+' Å',.035))}
 if(selected){let a=s.atoms[selected.pi],b=ligand.atoms[selected.li],d=distance(a,b);out.push(...dashLine(a,b,'#ffe281',selected.key+' '+fmt(d)+' Å',.065));const p=[0,1,2].map(i=>(a[i]+b[i])/2);out.push({kind:'text',position:p, label:fmt(d)+' Å',size:.6,color:'#ffe281'});}
 return out;
}
function updatePocket(){if(!series||!view)return;const keys=[...new Set([...visibleRows().map(r=>r.key),...(selected?[selected.key]:[])])];view.setPocketResidues?.(keys,$('sideStyle').value)}

// Live inspector derived from the same current coordinate arrays, never predicted labels.
let comparisonCache=null;
function category(s,r){
 const target=targetOf(s,site,region).ligand;
 const a=String(s.atoms[r.pi][3]).toUpperCase(),b=String(target.atoms[r.li][3]).toUpperCase();
 return closestOverlap(s,r)>.6?'overlap':r.polar?'polar':a==='C'&&b==='C'?'nonpolar':'other';
}
const catColors={overlap:'#ef8b81',polar:'#7ce0e5',nonpolar:'#b5d977',other:'#a4aebe'};
const catTitles={overlap:'Possible steric overlap',polar:'Polar heavy-atom proximity',nonpolar:'Carbon–carbon proximity',other:'Other heavy-atom proximity'};
function visibleRows(){
 const s=scenes[frame],chain=$('chainFilter').value,cl=$('classFilter').value,cut=+$('cutoff').value;
 return series.rows[frame].filter(r=>r.d<=cut&&(chain==='all'||r.key.startsWith(chain+':'))&&(cl==='all'||category(s,r)===cl));
}
function renderInspector(){
 const s=scenes[frame],t=targetNow().ligand,cut=+$('cutoff').value,near=series.rows[frame].filter(r=>r.d<=cut),rows=visibleRows();
 $('chainFootprint').innerHTML=['A','B'].map((ch,i)=>'<button data-ch="'+ch+'" aria-pressed="'+($('chainFilter').value===ch)+'"><i style="background:'+['#e3d650','#73d35b'][i]+'"></i><strong>Chain '+ch+'</strong><b>'+near.filter(r=>r.key.startsWith(ch+':')).length+'</b><small>residues ≤ '+fmt(cut,2)+' Å</small></button>').join('');
 $('chainFootprint').querySelectorAll('button').forEach(b=>b.onclick=()=>{$('chainFilter').value=$('chainFilter').value===b.dataset.ch?'all':b.dataset.ch;draw()});
 const rs=rows.slice(0,12),cx=170,cy=172,rad=115;
 let html='<circle cx="170" cy="172" r="67" fill="#142e3c" stroke="#76bcbb" stroke-dasharray="3 4"/><circle cx="170" cy="172" r="39" fill="#203d4b" stroke="#7ac9c3"/><text x="170" y="167" text-anchor="middle" font-size="12" fill="#fff">'+esc(t.name)+'</text><text x="170" y="184" text-anchor="middle" font-size="10" fill="#c6dde0">target</text>';
 rs.forEach((r,i)=>{const theta=2*Math.PI*i/rs.length-Math.PI/2,x=cx+rad*Math.cos(theta),y=cy+rad*Math.sin(theta),cat=category(s,r),color=catColors[cat],sel=r.key===selected?.key;
 const xp=cx+70*Math.cos(theta),yp=cy+70*Math.sin(theta);
 html+='<g tabindex="0" role="button" aria-label="'+esc(r.key+' '+r.res+' '+fmt(r.d)+' Å')+'" data-r="'+esc(r.key)+'"><title>'+esc(fmtPair(s,r)+' · '+catTitles[cat])+'</title><line x1="'+xp+'" y1="'+yp+'" x2="'+x+'" y2="'+y+'" stroke="'+(sel?'#ffe281':color)+'" stroke-width="'+(sel?3:1.4)+'" stroke-dasharray="4 3"/><rect x="'+(x-31)+'" y="'+(y-15)+'" width="62" height="30" rx="8" fill="#14232d" stroke="'+(sel?'#ffe281':color)+'" stroke-width="'+(sel?2.8:1.3)+'"/><text text-anchor="middle" x="'+x+'" y="'+(y-2)+'" font-size="10" fill="#f2f8f9">'+esc(r.key+' '+r.res)+'</text><text text-anchor="middle" x="'+x+'" y="'+(y+10)+'" font-size="9" fill="'+color+'">'+fmt(r.d)+' Å</text></g>';
 });
 html+='<text x="170" y="325" text-anchor="middle" font-size="10" fill="#a9c0ca">'+rs.length+' displayed · '+rows.length+' matching residues</text>';
 if(!rs.length)html+='<text x="170" y="270" text-anchor="middle" fill="#cbe3ea" font-size="12">No contacts match these filters.</text>';
 $('radial').innerHTML=html;
 const choose=k=>{stop();lock(k);draw()};
 $('radial').querySelectorAll('[data-r]').forEach(g=>{g.onclick=()=>choose(g.dataset.r);g.onkeydown=e=>{if(['Enter',' '].includes(e.key)){e.preventDefault();choose(g.dataset.r)}}});
 const r=series.by[frame].get(selected?.key);
 if(r){const a=s.atoms[selected.pi],b=t.atoms[selected.li],d=distance(a,b),c=category(s,r);
 $('focusDetail').innerHTML='<div class="ac-focuscard"><div class="ac-kicker">LOCKED ATOM PAIR</div><strong>'+esc(selected.key+' '+a[6])+'</strong><p>'+esc(a[7]+' ↔ '+name(b,selected.li))+' · <b>'+fmt(d)+' Å</b></p><small>Nearest pair now: '+esc(catTitles[c])+' ('+fmt(r.d)+' Å). Locked distance can differ as the frame changes.</small></div>';}
 renderComparison();
}
function renderComparison(){
 $('poseCompare').hidden=mode!=='pose';
 if(mode!=='pose')return;
 const other=leads.find(l=>l.key===$('compareLead').value);if(!other)return;
 if(!comparisonCache||comparisonCache.key!==other.key){const rs=nearestContacts(staticScene(base,reference,other),'lead');comparisonCache={key:other.key,rows:new Map(rs.map(r=>[r.key,r]))}}
 const cut=+$('cutoff').value,rs=series.rows[frame].map(a=>({a,b:comparisonCache.rows.get(a.key)})).filter(x=>x.b&&(x.a.d<=cut||x.b.d<=cut));
 const both=rs.filter(x=>x.a.d<=cut&&x.b.d<=cut).length;
 $('compareSummary').innerHTML=[[both,'Shared contact residues'],[rs.filter(x=>x.a.d<=cut&&x.b.d>cut).length,'Current only'],[rs.filter(x=>x.a.d>cut&&x.b.d<=cut).length,'Comparison only'],[rs.length?fmt(both/rs.length*100,1)+'%':'—','Contact set Jaccard overlap']].map(([n,t])=>'<article><b>'+n+'</b><span>'+t+'</span></article>').join('');
 $('compareRows').innerHTML=rs.sort((x,y)=>Math.abs(y.b.d-y.a.d)-Math.abs(x.b.d-x.a.d)).map(({a,b})=>'<tr><td><button data-r="'+esc(a.key)+'">'+esc(a.key+' '+a.res)+'</button></td><td>'+fmt(a.d)+'</td><td>'+fmt(b.d)+'</td><td>'+fmt(b.d-a.d)+'</td><td>'+(a.d<=cut?(b.d<=cut?'Both':'Current only'):'Comparison only')+'</td></tr>').join('');
 $('compareRows').querySelectorAll('[data-r]').forEach(b=>b.onclick=()=>{stop();lock(b.dataset.r);draw();$('studio').scrollIntoView({behavior:'smooth'})});
}

function metricCards(){
 const cut=+$('cutoff').value,s=scenes[frame],rows=series.rows[frame],near=rows.filter(r=>r.d<=cut),both=near.filter(r=>r.polar),target=targetNow().ligand,vals=mode==='md'?[[s.time_ps+' ps','Actual saved timestamp'],[target.atoms.length+' atoms','FAD heavy atoms with named connectivity'],[near.length,'Residues ≤ '+fmt(cut,2)+' Å now'],[both.length,'Nearest pairs both N/O/S (not H-bonds)']]:[[activeLead.pose.site||'—','Archived docking region'],[target.atoms.length+' atoms','Mapped heavy atoms'],[near.length,'Residues ≤ '+fmt(cut,2)+' Å'],[fmt(Math.min(...s.ligands.filter(l=>l.site!=='lead').flatMap(l=>l.atoms.flatMap(a=>target.atoms.map(b=>distance(a,b))))))+' Å','Closest native flavin distance']];
 $('metrics').innerHTML=vals.map(([v,t])=>'<article><b>'+esc(v)+'</b><span>'+esc(t)+'</span></article>').join('');
 $('stampName').textContent=mode==='md'?target.name+' · '+nativeMeta.archive.genotype.replace('_holo','').replace('_5EA2','') :activeLead.id+' · archived pose';
 $('stampTime').textContent=mode==='md'?(s.time_ps+' ps · saved frame '+(frame+1)+'/40 · '+nativeMeta.archive.redox):'Static · '+(activeLead.pose.site||'unknown')+' pocket';
 $('title').textContent=mode==='md'?target.name+' · '+(region?'isoalloxazine environment':'whole flavin environment'):activeLead.id+' · molecular pocket';
 $('time').textContent=mode==='md'?s.time_ps+' ps · '+(frame+1)+'/40':'Static';$('frame').value=String(frame);
}
function draw(focus=false){
 const token=++renderGeneration;renderQueue=renderQueue.catch(()=>{}).then(async()=>{
  if(token!==renderGeneration||!view||!scenes.length||!series)return;ensureChoice();
  const s=scenes[frame],os=overlays(),scene={...s,residueColors:colors,ligands:$('other').checked?s.ligands:s.ligands.filter(l=>l.site===site),overlays:os};
  currentScene=scene;
  try{
   if(!view.updateCoordinates?.(scene,{colors:false}))await view.loadScene(scene,{preserveCamera:!focus});
   if(token!==renderGeneration)return;
   view.setColorMode('custom');view.setRepresentation('cartoon');view.setSurface?.($('surface').checked?.13:false);view.setClip?.(+$('clip').value);updatePocket();
   if(focus)focusRegion(false);
   metricCards();renderInspector();renderTable();renderTrace();markHeat();inform(software?'Software coordinate projection · WebGL unavailable; real coordinates and contact distances preserved.':'NGL WebGL · '+(mode==='md'?'actual archived heavy-atom checkpoint · no interpolation':'static archived docking pose · no ligand trajectory'));
  }catch(e){fail(e);if(!software){await init(true);await view.loadScene(scene);focusRegion(false)}}
 });
 return renderQueue;
}
function pocketCamera(s,atoms,c){
 // Display-only directional search. Prefer views where the selected ligand is less
 // obscured by backbone ribbons; no atoms are moved, hidden or removed.
 const unit=a=>{const d=Math.hypot(...a);return d?a.map(x=>x/d):[0,0,1]},dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],pc=center(s.atoms),away=unit(c.map((x,i)=>x-pc[i]));
 const shell=s.atoms.filter(a=>distance(a,c)<23&&['CA','N','C','O'].includes(a[7]));let best=away,score=Infinity;
 for(let j=-1;j<100;j++){const y=1-2*(j+.5)/100,phi=j*Math.PI*(3-Math.sqrt(5)),r=Math.sqrt(Math.max(0,1-y*y)),dir=j<0?away:[r*Math.cos(phi),y,r*Math.sin(phi)];let cost=2.1*(1-dot(dir,away));
  for(const l of atoms){let block=0;for(const a of shell){const q=[a[0]-l[0],a[1]-l[1],a[2]-l[2]],depth=dot(q,dir);if(depth<1||depth>20)continue;const rr=dot(q,q)-depth*depth,lim=a[7]==='CA'?4.8:1.25;if(rr<lim)block=Math.max(block,a[7]==='CA'?1:.42);if(block===1)break}cost+=block}
  if(cost<score){best=dir;score=cost}
 }
 return c.map((v,i)=>v-18*best[i]);
}
function focusRegion(full){
 if(!scenes.length||!view)return;const s=scenes[frame],{ligand,indices}=targetNow(),atoms=full?ligand.atoms:indices.map(i=>ligand.atoms[i]),c=center(atoms),rad=Math.max(full?8:6.0,...atoms.map(a=>distance(a,c)))+(full?2.3:1.5);
 if(view.facePocket)view.facePocket(c,pocketCamera(s,atoms,c),rad);else view.focus(c,rad);
}
function renderTable(){
 const s=scenes[frame],rows=currentRows().filter(r=>r.key===selected?.key||($('chainFilter').value==='all'||r.key.startsWith($('chainFilter').value+':'))&&($('classFilter').value==='all'||category(s,r)===$('classFilter').value)),cut=+$('cutoff').value;
 $('contacts').innerHTML=rows.map(r=>{let st=r.stat,p=st.inside/st.n,match=r.key===selected?.key;return '<tr class="'+(match?'sel':'')+'"><td><button data-key="'+esc(r.key)+'">'+esc(r.key+' '+r.res)+'</button></td><td>'+esc(fmtPair(s,r))+(r.polar?'<small>polar heavy-atom pair</small>':'')+'</td><td>'+fmt(r.d)+(r.d<=cut?'':'<small>outside</small>')+(closestOverlap(s,r)>.6?'<small class="ac-overlap">overlap flag</small>':'')+'</td><td>'+fmt(st.min,1)+'–'+fmt(st.max,1)+'</td><td>'+(mode==='md'?st.inside+'/'+st.n+'<span class="ac-occ"><i style="width:'+Math.round(100*p)+'%"></i></span>':(r.d<=cut?'within':'outside'))+'</td></tr>'}).join('')||'<tr><td colspan="5">No residues within threshold.</td></tr>';
 $('contacts').querySelectorAll('button[data-key]').forEach(b=>b.onclick=()=>{stop();lock(b.dataset.key);draw()});
}
function renderTrace(){
 if(!selected)return;const s=scenes[frame],t=targetNow().ligand,a=s.atoms[selected.pi],b=t.atoms[selected.li],values=fixedPairTrace(scenes,site,selected),nearest=series.by.map(m=>m.get(selected.key).d),cut=+$('cutoff').value,dist=values[frame],lo=Math.max(0,Math.min(...values,...nearest,cut)-.3),hi=Math.max(lo+.7,Math.max(...values,...nearest,cut)+.3),x=i=>55+(scenes.length===1?265:530*i/(scenes.length-1)),y=d=>190-156*(d-lo)/(hi-lo);
 $('pairReadout').innerHTML='<strong>'+esc(t.name+' '+name(b,selected.li)+' ↔ '+selected.key+' '+a[6]+' '+a[7])+'</strong> · '+fmt(dist)+' Å<small>'+(mode==='md'?'Fixed pair locked to the chosen saved frame.':'Exact native archived pose geometry; one sample.')+'</small>';
 let html='<rect x="55" y="34" width="530" height="156" rx="5" fill="#102632"/>';
 for(let j=0;j<5;j++){const d=lo+j*(hi-lo)/4;html+='<line x1="55" x2="585" y1="'+y(d)+'" y2="'+y(d)+'" stroke="#2d4957"/><text x="48" y="'+(y(d)+4)+'" fill="#aac4cb" font-size="11" text-anchor="end">'+fmt(d,1)+'</text>'}
 html+='<text x="56" y="19" fill="#c7e5e5" font-size="12">Distance (Å)</text><line x1="55" x2="585" y1="'+y(cut)+'" y2="'+y(cut)+'" stroke="#81b58a" stroke-dasharray="4 4"/>';
 if(values.length>1){for(const [v,c] of [[nearest,'#6ad7dd'],[values,'#f4ce69']])html+='<polyline fill="none" stroke="'+c+'" stroke-width="2.7" points="'+v.map((d,i)=>x(i)+','+y(d)).join(' ')+'"/>';for(const j of [0,9,19,29,39])html+='<text x="'+x(j)+'" y="210" fill="#aac4cb" font-size="11" text-anchor="middle">'+scenes[j].time_ps+'</text>';html+='<text x="320" y="231" text-anchor="middle" fill="#aac4cb" font-size="12">Saved time (ps)</text><line x1="'+x(frame)+'" x2="'+x(frame)+'" y1="34" y2="190" stroke="#f5e8cf" stroke-dasharray="3 4"/>'}
 else html+='<text x="320" y="220" fill="#aac4cb" text-anchor="middle" font-size="12">Single archived pose · no trajectory</text>';
 html+='<circle cx="'+x(frame)+'" cy="'+y(dist)+'" r="5" fill="#f4ce69" stroke="#102632" stroke-width="1.5"/>';
 $('trace').innerHTML=html;
}
let heatKeys=[];
function heatColor(d){let stops=[[232,201,100],[99,218,209],[44,82,107],[24,44,61]],t=Math.min(1,Math.max(0,(d-2)/6))*3,k=Math.min(2,Math.floor(t)),f=t-k;return '#'+stops[k].map((v,i)=>Math.round(v+(stops[k+1][i]-v)*f).toString(16).padStart(2,'0')).join('')}
function renderHeat(){
 if(!series)return;const cut=+$('cutoff').value,stats=series.rows[0].map(r=>({...r,st:contactStats(series,r.key,cut)})).filter(r=>r.st.inside>0).sort((a,b)=>b.st.inside-a.st.inside||a.st.median-b.st.median).slice(0,30);
 heatKeys=stats.map(r=>r.key);let h=36+heatKeys.length*18,w=920,W=775/scenes.length;
 $('heat').setAttribute('viewBox','0 0 '+w+' '+Math.max(70,h));let result='<rect width="'+w+'" height="'+Math.max(70,h)+'" fill="#102431"/><text x="120" y="14" fill="#c8dadb" font-size="11">'+(scenes.length===1?'Single archived pose': 'Saved production time (ps)')+'</text>';
 heatKeys.forEach((k,j)=>{let y=24+j*18,r=series.by[0].get(k);result+='<text x="8" y="'+(y+12)+'" fill="#cbe5e1" font-size="11">'+esc(k+' '+r.res)+'</text>';for(let f=0;f<scenes.length;f++){let d=series.by[f].get(k).d;result+='<rect data-i="'+f+'" data-res="'+esc(k)+'" x="'+(120+f*W)+'" y="'+y+'" width="'+Math.max(1,W-.7)+'" height="17" fill="'+heatColor(d)+'" style="cursor:pointer"><title>'+esc(k+' · '+(mode==='md'?scenes[f].time_ps+' ps':'static')+' · '+fmt(d)+' Å')+'</title></rect>'}});
 result+='<line id="heatMarker" x1="120" x2="120" y1="22" y2="'+(h-10)+'" stroke="#fff1af" stroke-width="1.7" pointer-events="none"/>';
 $('heat').innerHTML=result;markHeat();
}
function markHeat(){const q=$('heatMarker');if(q){let x=120+(frame+.5)*775/scenes.length;q.setAttribute('x1',x);q.setAttribute('x2',x)}}
function setFrame(f){frame=Math.max(0,Math.min(scenes.length-1,Math.round(f)));return draw()}
async function play(){if(mode!=='md'||loading||recording)return;if(playing){stop();return}playing=true;$('play').textContent='■ Pause';const tick=async()=>{if(!playing)return;await setFrame((frame+1)%scenes.length);if(playing)timer=setTimeout(tick,1000/(+$('speed').value))};tick()}
function download(blob,file){const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=file;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500)}
async function snapshot(){try{stop();const blob=await view.captureImage({factor:$('quality').value==='ultra'?3:2});download(blob,'NQO1-'+(mode==='md'?nativeMeta.key+'-'+scenes[frame].time_ps+'ps':activeLead.id+'-static')+'.png')}catch(e){fail(e)}}
async function record(){
 if(recording||loading)return;const canvas=document.querySelector('#viewport canvas');if(!canvas?.captureStream||typeof MediaRecorder==='undefined'){inform('This browser cannot record WebM; PNG remains available.');return}
 recording=true;stop();spin(false);const disabled=[...document.querySelectorAll('.ac-controls select,.ac-mode button,#record,#frame,#play,#prev,#next')].map(e=>[e,e.disabled]);for(const [e] of disabled)e.disabled=true;let stream,rec,output,parts=[];
 try{
  if(mode==='md')await setFrame(0);
  stream=canvas.captureStream(30);const mime=['video/webm;codecs=vp9','video/webm;codecs=vp8','video/webm'].find(t=>MediaRecorder.isTypeSupported(t));if(!mime)throw Error('WebM encoding not available');
  rec=new MediaRecorder(stream,{mimeType:mime,videoBitsPerSecond:3500000});output=new Promise((res,rej)=>{rec.ondataavailable=e=>{if(e.data?.size)parts.push(e.data)};rec.onstop=()=>res(new Blob(parts,{type:mime}));rec.onerror=rej});rec.start();
  if(mode==='md'){for(let f=0;f<scenes.length;f++){await setFrame(f);inform('Recording actual saved frame '+(f+1)+'/'+scenes.length+' (silent)');await pause(200)}}
  else{if(view.stage?.setSpin)spin(true);inform('Recording static pose camera orbit, not MD (silent)');await pause(8000);spin(false)}
  rec.stop();const blob=await output;if(!blob.size)throw Error('Empty video');download(blob,'NQO1-'+(mode==='md'?nativeMeta.key+'-saved-frames':activeLead.id+'-static-orbit')+'.webm');inform('Silent WebM exported · native viewport only. Timing is display playback, not physical time.');
 }catch(e){fail(e)}finally{if(rec?.state==='recording')rec.stop();stream?.getTracks().forEach(t=>t.stop());recording=false;for(const [e,was] of disabled)e.disabled=was;spin(false)}
}
function csv(){
 if(!series)return;const header='condition,site,region,time_ps,residue,protein_atom,target_atom,min_distance_A,fixed_pair_distance_A\n';let out=[];
 const rows=heatKeys.length?heatKeys:currentRows().map(r=>r.key);
 for(const k of rows)for(let i=0;i<scenes.length;i++){const s=scenes[i],r=series.by[i].get(k),l=targetOf(s,site,region).ligand;out.push([mode==='md'?nativeMeta.key:activeLead.id,site,region?'isoalloxazine':'whole',s.time_ps??'',k,s.atoms[r.pi][7],name(l.atoms[r.li],r.li),fmt(r.d,6),selected?.key===k?fmt(distance(s.atoms[selected.pi],l.atoms[selected.li]),6):''].join(','))}
 download(new Blob([header,out.join('\n')+'\n'],{type:'text/csv'}),'NQO1-atomic-contacts.csv');
}
try{
 [manifest,ccd,leads,base,reference]=await Promise.all([get('full-replicas/index.json'),get('atomic-fad-connectivity.json'),get('leads.json'),get('aa-archive.json'),get('structure-archive.json')]);leads=leads.filter(l=>l.pose?.atoms?.length&&l.pose?.bonds?.length);
 $('rep').innerHTML=manifest.replicas.map(r=>'<option value="'+esc(r.key)+'">'+esc(label(r.archive))+'</option>').join('');$('rep').value='oxidized_P187S_5EA2_holo_12217';
 $('lead').innerHTML=leads.map(l=>'<option value="'+esc(l.key)+'">'+esc(l.id+' · '+(l.pose.site||'unassigned'))+'</option>').join('');$('lead').value=leads.find(l=>l.id==='RA608')?.key||leads[0].key;
 $('compareLead').innerHTML=$('lead').innerHTML;$('compareLead').value=leads.find(l=>l.key!==$('lead').value)?.key||$('lead').value;const query=new URLSearchParams(location.search);if(query.get('mode')==='pose')mode='pose';if(manifest.replicas.some(x=>x.key===query.get('rep')))$('rep').value=query.get('rep');if(leads.some(x=>x.id===query.get('lead')))$('lead').value=leads.find(x=>x.id===query.get('lead')).key;
 if(['C','D'].includes(query.get('site')))$('site').value=query.get('site');if(['ring','whole'].includes(query.get('region')))$('region').value=query.get('region');await init();await load();if(mode==='md'&&query.has('frame')&&Number.isFinite(+query.get('frame')))await setFrame(+query.get('frame'));if(query.has('residue')&&series?.by[frame]?.has(query.get('residue'))){lock(query.get('residue'));await draw();}
 $('compareLead').onchange=renderComparison;for(const id of ['chainFilter','classFilter'])$(id).onchange=()=>draw();$('focusResidue').onclick=()=>{if(!selected)return;const s=scenes[frame],a=s.atoms[selected.pi],b=targetNow().ligand.atoms[selected.li];view.focus(center([a,b]),7)};$('sharePose').onclick=async()=>{const q=new URL(location.href);q.search='';q.searchParams.set('mode',mode);if(mode==='md'){q.searchParams.set('rep',$('rep').value);q.searchParams.set('site',site);q.searchParams.set('region',region?'ring':'whole');q.searchParams.set('frame',frame)}else q.searchParams.set('lead',activeLead.id);if(selected)q.searchParams.set('residue',selected.key);try{await navigator.clipboard.writeText(q.href);inform('Selected-view link copied.')}catch{window.prompt('Copy selected-view link',q.href)}};for(const [id,m] of [['mdMode','md'],['poseMode','pose']])$(id).onclick=()=>{if(!recording&&mode!==m){mode=m;load()}};
 for(const k of ['rep','lead','site','region'])$(k).onchange=()=>{if(!recording)load()};
 $('frame').oninput=()=>{if(!recording){stop();setFrame(+$('frame').value)}};
 $('prev').onclick=()=>{if(!recording){stop();setFrame(frame-1)}};$('next').onclick=()=>{if(!recording){stop();setFrame(frame+1)}};$('play').onclick=play;
 $('cutoff').oninput=()=>{$('cutLabel').textContent=fmt(+$('cutoff').value,2)+' Å';renderHeat();draw()};$('sideStyle').onchange=updatePocket;
 $('quality').onchange=()=>view.setQuality?.($('quality').value);for(const id of ['ribbonWidth','ribbonOpacity'])$(id).oninput=()=>view.setCartoonStyle?.({opacity:+$('ribbonOpacity').value/100,width:+$('ribbonWidth').value/100});$('clip').oninput=()=>view.setClip?.(+$('clip').value);$('surface').onchange=()=>view.setSurface?.($('surface').checked?.13:false);for(const k of ['lines','other'])$(k).onchange=()=>draw();
 $('focus').onclick=()=>focusRegion(false);$('fullLigand').onclick=()=>focusRegion(true);$('wholeProtein').onclick=()=>view.reset();$('orbit').onclick=()=>spin(!spinning);$('snap').onclick=snapshot;$('record').onclick=record;$('csv').onclick=csv;
 $('heat').onclick=e=>{const q=e.target.closest('[data-i][data-res]');if(!q||recording)return;stop();frame=+q.dataset.i;lock(q.dataset.res);draw()};
 $('trace').onclick=e=>{if(mode!=='md'||recording)return;const b=$('trace').getBoundingClientRect(),x=(e.clientX-b.left)*620/b.width;stop();setFrame((x-55)/530*(scenes.length-1))};
 window.addEventListener('pagehide',()=>{stop();view?.dispose()});
 window.__atomicStudio={get mode(){return mode},get frame(){return frame},get view(){return view},get scene(){return currentScene},get selected(){return selected},get software(){return software},get series(){return series},get nLeads(){return leads.length},get nReplica(){return manifest.replicas.length},get nFrames(){return scenes.length}};
}catch(e){fail(e)}
