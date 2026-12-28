// Structural endpoints and sparse recovered checkpoint playback. No inferred physical trajectory.
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const dist=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]), xyz=a=>a.slice(0,3), key=a=>a[4]+':'+a[5], avg=a=>a.length?a.reduce((s,x)=>s+x,0)/a.length:0;
const fmt=(n,k=3)=>Number.isFinite(n)?n.toFixed(k):'—';
const radii={C:.76,N:.71,O:.66,F:.57,P:1.07,S:1.05,CL:1.02,BR:1.2,I:1.39};
const vecColor='#ffd27a';
export function covalentDisplayBonds(atoms){
 const out=[];
 for(let i=0;i<atoms.length;i++)for(let j=i+1;j<atoms.length;j++){
  const a=atoms[i],b=atoms[j],d=dist(a,b),r0=radii[a[3].toUpperCase()],r1=radii[b[3].toUpperCase()];
  if(r0&&r1&&d>.75&&d<=r0+r1+.37)out.push([i,j,1]);
 }
 return out;
}
export function staticScene(state,reference){
 const atoms=state.atoms.map(a=>[a[5],a[6],a[7],a[4],a[0],a[1],a[2],a[3]]);
 const ligands=state.ligands.map(l=>{
  const atoms=l.atoms.map(a=>a.slice(0,4)),orig=l.bonds||[];
  let bonds=orig, note=orig.length?'Archived bond list':'Geometry-derived connectivity for display; bond order not inferred.';
  if(!bonds.length&&reference?.ligands){
   const src=reference.ligands.find(r=>r.atoms.length===atoms.length&&r.bonds?.length&&r.atoms.every((a,i)=>a.slice(0,4).every((v,j)=>v===atoms[i][j])));
   if(src){bonds=src.bonds;note='Exact coordinate/element/order match to archived FAD bond list.'}
  }
  if(!bonds.length)bonds=covalentDisplayBonds(atoms);
  return {...l,atoms,bonds,bondNote:note};
 });
 return {id:state.id,title:state.title,atoms,ligands,chains:['A','B'],source:state.source,note:state.note,alignment:state.alignment,role:state.role,kind:'archive'};
}
export function checkpointScene(set,group,raw,i){
 if(set.nAtoms!==group.nAtoms||set.nFrames!==group.nFrames||raw.length!==set.nAtoms*set.nFrames*3)throw Error('Checkpoint binary dimensions differ from topology.');
 if(!group.frames[i]||!set.frames[i]||group.frames[i].sha256!==set.frames[i].sha256)throw Error('Checkpoint source mismatch.');
 const f=group.frames[i].fit,R=f.R,t=f.t,atoms=[],ligands=new Map();
 for(let j=0;j<set.nAtoms;j++){
  const k=(i*set.nAtoms+j)*3,x=raw[k],y=raw[k+1],z=raw[k+2],a=set.atoms[j],p=[x*R[0][0]+y*R[1][0]+z*R[2][0]+t[0],x*R[0][1]+y*R[1][1]+z*R[2][1]+t[1],x*R[0][2]+y*R[1][2]+z*R[2][2]+t[2]];
  if(a.isFad){let k=a.chain+':'+a.resn;if(!ligands.has(k))ligands.set(k,{name:'FAD '+a.chain,chain:a.chain,atoms:[],atomNames:[],bondNote:'Geometry-derived heavy-atom connectivity for display; bond order not inferred.'});let l=ligands.get(k);l.atoms.push([...p,a.element]);l.atomNames.push(a.name)}
  else atoms.push([...p,a.element,a.chain,a.resn,a.res,a.name]);
 }
 let ls=[...ligands.values()];for(const l of ls)l.bonds=covalentDisplayBonds(l.atoms);
 return {id:set.key+':'+set.frames[i].time_ps,title:group.label+' · '+set.frames[i].time_ps+' ps',atoms,ligands:ls,chains:['A','B'],source:set.frames[i].driveFile,alignment:{rmsd:f.rmsd_A,count:f.nCA},kind:'checkpoint',time_ps:set.frames[i].time_ps,group:set.key,seed:set.seed,frame:i,note:'Recovered physical coordinates, rigidly registered to archive reference. Sparse checkpoint; not a continuous trajectory.'};
}
export function matchedTimes(a,b){const t=new Set(b.frames.map(f=>f.time_ps));return a.frames.map(f=>f.time_ps).filter(v=>t.has(v))}
export function compareCAlpha(a,b){
 const ma=new Map(a.atoms.filter(x=>x[7]==='CA').map(x=>[key(x),x])),mb=new Map(b.atoms.filter(x=>x[7]==='CA').map(x=>[key(x),x])),rows=[];
 for(const [k,p] of ma){let q=mb.get(k);if(q)rows.push({key:k,from:p[6],to:q[6],p:xyz(p),q:xyz(q),d:dist(p,q)})}
 return {rows,rmsd:rows.length?Math.sqrt(avg(rows.map(x=>x.d*x.d))):null,max:rows.length?Math.max(...rows.map(x=>x.d)):null,matched:rows.length,unmatchedFrom:ma.size-rows.length,unmatchedTo:mb.size-rows.length};
}
export function displacementColor(d,scale=2){
 const stops=[[40,122,184],[120,218,203],[251,211,105],[242,104,125]],t=Math.min(1,Math.max(0,d/Math.max(.01,scale)))*3,k=Math.min(2,Math.floor(t)),f=t-k;
 return '#'+stops[k].map((v,i)=>Math.round(v+(stops[k+1][i]-v)*f).toString(16).padStart(2,'0')).join('');
}
const atomIdentity=(a)=>[a[4],a[5],a[7],a[3],['N','CA','C','O','OXT'].includes(a[7])?'backbone':a[6]].join('|');
export function illustrativeMorph(a,b,t){
 if(t<=0)return {...a,kind:'archive'};
 if(t>=1)return {...b,kind:'archive'};
 const mb=new Map(b.atoms.map(x=>[atomIdentity(x),x])),atoms=[];
 for(const p of a.atoms){const q=mb.get(atomIdentity(p));if(!q)continue;
  const r=[...p];r[0]=p[0]+t*(q[0]-p[0]);r[1]=p[1]+t*(q[1]-p[1]);r[2]=p[2]+t*(q[2]-p[2]);atoms.push(r);
 }
 return {...b,id:a.id+'-to-'+b.id+'-'+t,title:'Illustrative scaffold '+Math.round(t*100)+'%',atoms,ligands:[],kind:'interpolation',source:null,note:'Linear interpolation, not measured coordinates. Only atom-identity-matched backbone and same-residue sidechain atoms shown; no interpolated ligand.'};
}
export function buildVectors(rows,selected,mode,scale,min=.2){
 if(mode==='off')return [];
 let picked=mode==='selected'?rows.filter(r=>r.key===selected):[...rows].filter(r=>r.d>=min).sort((a,b)=>b.d-a.d).slice(0,48);
 return picked.filter(r=>r.d>1e-4).map(r=>({kind:'arrow',from:r.p,to:r.p.map((v,j)=>v+scale*(r.q[j]-v)),color:r.key===selected?'#fff4bd':vecColor,width:.09,label:r.key+' · '+fmt(r.d)+' Å · arrow '+scale+'×'}));
}
function rectLegend(scale){return '<div class="wbcmp-legend"><span>0 Å</span><i></i><span>≥ '+esc(scale)+' Å</span></div>'}
export function makeComparisonControls(container,{onSelect}={}){
 let atlas,trajectory,pockets,reference,states=new Map(),rawCache=new Map(),staticCache=new Map(),inited=false,promise=null,stopped=false,selected='A:187',lastPayload=null,seq=0,timer=null,playing=false,mode='static',el={};
 const e=(id)=>container.querySelector('[data-wbcmp="'+id+'"]'), opt=(v,l,sel=false)=>'<option value="'+esc(v)+'"'+(sel?' selected':'')+'>'+esc(l)+'</option>';
 const dom=()=>{
 container.classList.add('wbcmp');
 container.innerHTML=`<div class="wbcmp-intro"><div><span class="wbcmp-kicker">ALIGNED MOLECULAR COMPARISON</span><h3>Three structures, one camera</h3><p>WT reference · P187S · candidate or suppressor. Choose exact endpoints or only actually recovered MD times. Every panel shares canonical chain and residue numbering.</p></div><span class="wbcmp-chip">No simulated rescue efficacy</span></div>
 <div class="wbcmp-row"><label>Comparison mode<select data-wbcmp="mode"><option value="static">Aligned endpoint structures</option><option value="md">Recovered MD snapshots</option><option value="morph">Illustrative endpoint interpolation</option></select></label><label>WT / reference<select data-wbcmp="a"></select></label><label>P187S / comparison<select data-wbcmp="b"></select></label><label>Candidate / control<select data-wbcmp="c"></select></label></div>
 <div class="wbcmp-timeline" data-wbcmp="md" hidden><div class="wbcmp-row"><label>FAD state<select data-wbcmp="redox"><option value="ox">Oxidized FAD</option><option value="red">Reduced FAD</option></select></label><label class="wbcmp-check"><input data-wbcmp="paired" type="checkbox" checked> Match saved times between WT and P187S</label><label data-wbcmp="pairedWrap">Matched native time<select data-wbcmp="time"></select></label><label data-wbcmp="indA" hidden>WT native time<select data-wbcmp="timeA"></select></label><label data-wbcmp="indB" hidden>P187S native time<select data-wbcmp="timeB"></select></label></div><div class="wbcmp-play"><button data-wbcmp="prev">Previous</button><button data-wbcmp="play">Play checkpoints</button><button data-wbcmp="next">Next</button><span data-wbcmp="mdLabel" aria-live="polite"></span></div><p class="wbcmp-source">The third panel is the chosen <b>static</b> structural model and has no equivalent archived rescue trajectory. Timing applies to the two recovered WT and P187S conditions only.</p></div>
 <div data-wbcmp="morph" class="wbcmp-timeline" hidden><div class="wbcmp-row"><label>Illustrative interpolation <input type="range" min="0" max="100" step="10" value="100" data-wbcmp="phase"><output data-wbcmp="phaseOut">100%</output></label><button data-wbcmp="animate">Play illustration</button></div><p class="wbcmp-warning">This is linear interpolation between existing endpoints, not MD, a reaction path, or time. Interior phases show only common scaffold / identical side-chain atoms; ligands and unmatched atoms are omitted.</p></div>
 <div class="wbcmp-row wbcmp-controls"><label>Coloring<select data-wbcmp="color"><option value="chain">Chain A / B</option><option value="shift">Cα displacement vs baseline</option></select></label><label>Displacement reference<select data-wbcmp="base"><option value="successive">P187S vs WT; candidate vs P187S</option><option value="wt">All vs WT reference</option></select></label><label>Color maximum<select data-wbcmp="scale"><option value=".25">0.25 Å</option><option value=".5">0.5 Å</option><option value="1">1 Å</option><option value="2" selected>2 Å</option><option value="4">4 Å</option></select></label><label>Arrows<select data-wbcmp="arrows"><option value="off">Off</option><option value="selected" selected>Selected residue</option><option value="top">48 largest ≥0.2 Å</option></select></label><label>Arrow exaggeration<select data-wbcmp="magnify"><option value="1">1× (true)</option><option value="4" selected>4× (illustrative)</option><option value="10">10× (illustrative)</option></select></label></div>
 <div data-wbcmp="legend" class="wbcmp-leg"></div>
 <div class="wbcmp-cards" data-wbcmp="states"></div>
 <div class="wbcmp-selected"><label>Canonical residue <input data-wbcmp="residue" value="A:187" maxlength="12" placeholder="A:187 or B:271"></label><button data-wbcmp="goto">Select</button><div data-wbcmp="resInfo"></div></div>
 <details class="wbcmp-displacements"><summary>Largest aligned residue displacements and exact identity</summary><div class="wbcmp-table" data-wbcmp="table"></div></details>
 <div data-wbcmp="status" class="wbcmp-source" aria-live="polite">Loading archived structure identities…</div>`;
 ['mode','a','b','c','redox','paired','time','timeA','timeB','phase','color','base','scale','arrows','magnify','residue','goto','prev','play','next','animate','md','morph','pairedWrap','indA','indB','phaseOut','mdLabel','legend','states','resInfo','table','status'].forEach(k=>el[k]=e(k));
 };
 const stateOptions=(filter,defaultId)=>atlas.states.filter(filter).map(s=>opt(s.id,s.title,s.id===defaultId)).join('');
 const getStatic=(id)=>{if(!staticCache.has(id))staticCache.set(id,staticScene(states.get(id),reference));return staticCache.get(id)};
 const getSet=k=>trajectory.coordinateSets.find(s=>s.key===k),getGroup=k=>pockets.groups.find(s=>s.key===k);
 async function getCheckpoint(k,frame){
  const set=getSet(k),group=getGroup(k);
  if(!rawCache.has(k))rawCache.set(k,fetch('data/'+set.coordinates).then(r=>{if(!r.ok)throw Error('Missing checkpoint '+k);return r.arrayBuffer()}).then(b=>new Float32Array(b)));
  return checkpointScene(set,group,await rawCache.get(k),frame);
 }
 function mdOptions(reset=false){
 const p=el.redox.value,wa=getSet(p+'WT'),pb=getSet(p+'P'),common=matchedTimes(wa,pb);
 const time=reset?undefined:+el.time.value,ia=reset?undefined:+el.timeA.value,ib=reset?undefined:+el.timeB.value;
 el.time.innerHTML=common.map(t=>opt(t,t+' ps')).join('');
 el.timeA.innerHTML=wa.frames.map((f,j)=>opt(j,f.time_ps+' ps')).join('');
 el.timeB.innerHTML=pb.frames.map((f,j)=>opt(j,f.time_ps+' ps')).join('');
 el.time.value=String(common.includes(time)?time:common[0]);
 el.timeA.value=String(Number.isInteger(ia)&&ia>=0&&ia<wa.nFrames?ia:0);
 el.timeB.value=String(Number.isInteger(ib)&&ib>=0&&ib<pb.nFrames?ib:0);
 const paired=el.paired.checked;el.pairedWrap.hidden=!paired;el.indA.hidden=paired;el.indB.hidden=paired;el.play.disabled=!paired;el.prev.disabled=!paired;el.next.disabled=!paired;
 el.mdLabel.textContent=paired?common.length+' same-time pairs · all actual coordinates':'Independent actual timestamps · no matched-time inference';
 }
 function setMode(){
 mode=el.mode.value;el.md.hidden=mode!=='md';el.morph.hidden=mode!=='morph';el.a.disabled=el.b.disabled=mode==='md';
 el.phaseOut.textContent=el.phase.value+'%';if(mode==='md')mdOptions(false)
 }
 async function endpoints(){
  if(mode==='md'){
   const p=el.redox.value,wa=getSet(p+'WT'),pb=getSet(p+'P'),matched=el.paired.checked,
    ia=matched?wa.frames.findIndex(f=>f.time_ps===+el.time.value):+el.timeA.value,
    ib=matched?pb.frames.findIndex(f=>f.time_ps===+el.time.value):+el.timeB.value;
   return await Promise.all([getCheckpoint(wa.key,ia),getCheckpoint(pb.key,ib),getStatic(el.c.value)]);
  }
  return [getStatic(el.a.value),getStatic(el.b.value),getStatic(el.c.value)];
 }
 function metricCard(s,c,idx){
  const lab=['REFERENCE','COMPARISON','CANDIDATE / CONTROL'][idx],pair=idx===0?'Reference':c?'Cα displacement RMSD '+fmt(c.rmsd)+' Å · '+c.matched+' matched residues':'—';
  const type=s.kind==='checkpoint'?'RECOVERED MD · '+s.time_ps+' ps · seed '+s.seed:s.kind==='interpolation'?'ILLUSTRATIVE INTERPOLATION':s.role||'ARCHIVED STRUCTURE';
  const source=s.source&&/^https?:\/\//.test(s.source)?'<a href="'+esc(s.source)+'" target="_blank" rel="noopener">Coordinate source</a>':s.source?'<span class="wbcmp-file">'+esc(s.source)+'</span>':'';
  return '<article><span class="wbcmp-kicker">'+lab+'</span><strong>'+esc(s.title)+'</strong><span class="wbcmp-chip">'+esc(type)+'</span><b>'+esc(pair)+'</b><p>'+esc(s.note||'')+'</p>'+source+'</article>';
 }
 function renderResidue(payload){
  let title='<strong>'+esc(selected)+'</strong>';const [c1,c2]=payload.comparisons;
  const rows=[c1,c2].map((c,i)=>{let r=c.rows.find(v=>v.key===selected);return r?' <span>'+['Comparison','Candidate'][i]+': '+esc(r.from)+' → '+esc(r.to)+' <b>'+fmt(r.d)+' Å</b></span>':' <span>Canonical residue absent or unmatched.</span>'});
  el.resInfo.innerHTML=title+rows.join('');
 }
 function drawTable(payload){
 let html='<table><thead><tr><th>Canonical site</th><th>Residue identity</th><th>Cα shift</th></tr></thead><tbody>';
 for(const [i,c] of payload.comparisons.entries())html+='<tr class="wbcmp-thead"><th colspan="3">'+['Comparison vs WT','Candidate vs '+(el.base.value==='wt'?'WT':'P187S')][i]+'</th></tr>'+[...c.rows].sort((a,b)=>b.d-a.d).slice(0,18).map(r=>'<tr><td><button data-residue="'+esc(r.key)+'">'+esc(r.key)+'</button></td><td>'+esc(r.from)+' → '+esc(r.to)+'</td><td>'+fmt(r.d)+' Å</td></tr>').join('');
 el.table.innerHTML=html+'</tbody></table>';
 }
 async function render(selectionOnly=false){
 if(!inited||stopped)return;const token=++seq;el.status.textContent='Preparing aligned coordinates…';
 try{
 const s=await endpoints();if(token!==seq||stopped)return;
 const cmp1=compareCAlpha(s[0],s[1]),cmp2=compareCAlpha(el.base.value==='wt'?s[0]:s[1],s[2]),comp=[cmp1,cmp2];
 const phase=+el.phase.value/100,scale=+el.scale.value,arrows=el.arrows.value,mag=+el.magnify.value;
 const viewScenes=mode==='morph'?[s[0],illustrativeMorph(s[0],s[1],phase),illustrativeMorph(s[1],s[2],phase)]:s;
 const models=viewScenes.map((v,i)=>{let c=comp[i-1],scene={...v,overlays:c?buildVectors(c.rows,selected,arrows,mag):[],residueColors:c&&el.color.value==='shift'?Object.fromEntries(c.rows.map(r=>[r.key,displacementColor(r.d,scale)])):undefined,preferredColorMode:el.color.value==='shift'?'custom':'chain',selectedResidue:selected};
 return {id:v.id,label:i===2&&mode==='md'?'STATIC candidate · '+v.title:v.title,scene,meta:{kind:v.kind,source:v.source,note:v.note,time_ps:v.time_ps,alignment:v.alignment}};
 });
 const paired=mode==='md'&&s[0].time_ps===s[1].time_ps;
 const payload={models,selectedResidue:selected,mode,frame:mode==='md'?[s[0].frame,s[1].frame]:null,time_ps:paired?s[0].time_ps:null,selectionOnly,comparisons:comp,preferredColorMode:el.color.value==='shift'?'custom':'chain',summary:{paired,comparisonRmsd:cmp1.rmsd,candidateRmsd:cmp2.rmsd,arrowsScale:mag,phase:mode==='morph'?phase:null,note:mode==='md'?'Actual sparse recovered coordinates; third panel remains static.':mode==='morph'?'Illustrative interpolation; arrows and color reflect exact endpoint displacement.':'Exact archive aligned endpoints; arrows and color encode coordinate displacement.'}};
 lastPayload=payload;
 el.legend.innerHTML=el.color.value==='shift'?rectLegend(scale)+'<small>Comparison and candidate: matched Cα displacement from selected baseline; reference keeps its chain colors. Unmatched positions are not assigned an invented shift.</small>':'<span><b style="color:#56c5d6">●</b> Chain A</span> <span><b style="color:#b097f7">●</b> Chain B</span>';
 el.states.innerHTML=s.map((v,i)=>metricCard(v,comp[i-1],i)).join('');
 renderResidue(payload);drawTable(payload);
 const tr=mode==='md'?'WT '+s[0].time_ps+' ps · P187S '+s[1].time_ps+' ps · '+(paired?'matched time, same nominal seed':'different native times; descriptive geometry only'):'';
 if(mode==='md')el.mdLabel.textContent=tr;
 el.phaseOut.textContent=el.phase.value+'%';
 el.status.textContent=payload.summary.note+' Gold vectors '+mag+'×: visual exaggeration only. Numeric distances are unscaled.';
 await onSelect?.(payload);
 }catch(error){if(token===seq){el.status.textContent='Comparison unavailable: '+String(error.message||error);console.error(error)}}
 }
 function stopPlayback(){if(timer){clearTimeout(timer);timer=null}playing=false;if(el.play)el.play.textContent='Play checkpoints';if(el.animate)el.animate.textContent='Play illustration'}
 async function step(delta=1){
 if(mode==='md'&&el.paired.checked){let opts=[...el.time.options].map(o=>o.value),i=opts.indexOf(el.time.value);el.time.value=opts[(i+delta+opts.length)%opts.length];await render()}
 else if(mode==='morph'){el.phase.value=String((+el.phase.value+delta*10+110)%110);await render()}
 }
 function playback(){
 if(playing){stopPlayback();return}
 playing=true;const k=mode,button=k==='md'?el.play:el.animate;button.textContent='Freeze';
 const tick=async()=>{if(!playing||stopped||mode!==k)return;await step(1);if(playing&&!stopped&&mode===k)timer=setTimeout(tick,k==='md'?1250:900)};
 timer=setTimeout(tick,300);
 }
 function bind(){
 el.mode.onchange=()=>{stopPlayback();setMode();render()};
 for(const k of ['a','b','c','color','base','scale','arrows','magnify'])el[k].onchange=()=>render();
 el.redox.onchange=()=>{stopPlayback();mdOptions(true);render()};el.paired.onchange=()=>{stopPlayback();mdOptions(false);render()};
 for(const k of ['time','timeA','timeB'])el[k].onchange=()=>{stopPlayback();render()};
 el.phase.oninput=()=>{stopPlayback();el.phaseOut.textContent=el.phase.value+'%'};el.phase.onchange=()=>render();
 el.prev.onclick=()=>{stopPlayback();step(-1)};el.next.onclick=()=>{stopPlayback();step(1)};el.play.onclick=playback;el.animate.onclick=playback;
 el.goto.onclick=()=>selectResidue(el.residue.value,true);el.residue.onkeydown=ev=>{if(ev.key==='Enter')selectResidue(el.residue.value,true)};
 el.table.onclick=ev=>{const b=ev.target.closest('button[data-residue]');if(b)selectResidue(b.dataset.residue,true)};
 }
 async function init(){
 stopped=false;if(!promise){dom();promise=Promise.all(['morph-atlas','trajectory','pocket-dynamics','structure-archive'].map(k=>fetch('data/'+k+'.json').then(r=>{if(!r.ok)throw Error('Missing '+k);return r.json()}))).then(([a,t,p,r])=>{
 atlas=a;trajectory=t;pockets=p;reference=r;states=new Map(atlas.states.map(s=>[s.id,s]));
 el.a.innerHTML=stateOptions(s=>s.genotype==='WT'||s.id==='wtprep'||s.id==='wtcrystal','wtprep');
 el.b.innerHTML=stateOptions(s=>s.id==='archive'||s.id.startsWith('mut'),'mutsame');
 el.c.innerHTML=stateOptions(()=>true,'double');el.a.value='wtprep';el.b.value='mutsame';el.c.value='double';bind();inited=true;setMode();
 });}
 await promise;await render();
 }
 async function select(options){
 if(!inited)await init();stopped=false;
 if(typeof options==='string'){if(states.has(options))el.c.value=options;else return}
 else if(options){
  for(const k of ['mode','redox','a','b','c','color','base','scale','arrows','magnify'])if(options[k]!=null&&[...el[k].options].some(o=>o.value===String(options[k])))el[k].value=String(options[k]);
  if(options.selectedResidue)selectResidue(options.selectedResidue,false);
  if(options.phase!=null)el.phase.value=String(Math.max(0,Math.min(100,+options.phase)));
  if(typeof options.paired==='boolean')el.paired.checked=options.paired;
  if(options.group&&getSet(options.group)){
    el.mode.value='md';el.redox.value=options.group.slice(0,options.group.startsWith('red')?3:2);
    const set=getSet(options.group);let j=Number.isInteger(options.frame)?options.frame:set.frames.findIndex(f=>f.time_ps===+options.time_ps);
    if(j>=0&&j<set.nFrames){const tt=set.frames[j].time_ps,wa=getSet(el.redox.value+'WT'),pb=getSet(el.redox.value+'P');el.paired.checked=matchedTimes(wa,pb).includes(tt);setMode();if(el.paired.checked)el.time.value=String(tt);else if(options.group.endsWith('WT'))el.timeA.value=String(j);else el.timeB.value=String(j)}
  }
 }
 stopPlayback();setMode();
 if(options&&typeof options==='object'&&mode==='md'){for(const k of ['time','timeA','timeB'])if(options[k]!=null&&[...el[k].options].some(o=>o.value===String(options[k])))el[k].value=String(options[k])}
 await render();
 }
 function selectResidue(raw,emit=false){
 const v=String(raw).trim().toUpperCase().replace(/\s+/g,''),m=v.match(/^([AB]):?(-?\d+)$/);
 if(!m||+m[2]<-2||+m[2]>274){if(el.residue)el.residue.value=selected;return false}
 selected=m[1]+':'+Number(m[2]);if(el.residue)el.residue.value=selected;
 if(lastPayload)renderResidue(lastPayload);
 if(emit&&inited){render(true)}return true;
 }
 return {init,select,selectResidue,stop(){stopped=true;seq++;stopPlayback()},getSelected:()=>selected,getPayload:()=>lastPayload,refresh:()=>render()};
}
