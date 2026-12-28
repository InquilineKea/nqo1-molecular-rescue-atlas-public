/** Voxel-faithful cavity geometry from pocket-dynamics-v1. Nothing is generated
 * from a cartoon, an inferred tunnel or a different receptor state.
 */
const escapeHTML = s => String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const COLORS={open:'#55cde2',sealed:'#e9c778',mut:'#f088bc',wt:'#75baff'};
const AX=['X','Y','Z'];
export function voxelCoordinates(id,grid) {
 const [,ny,nz]=grid.shape;
 return [Math.floor(id/(ny*nz)), Math.floor(id/nz)%ny, id%nz];
}
export function voxelId(p,grid) {
 const [nx,ny,nz]=grid.shape;const [x,y,z]=p;
 return x>=0&&x<nx&&y>=0&&y<ny&&z>=0&&z<nz?(x*ny+y)*nz+z:-1;
}
export function voxelCenter(id,grid) {
 const p=voxelCoordinates(id,grid);
 return p.map((q,i)=>grid.origin_A[i]+q*grid.spacing_A);
}
// Counterclockwise faces point outward. Positions are doubled half-grid indices;
// shared vertices are deduplicated via exact integer keys before conversion to Å.
const SIDES=[
 [[-1,0,0],[[-1,-1,-1],[-1,-1,1],[-1,1,1],[-1,1,-1]]],
 [[1,0,0],[[1,-1,-1],[1,1,-1],[1,1,1],[1,-1,1]]],
 [[0,-1,0],[[-1,-1,-1],[1,-1,-1],[1,-1,1],[-1,-1,1]]],
 [[0,1,0],[[-1,1,-1],[-1,1,1],[1,1,1],[1,1,-1]]],
 [[0,0,-1],[[-1,-1,-1],[-1,1,-1],[1,1,-1],[1,-1,-1]]],
 [[0,0,1],[[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]]]
];
export function exposedVoxelMesh(ids,grid,{color=COLORS.open,opacity=.45,label='Candidate probe-center cells'}={}) {
 const occupied=new Set(ids); const index=new Map,vertices=[],faces=[];
 const vertex=(p,corner)=>{const q=p.map((x,i)=>2*x+corner[i]),k=q.join(',');
  if(!index.has(k)){index.set(k,vertices.length);vertices.push(q.map((v,i)=>grid.origin_A[i]+v*grid.spacing_A/2));}return index.get(k);};
 for(const id of occupied){const p=voxelCoordinates(id,grid);
  for(const [delta,corners] of SIDES){if(occupied.has(voxelId(p.map((x,i)=>x+delta[i]),grid)))continue;
   const a=corners.map(c=>vertex(p,c));faces.push([a[0],a[1],a[2]],[a[0],a[2],a[3]]);
  }
 }
 return {kind:'mesh',name:label,vertices,faces,color,opacity,voxelCount:occupied.size,volume_A3:occupied.size*grid.spacing_A**3};
}
export function selectCandidates(data,{group='oxP',frame=0,site='pose-RA608',probe='1.4',mode='local'}={}) {
 const g=data.groups.find(x=>x.key===group); if(!g)throw Error('Unknown checkpoint condition');
 const f=data.results.find(x=>x.key===group)?.frames[frame];if(!f)throw Error('Unknown checkpoint frame');
 const row=f.probes[String(probe)];if(!row)throw Error('Unknown probe radius');
 const k=site==='all'?-1:data.sites.findIndex(s=>s.id===site);
 if(k<0&&site!=='all')throw Error('Unknown cavity mask');
 const contains=b=>k<0||Boolean((b>>>k)&1),s=k>=0?data.sites[k]:null;
 let layers=[],summary={},neighbors=[];
 const stats=k>=0?row.siteMetrics[k]:{volume_A3:row.totalCandidateVolume_A3,sealed_A3:row.sealedVolume_A3,solventConnected_A3:row.totalCandidateVolume_A3-row.sealedVolume_A3,components:row.components.map(c=>c.id)};
 if(mode==='recurrence'){
  const rec=data.recurrence[group.startsWith('ox')?'oxP':'redP'][String(probe)];
  const pick=(a,bits)=>a.filter((x,i)=>contains(bits[i]));
  layers=[{ids:pick(rec.pOnly,rec.pBits),name:'P187S-only sampled cells',color:COLORS.mut},{ids:pick(rec.wOnly,rec.wBits),name:'WT-only sampled cells',color:COLORS.wt}];
  summary={mode,mutantOnly_A3:layers[0].ids.length*data.grid.spacing_A**3,wtOnly_A3:layers[1].ids.length*data.grid.spacing_A**3,pPersistent_A3:k>=0?rec.pPersistentByRegion[k]:null,wPersistent_A3:k>=0?rec.wPersistentByRegion[k]:null};
 }else{
  const touch=new Set(stats.components),open=[],sealed=[],comp=new Set;
  row.candidateVoxels.forEach((id,i)=>{
   if(k>=0&&(mode==='connected'?!touch.has(row.componentIds[i]):!contains(row.siteBits[i])))return;
   (row.sealedFlags[i]?sealed:open).push(id);comp.add(row.componentIds[i]);
  });
  layers=[{ids:open,name:'Boundary-connected sampled cells',color:COLORS.open},{ids:sealed,name:'Sealed sampled cells',color:COLORS.sealed}];
  summary={mode,volume_A3:(open.length+sealed.length)*data.grid.spacing_A**3,solventConnected_A3:open.length*data.grid.spacing_A**3,sealed_A3:sealed.length*data.grid.spacing_A**3,componentCount:comp.size,localVolume_A3:stats.volume_A3,largestFragment_A3:stats.largestFragment_A3??null};
 }
 if(k>=0)neighbors=row.connections.filter(c=>c[0]===k||c[1]===k).map(c=>({site:data.sites[c[0]===k?c[1]:c[0]].id,name:data.sites[c[0]===k?c[1]:c[0]].name,count:c[2]})).sort((a,b)=>b.count-a.count);
 const ids=layers.flatMap(l=>l.ids);
 const center=s?.center_A??(ids.length?ids.reduce((a,id)=>voxelCenter(id,data.grid).map((x,j)=>a[j]+x/ids.length),[0,0,0]):data.grid.origin_A.map((x,i)=>x+(data.grid.shape[i]-1)*data.grid.spacing_A/2));
 return {group,frame,site,probe:String(probe),mode,layers,summary,neighbors,center,siteRecord:s,time_ps:g.frames[frame].time_ps,source:g.frames[frame].source,fit:g.frames[frame].fit};
}
export function sectionAreas(layers,grid,axis) {
 const counts=Array(grid.shape[axis]).fill(0),gridArea=grid.spacing_A**2;
 for(const l of layers)for(const id of l.ids)counts[voxelCoordinates(id,grid)[axis]]+=gridArea;
 return counts;
}
function sliceSVG(layers,grid,axis,slice) {
 const axes=[0,1,2].filter(x=>x!==axis);
 const all=layers.flatMap(l=>l.ids.map(id=>voxelCoordinates(id,grid)));
 if(all.length===0)return '<svg viewBox="0 0 240 160" role="img" aria-label="No qualifying candidate cells"><text x="120" y="80" text-anchor="middle" fill="#a3afbf" font-size="12">No candidate cells</text></svg>';
 const ranges=axes.map(a=>[Math.min(...all.map(p=>p[a]))-1,Math.max(...all.map(p=>p[a]))+1]);
 const xspan=ranges[0][1]-ranges[0][0]+1,yspan=ranges[1][1]-ranges[1][0]+1;
 const side=Math.min(200/xspan,123/yspan),left=(240-xspan*side)/2,top=13+(124-yspan*side)/2;
 let rects='';
 for(const layer of layers)for(const id of layer.ids){
  let p=voxelCoordinates(id,grid);if(p[axis]!==slice)continue;
  let x=left+(p[axes[0]]-ranges[0][0])*side,y=top+(ranges[1][1]-p[axes[1]])*side;
  rects+=`<rect x="${x.toFixed(3)}" y="${y.toFixed(3)}" width="${side.toFixed(3)}" height="${side.toFixed(3)}" fill="${layer.color}" stroke="#14263b" stroke-width=".25"/>`;
 }
 const scale=grid.spacing_A*5,scaleW=5*side;
 return `<svg viewBox="0 0 240 166" role="img" aria-label="Exact grid cross-section at ${AX[axis]} ${grid.origin_A[axis]+slice*grid.spacing_A} Å"><rect x="${left}" y="${top}" width="${xspan*side}" height="${yspan*side}" fill="#0e1826" stroke="#395167"/>${rects}<path d="M20 146h${Math.min(170,scaleW)}" stroke="#d3e1ef" stroke-width="2"/><text x="20" y="159" font-size="10" fill="#a5bcce">${(Math.min(170,scaleW)/side*grid.spacing_A).toFixed(0)} Å</text><text x="220" y="150" text-anchor="end" font-size="10" fill="#a5bcce">${AX[axes[0]]} → · ${AX[axes[1]]} ↑</text></svg>`;
}
function metrics(data,selected){const m=selected.summary;
 const card=(v,l)=>`<div><strong>${escapeHTML(v)}</strong><span>${escapeHTML(l)}</span></div>`;
 if(selected.mode==='recurrence')return card(m.mutantOnly_A3+' Å³','Mutant-only')+card(m.wtOnly_A3+' Å³','WT-only')+(m.pPersistent_A3==null?'':card(m.pPersistent_A3+' Å³','Mutant all 6')+card(m.wPersistent_A3+' Å³','WT all 6'));
 return card(m.volume_A3+' Å³','Candidate volume')+card(m.solventConnected_A3+' Å³','Boundary-connected')+card(m.sealed_A3+' Å³','Sealed')+card(m.componentCount,'Global components')+(selected.mode==='connected'?card(m.localVolume_A3+' Å³','Within local mask'):'');
}
function opt(value,label){return `<option value="${escapeHTML(value)}">${escapeHTML(label)}</option>`}
export function makeCavityControls(container,{onSelect=()=>{}}={}) {
 let d=null,egress=null,ready=null,timer=null,selected=null,seq=0,previousSlice=null;
 let state={group:'oxP',frame:0,site:'pose-RA608',probe:'1.4',mode:'local',axis:2,slice:null,route:true};
 const el=name=>container.querySelector('[data-cv="'+name+'"]');
 function stop(){clearInterval(timer);timer=null;const p=el('play');if(p)p.textContent='Play checkpoints';}
 function play(){if(timer){stop();return}el('play').textContent='Pause';timer=setInterval(()=>{state.frame=(state.frame+1)%d.groups.find(g=>g.key===state.group).nFrames;render({sliceReset:false});},1300)}
 function timeline(){
  const g=d.groups.find(g=>g.key===state.group),r=d.results.find(g=>g.key===state.group),n=d.sites.findIndex(s=>s.id===state.site),
   samples=r.frames.map(f=>n<0?f.probes[state.probe].totalCandidateVolume_A3:f.probes[state.probe].siteMetrics[n].volume_A3);
  const max=Math.max(1,...samples);
  el('timeline').innerHTML=samples.map((v,i)=>`<button class="wb-cv-point${i===state.frame?' active':''}" data-cv-frame="${i}" aria-label="Select checkpoint ${g.frames[i].time_ps} ps, volume ${v} cubic angstroms" title="${v} Å³ · ${g.frames[i].time_ps} ps"><span class="wb-cv-bar" style="height:${5+v/max*35}px"></span><strong>${g.frames[i].time_ps}</strong><small>${v} Å³</small></button>`).join('');
  el('timeline').querySelectorAll('[data-cv-frame]').forEach(b=>b.onclick=()=>{stop();state.frame=Number(b.dataset.cvFrame);render({sliceReset:false});});
  el('timelineLabel').textContent=state.mode==='recurrence'?'Protein checkpoint backdrop; timeline shows local candidate volume (recurrence mesh is fixed across frames).':'Recorded checkpoint candidate volume (Å³). Click a measured sample.';
 }
 function renderSlice(reset=false) {
  if(!selected)return;
  const a=state.axis,areas=sectionAreas(selected.layers,d.grid,a),nonzero=areas.flatMap((v,i)=>v>0?[i]:[]);
  const low=nonzero.length?nonzero[0]:0,high=nonzero.length?nonzero.at(-1):d.grid.shape[a]-1;
  if(reset||state.slice==null||state.slice<low||state.slice>high||previousSlice!==a){
    const centered=Math.round((selected.center[a]-d.grid.origin_A[a])/d.grid.spacing_A);
    state.slice=nonzero.length?nonzero.reduce((best,i)=>Math.abs(i-centered)<Math.abs(best-centered)?i:best,nonzero[0]):Math.floor((low+high)/2);
  }
  previousSlice=a;
  const slider=el('slice');slider.min=low;slider.max=high;slider.value=state.slice;
  el('sliceValue').textContent=AX[a]+' = '+(d.grid.origin_A[a]+state.slice*d.grid.spacing_A).toFixed(1)+' Å';
  el('sliceArea').textContent=areas[state.slice].toFixed(0)+' Å² occupied probe-center cells';
  el('slicePicture').innerHTML=sliceSVG(selected.layers,d.grid,a,state.slice);
  const max=Math.max(1,...areas),width=240,x=i=>10+(width-20)*(high===low?.5:(i-low)/(high-low)),y=v=>43-30*v/max;
  el('sectionProfile').innerHTML=`<svg viewBox="0 0 240 52" role="img" aria-label="Cross-section area profile, ${AX[a]} axis"><line x1="10" y1="43" x2="230" y2="43" stroke="#526a7d"/><polyline points="${areas.slice(low,high+1).map((v,j)=>x(j+low).toFixed(2)+','+y(v).toFixed(2)).join(' ')}" fill="none" stroke="#80bce4" stroke-width="1.8"/><line x1="${x(state.slice)}" y1="7" x2="${x(state.slice)}" y2="43" stroke="#e6c76a" stroke-dasharray="2 2"/><circle cx="${x(state.slice)}" cy="${y(areas[state.slice])}" r="3" fill="#e6c76a"/><text x="10" y="50" font-size="8" fill="#91a9c1">${d.grid.origin_A[a]+low*d.grid.spacing_A} Å</text><text x="230" y="50" text-anchor="end" font-size="8" fill="#91a9c1">${d.grid.origin_A[a]+high*d.grid.spacing_A} Å</text><text x="11" y="9" fill="#acc6d9" font-size="9">max ${max} Å²</text></svg>`;
 }

 function renderRoute(current) {
  const route=egress?.rows?.[state.group]?.[state.frame]?.[state.probe]?.[state.site],out=[];
  el('routeStatus').textContent='';
  el('routeProfile').innerHTML='';
  if(!state.route){el('routeStatus').textContent='Geometric egress overlay off.';return {route,routeOverlays:out}}
  if(!route||state.mode==='recurrence'){el('routeStatus').textContent=state.mode==='recurrence'?'Choose a single-checkpoint cavity mode for a geometric route.':'Select a fixed region to inspect a route.';return {route:null,routeOverlays:out}}
  if(route.status!=='route'){el('routeStatus').textContent=route.status==='no-candidate'?'No qualifying candidate voxel in this region.':'No candidate voxel connects to the grid exterior for this probe with exact continuous segment clearance.';return {route,routeOverlays:out}}
  const pos=route.ids.map(id=>voxelCenter(id,d.grid)),tight=route.constrictionIndex,pr=Number(state.probe);
  const min=route.min_A;
  el('routeStatus').textContent=route.accessible+'/'+route.count+' candidate cells have geometric exterior access · shortest route '+route.length_A+' Å · minimum clearance radius '+min.toFixed(2)+' Å (diameter '+(2*min).toFixed(2)+' Å).';
  for(let i=0;i<pos.length-1;i++)out.push({kind:'line',from:pos[i],to:pos[i+1],color:route.clearance[i]<pr+.35?'#ff9f58':'#60ffd0',radius:.16});
  if(pos.length>1)out.push({kind:'sphere',center:pos[tight].map((x,j)=>(x+pos[tight+1][j])/2),radius:.38,color:'#ff9f58',opacity:.9});
  const x=i=>14+212*i/Math.max(1,route.clearance.length-1),y=v=>70-58*v/8;
  el('routeProfile').innerHTML=`<svg viewBox="0 0 240 90" role="img" aria-label="Clearance radius along exact grid egress route"><line x1="14" x2="226" y1="${y(pr)}" y2="${y(pr)}" stroke="#f1ad68" stroke-dasharray="3 2"/><polyline fill="none" stroke="#7fefc9" stroke-width="2" points="${route.clearance.map((v,i)=>x(i).toFixed(2)+','+y(v).toFixed(2)).join(' ')}"/><circle cx="${x(tight)}" cy="${y(min)}" r="3" fill="#ff9f58"/><text x="14" y="10" fill="#abc6d8" font-size="10">8 Å cap</text><text x="14" y="84" fill="#abc6d8" font-size="10">0 Å</text><text x="226" y="84" text-anchor="end" fill="#abc6d8" font-size="10">${route.length_A} Å traveled</text><text x="226" y="${y(pr)-3}" text-anchor="end" fill="#f1ad68" font-size="9">probe radius</text></svg>`;
  return {route,routeOverlays:out};
 }

 async function render({sliceReset=true,emit=true}={}) {
  if(!d)return;
  selected=selectCandidates(d,state);const current=selected,g=d.groups.find(g=>g.key===state.group);
  el('group').value=state.group;el('site').value=state.site;el('probe').value=state.probe;el('mode').value=state.mode;el('axis').value=String(state.axis);
  el('time').textContent=g.label+' · '+current.time_ps+' ps';
  el('metrics').innerHTML=metrics(d,current);
  el('legend').innerHTML=current.layers.map(l=>`<span><i style="background:${l.color}"></i>${escapeHTML(l.name)}</span>`).join('');
  el('siteNote').textContent=current.siteRecord?.note??'All qualifying geometric candidate components across this dimer.';
  el('source').innerHTML=`<a target="_blank" rel="noopener noreferrer" href="${escapeHTML(current.source)}">Recovered ${current.time_ps} ps checkpoint</a> · ${current.fit.nCA} core Cα · aligned RMSD ${current.fit.rmsd_A.toFixed(3)} Å`;
  el('connections').innerHTML=current.neighbors.length?current.neighbors.map(n=>`<button data-cv-neighbor="${escapeHTML(n.site)}"><span>${escapeHTML(n.name)}</span><b>${n.count}</b></button>`).join(''):'<p>No qualifying shared-component neighbors for this mask in the selected checkpoint. Select a fixed region to test connectivity.</p>';
  el('connections').querySelectorAll('[data-cv-neighbor]').forEach(b=>b.onclick=()=>chooseSite(b.dataset.cvNeighbor));
  timeline();renderSlice(sliceReset);const routePayload=renderRoute(current);
  if(!emit)return;
  const meshes=current.layers.filter(l=>l.ids.length>0).map(l=>exposedVoxelMesh(l.ids,d.grid,{color:l.color,label:l.name,opacity:.43}));
  const generation=++seq;
  try { await onSelect({...current,...routePayload,mesh:meshes[0]??{kind:'mesh',vertices:[],faces:[],color:COLORS.open,opacity:.43},meshes}); }
  catch(e){if(generation===seq)el('error').textContent='Overlay unavailable: '+e.message;}
 }
 async function chooseSite(id){await init();if(!d.sites.some(s=>s.id===id)&&id!=='all')return;stop();state.site=id;state.slice=null;return render();}
 async function setFrame(group,frame){await init();if(!d.groups.some(g=>g.key===group)||frame<0||frame>=d.groups.find(g=>g.key===group).nFrames)return;stop();state.group=group;state.frame=frame;return render({sliceReset:false});}
 async function init(){
  if(d)return; if(ready)return ready;
  ready=(async()=>{const r=await fetch('data/pocket-dynamics.json');if(!r.ok)throw Error('Missing archived cavity grid');d=await r.json();try{const er=await fetch('data/workbench-egress.json');if(er.ok)egress=await er.json()}catch(e){console.warn('Egress grid unavailable',e)}
   container.classList.add('wb-cv');container.innerHTML=`
    <div class="wb-cv-header"><div><p class="wb-cv-kicker">Voxel geometry · real checkpoints</p><h3>Cavity atlas</h3></div><button data-cv="play">Play checkpoints</button></div>
    <p class="wb-cv-muted">Exposed voxel faces, not invented smooth tunnels. Every cell comes from the archived probe-center candidate masks.</p>
    <div class="wb-cv-form">
     <label>Protein condition<select data-cv="group">${d.groups.map(g=>opt(g.key,g.label)).join('')}</select></label>
     <label>Site mask<select data-cv="site">${d.sites.map(s=>opt(s.id,s.name)).join('')}${opt('all','All dimer cavities')}</select></label>
     <label>Probe radius (Å)<select data-cv="probe">${d.method.probes_A.map(p=>opt(String(p),p.toFixed(1))).join('')}</select></label>
     <label>Mesh layer<select data-cv="mode">${opt('local','Local fixed mask')}${opt('connected','Shared component extent')}${opt('recurrence','P187S vs WT recurrence')}</select></label>
    </div>
    <strong class="wb-cv-time" data-cv="time"></strong><div class="wb-cv-metrics" data-cv="metrics"></div>
    <div class="wb-cv-legend" data-cv="legend"></div>
    <p class="wb-cv-muted" data-cv="timelineLabel"></p><div class="wb-cv-timeline" data-cv="timeline"></div>
    <div class="wb-cv-subhead"><strong>Cross-section</strong><select data-cv="axis" aria-label="Cross-section normal">${AX.map((a,i)=>opt(String(i),a+' normal')).join('')}</select></div>
    <div class="wb-cv-slice"><p><span data-cv="sliceValue"></span><b data-cv="sliceArea"></b></p><input data-cv="slice" aria-label="Grid cross-section coordinate" type="range" min="0" max="10" step="1"/><div data-cv="slicePicture"></div><div data-cv="sectionProfile"></div></div>
    <p class="wb-cv-muted">Axis-aligned area counts 1 Å² per occupied cell at one grid plane. A narrow slice is not an inferred tunnel bottleneck or transport rate.</p>
    <div class="wb-cv-subhead"><strong>Geometric egress route</strong><label><input type="checkbox" data-cv="route" checked> 3D route</label></div><p class="wb-cv-muted" data-cv="routeStatus"></p><div class="wb-cv-route" data-cv="routeProfile"></div><p class="wb-cv-muted">Green: clearance above threshold; amber: near-probe constriction. Exact 1 Å axis-grid route from a candidate cell to box exterior, including solvent segment; line profile is minimum continuous edge clearance, capped at 8 Å. Neither widest path nor validated ligand transport.</p><strong>Shared component neighbors at this checkpoint</strong><div class="wb-cv-neighbors" data-cv="connections"></div>
    <p class="wb-cv-muted" data-cv="siteNote"></p><p data-cv="source" class="wb-cv-muted"></p><p data-cv="error" class="wb-cv-error"></p>
    <details><summary>Geometric limitations and provenance</summary><p>${escapeHTML(d.method.definition)}</p><p>${escapeHTML(d.method.obstacles)} ${escapeHTML(d.method.alignment)}</p><p>${escapeHTML(d.method.masks)}</p><p>${escapeHTML(d.method.recurrence)}</p><p>Shared candidate-component membership is a local grid connectivity proxy; it does not establish a viable continuous substrate tunnel. Meshes show exactly the selected union of 1 Å cells, with no interpolated geometry or inferred occupancy probability. Playback switches between recovered checkpoints only.</p></details>`;
   for(const k of ['group','probe','mode','site'])el(k).onchange=()=>{stop();state[k]=el(k).value;if(k==='group')state.frame=0;state.slice=null;el('error').textContent='';render()};
   el('axis').onchange=()=>{state.axis=Number(el('axis').value);renderSlice(true)};
   el('slice').oninput=()=>{state.slice=Number(el('slice').value);renderSlice(false)};
   el('play').onclick=play;el('route').onchange=()=>{state.route=el('route').checked;render({sliceReset:false})};
   await render();
  })().catch(e=>{container.textContent='Cavity atlas unavailable: '+e.message;ready=null;throw e;});
  return ready;
 }
 return {init,selectSite:chooseSite,setFrame,stop,getSelection:()=>selected,render};
}
