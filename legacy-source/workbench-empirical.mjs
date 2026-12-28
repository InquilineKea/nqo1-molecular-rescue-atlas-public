import {checkpointScene,compareCAlpha,displacementColor,buildVectors} from './workbench-comparison.mjs';
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(v,n=3)=>Number.isFinite(v)?v.toFixed(n):'—';
const getJSON=k=>fetch('data/'+k+'.json').then(r=>{if(!r.ok)throw Error('Missing '+k);return r.json()});
const opts=(a,fn=(x)=>[x,x])=>a.map(x=>{const [v,l]=fn(x);return '<option value="'+esc(v)+'">'+esc(l)+'</option>'}).join('');
export function reconstructSample(basis,g,i,k){
 const n=g.nAtoms*3;if(basis.length!==6*n)throw Error('Basis size mismatch');
 const out=new Float32Array(basis.subarray(0,n));
 for(let j=0;j<Math.min(5,k);j++){const x=g.scores[i][j],off=(j+1)*n;for(let q=0;q<n;q++)out[q]+=x*basis[off+q]}
 return out;
}
export function reconstructionScene(native,set,g,basis,i,k){
 const x=reconstructSample(basis,g,i,k),atoms=[],ligands=native.ligands.map(l=>({...l,atoms:[]})),fm=new Map(ligands.map(l=>[l.chain,l]));let sq=0;
 for(let j=0;j<set.nAtoms;j++){
 const a=set.atoms[j],p=Array.from(x.subarray(j*3,j*3+3));
 if(a.isFad){const l=fm.get(a.chain),r=native.ligands.find(z=>z.chain===a.chain).atoms[l.atoms.length];sq+=p.reduce((s,v,k)=>s+(v-r[k])**2,0);l.atoms.push([...p,a.element])}
 else{const r=native.atoms[atoms.length];sq+=p.reduce((s,v,k)=>s+(v-r[k])**2,0);atoms.push([...p,a.element,a.chain,a.resn,a.res,a.name])}
 }
 return {...native,id:native.id+':pca-'+k,atoms,ligands,kind:'sample reconstruction',title:'Mathematical PCA reconstruction · '+k+' / 5 directions',note:'Mean plus retained sample-PC directions; not a recovered conformation or physical trajectory.',source:null,errorRms:Math.sqrt(sq/set.nAtoms)};
}
export function makeEmpiricalMotionControls(container,{onSelect}={}){
 let data,traj,pocket,promise,stopped=false,timer=null,playing=false,token=0,cache=new Map(),basisCache=new Map(),els={};
 const e=k=>container.querySelector('[data-emp="'+k+'"]');
 const set=()=>traj.coordinateSets.find(s=>s.key===els.group.value),g=()=>data.groups.find(s=>s.key===els.group.value),pg=()=>pocket.groups.find(s=>s.key===els.group.value);
 const raw=async(s)=>{if(!cache.has(s.key))cache.set(s.key,fetch('data/'+s.coordinates).then(r=>r.arrayBuffer()).then(b=>new Float32Array(b)));return await cache.get(s.key)};
 const basis=async(s)=>{if(!basisCache.has(s.key))basisCache.set(s.key,fetch('data/'+s.basisFile).then(r=>r.arrayBuffer()).then(b=>new Float32Array(b)));return await basisCache.get(s.key)};
 function build(){
 container.classList.add('emp');
 container.innerHTML=`<div class="emp-head"><div><span>EMPIRICAL MULTISCALE MOTION</span><h3>Watch the actual protein breathe</h3><p>Use real heavy-atom coordinates from six recovered checkpoints per condition. Compare backbone, side-chain and cofactor geometry. These are snapshots, not a continuous movie or an equilibrium trajectory.</p></div><b>24 native frames</b></div>
 <div class="emp-row"><label>Archived condition<select data-emp="group"></select></label><label>Actual recovered time<select data-emp="frame"></select></label><label>Display<SELECT data-emp="kind"><option value="native">Exact native coordinates</option><option value="pca">Mathematical sample-PCA reconstruction</option></SELECT></label><label data-emp="pcwrap" hidden>Retained sample components<select data-emp="pc"></select></label></div>
 <div class="emp-row"><label>Residue color<select data-emp="color"><option value="chain">Chain identity</option><option value="shift">Cα shift from first saved checkpoint</option></select></label><label>Displacement arrows<select data-emp="arrow"><option value="off">None</option><option value="top">Top 48 Cα shifts ≥ 0.2 Å (true vector)</option></select></label><div class="emp-play"><button data-emp="prev">Previous</button> <button data-emp="play">Play native frames</button> <button data-emp="next">Next</button></div></div>
 <div data-emp="status" class="emp-status" aria-live="polite"></div>
 <div class="emp-grid"><section><h4>Observed motion across regions</h4><p>RMS heavy-atom displacement relative to the first saved frame. Measures structural change, not thermal amplitude.</p><div data-emp="regional"></div><div><i class="emp-key bb"></i> Backbone <i class="emp-key sc"></i> Side chains</div></section>
 <section><h4>Data-derived Cartesian directions</h4><p>Mean-centered, unweighted SVD of all saved heavy atoms including both FADs. Six samples admit at most five directions; no frequencies, energies or kinetics.</p><div data-emp="spectrum"></div><div data-emp="score"></div><p class="emp-note">Use reconstruction to remove higher-order sample detail. It is not a physically relaxed structure, and the sign of each sample component is arbitrary.</p></section></div>
 <details open><summary>FAD-relative structural motion</summary><p>Exact native nearest heavy-atom distance from each FAD to selected residue; sample minimum/maximum and signed change from first recovered frame. Neither covalent bonds nor chemical turnover inferred.</p><div class="emp-table" data-emp="fad"></div></details><small data-emp="source" class="emp-note"></small>`;
 for(const k of ['group','frame','kind','pcwrap','pc','color','arrow','prev','play','next','status','regional','spectrum','score','fad','source'])els[k]=e(k);
 }
 function stopPlayback(){clearTimeout(timer);timer=null;playing=false;if(els.play)els.play.textContent=els.kind.value==='native'?'Play native frames':'Play sample reconstructions'}
 function setFrames(){els.frame.innerHTML=opts(g().times.map((t,i)=>[i,t+' ps']),x=>x);els.pc.innerHTML=opts([0,1,2,3,4,5],k=>[k,k+' / 5 directions']);els.pc.value='2';els.frame.value='0'}
 async function render(){
 if(stopped||!data)return;const n=++token,s=set(),d=g(),i=+els.frame.value,k=+els.pc.value,isPca=els.kind.value==='pca';els.pcwrap.hidden=!isPca;
 els.status.textContent='Preparing archived geometry…';
 try{
 const arr=await raw(s),native=checkpointScene(s,pg(),arr,i),first=checkpointScene(s,pg(),arr,0);
 let scene=isPca?reconstructionScene(native,s,d,await basis(d),i,k):native;
 if(n!==token||stopped)return;let cmp=compareCAlpha(first,scene);
 scene={...scene,overlays:els.arrow.value==='top'?buildVectors(cmp.rows,'','top',1,.2):[],residueColors:els.color.value==='shift'?Object.fromEntries(cmp.rows.map(r=>[r.key,displacementColor(r.d,2)])):undefined,preferredColorMode:els.color.value==='shift'?'custom':'chain'};
 els.status.textContent=native.title+' · '+s.nAtoms+' heavy atoms · '+(isPca?'mathematical reconstruction; per-atom error '+fmt(scene.errorRms)+' Å vs exact saved frame':'actual recovered protein and both FADs')+' · Cα RMS shift '+fmt(cmp.rmsd)+' Å vs first saved frame.';
 const mx=Math.max(.1,...d.regions.flatMap(r=>[r.backbone[i]||0,r.sidechain[i]||0]));
 els.regional.innerHTML=d.regions.map(r=>`<div class="emp-region"><span>${esc(r.name)}</span><div><i class="bb" style="width:${100*(r.backbone[i]||0)/mx}%"></i><b>${fmt(r.backbone[i],2)} Å</b></div><div><i class="sc" style="width:${100*(r.sidechain[i]||0)/mx}%"></i><b>${fmt(r.sidechain[i],2)} Å</b></div></div>`).join('');
 const cum=d.fractions.reduce((a,v,j)=>a+(j<k?v:0),0);
 els.spectrum.innerHTML=d.fractions.map((v,j)=>`<div class="emp-pc"><b>PC${j+1}</b><div><i style="width:${100*v}%;background:${isPca&&j>=k?'#526477':'#6ad0ec'}"></i></div><span>${fmt(100*v,1)}%</span></div>`).join('')+(isPca?'<p>Retained sample variance: '+fmt(cum*100,1)+'%</p>':'');
 els.score.innerHTML='<p>Selected frame scores (Cartesian Å): '+d.scores[i].map((x,j)=>'PC'+(j+1)+' '+fmt(x,1)).join(' · ')+'</p>';
 const f=d.cofactorDistances.slice().sort((a,b)=>Math.abs(b.distances_A[i]-b.distances_A[0])-Math.abs(a.distances_A[i]-a.distances_A[0]));
 els.fad.innerHTML='<table><thead><tr><th>Cofactor</th><th>Residue</th><th>Selected frame</th><th>Change vs first</th><th>Sample range</th></tr></thead><tbody>'+f.map(r=>{const a=r.distances_A,delta=a[i]-a[0];return '<tr><td>FAD '+esc(r.fad)+'</td><td>'+esc(r.residue)+'</td><td>'+fmt(a[i])+' Å</td><td>'+(delta>0?'+':'')+fmt(delta)+' Å</td><td>'+fmt(Math.min(...a))+' – '+fmt(Math.max(...a))+' Å</td></tr>'}).join('')+'</tbody></table>';
 els.source.innerHTML='Native coordinate source: <a href="'+esc(native.source)+'" target="_blank" rel="noopener">'+native.time_ps+' ps checkpoint</a>. Regional bars and FAD table always use exact native geometry, even during PCA reconstruction.';
 await onSelect?.({scene,center:null,radius:32,metadata:{title:native.title,label:isPca?'SAMPLE PCA RECONSTRUCTION':'RECOVERED NATIVE CHECKPOINT',note:isPca?'Mathematical Cartesian sample reconstruction; not a physical intermediate.':'Archived structural checkpoint; no fabricated motion or inferred mode frequency.',colorMode:scene.preferredColorMode,group:s.key,frame:i}});
 }catch(e){if(n===token){els.status.textContent='Unable to load archived motion: '+e.message;console.error(e)}}
 }
 async function step(dir){els.frame.value=String((+els.frame.value+dir+g().nFrames)%g().nFrames);await render()}
 function toggle(){if(playing){stopPlayback();return}playing=true;els.play.textContent='Freeze';const tick=async()=>{if(stopped||!playing)return;await step(1);if(!stopped&&playing)timer=setTimeout(tick,1250)};timer=setTimeout(tick,300)}
 async function init(){stopped=false;if(!promise){build();promise=Promise.all(['empirical-motion','trajectory','pocket-dynamics'].map(getJSON)).then(([d,t,p])=>{data=d;traj=t;pocket=p;els.group.innerHTML=opts(d.groups,x=>[x.key,x.name]);els.group.value='oxP';setFrames();els.group.onchange=()=>{stopPlayback();setFrames();render()};for(const k of ['frame','kind','pc','color','arrow'])els[k].onchange=()=>{stopPlayback();render()};els.prev.onclick=()=>{stopPlayback();step(-1)};els.next.onclick=()=>{stopPlayback();step(1)};els.play.onclick=toggle})}await promise;await render()}
 async function select(o={}){if(!promise)await init();else await promise;stopped=false;stopPlayback();if(typeof o==='string')o={group:o};if(o.group&&data.groups.some(g=>g.key===o.group)){els.group.value=o.group;setFrames()}if(Number.isInteger(o.frame)&&o.frame>=0&&o.frame<g().nFrames)els.frame.value=String(o.frame);if(o.kind==='pca'||o.kind==='native')els.kind.value=o.kind;await render()}
 return {init,stop(){stopped=true;token++;stopPlayback()},select,refresh:render};
}
