const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(x,n=2)=>Number.isFinite(x)?x.toFixed(n):'—';
const pct=x=>Number.isFinite(x)?fmt(x,2)+'%':'—';
export const statusLabel=s=>({modeled:'Geometric model',held_overlap:'Held: hard overlap',held_sparse:'Held: fewer independent constraints',held_rigid_rank:'Held: rigid fit rank deficient'}[s]||s);
const gradient=(x,max)=>Number.isFinite(x)?'hsl('+Math.round(210-165*Math.pow(Math.min(1,Math.max(0,x/max)),.55))+' 77% '+Math.round(27+33*Math.min(1,x/max))+'%)':'#212e42';
const chartLimit=x=>{x=Math.max(.001,x);const a=10**Math.floor(Math.log10(x));return Math.ceil(x/a)*a};
const med=a=>{if(!a.length)return null;const b=[...a].sort((x,y)=>x-y);return (b[Math.floor((b.length-1)/2)]+b[Math.ceil((b.length-1)/2)])/2};
const metric=(v,name)=>name==='Dimer opening'?v.seamPctReduction:v.regions[name]?.pctReduction;
export function summarizeLead(lead,region,k=1,group='all'){
 const rows=lead.rows.filter(q=>group==='all'||q.frame===group||q.frame.startsWith(group+'-'));
 const a=rows.filter(q=>q.status==='modeled'), nums=a.map(q=>metric(q.values[k],region)).filter(Number.isFinite);
 return {total:rows.length,n:a.length,min:nums.length?Math.min(...nums):null,max:nums.length?Math.max(...nums):null,median:med(nums),nOverlap:rows.filter(q=>q.status==='held_overlap').length};
}
export function fieldAt(data,buf,row,k){
 if(row.status!=='modeled'||!Number.isInteger(row.byteOffset))return null;
 const length=data.canonical.length,offset=row.byteOffset+k*length*4;
 if(offset<0||offset+4*length>buf.byteLength)throw Error('Field offset out of bounds');
 return new Float32Array(buf,offset,length);
}
export function pairedDifferences(lead,region,k){
 const map=new Map(lead.rows.map(q=>[q.frame+' '+q.placement,q]));
 const out=[];
 for(const g of lead.rows.filter(q=>q.placement==='global')){
  let l=map.get(g.frame+' local'),x=g.status==='modeled'?metric(g.values[k],region):null,y=l?.status==='modeled'?metric(l.values[k],region):null;
  out.push({frame:g.frame,a:x,b:y,diff:Number.isFinite(x)&&Number.isFinite(y)?y-x:null,globalStatus:g.status,localStatus:l?.status});
 }
 return out;
}
export function mountLigandMechanics17(container,{openPage=()=>{},onSelect=()=>{}}={}){
 let root=typeof container==='string'?document.querySelector(container):container,dead=false,d=null,buff=null;
 if(!root)throw Error('Ligand mechanics container missing');
 root.classList.add('lm17');
 root.innerHTML='<p class="lm17loading">Loading matched receptor and pose mechanics…</p>';
 const abort=new AbortController();
 const ctrl={lead:null,frame:'archive',placement:'archive',k:1,region:'FAD loop',group:'all',anchor:'A:187',selected:'A:187'};
 const el=q=>root.querySelector(q);
 const current=()=>d?.leads.find(x=>x.key===ctrl.lead);
 const row=()=>current()?.rows.find(q=>q.frame===ctrl.frame&&q.placement===ctrl.placement);
 const frame=()=>d.frames.find(f=>f.key===ctrl.frame);
 const vals=()=>row()?.values?.[ctrl.k];
 function scaffold(){
  root.innerHTML=`<header class="lm17hero"><div><p class="lm17kicker">Matched counterfactual · freely moving ligand</p><h2>Which rescue pose changes the dimer’s mechanics?</h2><p>Compare the same NQO1 coordinates with and without an additional geometric contact network. Explore the FAD loop, dimer seam and degradation-sensitive tail instead of treating a docking score as rescue.</p></div><div class="lm17card lm17caveat"><b>Model, not molecular dynamics</b><p>We have not assigned a validated ligand force field. These perturbations quantify sensitivity to hypothetical contacts, not binding, restoration of activity or protein lifetime.</p></div></header>
  <div class="lm17controls"><label>Exact archived ligand<select data-lm17="lead"></select></label><label>Matched receptor geometry<select data-lm17="frame"></select></label><label>Contact placement<select data-lm17="placement"></select></label><label>Arbitrary spring strength<select data-lm17="strength"></select></label><label>Applied model load<select data-lm17="anchor"></select></label></div>
  <div data-lm17="gate"></div>
  <div data-lm17="detail"></div>
  <section class="lm17card"><div class="lm17flex"><div><h3>Pose sensitivity across actual structural checkpoints</h3><p>Both global and local rigid transfer of this archived pose. Each has its own matched no-contact baseline. Select a checkpoint to inspect the geometry; held results remain visible.</p></div><label>Region<select data-lm17="region"></select></label></div><div data-lm17="sensitivity"></div></section>
  <section class="lm17card"><div class="lm17flex"><div><h3>Across the archive</h3><p>Compare conditional model response and geometry coverage, rather than ranking by one rescue score. Sorted by median for the selected metric; ranges describe model scenarios only.</p></div><label>Receptor subset<select data-lm17="group"><option value="all">All placements</option><option value="archive">Exact archive only</option><option value="oxP">P187S oxidized</option><option value="redP">P187S reduced</option><option value="oxWT">WT oxidized</option><option value="redWT">WT reduced</option></select></label></div><div data-lm17="ranking"></div></section>
  <details class="lm17card"><summary>How are these matched estimates calculated?</summary><dl>${Object.entries(d.method).map(([k,v])=>'<dt>'+esc(k)+'</dt><dd>'+esc(v)+'</dd>').join('')}</dl><p>Data SHA-256: <code>${esc(d.binary.sha256)}</code>. A row is never silently converted from missing to zero.</p></details>`;
  el('[data-lm17=lead]').innerHTML=d.leads.map(q=>`<option value="${esc(q.key)}">${esc(q.id)} · ${esc(q.site)}</option>`).join('');
  el('[data-lm17=frame]').innerHTML=d.frames.map(f=>`<option value="${f.key}">${esc(f.label)}</option>`).join('');
  el('[data-lm17=strength]').innerHTML=d.scales.map((k,i)=>`<option value="${i}">${i===0?'Weak':i===1?'Medium':'Strong'} · k=${k}</option>`).join('');
  el('[data-lm17=region]').innerHTML=[...d.regions,'Dimer opening'].map(r=>`<option>${esc(r)}</option>`).join('');
  el('[data-lm17=anchor]').innerHTML=['A','B'].flatMap(c=>[187,80,247,271].map(n=>`<option>${c}:${n}</option>`)).join('');
  for(const [name,key] of [['lead','lead'],['frame','frame'],['placement','placement'],['strength','k'],['region','region'],['group','group'],['anchor','anchor']]){
   const control=el('[data-lm17='+name+']');
   control.onchange=()=>{ctrl[key]=name==='strength'?Number(control.value):control.value;refresh()};
  }
  root.addEventListener('click',click);
 }
 function click(e){
   let a=e.target.closest('[data-lm17-action]');if(!a||!root.contains(a))return;
   if(a.dataset.lm17Action==='selectLead'){ctrl.lead=a.dataset.key;refresh();root.scrollIntoView({block:'start',behavior:'smooth'})}
   if(a.dataset.lm17Action==='selectFrame'){ctrl.frame=a.dataset.frame;ctrl.placement=a.dataset.placement;refresh();el('[data-lm17=gate]').scrollIntoView({block:'center',behavior:'smooth'})}
   if(a.dataset.lm17Action==='residue'&&d.canonical.includes(a.dataset.key)){ctrl.selected=a.dataset.key;renderDetails();onSelect(ctrl.selected)}
   if(a.dataset.lm17Action==='workbench'){
    let f=frame();openPage('workbench',{lead:ctrl.lead,residue:ctrl.selected,...(f.group!=='archive'?{group:f.group,frame:f.frame,placement:ctrl.placement}: {})});
   }
 }
 function sync(){
   const placements=ctrl.frame==='archive'?['archive']:['global','local'];if(!placements.includes(ctrl.placement))ctrl.placement=placements[placements.length-1];
   el('[data-lm17=placement]').innerHTML=placements.map(x=>`<option>${x}</option>`).join('');
   for(const [name,key] of [['lead','lead'],['frame','frame'],['placement','placement'],['strength','k'],['region','region'],['group','group'],['anchor','anchor']])el('[data-lm17='+name+']').value=ctrl[key];
 }
 function refresh(){if(dead)return;sync();renderDetails();renderSensitivity();renderRanking()}
 function renderDetails(){
  const L=current(),q=row(),f=frame(),v=vals();if(!q)return;
  const held=q.status!=='modeled';
  el('[data-lm17=gate]').innerHTML=`<div class="lm17gate ${held?'hold':'model'}"><b>${esc(L.id)} · ${esc(f.label)} · ${esc(statusLabel(q.status))}</b><span>${q.contacts.length} contacted residues · ${q.hardAtoms} ligand heavy atoms with hard overlaps · minimum gap ${fmt(q.minGap)} Å · FAD gap ${fmt(q.minFadGap)} Å ${q.constraintRank!=null?'· '+q.constraintRank+' retained constraints':''}</span><small>Pose source: ${esc(L.source)}. ${esc(L.parameterStatus)}.</small><button data-lm17-action="workbench">Open selected residue & ligand in 3D ↗</button></div>`;
  const contacts=q.contacts.map(c=>`<button data-lm17-action="residue" data-key="${c.residue}" class="${c.residue===ctrl.selected?'selected':''}" ${d.canonical.includes(c.residue)?'':'disabled'} title="Ligand heavy atom ${c.atom} ↔ ${esc(c.proteinElement)} · nearest ${fmt(c.distance)} Å">${c.residue}<small>${fmt(c.distance)} Å</small></button>`).join('');
  if(held){
    el('[data-lm17=detail]').innerHTML=`<section class="lm17card"><h3>No compliance estimate admitted for this placement</h3><p>${esc(statusLabel(q.status))}. The model will not infer a mechanical effect from this failed geometry. Select another placement or a reference pose.</p><div class="lm17contacts">${contacts||'No residue contacts'}</div></section>`;return;
  }
  const barMax=chartLimit(Math.max(v.seamPctReduction,...d.regions.map(r=>v.regions[r].pctReduction)));
  const bars=d.regions.map(r=>{const z=v.regions[r],v0=q.values[0].regions[r],v2=q.values[2].regions[r],a=v.regions['A '+r],b=v.regions['B '+r];return `<div class="lm17metric"><b>${esc(r)}</b><div class="lm17bar"><i style="width:${Math.min(100,100*z.pctReduction/barMax)}%"></i></div><strong>${pct(z.pctReduction)}</strong><small>Trace: ${fmt(z.before,4)} → ${fmt(z.after,4)} model units · ${z.n} residues</small><small>A ${pct(a?.pctReduction)} / B ${pct(b?.pctReduction)} · k sensitivity ${pct(v0.pctReduction)}–${pct(v2.pctReduction)}</small></div>`}).join('');
  const response=v.loadResponsePctChange[ctrl.anchor]||{};
  const signedMax=chartLimit(Math.max(0,...Object.values(response).map(Math.abs)));
  const field=fieldAt(d,buff,q,ctrl.k);
  const selected=field[d.canonical.indexOf(ctrl.selected)], fieldMax=chartLimit(Math.max(...Array.from(field).filter(Number.isFinite)));
  const track=['A','B'].map(c=>`<div class="lm17track"><strong>Chain ${c}</strong><div>${d.canonical.map((key,i)=>key.startsWith(c+':')?`<button data-lm17-action="residue" data-key="${key}" title="${key}: ${pct(field[i])} trace reduction" aria-label="${key}: ${pct(field[i])}" style="background:${gradient(field[i],fieldMax)}" class="${key===ctrl.selected?'selected':''}"></button>`:'').join('')}</div></div>`).join('');
  el('[data-lm17=detail]').innerHTML=`<div class="lm17grid"><section class="lm17card"><p class="lm17kicker">Same receptor · no-contact vs pose</p><h3>Compliance reduction by region</h3><div class="lm17big"><strong>${pct(v.globalPctReduction)}</strong><span>global trace reduction</span></div><p><small>Bars auto-scale to 0–${fmt(barMax,3)}% to reveal small model changes. Read the absolute percentages, not the bar lengths across ligands.</small></p>${bars}<div class="lm17metric"><b>Dimer contact opening</b><div class="lm17bar"><i style="width:${100*v.seamPctReduction/barMax}%"></i></div><strong>${pct(v.seamPctReduction)}</strong><small>Directional relative motion across ${v.seamPairs} opposed-chain heavy-atom contact pairs.</small></div><small>Positive compliance reductions are built into this positive-spring model. They do not constitute evidence of actual rigidity or improved stability.</small></section>
  <section class="lm17card"><p class="lm17kicker">Remote mechanical response</p><h3>What changes when ${ctrl.anchor} is perturbed?</h3><p>Signed change of directional-isotropic RMS response under the same model load. Positive = predicted increase; negative = decrease. Unlike trace reduction, this can have either sign. Symmetric bar scale: ±${fmt(signedMax,3)}%.</p>${d.regions.map(r=>{let x=response[r];return `<div class="lm17signed"><b>${esc(r)}</b><div><i class="${x<0?'negative':'positive'}" style="width:${50*Math.min(Math.abs(x??0)/signedMax,1)}%"></i></div><strong>${Number.isFinite(x)&&x>=0?'+':''}${pct(x)}</strong></div>`}).join('')}<p class="lm17kicker">Contact geometry · nearest ligand-heavy atom</p><div class="lm17contacts">${contacts}</div></section></div>
  <section class="lm17card"><h3>Residue-level compliance map</h3><p>Click a residue to inspect it in 3D. Canonical positions only; extra observed noncanonical termini remain in the mechanical network but are not drawn here. Auto-scaled color for this specific placement: blue = 0%, warm amber = ${fmt(fieldMax,3)}%; gray = unavailable, not zero. Tiny absolute changes can look vivid on this scale. ${ctrl.selected} currently shows <b>${pct(selected)}</b> model trace reduction.</p><div class="lm17trackScroller">${track}</div><div class="lm17legend">0% <i></i> ${fmt(fieldMax,3)}%</div><button data-lm17-action="workbench">Open ${ctrl.selected} with ${esc(L.id)} in structure viewer ↗</button></section>`;
 }
 function renderSensitivity(){
  let L=current(),rows=pairedDifferences(L,ctrl.region,ctrl.k),counts=rows.filter(q=>Number.isFinite(q.diff)),max=Math.max(.01,...rows.flatMap(a=>[a.a,a.b]).filter(Number.isFinite));
  let html='<table><thead><tr><th>Actual checkpoint</th><th>Global fixed</th><th>Local rigid fit</th><th>Local − global (pp)</th></tr></thead><tbody>';
  for(let q of rows){
    let f=d.frames.find(f=>f.key===q.frame);
    const cell=(x,s,pl)=>`<button class="lm17micro ${!Number.isFinite(x)?'unavailable':''}" data-lm17-action="selectFrame" data-frame="${q.frame}" data-placement="${pl}" title="${esc(statusLabel(s))}"><i style="width:${Number.isFinite(x)?100*x/max:0}%"></i><span>${Number.isFinite(x)?pct(x):esc(statusLabel(s))}</span></button>`;
    html+=`<tr><td>${esc(f.label)}</td><td>${cell(q.a,q.globalStatus,'global')}</td><td>${cell(q.b,q.localStatus,'local')}</td><td>${Number.isFinite(q.diff)?(q.diff>=0?'+':'')+fmt(q.diff):'—'}</td></tr>`;
  }
  el('[data-lm17=sensitivity]').innerHTML=`<p><b>${counts.length}/${rows.length}</b> checkpoint pairs admitted in both transfer modes; paired differences are not inferable for other rows.</p><div class="lm17table">${html+'</tbody></table>'}</div>`;
 }
 function renderRanking(){
   let data=d.leads.map(q=>({...summarizeLead(q,ctrl.region,ctrl.k,ctrl.group),id:q.id,key:q.key,site:q.site})).sort((a,b)=>(b.median??-Infinity)-(a.median??-Infinity)||a.id.localeCompare(b.id));
   el('[data-lm17=ranking]').innerHTML=`<div class="lm17table"><table><thead><tr><th>Exact ligand</th><th>Matched placements</th><th>Hard-overlap holds</th><th>Median reduction</th><th>Scenario range</th></tr></thead><tbody>${data.map(q=>`<tr><td><button data-lm17-action="selectLead" data-key="${esc(q.key)}" class="${ctrl.lead===q.key?'selected':''}">${esc(q.id)} <small>${esc(q.site)}</small></button></td><td>${q.n}/${q.total}</td><td>${q.nOverlap}</td><td>${fmt(q.median)}%</td><td>${fmt(q.min)}–${fmt(q.max)}%</td></tr>`).join('')}</tbody></table></div>`;
 }
 const ready=Promise.all([fetch(new URL('./data/ligand-mechanics17.json',import.meta.url),{signal:abort.signal}).then(r=>{if(!r.ok)throw Error('Missing model index');return r.json()}),fetch(new URL('./data/ligand-mechanics17.f32',import.meta.url),{signal:abort.signal}).then(r=>{if(!r.ok)throw Error('Missing fields');return r.arrayBuffer()})]).then(([j,b])=>{
  if(dead)return;d=j;buff=b;if(b.byteLength!==d.binary.bytes)throw Error('Wrong field file length');ctrl.lead=d.leads.find(q=>q.id==='RA608')?.key||d.leads[0].key;scaffold();refresh();
 }).catch(e=>{if(!dead)root.innerHTML='<p role="alert">Could not load ligand mechanics: '+esc(e.message)+'</p>'});
 return {ready,stop(){dead=true;abort.abort();root.removeEventListener('click',click)},selectLead(key){ctrl.lead=key;if(d)refresh()},selectResidue(key){ctrl.selected=key;if(d)renderDetails()}};
}
