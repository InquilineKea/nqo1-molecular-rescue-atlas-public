const esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(x,d=2)=>Number.isFinite(x)?x.toFixed(d):'Not available';
const safe=x=>Number.isFinite(x);
const clamp=x=>Math.min(1,Math.max(0,x));
const MISSING='#253146', TRACKS=[
 ['seq','Sequence','Canonical position · exact model residue when coordinates exist'],
 ['ss','Secondary structure','Original PDB annotation · H helix / E sheet / L not annotated'],
 ['curated','UniProt features','Reviewed P15559 sequence annotations · color separates FAD/substrate/PTM/variant/CTD features'],
 ['land','Landmarks','P187S mutation site, H80/E247 suppressor positions, K262/K271 seam and tail'],
 ['fad','FAD proximity','Nearest heavy atom of either FAD · deep blue far → amber ≤4.5 Å'],
 ['pocket','Pocket membership','Archived SiteMap and ensemble nominations, not validated binding sites'],
 ['ifc','Dimer interface','Distinct opposite-chain neighbors within 4.5 Å · 0–10+'],
 ['sasa','Exposure','Geometric heavy-atom SASA, including cofactor/ligand occlusion · 0–180+ Å²'],
 ['rmsf','MD flexibility','Cα RMSF from six real saved checkpoints · 0–1.5+ Å'],
 ['mechanics','Mechanical response','Full-mode isotropic unit load, normalized color relative to maximum in selected field']
];
const landmarks={57:'Cofactor loop 57–66',66:'Cofactor loop 57–66',80:'H80R suppressor',118:'Glu118 active-site landmark',127:'Catalytic entrance loop 127–134',134:'Catalytic entrance loop 127–134',162:'His162 active-site landmark',187:'P187S',247:'E247Q suppressor',262:'Lys262 seam',271:'Lys271 tail'};
const targetLabel=n=>landmarks[n]||((n>=57&&n<=66)?'Cofactor loop 57–66':(n>=127&&n<=134)?'Catalytic entrance loop 127–134':'');
function mix(a,b,x){x=clamp(x);let p=[0,2,4].map(i=>Math.round(parseInt(a.slice(i,i+2),16)*(1-x)+parseInt(b.slice(i,i+2),16)*x));return '#'+p.map(v=>v.toString(16).padStart(2,'0')).join('')}
const seqColor=(aa,chain,observed)=>!observed?MISSING:chain==='A'?'#206d78':'#765aa5';
const ssColors={H:'#ef786d',E:'#79b1df',L:'#40546b'};
const featuresAt=(data,n)=>(data.uniprot?.features||[]).filter(f=>f.start<=n&&n<=f.end);
const featureName=f=>f.type+(f.ligand?' · '+f.ligand:'')+(f.description?' · '+f.description:'');
const pocketID=r=>/^(std\d|sh\d|E\d{2}|raRegion)$/.test(r);
const pocketMembership=m=>m.filter(pocketID);
function colorScale(x,max){return safe(x)?mix('233a5e','f5ab58',Math.sqrt(clamp(x/(max||1)))):MISSING}
export function trackColor(data,modelId,mdId,load,track,key){
 const m=data.models[modelId],r=m?.rows[key],g=data.md[mdId],n=Number(key.split(':')[1]), chain=key[0],region=data.membership[key]||[];
 if(track==='seq')return seqColor(r?.aa,chain,Boolean(r));
 if(track==='ss')return r?ssColors[r.ss]||MISSING:MISSING;
 if(track==='curated'){let features=featuresAt(data,n);if(features.some(f=>f.ligand==='FAD'))return '#edba5e';if(features.some(f=>f.ligand==='substrate'))return '#aee3ea';if(features.some(f=>f.type==='Modified residue'))return '#8bceed';if(features.some(f=>f.type==='Natural variant'))return '#ef83be';if(features.some(f=>f.type==='Mutagenesis'))return '#ae9bed';if(features.length)return '#425968';return '#273649'}
 if(track==='land'){if(n===187)return '#ff759c';if(n===80||n===247)return '#8aefca';if(n===262||n===271)return '#e9c65d';if(targetLabel(n))return '#b786d6';return '#273649'}
 if(track==='fad')return r?mix('263758','efba65',clamp((10-Math.min(...r.fad))/8)):MISSING;
 if(track==='pocket'){let p=pocketMembership(region);if(!p.length)return '#273649';let a=data.regions.find(x=>x.id===p[0]);return a?.color?.startsWith('#')?a.color:'#7fcad8'}
 if(track==='ifc')return r?colorScale(r.ifc,10):MISSING;
 if(track==='sasa')return r?colorScale(r.sasa,180):MISSING;
 if(track==='rmsf')return colorScale(g?.rows[key],1.5);
 if(track==='mechanics'){let field=m?.mechanics?.loads[load],max=field?Math.max(...Object.values(field)):0;return colorScale(field?.[key],max)}
 return MISSING;
}
export function residueRecord(data,modelId,mdId,load,key){
 let r=data.models[modelId]?.rows[key], n=Number(key.split(':')[1]), md=data.md[mdId], region=data.membership[key]||[], mechanics=data.models[modelId]?.mechanics?.loads[load];
 return {key,n,chain:key[0],referenceAA:data.referenceSequence[n-1],observedAA:r?.aa??null,hasCoordinates:Boolean(r),ss:r?.ss??null,fad:r?.fad??null,interfaceCount:r?.ifc??null,interfacePartners:r?.ifKeys??[],sasa:r?.sasa??null,sidechainSasa:r?.sc??null,nzSasa:r?.nz??null,ca:r?.ca??null,pockets:pocketMembership(region),regions:region,rmsf:md?.rows[key]??null,mdCondition:mdId,mechanicalResponse:mechanics?.[key]??null,mechanicalLoad:load,landmark:targetLabel(n),curated:featuresAt(data,n),historicalLysineASA:data.historicalLysineASA[key]||[]};
}
function titleFor(track,r,d){
 if(track==='seq')return r.key+' '+(r.observedAA||r.referenceAA)+' '+(r.hasCoordinates?'':'(reference identity only; no model coordinates)');
 if(track==='ss')return r.ss?({H:'Annotated helix',E:'Annotated sheet',L:'No HELIX/SHEET annotation'}[r.ss]):'No model coordinates';
 if(track==='curated')return r.curated.map(featureName).join('; ')||'No UniProt feature annotation';
 if(track==='land')return r.landmark||'Not nominated as a landmark';
 if(track==='fad')return r.fad?'FAD site 1: '+fmt(r.fad[0])+' Å · site 2: '+fmt(r.fad[1])+' Å':'No FAD distance';
 if(track==='pocket')return r.pockets.map(id=>d.regions.find(x=>x.id===id)?.short||id).join(', ')||'Not in nominated pocket masks';
 if(track==='ifc')return safe(r.interfaceCount)?r.interfaceCount+' opposite-chain residue neighbors':'Missing coordinates';
 if(track==='sasa')return safe(r.sasa)?fmt(r.sasa)+' Å² calculated SASA':'No SASA';
 if(track==='rmsf')return safe(r.rmsf)?fmt(r.rmsf,3)+' Å · '+r.mdCondition:'No archived RMSF';
 if(track==='mechanics')return safe(r.mechanicalResponse)?fmt(r.mechanicalResponse,7)+' model units · load '+r.mechanicalLoad:'No exact compliance model/load';
 return '';
}
const labelSS={H:'Helix (annotated)',E:'Sheet (annotated)',L:'Not annotated helix/sheet'};
export function makeResidueTracks(container,{onSelect=()=>{},onColor=null}={}){
 let data=null,loading=null,model='archive',mdId='oxP',load='A:187',selection='A:187',scale='overview',root=container,modelContext='';
 if(typeof root==='string')root=document.querySelector(root);
 if(!root)throw Error('Residue track container missing');
 const el=q=>root.querySelector(q);
 function scaffold(){
 root.classList.add('wbtracks');
 root.innerHTML=`<div class="wt-head"><div><p class="wt-kicker">Linked sequence explorer · both protomers</p><h3>From sequence to structure</h3><p>Click any colored cell to select the exact canonical residue in the molecular viewport. A blank/hatched cell means unavailable, not zero.</p></div><div class="wt-selected" data-wt="selected"></div></div>
 <div class="wtControls"><label>Jump to residue <div class="wtJump"><input data-wt="jump" spellcheck="false" placeholder="A:187" aria-label="Canonical residue"><button data-wt="go">Locate</button></div></label><label>Track zoom<select data-wt="zoom"><option value="overview">Compact overview</option><option value="detail">Amino-acid letters</option></select></label><label>Archived RMSF condition<select data-wt="md"></select></label><label>Mechanical perturbation<select data-wt="load"></select></label>${onColor?'<label>Paint structure by<select data-wt="paint"><option value="">Choose track</option>'+TRACKS.filter(a=>a[0]!=='seq').map(([k,l])=>'<option value="'+k+'">'+l+'</option>').join('')+'</select></label>':''}</div>
 <div class="wtLegend"><span class="wtSw" style="--sw:#206d78">Chain A</span><span class="wtSw" style="--sw:#765aa5">Chain B</span><span class="wtSw" style="--sw:#ef786d">Helix</span><span class="wtSw" style="--sw:#79b1df">Sheet</span><span class="wtSw" style="--sw:#ff759c">P187S</span><span class="wtSw" style="--sw:#8aefca">Suppressor</span><span class="wtGrad">Low <i></i> High</span><span class="wtSw" style="--sw:#edba5e">UniProt FAD</span><span class="wtSw" style="--sw:#aee3ea">Substrate</span><span>Gray = missing · SS L = unannotated</span></div>
 <div class="wtContext" data-wt="context"></div><div class="wtScroll" data-wt="scroll" tabindex="0" aria-label="Scrollable amino-acid annotation tracks, chain A and B"><div class="wtGrid" data-wt="grid"></div></div>
 <p class="wtHelp">Move horizontally for all 274 positions. Arrow keys navigate from a selected amino acid; Ctrl/Cmd + scroll can be replaced by the track zoom toggle. Click the track labels for their methods.</p>
 <div data-wt="detail"></div>
 <details class="wtMethods"><summary>Data sources, scales and limitations</summary><dl>${Object.entries(data.method).map(([k,v])=>'<dt>'+esc(k)+'</dt><dd>'+esc(v)+'</dd>').join('')}</dl></details>`;
 el('[data-wt=md]').innerHTML=Object.entries(data.md).map(([k,g])=>`<option value="${k}">${esc(g.genotype.replace(/_/g,' '))} · ${esc(g.redox)} · n=${g.nFrames}</option>`).join('');
 el('[data-wt=md]').value=mdId;
 el('[data-wt=load]').innerHTML=['A','B'].flatMap(c=>[187,80,247,271].map(n=>`<option value="${c}:${n}">${c}:${n} · ${esc(targetLabel(n))}</option>`)).join('');
 el('[data-wt=load]').value=load;
 el('[data-wt=jump]').addEventListener('keydown',e=>{if(e.key==='Enter')go()});
 el('[data-wt=go]').onclick=go;
 el('[data-wt=zoom]').onchange=e=>{scale=e.target.value;renderGrid();select(selection)};
 el('[data-wt=md]').onchange=e=>{mdId=e.target.value;renderGrid();select(selection,{scroll:false});paint()};
 el('[data-wt=load]').onchange=e=>{load=e.target.value;renderGrid();select(selection,{scroll:false});paint()};
 el('[data-wt=paint]')?.addEventListener('change',paint);
 root.addEventListener('click',e=>{let b=e.target.closest('[data-wt-res]');if(b&&root.contains(b)){choose(b.dataset.wtRes)}});
 root.addEventListener('keydown',e=>{if(!e.target.matches('[data-wt-res]')||!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown'].includes(e.key))return;
   e.preventDefault();let n=Number(selection.split(':')[1]),c=selection[0];
   if(e.key==='ArrowLeft')n=Math.max(1,n-1);if(e.key==='ArrowRight')n=Math.min(274,n+1);if(e.key==='ArrowUp'||e.key==='ArrowDown')c=c==='A'?'B':'A';choose(c+':'+n);el('[data-wt-row="seq"] [data-wt-res="'+c+':'+n+'"]')?.focus({preventScroll:true});
 });
 }
 function go(){let v=el('[data-wt=jump]').value.trim().toUpperCase();if(/^\d+$/.test(v))v=selection[0]+':'+v;if(!data.keys.includes(v)){el('[data-wt=jump]').setCustomValidity('Enter A:1–274 or B:1–274');el('[data-wt=jump]').reportValidity();return}el('[data-wt=jump]').setCustomValidity('');choose(v)}
 function choose(key){select(key);onSelect(key)}
 function cell(track,key){
   let r=residueRecord(data,model,mdId,load,key),c=trackColor(data,model,mdId,load,track,key),txt='';
   if(track==='seq')txt=scale==='detail'?(r.observedAA||r.referenceAA||'?'):'';
   if(track==='land'&&[80,187,247,262,271].includes(r.n))txt=scale==='detail'?'•':'';
   let missing=track==='seq'||track==='ss'||track==='fad'||track==='ifc'||track==='sasa'? !r.hasCoordinates:track==='rmsf'? !safe(r.rmsf):track==='mechanics'?!safe(r.mechanicalResponse):false;
   return `<button type="button" data-wt-res="${key}" tabindex="${track==='seq'&&key===selection?0:-1}" class="wtCell ${missing?'missing':''} ${key===selection?'sel':''}" style="--cell:${c}" aria-label="${esc(key+' '+titleFor(track,r,data))}" title="${esc(key+' · '+titleFor(track,r,data))}">${esc(txt)}</button>`;
 }
 function renderGrid(){
   let grid=el('[data-wt=grid]');grid.classList.toggle('detail',scale==='detail');
   let html='';
   for(let chain of ['A','B']){
     let keys=data.keys.filter(k=>k.startsWith(chain+':'));
     html+=`<div class="wtChain"><div class="wtRow wtRuler" data-wt-chain="${chain}"><b class="wtRowTitle">Chain ${chain} · position</b>${keys.map((k,i)=>`<span class="wtTick ${(i+1)%10===0||i===0||i===273?'major':''}">${(i+1)%10===0||i===0||i===273?i+1:''}</span>`).join('')}</div>${TRACKS.map(([t,l,m])=>`<div class="wtRow" data-wt-row="${t}"><b class="wtRowTitle" title="${esc(m)}">${l}</b>${keys.map(k=>cell(t,k)).join('')}</div>`).join('')}</div>`
   }
   grid.innerHTML=html;
   let s=data.models[model],m=data.md[mdId];
   el('[data-wt=context]').innerHTML=`<b>Structure:</b> ${esc(s?.title||'No exact model')} · ${s?.nResidues||0}/548 observed residues. ${esc(modelContext)} <b>MD:</b> ${esc(m.genotype.replace(/_/g,' '))}, ${esc(m.redox)}; six checkpoints, seed ${m.seed}. <b>Mechanics:</b> ${s?.mechanics?'full archived '+s.mechanics.nModes+' nonrigid modes':'not available in this coordinate model'}.`;
 }
 function details(r){
   let row=(name,value,caption='')=>`<div><dt>${esc(name)}</dt><dd>${value}<small>${esc(caption)}</small></dd></div>`;
   const reg=r.regions.map(id=>data.regions.find(x=>x.id===id)).filter(Boolean);
   el('[data-wt=selected]').innerHTML=`<strong>${r.key}</strong><span>${r.observedAA||r.referenceAA||'?'} ${r.landmark?'· '+esc(r.landmark):''}</span>`;
   el('[data-wt=detail]').innerHTML=`<div class="wtDetail"><div><p class="wt-kicker">Selected · ${r.key}</p><h4>${esc((r.observedAA||r.referenceAA||'?')+(r.landmark?' · '+r.landmark:''))}</h4><p>${r.hasCoordinates?'Exact canonical residue in selected model.':'No observed coordinates in selected model; reference-sequence position only.'} ${r.referenceAA!==r.observedAA&&r.hasCoordinates?'WT reference identity: '+esc(r.referenceAA)+'.':''}</p><div class="wtTags">${reg.length?reg.map(x=>`<span title="${esc(x.note||'Archived region')}" style="--tag:${esc(x.color||'#6eb4c4')}">${esc(x.short||x.name)}</span>`).join(''):'<span>No archived pocket/landmark nomination</span>'}</div></div>
    <dl>${row('Secondary structure',esc(labelSS[r.ss]||'Not available'),'Original PDB annotation, not recomputed DSSP')}
    ${row('FAD site 1 / site 2',r.fad?r.fad.map(x=>fmt(x)+' Å').join(' / '):'Not available','Nearest archived heavy atoms')}
    ${row('Dimer interface',safe(r.interfaceCount)?r.interfaceCount+' residues':'Not available','Opposite-chain contact cutoff 4.5 Å')}
    ${row('Solvent exposure',safe(r.sasa)?fmt(r.sasa)+' Å²':'Not available','96-point heavy-atom SASA (1.4 Å probe)')}
    ${row('Side-chain / Lys NZ',safe(r.sidechainSasa)?fmt(r.sidechainSasa)+' / '+fmt(r.nzSasa)+' Å²':'Not available','NZ only for coordinate-observed lysines')}
    ${row('Checkpoint flexibility',safe(r.rmsf)?fmt(r.rmsf,3)+' Å':'Not available','Six recovered checkpoints · '+r.mdCondition)}
    ${row('Mechanical response',safe(r.mechanicalResponse)?r.mechanicalResponse.toExponential(3):'Not available','Model units · perturbation '+r.mechanicalLoad)}
    </dl>
   ${r.curated.length?`<div class="wtCurated"><b><a href="https://www.uniprot.org/uniprotkb/P15559/entry" target="_blank" rel="noopener">UniProt P15559 annotations</a></b>${r.curated.map(f=>`<p><strong>${esc(featureName(f))}</strong> · ${f.start}–${f.end}. ${f.evidence?.length?f.evidence.map(e=>e.source==='PubMed'?'<a href="https://pubmed.ncbi.nlm.nih.gov/'+encodeURIComponent(e.id)+'/" target="_blank" rel="noopener">PMID '+esc(e.id)+'</a>':esc(e.evidenceCode)).join(' · '):'No feature evidence code supplied.'}</p>`).join('')}</div>`:''}
   ${r.interfacePartners.length?`<div class="wtPartners"><b>Opposite-chain neighbors</b>${r.interfacePartners.map(k=>`<button data-wt-res="${k}">${k}</button>`).join('')}</div>`:''}
   ${r.historicalLysineASA.length?`<details class="wtHistoric"><summary>Historical lysine ASA archive · distinct source states</summary><table><thead><tr><th>Archived state</th><th>ASA (Å²)</th></tr></thead><tbody>${r.historicalLysineASA.map(x=>'<tr><td>'+esc(x.state)+'</td><td>'+fmt(x.asa)+'</td></tr>').join('')}</tbody></table><small>Original archive values are not equated with the 96-point geometrical calculation above.</small></details>`:''}</div>`;
 }
 function scrollToSelection(){
   let c=el('[data-wt-row="seq"] [data-wt-res="'+selection+'"]'),s=el('[data-wt=scroll]');
   if(!c||!s)return;let a=c.getBoundingClientRect(), b=s.getBoundingClientRect(),left=b.left+165,right=b.right;
   if(a.left<left||a.right>right)s.scrollLeft+=a.left-(left+right)/2;
 }
 function select(key,{scroll=true}={}){
  if(!data){selection=key;return}
  if(!data.keys.includes(key))return;
  for(let e of root.querySelectorAll('.wtCell.sel')){e.classList.remove('sel');e.tabIndex=-1}
  selection=key;for(let e of root.querySelectorAll('.wtCell[data-wt-res="'+key+'"]')){e.classList.add('sel');if(e.parentElement.dataset.wtRow==='seq')e.tabIndex=0}
  el('[data-wt=jump]').value=key;details(residueRecord(data,model,mdId,load,key));if(scroll)scrollToSelection();
 }
 function colors(track){if(!data||!TRACKS.some(x=>x[0]===track))return{};return Object.fromEntries(data.keys.map(k=>[k,trackColor(data,model,mdId,load,track,k)]))}
 function paint(){if(onColor){let track=el('[data-wt=paint]')?.value;if(track)onColor(colors(track),track)}}
 function setState(id){if(!data){modelContext='';model=typeof id==='object'?id.id:id;return}let key=typeof id==='object'?id.id:id;if(data.md[key]){mdId=key;el('[data-wt=md]').value=key;model=key.includes('WT')?'wtprep':'archive';modelContext='Reference track model is separate from the exact checkpoint shown in 3D.'}else if(data.models[key]){model=key;modelContext=''}else{modelContext='No model-matched track payload for '+String(key)+'. Geometry shown from last admitted coordinate model; other fields not inferred.'}
   renderGrid();select(selection,{scroll:false});paint();
 }
 async function init(){if(loading)return loading;loading=fetch('data/workbench-tracks.json').then(r=>{if(!r.ok)throw Error('Residue tracks request failed');return r.json()}).then(d=>{data=d;if(!data.models[model])model='archive';scaffold();renderGrid();select(selection);return d});return loading}
 return{init,select,setState,getResidue:key=>data?residueRecord(data,model,mdId,load,key):null,colors,stop(){}};
}
