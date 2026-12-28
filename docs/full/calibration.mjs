const $=id=>document.getElementById(id);
const esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(x,d=3)=>typeof x==='number'?Number(x.toFixed(d)).toString():String(x??'—');
const hue={'WT':'#62d9ff','P187S':'#ffbb8b','R139W':'#c8a5ff','Δ50-WT':'#6adab2','Δ50-P187S':'#efd77e'};
const BP='SKZKXVWQIHWABR-UHFFFAOYSA-N', NAM='DFPAKSUCGFBDDF-UHFFFAOYSA-N';
const getJSON=async file=>{const r=await fetch('data/'+file+'.json');if(!r.ok)throw new Error(file+': '+r.status);return r.json()};
const link=(src,label)=>'<a href="'+esc(src.url)+'" target="_blank" rel="noopener noreferrer">'+esc(label||src.title)+'</a>';
function showValue(p){if(p.value==null)return 'Not determined';return (p.bound||'')+fmt(p.value)+(p.error==null?'':' ± '+fmt(p.error))}
const csvCell=v=>'"'+String(v??'').replaceAll('"','""')+'"';
export function csvMeasurements(data){
 const fields=['dataset','category','assay','genotype','condition','value','units','uncertainty','uncertainty_type','bound','note','method','source_DOI','source_location'];
 return [fields,...data.datasets.flatMap(d=>d.points.map(p=>[d.id,d.category,d.title,p.genotype,p.condition,p.value,d.unit,p.error,d.errorLabel,p.bound,p.note,d.method,data.sources[d.source].doi,d.locator]))].map(r=>r.map(csvCell).join(',')).join('\r\n');
}
export function buildPlot(d,scale='linear'){
 const points=d.points, values=points.filter(p=>p.value!=null), isLog=scale==='log'&&values.every(p=>p.value>0);
 let min=0,max=Math.max(1,...values.map(p=>p.value+(p.error||0)))*1.12;
 if(isLog){min=Math.min(...values.map(p=>Math.max(p.value-(p.error||0),p.value*.15)))*.6;max*=1.14}
 const x0=240,x1=745,rowH=32,top=24,bottom=55,W=960,H=top+points.length*rowH+bottom;
 const axis=isLog?v=>Math.log10(v):v=>v, low=axis(min), high=axis(max), sx=v=>x0+(axis(Math.max(v,min))-low)/(high-low)*(x1-x0);
 const ticks=isLog?[min,...Array.from({length:Math.max(0,Math.floor(high)-Math.ceil(low)+1)},(_,i)=>10**(Math.ceil(low)+i)),max]:Array.from({length:5},(_,i)=>max*i/4);
 const yA=top+points.length*rowH;
 const grid=ticks.map(v=>'<line x1="'+sx(v)+'" x2="'+sx(v)+'" y1="8" y2="'+yA+'" class="calibGridline"/><text x="'+sx(v)+'" y="'+(yA+19)+'" text-anchor="middle" font-size="12">'+esc(fmt(v,2))+'</text>').join('');
 const marks=points.map((p,i)=>{
  const y=top+i*rowH, color=hue[p.genotype]||'#a2cde0';
  let s='<text x="10" y="'+(y+4)+'" font-size="13">'+esc(p.label)+'</text>';
  if(p.value==null)return s+'<text x="'+(x0+6)+'" y="'+(y+4)+'" font-size="12" opacity=".65">not determined</text>';
  const x=sx(p.value), end=fmt(p.value), error=p.error;
  if(error!=null){const xl=sx(p.value-error),xh=sx(p.value+error);
   s+='<line x1="'+xl+'" x2="'+xh+'" y1="'+y+'" y2="'+y+'" class="calibErr"/><path d="M'+xl+' '+(y-6)+'v12 M'+xh+' '+(y-6)+'v12" class="calibErr"/>';
  }else if(p.bound==='<'){
   const xl=Math.max(x0,x-25);
   s+='<path d="M'+x+' '+y+'H'+xl+' m0 0l7 -5m-7 5l7 5" stroke="'+color+'" stroke-width="2" fill="none"/>';
  }
  s+='<circle cx="'+x+'" cy="'+y+'" r="6.5" stroke="'+color+'" fill="'+(p.bound==='< '||p.bound==='<'?'#0e1f31':color)+'" stroke-width="2"><title>'+esc(p.label+': '+showValue(p)+' '+d.unit)+'</title></circle>';
  s+='<text x="'+(x1+12)+'" y="'+(y+4)+'" fill="'+color+'" font-size="13" font-weight="600">'+esc(showValue(p))+'</text>';
  return s;
 }).join('');
 return '<svg viewBox="0 0 '+W+' '+H+'" role="img" aria-label="'+esc(d.title)+'"><title>'+esc(d.title)+'</title>'+grid+'<line x1="'+x0+'" x2="'+x1+'" y1="'+yA+'" y2="'+yA+'" class="calibAxis"/>'+marks+'<text x="'+((x0+x1)/2)+'" y="'+(H-4)+'" text-anchor="middle" font-size="12">'+esc(d.unit+(isLog?' · log₁₀ axis':' · linear axis'))+'</text></svg>';
}
function sourceCaption(source,d){return '<span class="calibChip">'+esc(source.year+' · '+d.locator)+'</span><span class="calibChip">Experimental assay</span><span class="calibChip">'+esc(d.errorLabel)+'</span>'}
export function makeCalibration({leads=[],openPage=()=>{}}={}){
 let data=null,aa=null,tox=null,selectID='bp_mena_eff',loading=null,bound=false;
 const getLead=k=>leads.find(x=>x.key===k);
 function leadCard(key){const r=getLead(key);return r?'<img src="'+esc(r.diagram)+'" alt="'+esc(r.id)+' molecular diagram"><p class="source">Exact archive identity: <code>'+esc(key)+'</code></p>':''}
 function detailRows(rows){return rows.map(([a,b])=>'<dt>'+esc(a)+'</dt><dd>'+b+'</dd>').join('')}
 function renderBridge(){
  const bp=aa?.evidenceMatrix?.find(r=>r.compound==='BPPSA'), genetic=aa?.geneticBenchmark||[];
  const gg=id=>genetic.find(g=>g.Genotype===id);
  const g0=gg('01_P187S'),g1=gg('04_P187S_H80R'),g2=gg('05_P187S_E247Q'),g3=gg('06_P187S_H80R_E247Q');
  const delta=(a,b)=>a&&b?fmt(Number(a.dStability_kcal_mol)-Number(b.dStability_kcal_mol)):'—';
  const tx=tox?.byKey?.[BP], records=tx?.publicRecords||[];
  const exactPoseCount=leads.filter(x=>x.pose).length, matches=leads.filter(x=>x.pose&&[BP,NAM].includes(x.key)).length;
  const bps=bp?fmt(Number(bp.CTD_log2_MSF_median)):'—', ifs=bp?fmt(Number(bp.n_systems_with_any_catalytic_overlap),0):'—', bpn=bp?fmt(Number(bp.systems),0):'—', near=bp?fmt(Number(bp.closest_FAD_A)):'—';
  $('calibBridge').innerHTML=[
  {title:'BPPSA · structurally credible comparator',state:'Identity match · directional support only',cls:'calibGood',img:BP,rows:[
    ['Measured','P187S menadione catalytic efficiency 9 → 30 µM⁻¹ s⁻¹ at 0.40 µM BPPSA; Rg 3.04 → 2.69 nm. Acute IC₅₀ 26.2 µM. '+link(data.sources.bp,'Primary study')],
    ['Archive proxy',bp?'Across '+bpn+' archived BPPSA model systems (WT/P187S alternative 6FY4 pose placements), median CTD log₂ MSF change '+bps+'; closest FAD '+near+' Å; '+ifs+'/'+bpn+' overlap a catalytic geometry.':'Not available in current payload.'],
    ['Comparison','CTD damping and catalytic interference are directionally compatible with experimentally observed compaction and high-concentration inhibition. Different observables and concentrations, so neither result is numerically calibrated. '+(getLead(BP)?.pose?'Atlas pose available.':'Exact compound is listed but has no admitted Iteration-10 pose; not a member of the 56 pose-mapped screen.')],
    ['Toxicology',records.length?'Separate '+records.length+' archived predictor record(s) exist. These have no matched toxicity assay in the cited chaperone study.':'No exact numeric predictor record loaded.'],
    ['Structural control','<a href="https://www.rcsb.org/structure/6FY4" target="_blank" rel="noopener noreferrer">PDB 6FY4</a>: WT crystal, 2.76 Å; BPPSA density in only one of four sites, two alternative placements. Not mutant-bound experimental density.']
  ],buttons:[['leads',BP,'Open exact BPPSA'],['toxicology',BP,'Predicted ADMET'],['evidencematrix',BP,'Archived evidence']]},
  {title:'H4593 · nicotinamide',state:'Identity match · P187S functional gap',cls:'calibBad',img:NAM,rows:[
    ['Identity','The archive fragment H4593 matches pyridine-3-carboxamide (nicotinamide), <a target="_blank" rel="noopener noreferrer" href="https://pubchem.ncbi.nlm.nih.gov/compound/936">CID 936</a>.'],
    ['Measured','WT Ki,app 14.01 ± 4.34 mM; R139W 13.55 ± 3.22 mM; P187S not determined. No detectable P187S thermal stabilization reported. '+link(data.sources.ki,'Primary study')],
    ['Archive proxy',getLead(NAM)?.pose?'Pose admitted.':'No admitted pose or matched functional prediction for H4593.'],
    ['Comparison','Known biochemical activity is not proof of rescue; no P187S kinetic benchmark. Do not treat missing as zero.']
  ],buttons:[['leads',NAM,'Open H4593']]},
  {title:'H80R / E247Q · suppressor controls',state:'Genotype match · endpoint mismatch',cls:'calibGood',rows:[
    ['Measured','P187S FAD Kd 207 ± 27 nM; +H80R 18 ± 12 nM (Fig. 4D); +E247Q 103 ± 12 nM and both 10 ± 4 nM (Fig. 5E). H80R alone has little half-life effect (1.4 → 1.6 h). '+link(data.sources.sup,'Primary study')],
    ['Archive genetic score',g0?'Reported dStability relative to WT: P187S '+fmt(Number(g0.dStability_kcal_mol))+' kcal/mol; H80R '+(g1?fmt(Number(g1.dStability_kcal_mol)):'—')+'; E247Q '+(g2?fmt(Number(g2.dStability_kcal_mol)):'—')+'; both '+(g3?fmt(Number(g3.dStability_kcal_mol)):'—')+'. H80R changes score by '+delta(g1,g0)+'; E247Q '+delta(g2,g0)+'.':'No archived genotype score loaded.'],
    ['Comparison','H80R lowers the archived destabilization score, but E247Q alone increases it. Experiments demonstrate E247Q can improve FAD binding and protect selected C-terminal features, not necessarily the same endpoint as total model dStability. No cross-endpoint RMSE or measured epistasis calibration.']
  ],buttons:[['suppressep',null,'Suppressor factorial lab'],['morph',null,'Structure atlas']]},
  {title:'FAD + dicoumarol · separate stability and catalysis',state:'Measured controls · no matched lead score',cls:'calibBad',rows:[
    ['Measured','P187S apparent Tm 42.6 °C apo →49.9 °C FAD →58.7 °C FAD+dicoumarol; competitive dicoumarol Ki,app 10.95 nM under excess FAD. '+link(data.sources.tm,'Thermal study')+' · '+link(data.sources.ki,'Inhibition study')],
    ['Structural anchors','<a href="https://www.rcsb.org/structure/2F1O" rel="noopener noreferrer" target="_blank">2F1O (WT)</a> and <a href="https://www.rcsb.org/structure/5FUQ" rel="noopener noreferrer" target="_blank">5FUQ (H80R)</a> show dicoumarol in crystallographic enzyme complexes.'],
    ['Comparison','A stable but inhibited reference demonstrates why no-clash or strong binding alone cannot establish enzyme rescue. FAD contact distances are not FAD retention Kd.']
  ],buttons:[['catalysis',null,'Catalytic reference'],['interference',null,'Geometric overlap screen']]},
  {title:'Unvalidated remote and degron leads',state:'No matched experimental endpoint',cls:'calibMute',rows:[
    ['Scope',exactPoseCount+' exact pose-mapped chemical states in the atlas; '+matches+' exact identity matches to the BPPSA or nicotinamide primary comparator dataset.'],
    ['Model data','RA608, R501, CAT_DE_014 and other leads remain computational hypotheses: no linked measured activation, inhibition, FAD affinity, thermal shift or cellular turnover found in selected papers.'],
    ['Next validation','Compare actual matched enzyme kinetics and direct FAD binding together with independently measured stability. A dose or benefit must not be inferred from a docking score.']
  ],buttons:[['frontier',null,'Multi-axis frontier'],['evidencegaps',null,'Next-test planner']]}
  ].map(x=>'<article><span class="calibChip '+x.cls+'">'+esc(x.state)+'</span><h3>'+esc(x.title)+'</h3>'+(x.img?leadCard(x.img):'')+'<dl>'+detailRows(x.rows)+'</dl>'+x.buttons.map(([page,key,label])=>'<button data-calib-page="'+page+'" data-calib-key="'+esc(key||'')+'">'+esc(label)+'</button>').join('')+'</article>').join('');
 }
 function refreshOptions(){
  const cat=$('calibCat').value,available=data.datasets.filter(d=>!cat||d.category===cat);
  if(!available.some(d=>d.id===selectID))selectID=available[0].id;
  $('calibDataset').innerHTML=available.map(d=>'<option value="'+esc(d.id)+'">'+esc(d.title)+'</option>').join('');
  $('calibDataset').value=selectID;
  renderAssay();
 }
 function renderAssay(){
  const d=data.datasets.find(v=>v.id===selectID)||data.datasets[0],s=data.sources[d.source];
  $('calibAssay').innerHTML='<h3>'+esc(d.title)+'</h3>'+sourceCaption(s,d);
  $('calibPlot').innerHTML=buildPlot(d,$('calibScale').value);
  $('calibTable').innerHTML='<table><thead><tr><th>Sample</th><th>Exposure / construct</th><th>Measured '+esc(d.unit)+'</th><th>Notes</th></tr></thead><tbody>'+d.points.map(p=>'<tr><td style="color:'+esc(hue[p.genotype]||'#cddbe4')+'">'+esc(p.label)+'</td><td>'+esc(p.condition)+'</td><td><b>'+esc(showValue(p))+'</b></td><td>'+esc(p.note||'')+'</td></tr>').join('')+'</tbody></table>';
  $('calibMethods').innerHTML='<div class="calibMethods"><div><p class="kicker">ASSAY CONDITIONS</p><p>'+esc(d.method)+'</p><p class="source">'+link(s,s.year+' · '+d.locator)+' · DOI '+esc(s.doi)+'</p></div><div><p class="kicker">INTERPRETATION</p><p>'+esc(d.interpretation)+'</p><p class="source">'+esc(s.identity)+'</p></div></div>';
 }
 function setChart(id){const d=data.datasets.find(v=>v.id===id);if(!d)return;$('calibCat').value=d.category;selectID=id;$('calibScale').value='linear';refreshOptions()}
 function download(){
  const blob=new Blob([csvMeasurements(data)],{type:'text/csv;charset=utf-8'}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download='nqo1-experimental-calibration.csv';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)
 }
 async function init(){
  if(!loading)loading=Promise.all([getJSON('calibration'),getJSON('aa-index').catch(()=>null),getJSON('toxicology').catch(()=>null)]).then(([d,a,t])=>{data=d;aa=a;tox=t});
  await loading;
  if(!bound){
   bound=true;
   $('calibHighlights').innerHTML=[
   ['bp_mena_eff','CATALYTIC EFFICIENCY','9 → 30','P187S menadione kcat/Km · 3.33× with BPPSA'],
   ['bp_ic50','INHIBITION','26.2 µM','P187S acute BPPSA IC₅₀ · high exposure blocks'],
   ['dic_tm','THERMAL CONTROL','42.6 → 58.7 °C','P187S apo vs FAD + dicoumarol'],
   ['sup247_kd','SUPPRESSOR BENCHMARK','207 → 10 nM','P187S FAD Kd with H80R + E247Q'],
   ['sup_half','TURNOVER CONTROL','1.4 → 1.6 h','P187S half-life after H80R; modest change']
   ].map(([id,k,v,n])=>'<button class="calibCard" data-calib-chart="'+id+'"><span>'+esc(k)+'</span><b>'+esc(v)+'</b><small>'+esc(n)+'</small></button>').join('');
   $('calibHighlights').addEventListener('click',e=>{const b=e.target.closest('[data-calib-chart]');if(b)setChart(b.dataset.calibChart)});
   $('calibBridge').addEventListener('click',e=>{const b=e.target.closest('[data-calib-page]');if(b){let page=b.dataset.calibPage;if(page==='suppressep'){page=['suppressor','suppressep'].find(id=>document.getElementById(id))||'morph'}if(!document.getElementById(page))return;openPage(page,b.dataset.calibKey||undefined)}});
   $('calibCat').addEventListener('change',refreshOptions);$('calibDataset').addEventListener('change',()=>{selectID=$('calibDataset').value;renderAssay()});$('calibScale').addEventListener('change',renderAssay);$('calibExport').addEventListener('click',download);
   $('calibSources').innerHTML=Object.entries(data.sources).map(([k,s])=>'<article><p class="kicker">'+esc(s.year+' · '+data.datasets.filter(d=>d.source===k).length+' assay panels')+'</p><h3>'+link(s)+'</h3><p class="source">'+esc(s.identity)+'</p><small>DOI: '+esc(s.doi)+'</small></article>').join('');
   renderBridge();
  }
  refreshOptions();
 }
 return {init,stop(){},select(id){if(data)setChart(id)}};
}
