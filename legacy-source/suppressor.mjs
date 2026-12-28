// Suppressor epistasis: descriptive matched time/seed factorial contrasts only.
export const CORNERS=['P187S_5EA2_holo','P187S_H80R_holo','P187S_E247Q_holo','P187S_H80R_E247Q_holo'];
export const SEEDS=[12217,84743];
const LABELS=['P187S','+ H80R','+ E247Q','H80R + E247Q'];
const CODES=['00','10','01','11'];
const COLORS=['#c8d1dd','#58d7c7','#bea5ff','#ffbf77'];
export const READOUTS=[
 {id:'loop127_rmsd_A',name:'Loop 127–134 RMSD',unit:'Å',chain:true,desc:'Structural deviation of the entrance loop around residues 127–134. A decrease means less deviation from the trajectory reference, not increased catalytic activity.'},
 {id:'K271_NZ_sasa_A2',name:'K271 NZ exposed surface',unit:'Å²',chain:true,desc:'Solvent-accessible surface area around the terminal NZ atom of K271, a geometric exposure proxy. No ubiquitination or turnover is measured.'},
 {id:'core_CTD_contacts_fraction',name:'Core–CTD contact fraction',unit:'fraction',chain:false,desc:'Fraction of the archived reference core–CTD contacts retained. Changes are fractions (0.01 = one percentage point), not protein stability or free energy.'},
 {id:'interprotomer_contacts_fraction',name:'Interprotomer contact fraction',unit:'fraction',chain:false,desc:'Fraction of archived interprotomer contacts retained. Changes in contact retention are not binding affinity or dimerization occupancy.'},
 {id:'fad_center_loop127_A',name:'FAD centroid ↔ loop 127',unit:'Å',chain:true,desc:'Distance between the FAD centroid and the loop 127 reference geometry. Larger is not automatically better or worse.'},
 {id:'N5_loop127_A',name:'FAD N5 ↔ loop 127',unit:'Å',chain:true,desc:'Distance from the FAD N5 landmark to the loop 127 reference geometry. This is not substrate donor–acceptor geometry or hydride-transfer efficiency.'},
 {id:'ctd_core_A',name:'CTD ↔ core distance',unit:'Å',chain:true,desc:'Archive-reported relative CTD/core separation; a shape proxy, not a thermodynamic estimate.'},
 {id:'ctd_rmsd_A',name:'CTD RMSD',unit:'Å',chain:true,desc:'Conformational deviation of the C-terminal domain from the archive-defined reference.'},
 {id:'loop57_rmsd_A',name:'Loop 57 RMSD',unit:'Å',chain:true,desc:'Conformational deviation of the loop around residue 57 from the archive-defined reference.'},
 {id:'core_rmsd_A',name:'Core RMSD',unit:'Å',chain:false,desc:'Conformational deviation of the archived protein core; smaller deviation alone does not establish a better functional state.'},
 {id:'dimer_core_separation_A',name:'Dimer core separation',unit:'Å',chain:false,desc:'Distance separating the two protein cores. Changes do not quantify binding free energy or equilibrium populations.'}
];
const finite=x=>typeof x==='number'&&Number.isFinite(x);
const $=id=>document.getElementById(id);
const esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
export function getValue(f,metric,chain='mean'){
 if(!f)return null;
 if(!metric.chain)return finite(f[metric.id])?f[metric.id]:null;
 const a=f['A_'+metric.id],b=f['B_'+metric.id];
 if(chain==='A')return finite(a)?a:null;if(chain==='B')return finite(b)?b:null;
 return finite(a)&&finite(b)?(a+b)/2:null;
}
const diff=(a,b)=>finite(a)&&finite(b)?a-b:null;
export function contrast(y){
 const [a,b,c,d]=y;
 const full=y.every(finite);
 return {a,b,c,d,h0:diff(b,a),h1:diff(d,c),e0:diff(c,a),e1:diff(d,b),add:[a,b,c].every(finite)?b+c-a:null,j:full?d-b-c+a:null,joint:diff(d,a)};
}
export function buildGrid(data,redox,seed,metric,chain='mean'){
 const reps=CORNERS.concat('WT_holo').map(g=>data.replicas.find(r=>r.redox===redox&&r.genotype===g&&r.seed===seed));
 const maps=reps.map(r=>r?new Map(r.frames.map(f=>[f.time_ps,f])):null);
 const usable=maps.slice(0,4).filter(Boolean);
 let times=usable.length?[...usable[0].keys()].filter(t=>usable.every(m=>m.has(t))).sort((a,b)=>a-b):[];
 return {available:reps.slice(0,4).map(Boolean),complete:reps.slice(0,4).every(Boolean),rows:times.map(t=>{
  const y=maps.slice(0,4).map(m=>getValue(m?.get(t),metric,chain)),wt=getValue(maps[4]?.get(t),metric,chain);
  return {t,y,wt,...contrast(y)};
 })};
}
export function avg(a){return a.length?a.reduce((s,x)=>s+x,0)/a.length:null}
export function med(a){if(!a.length)return null;const b=a.slice().sort((x,y)=>x-y),i=Math.floor(b.length/2);return b.length%2?b[i]:(b[i-1]+b[i])/2}
export function summarize(grid,from,to,estimator='mean'){
 const rows=grid.rows.filter(r=>r.t>=from&&r.t<=to);
 const f=estimator==='median'?med:avg;
 const agg=key=>f(rows.map(key).filter(finite));
 // Every metric/corner must be available for all selected times, never average different supports.
 const y=Array.from({length:4},(_,i)=>rows.length&&rows.every(r=>finite(r.y[i]))?agg(r=>r.y[i]):null);
 const z=contrast(y),jj=rows.map(r=>r.j).filter(finite);
 const wt=rows.length&&rows.every(r=>finite(r.wt))?agg(r=>r.wt):null;
 return {...z,y,wt,n:rows.length,rows,meanJ:avg(jj),medianJ:med(jj),minJ:jj.length?Math.min(...jj):null,maxJ:jj.length?Math.max(...jj):null,pos:jj.filter(v=>v>0).length,neg:jj.filter(v=>v<0).length,exact:jj.length,complete:grid.complete};
}
const sign=x=>!finite(x)?null:Math.abs(x)<1e-10?0:Math.sign(x);
const cls=x=>sign(x)>0?'supPlus':sign(x)<0?'supMinus':'supZero';
function fmt(x,unit,plus=false){if(!finite(x))return '—';const decimals=unit==='fraction'?4:unit==='Å²'?2:3;const v=Math.abs(x)<.5*10**(-decimals)?0:x;return (plus&&v>0?'+':'')+v.toFixed(decimals)}
function badge(a,b){if(!finite(a)||!finite(b))return ['na','Not computable'];const s=sign(a),t=sign(b);return s===0||t===0?['na','Zero / mixed']:s===t?['agree','Same direction']:['disagree','Opposite signs']}
function metricCard(value,label){return '<div class="metric"><b>'+esc(value)+'</b><span>'+esc(label)+'</span></div>'}
function square(seed,s,m){
 const node=(i)=>'<div class="supNode" style="--cc:'+COLORS[i]+'" aria-disabled="'+(!finite(s.y[i])).toString()+'"><small>'+CODES[i]+' · '+esc(LABELS[i])+'</small><strong>'+fmt(s.y[i],m.unit)+'</strong><em>'+(finite(s.y[i])?esc(m.unit):'Not archived')+'</em></div>';
 const edge=(v,who,condition,vertical=false)=>'<div class="supEdge"><span class="supArrow">'+(vertical?'↓':'→')+'</span><span class="supEdgeValue '+cls(v)+'">'+fmt(v,m.unit,true)+'</span><small>'+who+' '+condition+'</small></div>';
 const jtxt=finite(s.j)?fmt(s.j,m.unit,true):'—';
 const box=(label,value,sg=false)=>'<div><span>'+esc(label)+'</span><b class="'+(sg?cls(value):'')+'">'+fmt(value,m.unit,sg)+'</b></div>';
 return '<article class="supCard"><h3>Seed '+seed+' <span class="chip">'+s.n+' matched time'+(s.n===1?'':'s')+'</span></h3><p class="subtle">Native units: '+esc(m.unit)+' · independently retained seed summary</p><div class="supSquare">'+node(0)+edge(s.h0,'H80R','E247Q absent')+node(1)+edge(s.e0,'E247Q','H80R absent',true)+'<div class="supEdge center"><small>Residual J</small><b>'+jtxt+'</b><small>'+esc(m.unit)+'</small></div>'+edge(s.e1,'E247Q','H80R present',true)+node(2)+edge(s.h1,'H80R','E247Q present')+node(3)+'</div><div class="supCallout">'+box('Additive 11',s.add)+box('Actual 11',s.d)+box('Joint − 00',s.joint,true)+box('Mean pointwise J',s.meanJ,true)+box('Median pointwise J',s.medianJ,true)+box('WT (not a corner)',s.wt)+'</div><p class="source">'+(s.exact?'Pointwise J range '+fmt(s.minJ,m.unit,true)+' to '+fmt(s.maxJ,m.unit,true)+'; '+s.pos+'/'+s.exact+' positive, '+s.neg+'/'+s.exact+' negative.':'The required E247Q and double corners are absent here; J and the additive 11 prediction are withheld rather than invented.')+'</p></article>';
}
function plot(grid,metric,lo,hi,seed,residual=false){
 const W=660,H=residual?177:250,L=65,R=22,T=16,B=35,innerW=W-L-R,innerH=H-T-B;
 const rows=grid.rows;if(!rows.length)return '<p>No matched times.</p>';
 const times=rows.map(r=>r.t),minX=times[0],maxX=times[times.length-1],x=t=>L+innerW*(t-minX)/Math.max(1,maxX-minX);
 const curves=residual?[{name:'J residual',color:'#f5c789',values:rows.map(r=>r.j)}]:CORNERS.map((_,i)=>({name:LABELS[i],color:COLORS[i],values:rows.map(r=>r.y[i])})).concat([{name:'WT comparison',color:'#9aa8bd',dash:'4 5',values:rows.map(r=>r.wt)},{name:'Additive expectation',color:'#f8d4a3',dash:'7 5',values:rows.map(r=>r.add)}]);
 const vals=curves.flatMap(c=>c.values).filter(finite);if(!vals.length)return '<div class="notice">Residual withheld: two required corners missing.</div>';
 let minY=Math.min(...vals),maxY=Math.max(...vals);if(residual){const a=Math.max(Math.abs(minY),Math.abs(maxY));minY=-a;maxY=a}
 const pad=(maxY-minY)*.08||Math.max(Math.abs(maxY)*.05,.01);minY-=pad;maxY+=pad;
 const y=v=>T+innerH*(maxY-v)/(maxY-minY);
 const ticks=Array.from({length:4},(_,i)=>minY+(maxY-minY)*i/3);
 const xt=[minX,minX+(maxX-minX)/3,minX+2*(maxX-minX)/3,maxX];
 let svg='<svg class="supPlot" viewBox="0 0 '+W+' '+H+'" role="img" aria-label="'+esc((residual?'Pointwise factorial residual':'Four corner time traces')+' for seed '+seed)+'"><rect x="'+L+'" y="'+T+'" width="'+innerW+'" height="'+innerH+'" fill="#10263a" rx="5"/><rect x="'+Math.max(L,x(lo)-2)+'" y="'+T+'" width="'+Math.max(4,x(hi)-x(lo)+4)+'" height="'+innerH+'" fill="#527d87" opacity=".16"/>';
 for(const yy of ticks){svg+='<path d="M'+L+' '+y(yy)+' H'+(W-R)+'" stroke="#31495c" stroke-width=".7"/><text x="'+(L-7)+'" y="'+(y(yy)+3)+'" font-size="10" text-anchor="end">'+fmt(yy,metric.unit)+'</text>'}
 for(const xx of xt){svg+='<text x="'+x(xx)+'" y="'+(H-13)+'" font-size="10" text-anchor="middle">'+Math.round(xx)+' ps</text>'}
 if(residual)svg+='<path d="M'+L+' '+y(0)+' H'+(W-R)+'" stroke="#a1b8ce" stroke-dasharray="4 3"/>';
 for(const c of curves){let d='',prev=false;for(let i=0;i<c.values.length;i++){const v=c.values[i];if(finite(v)){d+=(prev?'L':'M')+x(times[i]).toFixed(2)+' '+y(v).toFixed(2)+' ';prev=true}else prev=false}if(!d)continue;svg+='<path d="'+d+'" fill="none" stroke="'+c.color+'" stroke-width="'+(c.dash?1.6:2.15)+'" stroke-dasharray="'+(c.dash||'none')+'" opacity="'+(c.dash?.8:1)+'"/>';
  for(let i=0;i<c.values.length;i++){const v=c.values[i];if(finite(v))svg+='<circle cx="'+x(times[i])+'" cy="'+y(v)+'" r="'+(c.dash?1.6:2.2)+'" fill="'+c.color+'" data-sup-time="'+times[i]+'"><title>'+esc(c.name+' · '+times[i]+' ps · '+fmt(v,metric.unit)+' '+metric.unit)+'</title></circle>'}
 }
 svg+='<text x="11" y="'+(T+innerH/2)+'" transform="rotate(-90 11 '+(T+innerH/2)+')" font-size="10" text-anchor="middle">'+esc(metric.unit)+'</text></svg>';return svg;
}
export function makeSuppressor({openPage}={}){
 let data=null,loadPromise=null,initialized=false;
 const red=()=>$('supRedox').value;
 const currentMetric=()=>READOUTS.find(m=>m.id===$('supMetric').value)||READOUTS[0];
 const selectedSeeds=()=>$('supSeed').value==='both'?SEEDS:[Number($('supSeed').value)];
 const windowTimes=()=>{const t=$('supEstimator').value==='frame'?Number($('supTime').value):null;return t==null?[Number($('supStart').value),Number($('supEnd').value)]:[t,t]};
 const opt=(v,label)=>'<option value="'+esc(v)+'">'+esc(label)+'</option>';
 const chainFor=m=>m.chain?$('supChain').value:'mean';
 function setTimes(){
  const metric=currentMetric(),seed=SEEDS[0],grid=buildGrid(data,red(),seed,metric,chainFor(metric));
  const t=grid.rows.map(r=>r.t),prev=[$('supStart').value,$('supEnd').value,$('supTime').value].map(v=>v===''?null:Number(v));
  for(const [i,id] of ['supStart','supEnd','supTime'].entries()){$(id).innerHTML=t.map(k=>opt(k,k+' ps')).join('');$(id).value=t.includes(prev[i])?prev[i]:i===1?t[t.length-1]:t[0]}
 }
 function render(){
  if(!data)return;
  const m=currentMetric(),r=red(),chain=chainFor(m),est=$('supEstimator').value,seedIds=selectedSeeds();
  $('supChain').disabled=!m.chain;
  $('supStartLabel').hidden=est==='frame';$('supEndLabel').hidden=est==='frame';$('supTimeLabel').hidden=est!=='frame';
  let [lo,hi]=windowTimes();if(lo>hi){const z=lo;lo=hi;hi=z}
  $('supDescription').textContent=m.desc+' · '+(!m.chain?'Dimer-level observable; chain control does not apply.':chain==='mean'?'Arithmetic A/B mean within each dimer timepoint, not two independent chains.':'Only protomer '+chain+'; not a separate biological replicate.');
  let full=SEEDS.map(s=>({seed:s,g:buildGrid(data,r,s,m,chain)})).map(a=>({...a,z:summarize(a.g,lo,hi,est)}));
  let vis=full.filter(v=>seedIds.includes(v.seed));
  $('supCards').innerHTML=vis.map(a=>square(a.seed,a.z,m)).join('');
  const [s1,s2]=full.map(a=>a.z);
  if(finite(s1.j)&&finite(s2.j)){
   const [status,lab]=badge(s1.j,s2.j);
   $('supSummary').innerHTML='<b>'+esc(m.name)+'</b> · '+esc(lo)+'–'+esc(hi)+' ps · '+esc(est==='frame'?'exact single timepoint':est+' statistic')+'<br>J across the two seed summaries: <b class="'+cls(s1.j)+'">'+fmt(s1.j,m.unit,true)+'</b> / <b class="'+cls(s2.j)+'">'+fmt(s2.j,m.unit,true)+' '+esc(m.unit)+'</b> <span class="supBadge '+status+'">'+lab+'</span>. '+(est==='median'?'These are contrasts of median corner values; the median pointwise J is separately displayed. ':'')+'No pooled p-value or sign-probability inference.';
  } else {
   $('supSummary').innerHTML='<b class="supBad">Incomplete factorial coverage in '+esc(r)+' FAD.</b> '+(r==='reduced'?'P187S and H80R have paired trajectories, but E247Q and the double suppressor are absent. Only H80R’s conditional change on P187S without E247Q can be read.':'One or more required matched corner measurements are absent. No interaction contrast can be computed.');
  }
  $('supTraces').innerHTML=vis.map(a=>'<article class="supTraceCard"><h3>Seed '+a.seed+' · corner values</h3>'+plot(a.g,m,lo,hi,a.seed)+'<h3>Same seed · J(t) residual</h3>'+plot(a.g,m,lo,hi,a.seed,true)+'</article>').join('');
  $('supAtlas').innerHTML='<table class="supTable"><thead><tr><th>Observable</th><th>Units</th><th>J · 12217</th><th>J · 84743</th><th>H80R alone · 12217 / 84743</th><th>E247Q alone · 12217 / 84743</th><th>Joint − 00 · 12217 / 84743</th><th>Two-seed agreement</th></tr></thead><tbody>'+READOUTS.map(q=>{
   const zs=SEEDS.map(s=>summarize(buildGrid(data,r,s,q,chainFor(q)),lo,hi,est)),[kind,txt]=badge(zs[0].j,zs[1].j),pair=k=>zs.map(z=>fmt(z[k],q.unit,true)).join(' / ');
   return '<tr><td><button data-sup-metric="'+q.id+'" '+(q.id===m.id?'aria-selected="true"':'')+'>'+esc(q.name)+'</button></td><td>'+esc(q.unit)+'</td><td class="'+cls(zs[0].j)+'">'+fmt(zs[0].j,q.unit,true)+'</td><td class="'+cls(zs[1].j)+'">'+fmt(zs[1].j,q.unit,true)+'</td><td>'+pair('h0')+'</td><td>'+pair('e0')+'</td><td>'+pair('joint')+'</td><td><span class="supBadge '+kind+'">'+txt+'</span></td></tr>'
  }).join('')+'</tbody></table>';
 }
 function exportTSV(){
  const r=red(),m=currentMetric(),chain=chainFor(m),[start,end]=windowTimes(),lo=Math.min(start,end),hi=Math.max(start,end);
  const hs=['redox','seed','metric','unit','chain','time_ps','in_selected_window','y00_P187S','y10_H80R','y01_E247Q','y11_double','WT_not_corner','additive11','J_pointwise','H80R_without_E247Q','H80R_with_E247Q','E247Q_without_H80R','E247Q_with_H80R'];
  let rows=[hs.join('\t')];
  for(const seed of SEEDS)for(const v of buildGrid(data,r,seed,m,chain).rows)rows.push([r,seed,m.id,m.unit,chain,v.t,v.t>=lo&&v.t<=hi?1:0,...v.y,v.wt,v.add,v.j,v.h0,v.h1,v.e0,v.e1].map(x=>x==null?'':String(x)).join('\t'));
  const blob=new Blob([rows.join('\n')+'\n'],{type:'text/tab-separated-values'}),a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download='NQO1_suppressor_'+r+'_'+m.id+'_'+chain+'.tsv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
 }
 function setup(){
  $('supMetric').innerHTML=READOUTS.map(m=>opt(m.id,m.name+' · '+m.unit)).join('');
  $('supHeadline').innerHTML=metricCard('320 rows','Complete oxidized four-corner factorial')+metricCard('40 × 2','Matched 155–350 ps timepoints × seeds per corner')+metricCard('11','Native structural readouts, not efficacy scores')+metricCard('No J','Reduced FAD: missing two corners');
  setTimes();
  $('supRedox').addEventListener('change',()=>{setTimes();render()});
  for(const id of ['supMetric','supChain','supSeed','supEstimator','supStart','supEnd','supTime'])$(id).addEventListener('change',render);
  $('supAtlas').addEventListener('click',e=>{const b=e.target.closest('[data-sup-metric]');if(b){$('supMetric').value=b.dataset.supMetric;render();$('supCards').scrollIntoView({behavior:'smooth',block:'center'})}});
  $('supTraces').addEventListener('click',e=>{const p=e.target.closest('[data-sup-time]');if(p){$('supEstimator').value='frame';$('supTime').value=p.dataset.supTime;render()}});
  $('supExport').addEventListener('click',exportTSV);
  $('suppressor').addEventListener('click',e=>{const b=e.target.closest('[data-sup-nav]');if(b&&openPage){const ch=$('supChain').value==='B'?'B':'A';openPage(b.dataset.supNav,b.dataset.supKey.replace(/^PRIVATE_INPUT_PATH':'))}});
  const urls=Object.entries(data.summarySource||{}).map(([k,v])=>typeof v==='string'&&/^https?:/.test(v)?'<a href="'+esc(v)+'" target="_blank" rel="noopener">'+esc(k)+'</a>':'').filter(Boolean).join(' · ');
  const count=data.replicas.reduce((a,r)=>a+r.frames.length,0);
  $('supMethods').innerHTML='<p>Loaded '+count+' exact archived time-summary rows covering '+data.replicas.length+' condition/seed replicas. The oxidized 2×2 uses four P187S backgrounds × two seeds × 40 matched times = 320 rows. WT comparators are separate. The reduced data include only WT, P187S and H80R per seed. All four available corners are joined on nominal time, exact seed, redox and genotype keys before contrast calculations. Chain-average mode averages within the dimer first. A seed summary is a descriptive replicate, not a sample of independent timepoints. No new MD calls, no imputed missing values, no confidence intervals. Distinct receptor/preparation and simulation choices may contribute to differences; the arithmetic contrast is not an experimentally proven mutation interaction.</p><p class="source">Original archive links: '+(urls||'see trajectory summary source metadata')+' · <a href="data/trajectory.json" download>Download exact source summary JSON</a>.</p>';
  initialized=true;
 }
 return {async init(){if(!loadPromise)loadPromise=fetch('data/trajectory.json').then(r=>{if(!r.ok)throw Error('Trajectory archive unavailable');return r.json()}).then(d=>{data=d;if(!initialized)setup();return d});await loadPromise;render()},stop(){}};
}
