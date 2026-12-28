import {genotypes,comparisons,makeDesign,prepareRecords,residueEffect,series,measurement,rankRows,region,windows} from './contact-intervention-core.mjs';
const $=id=>document.getElementById(id);
const escape=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(v,n=2)=>Number.isFinite(v)?v.toFixed(n):'—', signed=v=>Number.isFinite(v)?(v>0?'+':'')+fmt(v,metric==='occupancy'?1:3):'HELD';
const positive='#f7c96c',negative='#65d7df',gray='#273c49',palette=['#70d9cd','#fac96d','#a28ce6','#f18b91'];
const root='data/cofactor-coupling/',fetchData=async(p,binary=false)=>{let r=await fetch(root+p);if(!r.ok)throw Error(p+' HTTP '+r.status);return binary?r.arrayBuffer():r.json()};
const opt=(k,l)=>'<option value="'+escape(k)+'">'+escape(l)+'</option>';
let records=[],raws=new Map(),resids=[],design,rows=[],lookup=new Map(),mode='interaction',site='C',zone='ring',metric='occupancy',cut=4.5,window='full',selected=null,frame=0,ready=false;
Object.entries(comparisons).forEach(([k,v])=>$('mode').insertAdjacentHTML('beforeend',opt(k,v.label)));
Object.entries(genotypes).forEach(([k,v])=>$('genotype').insertAdjacentHTML('beforeend',opt(k,v)));
$('mode').value=mode;
const query=new URLSearchParams(location.search);
for(const id of ['mode','site','zone','metric','redox','genotype','window'])if([...$(id).options].some(o=>o.value===query.get(id)))$(id).value=query.get(id);
if(query.has('cut')&&Number.isFinite(+query.get('cut'))&&+query.get('cut')>=3&&+query.get('cut')<=6)$('cut').value=query.get('cut');
const unit=()=>metric==='distance'?'Å':'pp';
const termLabel=t=>genotypes[t.genotype]+' · '+t.redox;
function fail(e){console.error(e);$('status').textContent='Unable to load/compute public source: '+e.message;$('status').classList.add('ac-error')}
function status(){return {records,raws,design,rows,selected,site,zone,metric,cut,window,frame,mode,ready}}
function card(a,b){return '<article><b>'+escape(a)+'</b><span>'+escape(b)+'</span></article>'}
function formula(){
 const d=design.comparison;let f=d.closer?'|P187S − WT| − |suppressed − WT|':d.redox?'Reduced − oxidized':d.label;
 if(mode==='interaction') f='Double − H80R − E247Q + P187S';
 $('formula').innerHTML='<b>'+escape(f)+'</b> · '+escape(unit())+'. '+(d.closer?'Positive = closer to WT for this descriptor (not efficacy).':metric==='distance'?'Positive = larger contrast in median nearest-heavy-atom distance; for a factorial, positive is an above-additive distance residual.':'Positive = occupancy gain for a simple pair or above-additive occupancy residual for the factorial. One pp is one percentage point.')+' '+(d.redox?'Matched construct and velocity seed; redox preparations are models.':'Matched redox state and velocity seed.');
 $('design').innerHTML=design.seeds.map(s=>'<article><h3>Seed '+s.seed+' · '+(s.corners.every(Boolean)?'<span class="ci-ok">complete</span>':'<span class="ci-hold">incomplete</span>')+'</h3><ul>'+design.terms.map((t,i)=>'<li><span>'+escape(termLabel(t))+'</span><span class="'+(s.corners[i]?'ci-ok':'ci-hold')+'">'+(s.corners[i]?'40 saved frames':'MISSING')+'</span></li>').join('')+'</ul></article>').join('');
 const n=rows.filter(r=>r.direction).length,strict=rows.filter(r=>r.direction&&r.halves&&(r.thresholds===null||r.thresholds)).length,held=rows.filter(r=>!r.matched).length;
 $('cards').innerHTML=[card(rows.length,'Mapped residue labels in source union'),card(n,'Same nonzero sign in both seeds'),card(strict,'Also survives time / cutoff checks'),card(held,'Held: missing a seed or corner')].join('');
}
function readName(res){
 let names=new Set(design.seeds.flatMap(s=>s.corners.map(r=>{let j=r?.residueIndex?.[res];return j===undefined?null:r.resnames[j]})).filter(Boolean));
 return [...names].join(' / ');
}
function ink(v,cap){
 if(v===null||!Number.isFinite(v))return 'url(#heldPattern)';
 if(Math.abs(v)<1e-8)return gray;
 let a=Math.min(1,Math.abs(v)/cap),from=[39,60,73],to=v>0?[247,201,108]:[101,215,223];
 return 'rgb('+from.map((x,i)=>Math.round(x+(to[i]-x)*Math.max(.22,Math.sqrt(a)))).join(',')+')';
}
function renderMap(){
 const svg=$('map'),minx=150,maxx=1070,minres=Math.min(...resids.map(s=>Number(s.split(':')[1]))),maxres=Math.max(...resids.map(s=>Number(s.split(':')[1]))),w=(maxx-minx)/(maxres-minres+1),X=i=>minx+(i-minres)*w,cap=metric==='occupancy'?Math.max(25,...rows.flatMap(r=>r.bySeed.map(s=>Math.abs(s.effect??0)))):Math.max(.5,...rows.flatMap(r=>r.bySeed.map(s=>Math.abs(s.effect??0))));
 const ycoord={'A': [67,96],'B':[153,182]},summaryColor='white';let html='<defs><pattern id="heldPattern" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(30)"><rect width="6" height="6" fill="#263746"/><line x1="0" x2="0" y1="0" y2="6" stroke="#7b8b9a" stroke-width="2"/></pattern></defs><rect width="1100" height="234" fill="#0a1d28"/>';
 for(const [protein,ys] of Object.entries(ycoord)){
   html+='<text x="18" y="'+(ys[0]-11)+'" fill="#b5d8d8" font-size="13" font-weight="bold">Protein '+protein+'</text>';
   for(const [j,y] of ys.entries())html+='<text x="140" text-anchor="end" y="'+(y+14)+'" fill="#b6c9cc" font-size="12">seed '+design.seeds[j].seed+'</text>';
   for(let n=minres;n<=maxres;n++){
     const res=protein+':'+n,r=lookup.get(res);
     if(!r)continue;
     for(const [j,y] of ys.entries()){
       const v=r.bySeed[j].effect,fill=ink(v,cap);
       html+='<rect data-res="'+res+'" x="'+X(n).toFixed(3)+'" y="'+y+'" width="'+(w-.18).toFixed(3)+'" height="20" fill="'+fill+'"><title>'+escape(res+' '+readName(res)+' · seed '+r.bySeed[j].seed+' · '+signed(v)+' '+unit())+'</title></rect>';
     }
     if(r.direction)html+='<rect x="'+X(n)+'" y="'+(ys[1]+21)+'" width="'+w+'" height="2.8" fill="#82d5ac" pointer-events="none"/>';
   }
 }
 for(const n of [-2,40,80,120,160,187,220,247,271]){
  const x=X(n)+w/2,k=[80,187,247,271].includes(n);html+='<line x1="'+x+'" x2="'+x+'" y1="24" y2="205" stroke="'+(k?'#c7bd8d':'#48616a')+'" opacity="'+(k?.65:.35)+'" stroke-dasharray="3 4" pointer-events="none"/><text x="'+x+'" y="'+(k?16:31)+'" font-size="11" text-anchor="middle" fill="'+(k?'#e4d195':'#adc8ca')+'">'+n+'</text>';
 }
 if(selected){const [ch,n]=selected.split(':'),ys=ycoord[ch];html+='<rect x="'+(X(+n)-.8)+'" y="'+(ys[0]-2)+'" width="'+(w+1.8)+'" height="'+(ys[1]-ys[0]+24)+'" fill="none" stroke="'+summaryColor+'" stroke-width="1.6" pointer-events="none"/>'}
 svg.innerHTML=html;
 $('negCap').textContent='−'+fmt(cap,metric==='distance'?2:0)+' '+unit();$('posCap').textContent='+'+fmt(cap,metric==='distance'?2:0)+' '+unit();
 $('mapNote').textContent='Scale shared across both protein chains and both velocity seeds, recalculated for the selected contrast. Archived B:-2, B:-1 and B:0 are retained as modeled N-terminal labels, not canonical residue numbers. Thin mint marks beneath a pair identify the same nonzero sign in both seeds. '+(selected?'White outline: '+selected+'.':'');
}
function boundaryFlag(r){return r.bySeed.some(s=>Number.isFinite(s.forced)&&Math.abs(s.forced)>1e-8)?'<span class="ci-flag ci-hold">Occupancy support forces residual sign in ≥1 seed</span>':''}
function evidence(r){
 if(!r.matched)return '<span class="ci-hold">HELD · missing corner / seed</span>';
 if(r.direction){
  const text='Same direction in both seeds',half=r.halves?'halves agree':'halves differ or zero',th=r.thresholds===null?'distance metric':r.thresholds?'cutoff neighbors agree':'cutoff sensitivity';
  return '<span class="ci-ok">'+text+'</span><span class="ci-flag">'+half+' · '+th+'</span>'+boundaryFlag(r);
 }
 return (r.rating==='unchanged'?'Zero in both seeds':'Signs differ / one zero')+boundaryFlag(r);
}
function renderRows(){
 let search=$('search').value.trim().toLowerCase(),chain=$('chain').value,filter=$('filter').value,sort=$('sort').value;
 let rr=rankRows(rows,sort).filter(r=>(chain==='all'||r.residue.startsWith(chain+':'))&&(!search||r.residue.toLowerCase().includes(search)||readName(r.residue).toLowerCase().includes(search)||region(r.residue).toLowerCase().includes(search)));
 if(filter==='changed')rr=rr.filter(r=>!r.matched||r.rating!=='unchanged');
 if(filter==='same')rr=rr.filter(r=>r.direction);
 if(filter==='strict')rr=rr.filter(r=>r.direction&&r.halves&&(r.thresholds===null||r.thresholds));
 const shown=rr.slice(0,250);
 $('rows').innerHTML=shown.map(r=>'<tr class="'+(selected===r.residue?'sel':'')+'"><td><button data-select="'+r.residue+'">'+r.residue+' '+escape(readName(r.residue))+'</button><small>'+escape(region(r.residue))+'</small></td>'+r.bySeed.map(s=>'<td class="'+(s.effect===null?'ci-hold':s.effect<0?'neg':s.effect>0?'pos':'')+'">'+signed(s.effect)+'</td>').join('')+'<td>'+fmt(r.lowerMagnitude,metric==='distance'?3:1)+'</td><td>'+evidence(r)+'</td></tr>').join('')||'<tr><td colspan="5">No residue matches these filters.</td></tr>';
 $('rowCount').textContent=shown.length+' displayed / '+rr.length+' filtered residues; CSV always includes every mapped residue and both seeds. Units '+unit()+'. Select a residue to inspect its source values.';
}
function graph(curves,times){
 const w=630,h=218,left=54,right=610,top=20,bottom=178,finite=curves.filter(Boolean).flat(),lo=Math.max(0,Math.min(...finite,cut)-.2),hi=Math.max(lo+.5,Math.max(...finite,cut)+.2),X=t=>left+(right-left)*t/39,Y=v=>bottom-(bottom-top)*(v-lo)/(hi-lo);
 let html='<rect x="'+left+'" y="'+top+'" width="'+(right-left)+'" height="'+(bottom-top)+'" fill="#102531" stroke="#37505b"/>';
 for(let j=0;j<=4;j++){const v=lo+(hi-lo)*j/4,y=Y(v);html+='<line x1="'+left+'" x2="'+right+'" y1="'+y+'" y2="'+y+'" stroke="#2d4350"/><text x="'+(left-8)+'" y="'+(y+4)+'" fill="#b6cccc" text-anchor="end" font-size="11">'+fmt(v,2)+'</text>'}
 if(metric==='occupancy')html+='<line x1="'+left+'" x2="'+right+'" y1="'+Y(cut)+'" y2="'+Y(cut)+'" stroke="#ffffff" opacity=".65" stroke-dasharray="4 4"/><text x="'+(right-4)+'" y="'+(Y(cut)-4)+'" text-anchor="end" fill="#fff" font-size="11">cutoff '+fmt(cut,2)+' Å</text>';
 for(let t of [0,10,20,30,39])html+='<text x="'+X(t)+'" y="198" fill="#b6cccc" text-anchor="middle" font-size="11">'+times[t]+'</text>';
 html+='<text x="9" y="12" fill="#b6cccc" font-size="11">Å</text><text x="328" y="214" text-anchor="middle" fill="#b6cccc" font-size="11">Saved production time (ps)</text>';
 curves.forEach((s,i)=>{if(!s)return;html+='<polyline points="'+s.map((v,t)=>X(t).toFixed(2)+','+Y(v).toFixed(2)).join(' ')+'" fill="none" stroke="'+palette[i]+'" stroke-width="1.7"/>';html+='<circle cx="'+X(frame)+'" cy="'+Y(s[frame])+'" r="4" fill="'+palette[i]+'" stroke="#fff"><title>'+escape(fmt(s[frame],3)+' Å')+'</title></circle>'});
 html+='<line x1="'+X(frame)+'" x2="'+X(frame)+'" y1="'+top+'" y2="'+bottom+'" stroke="#e9eacb" opacity=".55" pointer-events="none"/>';
 return '<svg viewBox="0 0 '+w+' '+h+'" aria-label="Nearest distance traces for exact named residue" role="img">'+html+'</svg>';
}
function renderDetail(){
 const r=lookup.get(selected);if(!r)return;
 $('selected').value=selected;$('time').textContent=(155+5*frame)+' ps';$('selectedTitle').textContent=selected+' '+readName(selected)+' · '+(region(selected)==='—'?'mapped contact residue':region(selected));
 let summary='Seed 12217 '+signed(r.bySeed[0].effect)+' '+unit()+'; seed 84743 '+signed(r.bySeed[1].effect)+' '+unit()+'. ';
 if(r.direction)summary+='Both seeds point in the same direction; weaker-seed magnitude '+fmt(r.lowerMagnitude,metric==='distance'?3:1)+' '+unit()+'. '+(r.halves?'Both time halves agree.':'At least one time half differs or has no effect.')+' '+(r.thresholds===null?'':r.thresholds?'Neighboring cutoffs agree.':'The sign changes or becomes zero at a neighboring cutoff.');
 else if(!r.matched)summary+='A contrast corner is missing; do not interpret the absent seed as zero.';
 else summary+=r.rating==='unchanged'?'No selected-descriptor contrast in either seed.':'Direction is not reproduced with a nonzero effect in both seeds.';
 if(r.bySeed.some(s=>Number.isFinite(s.forced)&&Math.abs(s.forced)>1e-8))summary+=' Warning: the additive occupancy prediction exceeds its physical 0–100% support in at least one seed, so its residual sign is partly or entirely forced by the ceiling/floor; that is not evidence of biochemical epistasis.';
 $('selectedSummary').textContent=summary;
 $('detail').innerHTML=design.seeds.map((s,j)=>{
  const stats=r.bySeed[j],curves=s.corners.map(rec=>series(rec,rec&&raws.get(rec.key),site,zone,selected)),times=s.corners.find(Boolean)?.times??Array.from({length:40},(_,i)=>155+5*i);
  let labels=design.terms.map((t,i)=>'<span style="color:'+palette[i]+'">● '+escape(termLabel(t))+(s.corners[i]?'':' · MISSING')+'</span>').join('');
  const chart=curves.some(Boolean)?graph(curves,times):'<p>Missing all corners.</p>';
  let table=design.terms.map((t,i)=>{const rr=s.corners[i],v=stats.values[i],q=rr?'atomic-contact.html?rep='+encodeURIComponent(rr.key)+'&site='+site+'&frame='+frame+'&region='+(zone==='ring'?'ring':'whole')+'&residue='+encodeURIComponent(selected):null;
   return '<tr><td style="color:'+palette[i]+'">'+escape(termLabel(t))+'</td><td>'+fmt(v,metric==='distance'?3:1)+'</td><td>'+fmt(curves[i]?.[frame],3)+'</td><td>'+(q?'<a href="'+escape(q)+'">Inspect ↗</a>':'<span class="ci-hold">MISSING</span>')+'</td></tr>';
  }).join('');
  return '<article><h3>Seed '+s.seed+' · <span class="'+(stats.effect===null?'ci-hold':stats.effect>0?'pos':'neg')+'">'+signed(stats.effect)+' '+unit()+'</span></h3><div class="ac-tracekey">'+labels+'</div>'+chart+'<div class="ac-table"><table><thead><tr><th>Exact corner</th><th>Summary '+(metric==='occupancy'?'%':'Å')+'</th><th>Frame Å</th><th>3D residue</th></tr></thead><tbody>'+table+'</tbody></table></div><p class="ci-small">Early / late: '+signed(stats.early)+' / '+signed(stats.late)+' '+unit()+'. '+(metric==='occupancy'?'Cutoff sweep '+fmt(cut-.5,2)+' / '+fmt(cut,2)+' / '+fmt(cut+.5,2)+' Å: '+stats.cutoff.map(signed).join(' / ')+' pp.':'')+'</p>'+(mode==='interaction'&&Number.isFinite(stats.expected)?'<div class="ci-note"><b>Additive expectation:</b> '+fmt(stats.expected,metric==='occupancy'?1:3)+' '+(metric==='occupancy'?'%':'Å')+(metric==='occupancy'&&Number.isFinite(stats.forced)?'. '+(Math.abs(stats.forced)>1e-8?'Outside occupancy support. Minimum unavoidable signed residual '+signed(stats.forced)+' pp; additional departure '+signed(stats.beyondBound)+' pp. This clips the null only as a diagnostic, not a biological model.':'Within 0–100% occupancy support.'):'')+'</div>':'')+'</article>';
 }).join('');
}
function selection(res){if(!lookup.has(res))return;selected=res;renderMap();renderRows();renderDetail();setQuery()}
function setQuery(){
 const q=new URLSearchParams({mode,site,zone,metric,redox:$('redox').value,genotype:$('genotype').value,cut:String(cut),window,residue:selected??'',frame:String(frame)});
 history.replaceState(null,'','?'+q.toString());
}
function calculate(){
 if(!records.length)return;mode=$('mode').value;site=$('site').value;zone=$('zone').value;metric=$('metric').value;cut=+$('cut').value;window=$('window').value;
 $('cutOut').textContent=fmt(cut,2)+' Å';$('cutControl').hidden=metric==='distance';$('redoxControl').hidden=mode==='redox';$('genotypeControl').hidden=mode!=='redox';
 design=makeDesign(records,mode,$('redox').value,$('genotype').value);
 rows=resids.map(res=>residueEffect(design,raws,site,zone,res,cut,metric,window));lookup=new Map(rows.map(r=>[r.residue,r]));
 if(!selected||!lookup.has(selected))selected=rankRows(rows)[0]?.residue;
 formula();renderMap();renderRows();renderDetail();setQuery();
}
for(const id of ['mode','site','zone','metric','redox','genotype','window','cut'])$(id).addEventListener('input',()=>{if(ready){if(['mode','site','zone','metric','redox','genotype'].includes(id))selected=null;calculate()}});
for(const id of ['chain','filter','sort','search'])$(id).addEventListener('input',()=>{if(ready)renderRows()});
$('rows').onclick=e=>{const r=e.target.closest('[data-select]');if(r)selection(r.dataset.select)};
$('map').onclick=e=>{if(e.target.dataset.res)selection(e.target.dataset.res)};
$('selected').onchange=()=>selection($('selected').value);
$('frame').oninput=()=>{frame=Math.max(0,Math.min(39,+$('frame').value));renderDetail();setQuery()};
$('download').onclick=()=>{
 if(!ready)return;
 const quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';
 const headers=['residue','residue_name','region','contrast','cofactor_site','cofactor_part','metric','window','cutoff_A','seed','effect','early','late','cut_minus_0.5','cut_same','cut_plus_0.5','corner_labels','corner_values','missing_indices','additive_expected','minimum_boundary_residual','additional_departure_from_boundary','same_nonzero_sign_both','halves_sign','cutoff_sign'];
 const csv=[headers.join(','),...rows.flatMap(r=>r.bySeed.map(s=>[r.residue,readName(r.residue),region(r.residue),mode,site,zone,metric,window,metric==='occupancy'?cut:null,s.seed,s.effect,s.early,s.late,...(metric==='occupancy'?s.cutoff:[null,null,null]),design.terms.map(termLabel).join(' | '),s.values.map(x=>x??'MISSING').join(' | '),s.missing.join(';'),s.expected,s.forced,s.beyondBound,r.direction,r.halves,r.thresholds].map(quote).join(',')))].join('\n');
 const url=URL.createObjectURL(new Blob([csv],{type:'text/csv'})),a=document.createElement('a');a.href=url;a.download='nqo1-contact-intervention-'+mode+'-'+site+'-'+zone+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(url),900)
};
try{
 const data=await fetchData('index.json');
 if(data.replicas.length!==17||data.order!=='[site C,D][zone ring,nonring][frame][residue]')throw Error('Unexpected public array format');
 records=prepareRecords(data.replicas);
 resids=[...new Set(records.flatMap(r=>r.residues))].sort((a,b)=>a.localeCompare(b,undefined,{numeric:true}));
 $('selected').innerHTML=resids.map(r=>opt(r,r)).join('');
 await Promise.all(records.map(async r=>{let b=new Float32Array(await fetchData(r.file,true));if(b.length!==2*2*40*r.residues.length||!b.every(Number.isFinite))throw Error('Invalid binary '+r.key);raws.set(r.key,b)}));
 selected=resids.includes(query.get('residue'))?query.get('residue'):null;frame=query.has('frame')?Math.max(0,Math.min(39,Math.round(Number(query.get('frame'))||0))):0;$('frame').value=frame;
 ready=true;calculate();$('status').textContent='All 17 derived arrays loaded · exact residue IDs · two velocity seeds · no pooled trajectory frames.';
 windowThis();
}catch(e){fail(e)}
function windowThis(){globalThis.__contactIntervention={get state(){return status()}}}
