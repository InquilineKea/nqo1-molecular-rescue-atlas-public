const $=id=>document.getElementById(id);
const esc=v=>String(v??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(v,d=2)=>Number.isFinite(v)?v.toFixed(d).replace(/\.00$/,''):'—';
const A=(id,label,unit,dir,note,group='Catalytic space')=>({id,label,unit,dir,note,group});
const AXES=[
 A('loopClear','Entrance-loop clear mappings','%',1,'Percent of saved rigid public reference mappings with no ≥0.60 Å hard overlap. All mappings are not independent experiments.'),
 A('substrateClear','Substrate clear mappings','%',1,'Among mappings with modeled substrate, percent with no hard overlap. Geometry only, not turnover.'),
 A('substrateGap','Worst substrate VdW gap','Å',1,'Minimum ligand–substrate van der Waals surface gap across same occupied mappings. Larger means more geometric clearance.'),
 A('loopGap','Worst entrance-loop VdW gap','Å',1,'Minimum ligand–entrance loop van der Waals surface gap over 24 mappings.'),
 A('fadClear','FAD clear mappings','%',1,'Percent with no ≥0.60 Å hard overlap with FAD; does not measure retention.'),
 A('fadGap','Worst FAD VdW gap','Å',null,'Signed surface gap over 24 archived rigid maps. Proximity is neither intrinsically good nor bad.'),
 A('nativeFadDistance','Native FAD nearest heavy-atom distance','Å',null,'Saved ligand–FAD nearest heavy atom distance; geometric only.'),
 A('fadContacts','Median ligand atoms near FAD','atoms',null,'Number of saved ligand atoms making close geometric FAD contact; no universal favorable direction.'),
 A('localClear','Local rigid transfer clear','%',1,'No hard ligand–protein/FAD overlap in the six sampled checkpoints of the selected condition; local fit, not redocking.','Checkpoint sensitivity'),
 A('globalClear','Global rigid transfer clear','%',1,'No hard overlap in the same six checkpoints after global/core alignment; ligand motion not simulated.','Checkpoint sensitivity'),
 A('localGap','Local worst surface gap','Å',1,'Worst ligand–protein/FAD clearance among six checkpoints after local fit.','Checkpoint sensitivity'),
 A('globalGap','Global worst surface gap','Å',1,'Worst clearance among six checkpoints after global fit.','Checkpoint sensitivity'),
 A('localRetention','Local reference-contact retention','%',1,'Median retained archived residue contacts (≤4.5 Å) after local fit. Descriptive geometric preservation only.','Checkpoint sensitivity'),
 A('globalRetention','Global reference-contact retention','%',1,'Median retained archived residue contacts after core fit. Not energetic binding.','Checkpoint sensitivity'),
 A('Shift','Local pose displacement','Å',null,'Median rigid shift caused by local fit in six selected checkpoints. This is not ligand mobility.','Checkpoint sensitivity'),
 A('shieldCTD','CTD hydrophobic shielding','Å²',null,'Archived ligand-removed baseline mean minus ligand-present LowMode mean; unequal conformer counts prohibit a strict rank.','Proteostasis proxy'),
 A('shieldNZ','K271 NZ shielding','Å²',null,'Direct lysine nitrogen burial proxy. No ubiquitination or lifetime measurement.','Proteostasis proxy'),
 A('shieldSC','K271 side-chain shielding','Å²',null,'Whole side-chain burial proxy; distinct from NZ protection.','Proteostasis proxy'),
 A('shieldLoop','Loop127–134 backbone shielding','Å²',null,'Protein backbone ASA proxy; not measured catalytic activity.','Proteostasis proxy'),
 A('torsionRMSE','QM/MM torsion disagreement','kcal/mol',null,'Two archived strict scan comparisons; compounds and model versions differ. Not universal force-field validity.','Model validity'),
 ...[['DILI','DILI'],['AMES','Ames'],['hERG','hERG'],['ClinTox','ClinTox'],['BBB_Martins','BBB'],['PAMPA_NCATS','PAMPA']].map(([k,l])=>A('tx_'+k,l+' archived predictor '+(['BBB_Martins','PAMPA_NCATS'].includes(k)?'min':'max'),'score',null,'Extreme over exact raw submissions; repeats not independent, model checkpoint not verified, not a probability of harm or validated safety.','Toxicology'))
];
const AX=Object.fromEntries(AXES.map(a=>[a.id,a]));
const checkpoint=new Set(AXES.filter(a=>a.group==='Checkpoint sensitivity').map(a=>a.id));
export const getEvidence=(r,id,cond='oxP')=>r.axes[checkpoint.has(id)?cond+'_'+id:id]??null;
const val=(r,id,c)=>getEvidence(r,id,c)?.value;
export function pareto(rows,x,y,condition='oxP'){
 const dx=AX[x]?.dir,dy=AX[y]?.dir;
 if(!dx||!dy||x===y)return null;
 const common=rows.filter(r=>Number.isFinite(val(r,x,condition))&&Number.isFinite(val(r,y,condition)));
 // Guard even if archived record coverage unexpectedly changes. Unequal numbers of
 // geometric mappings/checkpoints are not comparable; require the same denominator
 // on each axis for every point before declaring a frontier.
 const nx=new Set(common.map(r=>getEvidence(r,x,condition).n));
 const ny=new Set(common.map(r=>getEvidence(r,y,condition).n));
 if(nx.size>1||ny.size>1)return null;
 return new Set(common.filter(b=>!common.some(a=>a.key!==b.key&&dx*val(a,x,condition)>=dx*val(b,x,condition)&&dy*val(a,y,condition)>=dy*val(b,y,condition)&&(dx*val(a,x,condition)>dx*val(b,x,condition)||dy*val(a,y,condition)>dy*val(b,y,condition)))).map(r=>r.key));
}
function flags(r,c='oxP'){
 const f=[];
 if(Object.values(r.gate).some(v=>v===false||v==='False'))f.push('Recorded strain gate failed');
 if(r.torsion)f.push('QM/MM torsion disagreement');
 if(r.alerts.length)f.push('MOE structural alert');
 if(['DILI','AMES','hERG','ClinTox'].some(k=>getEvidence(r,'tx_'+k,c)?.value>.15))f.push('Archive predictor >0.15 band');
 if(getEvidence(r,'loopClear',c)?.value<100)f.push('Rigid loop overlap');
 return f;
}
function option(v,l){return '<option value="'+esc(v)+'">'+esc(l)+'</option>'}
const plotNS='http://www.w3.org/2000/svg';
const colorMap={RA:'#62daef',DE:'#f2aa68',CS:'#aa93f7','ADMET archive only':'#94a4b1',other:'#97d5ae'};
const groupOf=r=>r.site||r.family[0]||'other';
const pretty=(r,id,c)=>{const v=getEvidence(r,id,c),a=AX[id];if(!v)return '—';return fmt(v.value)+(a.unit==='%'?'%':a.unit==='score'?'':' '+a.unit)};
const valueHtml=(r,id,c)=>{
 let v=getEvidence(r,id,c);if(!v)return '<span class="frontMissing">Not recovered</span>';
 return '<b>'+esc(pretty(r,id,c))+'</b><small>'+esc(v.pass!=null?v.pass+'/'+v.n+' clear':v.n+' sampled/recorded')+(v.min!=null?' · range '+fmt(v.min)+' to '+fmt(v.max):'')+'</small>';
};
export function makeFrontier({leads,openPage}){
 let d,loaded,ready=false,base=[],selected,compare,pg=0,ps=16,relation,chosen={x:'loopClear',y:'localClear'},active=true;
 const cond=()=>$('frCond').value||'oxP';
 const tooltip=()=> $('frTooltip');
 function svg(tag,attrs,text){
  let n=document.createElementNS(plotNS,tag);Object.entries(attrs).forEach(([k,v])=>n.setAttribute(k,v));if(text!=null)n.textContent=text;return n;
 }
 function sourceLinks(row){
  return [['evidencematrix','Evidence matrix',row.pose],['ensemble','Checkpoint motion',row.pose],['interference','Catalytic access',row.pose],['toxicology','Toxicology',true],['evidencegaps','Next test',true]].filter(x=>x[2]).map(([p,l])=>'<button data-fr-page="'+p+'">'+l+'</button>').join('');
 }
 function detail(){
  let r=d.rows.find(r=>r.key===selected),q=d.rows.find(r=>r.key===compare),c=cond();
  if(!r)return;
  $('frDetailTitle').textContent=r.id+' · '+groupOf(r);
  let groups=[
   ['Catalytic space',['substrateClear','substrateGap','loopClear','loopGap','fadClear','nativeFadDistance','fadContacts']],
   ['Selected checkpoint condition',['globalClear','localClear','globalRetention','localRetention','localGap','Shift']],
   ['Proteostasis / burial',['shieldCTD','shieldNZ','shieldSC','shieldLoop']],
   ['Toxicology (model only)',['tx_DILI','tx_AMES','tx_hERG','tx_ClinTox','tx_BBB_Martins','tx_PAMPA_NCATS']]
  ];
  $('frDetail').innerHTML='<div class="frontID">'+esc(r.key)+'</div><p>'+flags(r,c).map(f=>'<span class="frontFlag">'+esc(f)+'</span>').join('')+'</p><div class="frontLink">'+sourceLinks(r)+'</div>'+groups.map(([title,ids])=>'<details class="frDetails" '+(title==='Selected checkpoint condition'?'open':'')+'><summary>'+title+'</summary>'+ids.map(id=>'<div class="frontField"><span>'+esc(AX[id].label)+'</span><div>'+valueHtml(r,id,c)+'</div></div>').join('')+'</details>').join('')+'<div class="frontField"><span>Force-field evidence</span><div>'+([r.torsion?('Archived scan RMSE '+r.torsion.rmse+' kcal/mol; '+r.torsion.method):'',...Object.entries(r.gate).map(([k,v])=>k+': '+v)].filter(Boolean).map(esc).join('<br>')||'<span class="frontMissing">Not recovered</span>')+'</div></div><p class="frontNote">Direct matched catalytic turnover, FAD retention and protein lifetime: not recovered in this archive. A geometric pass is not evidence of biochemical rescue.</p>';
  $('frDetail').querySelectorAll('[data-fr-page]').forEach(b=>b.onclick=()=>openPage?.(b.dataset.frPage,r.key));
  if(!q)return;
  let ids=[chosen.x,chosen.y,'fadClear','shieldCTD','shieldNZ','tx_DILI','tx_AMES','torsionRMSE'].filter((x,i,a)=>a.indexOf(x)===i);
  $('frCompareDetail').innerHTML='<div class="tableWrap"><table><thead><tr><th>Evidence lane</th><th>'+esc(r.id)+'</th><th>'+esc(q.id)+'</th></tr></thead><tbody>'+ids.map(id=>'<tr><th>'+esc(AX[id].label)+'</th><td>'+valueHtml(r,id,c)+'</td><td>'+valueHtml(q,id,c)+'</td></tr>').join('')+'<tr><th>Model flags</th><td>'+esc(flags(r,c).join('; ')||'None in recovered fields')+'</td><td>'+esc(flags(q,c).join('; ')||'None in recovered fields')+'</td></tr><tr><th>Direct turnover</th><td class="frontMissing">Not recovered</td><td class="frontMissing">Not recovered</td></tr></tbody></table></div><p class="subtle">The two records may have different evidence coverage. Missing values are neither good nor bad. No score is summed.</p>';
 }
 function color(r,mode){
  if(mode==='flag')return flags(r).length?'#ef9867':'#7bd0c2';
  if(mode==='data')return Object.keys(r.axes).length>=20?'#73d8cf':Object.keys(r.axes).length>=8?'#a6a2e9':'#94a4b1';
  return colorMap[groupOf(r)]||colorMap.other;
 }
 function plot(){
  let x=chosen.x,y=chosen.y,c=cond(),showRange=$('frRange').checked,mode=$('frColor').value;
  let pts=base.filter(r=>Number.isFinite(val(r,x,c))&&Number.isFinite(val(r,y,c))),sx=AX[x],sy=AX[y],s=$('frPlot');
  relation=pareto(base,x,y,c);
  s.replaceChildren();tooltip().hidden=true;
  $('frInterpret').innerHTML='<b>Horizontal:</b> '+esc(sx.note)+'<br><b>Vertical:</b> '+esc(sy.note);
  $('frCommon').textContent=pts.length+'/'+base.length+' states have both coordinates; '+(base.length-pts.length)+' omitted from plot (not scored). '+(relation?relation.size+' non-dominated on these two axes only, including ties.':'Descriptive map only; incomparable or directionless axes disable Pareto highlighting.');
  const W=820,H=460,L=77,R=34,T=24,B=64;
  if(!pts.length){s.append(svg('text',{x:W/2,y:H/2,'text-anchor':'middle',class:'frPlotTitle'},'No common measurements for these axes.'));return;}
  function extent(a){
   let all=pts.flatMap(r=>{let z=getEvidence(r,a,c);return showRange?[z.value,z.min,z.max].filter(Number.isFinite):[z.value]});
   let lo=Math.min(...all),hi=Math.max(...all);
   if(AX[a].unit==='%')return [0,105];
   if(lo===hi){let m=Math.max(Math.abs(lo)*.08,0.1);lo-=m;hi+=m}
   else{let m=(hi-lo)*.05;lo-=m;hi+=m}return [lo,hi];
  }
  let [xmin,xmax]=extent(x),[ymin,ymax]=extent(y),px=v=>L+(W-L-R)*(v-xmin)/(xmax-xmin),py=v=>H-B-(H-B-T)*(v-ymin)/(ymax-ymin);
  for(let i=0;i<=5;i++){
   let a=xmin+(xmax-xmin)*i/5,b=ymin+(ymax-ymin)*i/5;
   s.append(svg('line',{x1:px(a),x2:px(a),y1:T,y2:H-B,class:'frGrid'}),svg('text',{x:px(a),y:H-B+18,class:'frAxis','text-anchor':'middle'},fmt(a,1)),svg('line',{x1:L,x2:W-R,y1:py(b),y2:py(b),class:'frGrid'}),svg('text',{x:L-9,y:py(b)+4,class:'frAxis','text-anchor':'end'},fmt(b,1)));
  }
  s.append(svg('text',{x:(L+W-R)/2,y:H-15,'text-anchor':'middle',class:'frLabel'},sx.label+' ('+sx.unit+')'),svg('text',{x:17,y:(T+H-B)/2,transform:'rotate(-90 17 '+(T+H-B)/2+')','text-anchor':'middle',class:'frLabel'},sy.label+' ('+sy.unit+')'));
  if(relation){
   const front=pts.filter(r=>relation.has(r.key)).sort((a,b)=>val(a,x,c)-val(b,x,c));
   if(front.length>1)s.append(svg('polyline',{points:front.map(r=>px(val(r,x,c))+','+py(val(r,y,c))).join(' '),fill:'none',stroke:'#e1f8be','stroke-width':'1.6','stroke-dasharray':'5 6',opacity:'.65'}));
  }
  const coords=new Map();
  for(let r of pts){let a=px(val(r,x,c)),b=py(val(r,y,c)),k=a.toFixed(3)+'|'+b.toFixed(3);if(!coords.has(k))coords.set(k,[]);coords.get(k).push(r)}
  [...coords.entries()].forEach(([k,rs])=>{
   let [a,b]=k.split('|').map(Number),rr=rs.find(r=>r.key===selected)||rs[0],n=rs.length,focus=rs.some(r=>r.key===selected),ring=relation&&rs.some(r=>relation.has(r.key)),cc=color(rr,mode);
   if(showRange)for(let r of rs){let u=getEvidence(r,x,c),v=getEvidence(r,y,c),col=color(r,mode);if(u.min!=null)s.append(svg('line',{x1:px(u.min),x2:px(u.max),y1:b,y2:b,stroke:col,opacity:.22}));if(v.min!=null)s.append(svg('line',{x1:a,x2:a,y1:py(v.min),y2:py(v.max),stroke:col,opacity:.22}));}
   let e=svg('circle',{cx:a,cy:b,r:focus?9:n>1?7:5,fill:cc,stroke:focus?'#fff':ring?'#e1f8be':'#172738','stroke-width':focus?3:ring?2:1.2,class:'frDot',tabindex:'0','aria-label':rr.id+(n>1?' and '+(n-1)+' tied states':'')+'; '+pretty(rr,x,c)+', '+pretty(rr,y,c)});
   let title=svg('title',{},rs.map(r=>r.id).join(', ')+' · '+pretty(rr,x,c)+' × '+pretty(rr,y,c));e.append(title);
   let tip=()=>{
    tooltip().innerHTML='<b>'+esc(rs.map(r=>r.id).slice(0,6).join(', '))+(n>6?' + '+(n-6)+' more':'')+'</b><br>'+esc(pretty(rr,x,c))+' · '+esc(pretty(rr,y,c))+(n>1?'<br>'+n+' overlaid points; click to cycle':'');
    tooltip().hidden=false;tooltip().style.left=Math.min(a/W*100,68)+'%';tooltip().style.top=Math.max(b/H*100-9,2)+'%';
   };
   e.onfocus=e.onmouseenter=tip;e.onblur=e.onmouseleave=()=>tooltip().hidden=true;e.onclick=()=>{let i=rs.findIndex(r=>r.key===selected);pick(rs[(i+1)%n].key)};e.onkeydown=ev=>{if(ev.key==='Enter'||ev.key===' '){ev.preventDefault();e.onclick()}};
   s.append(e);
   if(n>1)s.append(svg('text',{x:a+9,y:b-7,fill:'#dfeaf2','font-size':10,'pointer-events':'none'},String(n)));
  });
  const leg=mode==='flag'?[['#ef9867','At least one recorded flag'],['#7bd0c2','No flag in recovered fields (not a pass)']]:mode==='data'?[['#73d8cf','≥20 displayed axis values'],['#a6a2e9','8–19 values'],['#94a4b1','<8 values']]:Object.entries(colorMap).map(([k,v])=>[v,k]);
  $('frLegend').innerHTML=leg.map(([k,v])=>'<span><i style="background:'+k+'"></i>'+esc(v)+'</span>').join('')+(relation?'<span><i style="background:transparent;border:2px solid #e1f8be"></i>Non-dominated</span>':'')+'<span><i style="background:#243240;border:2px solid #fff"></i>Selected</span>';
 }
 function table(){
  let x=chosen.x,y=chosen.y,c=cond();
  let rowRelation=r=>!Number.isFinite(val(r,x,c))||!Number.isFinite(val(r,y,c))?'Not plotted':relation==null?'Descriptive':relation.has(r.key)?'Non-dominated':'Dominated (2 axes)';
  // Group measured rows first, then names, never a score.
  let rows=[...base].sort((a,b)=>(rowRelation(a)==='Not plotted')-(rowRelation(b)==='Not plotted')||a.id.localeCompare(b.id));
  pg=Math.min(pg,Math.max(0,Math.ceil(rows.length/ps)-1));
  $('frXCol').textContent=AX[x].label;$('frYCol').textContent=AX[y].label;
  $('frCount').textContent=rows.length+' exact states · page '+(pg+1)+' of '+Math.max(1,Math.ceil(rows.length/ps));
  $('frPrev').disabled=pg===0;$('frNext').disabled=(pg+1)*ps>=rows.length;
  $('frRows').innerHTML=rows.slice(pg*ps,(pg+1)*ps).map(r=>'<tr><th><button data-frkey="'+esc(r.key)+'">'+esc(r.id)+'</button><small>'+esc(groupOf(r))+'</small></th><td>'+valueHtml(r,x,c)+'</td><td>'+valueHtml(r,y,c)+'</td><td>'+esc(rowRelation(r))+'</td><td>'+flags(r,c).map(f=>'<span class="frontFlag">'+esc(f)+'</span>').join('')+'</td></tr>').join('');
  $('frRows').querySelectorAll('[data-frkey]').forEach(e=>e.onclick=()=>pick(e.dataset.frkey));
 }
 function pick(k){selected=k;$('frSelect').value=k;plot();table();detail()}
 function refresh(){
  let s=$('frScope').value,f=$('frFamily').value,q=$('frSearch').value.toLowerCase();
  base=d.rows.filter(r=>(s==='all'||s==='poses'&&r.pose||s==='low'&&r.lowMode||s==='tox'&&r.toxCounts.publicRecords||s==='archive'&&r.archiveOnly)&&(!f||r.site===f||r.family.includes(f))&&(!q||[r.id,r.key,...r.aliases,...r.family].join(' ').toLowerCase().includes(q)));
  chosen={x:$('frX').value,y:$('frY').value};plot();table();detail();
 }
 function download(){
  let ids=AXES.map(a=>a.id),c=cond(),quote=x=>'"'+String(x??'').replace(/"/g,'""')+'"',header=['exact_inchikey','name','family','condition',...ids.flatMap(id=>[id,id+'_n',id+'_range_min',id+'_range_max']), 'model_flags'];
  let rows=base.map(r=>[r.key,r.id,groupOf(r),c,...ids.flatMap(id=>{let a=getEvidence(r,id,c);return [a?.value,a?.n,a?.min,a?.max]}),flags(r,c).join('; ')]);
  let b=new Blob([[header,...rows].map(r=>r.map(quote).join(',')).join('\n')],{type:'text/csv'}),url=URL.createObjectURL(b),a=document.createElement('a');a.href=url;a.download='nqo1_frontier_'+c+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(url),500);
 }
 async function init(){
  active=true;if(ready){refresh();return}
  if(!loaded)loaded=fetch('data/frontier.json').then(r=>{if(!r.ok)throw Error(r.status);return r.json()});
  d=await loaded;ready=true;
  $('frHeadline').innerHTML=[['Exact chemical states',d.rows.length],['Mapped poses',d.rows.filter(r=>r.pose).length],['LowMode shielding',d.rows.filter(r=>r.lowMode).length],['Raw ADMET states',d.rows.filter(r=>r.toxCounts.publicRecords).length],['Direct turnover recovered',0]].map(([l,n])=>'<div><strong>'+n+'</strong><span>'+l+'</span></div>').join('');
  let allFamilies=[...new Set(d.rows.flatMap(r=>[...r.family,r.site].filter(Boolean)))].sort();
  $('frFamily').innerHTML=option('','All families')+allFamilies.map(x=>option(x,x)).join('');
  $('frCond').innerHTML=d.groups.map(g=>option(g.key,g.label)).join('');$('frCond').value='oxP';
  let axisOptions=[...new Set(AXES.map(a=>a.group))].map(g=>'<optgroup label="'+esc(g)+'">'+AXES.filter(a=>a.group===g).map(a=>option(a.id,a.label)).join('')+'</optgroup>').join('');
  $('frX').innerHTML=$('frY').innerHTML=axisOptions;$('frX').value=chosen.x;$('frY').value=chosen.y;
  let opts=d.rows.slice().sort((a,b)=>a.id.localeCompare(b.id)).map(r=>option(r.key,r.id+' · '+groupOf(r))).join('');
  $('frSelect').innerHTML=$('frCompare').innerHTML=opts;
  selected=d.rows.find(r=>r.id==='RA608')?.key||d.rows[0].key;compare=d.rows.find(r=>r.id==='CAT_DE_014')?.key||d.rows[1].key;
  $('frSelect').value=selected;$('frCompare').value=compare;
  ['frScope','frFamily','frCond','frX','frY','frColor','frRange'].forEach(id=>$(id).onchange=()=>{pg=0;refresh()});
  $('frSearch').oninput=()=>{pg=0;refresh()};$('frSelect').onchange=()=>pick($('frSelect').value);$('frCompare').onchange=()=>{compare=$('frCompare').value;detail()};
  $('frPrev').onclick=()=>{pg--;table()};$('frNext').onclick=()=>{pg++;table()};$('frDownload').onclick=download;
  if(active)refresh();
 }
 return {init,stop:()=>{active=false;if(tooltip())tooltip().hidden=true},select:async key=>{await init();if(d.rows.some(r=>r.key===key))pick(key)}};
}
