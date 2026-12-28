const $=id=>document.getElementById(id);
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(v,n=2)=>Number.isFinite(v)?v.toFixed(n):'—';
const colorSeed=s=>s===12217?'#64e2d0':'#e3a6fa';
export const METRICS={
 N5_loop127_A:{name:'FAD N5–entrance loop distance',unit:'Å',chain:true,why:'Distance from flavin N5 to entrance-loop region; a geometric access proxy, not electron-transfer or substrate flux.'},
 fad_center_loop127_A:{name:'FAD-center–entrance loop distance',unit:'Å',chain:true,why:'Center-of-FAD to entrance-loop distance; geometric separation, not a catalytic rate.'},
 K271_NZ_sasa_A2:{name:'K271 terminal nitrogen exposure',unit:'Å²',chain:true,why:'Solvent-accessible area of the K271 NZ atom, a local exposure proxy. Exposure is not degradation or ubiquitination.'},
 ctd_core_A:{name:'CTD–core separation',unit:'Å',chain:true,why:'Archived separation of CTD from core: geometric packing, not a binding energy.'},
 ctd_rmsd_A:{name:'CTD RMSD',unit:'Å',chain:true,why:'CTD displacement from its aligned starting structure; not an absolute measure of protein folding.'},
 loop57_rmsd_A:{name:'FAD loop 57–66 RMSD',unit:'Å',chain:true,why:'Deviation of the FAD-contacting loop from the aligned starting reference.'},
 loop127_rmsd_A:{name:'Entrance loop 127–134 RMSD',unit:'Å',chain:true,why:'Deviation of the entrance loop from the aligned starting reference, not an opening angle.'},
 core_CTD_contacts_fraction:{name:'Core–CTD contact fraction',unit:'fraction',why:'Archived contact fraction relative to the source definition, not a stability constant.'},
 interprotomer_contacts_fraction:{name:'Interprotomer contact fraction',unit:'fraction',why:'Fraction of archived reference dimer contacts retained under the source geometry definition.'},
 dimer_core_separation_A:{name:'Dimer core separation',unit:'Å',why:'Separation of dimer cores, a geometry proxy for packing and not dimer dissociation energy.'},
 core_rmsd_A:{name:'Core alignment RMSD',unit:'Å',why:'Aligned core deviation from its starting model.'}
};
const labelGen=g=>g==='WT_holo'?'WT':g==='P187S_5EA2_holo'?'P187S':g.replace('P187S_','P187S + ').replace('_holo','').replace('_',' + ');
const condKey=(g,r)=>r+'|'+g;
const condLabel=(g,r)=>labelGen(g)+' · '+r+' FAD';
export function metricValue(frame,key,chain='mean'){
 const m=METRICS[key];if(!m)return NaN;
 if(!m.chain)return frame[key];
 if(chain==='A'||chain==='B')return frame[chain+'_'+key];
 const a=frame['A_'+key],b=frame['B_'+key];return Number.isFinite(a)&&Number.isFinite(b)?(a+b)/2:NaN;
}
export function prepareLandscape(data){
 const checkpoints=new Map();
 for(const g of data.coordinateSets)for(const f of g.frames)checkpoints.set([g.redox,g.genotype,g.seed,f.time_ps].join('|'),{...f,coordKey:g.key,identity:g.identity});
 const states=new Map(),rows=[];
 for(const r of data.replicas){const key=condKey(r.genotype,r.redox);if(!states.has(key))states.set(key,{key,label:condLabel(r.genotype,r.redox),redox:r.redox,genotype:r.genotype,rows:[]});
  for(const frame of r.frames){const id=[r.redox,r.genotype,r.seed,frame.time_ps].join('|');const row={...frame,id,condition:key,checkpoint:checkpoints.get(id)||null};states.get(key).rows.push(row);rows.push(row);}
 }
 return{states:[...states.values()],rows,checkpoints};
}
export function buildBins(points,extent,n){
 const {xmin,xmax,ymin,ymax}=extent;
 const bins=Array.from({length:n*n},(_,i)=>({i,ix:i%n,iy:Math.floor(i/n),points:[]}));
 for(const p of points){const ix=Math.min(n-1,Math.max(0,Math.floor((p.x-xmin)/(xmax-xmin)*n))),iy=Math.min(n-1,Math.max(0,Math.floor((p.y-ymin)/(ymax-ymin)*n)));bins[iy*n+ix].points.push(p)}
 return bins.map(b=>({...b,n:b.points.length,p:points.length?b.points.length/points.length:0,log:b.points.length?-Math.log(b.points.length/points.length):null}));
}
function extentFor(points){const x=points.map(r=>r.x),y=points.map(r=>r.y);let xmin=Math.min(...x),xmax=Math.max(...x),ymin=Math.min(...y),ymax=Math.max(...y);let px=(xmax-xmin||1)*.05,py=(ymax-ymin||1)*.05;return{xmin:xmin-px,xmax:xmax+px,ymin:ymin-py,ymax:ymax+py}}
function median(v){const r=[...v].sort((a,b)=>a-b);return r.length?(r[Math.floor((r.length-1)/2)]+r[Math.ceil((r.length-1)/2)])/2:NaN}
function heat(t){t=Math.min(1,Math.max(0,t));const stops=[[31,54,72],[45,113,124],[79,208,181],[255,210,119]],i=Math.min(2,Math.floor(t*3)),u=t*3-i;return 'rgb('+stops[i].map((x,j)=>Math.round(x+(stops[i+1][j]-x)*u)).join(',')+')'}
const pText=(p,x,y)=>esc(labelGen(p.genotype)+' '+p.redox+', seed '+p.seed+' · '+p.time_ps+' ps; '+METRICS[x].name+' '+fmt(p.x)+' '+METRICS[x].unit+'; '+METRICS[y].name+' '+fmt(p.y)+' '+METRICS[y].unit+(p.checkpoint?' · actual checkpoint':' · summary only'));
function axisLabel(m){return METRICS[m].name+' ('+METRICS[m].unit+')'}
function opts(a){return a.map(([k,v])=>'<option value="'+esc(k)+'">'+esc(v)+'</option>').join('')}
function line(x1,y1,x2,y2,style=''){return '<line x1="'+x1+'" y1="'+y1+'" x2="'+x2+'" y2="'+y2+'" '+style+'/>'}
function svgText(x,y,t,extra=''){return '<text x="'+x+'" y="'+y+'" fill="#aac4d4" font-size="10" '+extra+'>'+esc(t)+'</text>'}
function stat(n,t){return '<div class="conf-stat"><b>'+esc(n)+'</b><small>'+esc(t)+'</small></div>'}
export function makeConformation({openPage}={}){
 let loaded=null,ready=false,selected=null,A=null,B=null,points=[],settings=null;
 const open=id=>{if(typeof openPage==='function')openPage(id);else{const b=document.querySelector('[data-page="'+id+'"]');b?.click()}};
 function landscape(state,ps,bins,ext,max,mode,n){
  const W=480,H=365,L=68,T=20,R=16,Bot=66, PW=W-L-R,PH=H-T-Bot;
  const xp=x=>L+(x-ext.xmin)/(ext.xmax-ext.xmin)*PW,yp=y=>T+PH-(y-ext.ymin)/(ext.ymax-ext.ymin)*PH;
  let s='<svg viewBox="0 0 '+W+' '+H+'" role="img" aria-label="'+esc(state.label+' sampled conformation coordinates')+'">';
  s+='<rect x="'+L+'" y="'+T+'" width="'+PW+'" height="'+PH+'" fill="#111d2c" stroke="#426175" rx="2"/>';
  for(let i=0;i<=4;i++){const a=L+PW*i/4,b=T+PH*i/4;s+=line(a,T,a,T+PH,'stroke="#6f93a5" stroke-opacity=".22"')+line(L,b,L+PW,b,'stroke="#6f93a5" stroke-opacity=".22"');s+=svgText(a,T+PH+16,fmt(ext.xmin+(ext.xmax-ext.xmin)*i/4,2),'text-anchor="middle"')+svgText(L-6,b+3,fmt(ext.ymax-(ext.ymax-ext.ymin)*i/4,2),'text-anchor="end"')}
  if(mode!=='scatter')for(const b of bins){if(!b.n)continue;const q=mode==='log'?b.log:b.p;let first=b.points.slice().sort((a,c)=>Number(!!c.checkpoint)-Number(!!a.checkpoint))[0];const val=mode==='log'?fmt(q,2):b.n+'/'+ps.length;let x=L+b.ix*PW/n,y=T+PH-(b.iy+1)*PH/n; 
    s+='<rect data-cf-id="'+esc(first.id)+'" class="cf-point" x="'+x+'" y="'+y+'" width="'+PW/n+'" height="'+PH/n+'" fill="'+heat(q/(max||1))+'" fill-opacity=".83" stroke="#121d2f" stroke-width=".7"><title>'+esc(val+' · '+b.n+' saved summary row(s); click to inspect a member (checkpoint preferred)')+'</title></rect>';
    if(n<=10)s+='<text x="'+(x+PW/n/2)+'" y="'+(y+PH/n/2+3)+'" pointer-events="none" fill="'+(q/max>.6?'#112135':'#e6f7f5')+'" font-size="9" text-anchor="middle">'+esc(mode==='log'?fmt(q,1):b.n)+'</text>';
   }
  for(const p of ps){const active=p.id===selected,rad=active?6.8:mode==='scatter'?4:2.1;s+='<circle class="cf-point" data-cf-id="'+esc(p.id)+'" cx="'+xp(p.x)+'" cy="'+yp(p.y)+'" r="'+rad+'" fill="'+colorSeed(p.seed)+'" fill-opacity="'+(mode==='scatter'||active ? .92 : .67)+'" stroke="'+(active?'white':'none')+'" stroke-width="2"><title>'+pText(p,settings.x,settings.y)+'</title></circle>';if(p.checkpoint)s+='<circle cx="'+xp(p.x)+'" cy="'+yp(p.y)+'" r="'+(rad+2.7)+'" fill="none" stroke="#ffd58a" stroke-width="1.45" pointer-events="none"/>'}
  s+=svgText(L+PW/2,H-18,axisLabel(settings.x),'text-anchor="middle"')+svgText(13,T+PH/2,axisLabel(settings.y),'text-anchor="middle" transform="rotate(-90 13 '+(T+PH/2)+')"');
  s+='</svg>';return '<div class="conf-figure"><h3>'+esc(state.label)+'</h3><div class="conf-subtitle"><span>'+ps.length+' summaries · 2 seeds</span><span>'+ps.filter(p=>p.checkpoint).length+' exact checkpoints</span></div>'+s+'</div>'
 }
 function trace(metric){
  const W=660,H=190,L=56,R=13,T=12,D=28,PW=W-L-R,PH=H-T-D;
  let key=metric==='x'?settings.x:settings.y,min=Math.min(...points.map(p=>p[metric])),max=Math.max(...points.map(p=>p[metric]));let pad=(max-min||1)*.05;min-=pad;max+=pad;
  const tmin=Math.min(...points.map(p=>p.time_ps)),tmax=Math.max(...points.map(p=>p.time_ps));let x=t=>L+PW*(t-tmin)/(tmax-tmin||1),y=v=>T+PH*(max-v)/(max-min||1);
  let s='<h3 class="conf-trace-title">'+esc(axisLabel(key))+'</h3><svg viewBox="0 0 '+W+' '+H+'" role="img" aria-label="'+esc(axisLabel(key)+' over archived time')+'">';
  for(let i=0;i<=4;i++){const a=L+PW*i/4,b=T+PH*i/4;s+=line(a,T,a,T+PH,'stroke="#617f92" stroke-opacity=".3"')+line(L,b,W-R,b,'stroke="#617f92" stroke-opacity=".3"');s+=svgText(a,H-8,fmt(tmin+(tmax-tmin)*i/4,0)+' ps','text-anchor="middle"')+svgText(L-5,b+3,fmt(max-(max-min)*i/4,2),'text-anchor="end"')}
  for(const state of [A,B])for(const seed of [12217,84743]){
   let pp=points.filter(p=>p.condition===state.key&&p.seed===seed).sort((a,b)=>a.time_ps-b.time_ps);if(!pp.length)continue;
   let dash=state.key===A.key?'':'stroke-dasharray="5 4"';s+='<polyline points="'+pp.map(p=>x(p.time_ps)+','+y(p[metric])).join(' ')+'" fill="none" stroke="'+colorSeed(seed)+'" stroke-opacity=".65" stroke-width="1.5" '+dash+'/>';
   for(const p of pp){const active=p.id===selected;s+='<circle data-cf-id="'+esc(p.id)+'" class="cf-point" cx="'+x(p.time_ps)+'" cy="'+y(p[metric])+'" r="'+(active?5:p.checkpoint?3.6:2.2)+'" fill="'+colorSeed(seed)+'" stroke="'+(active?'#fff':p.checkpoint?'#ffd58a':'none')+'" stroke-width="'+(active?2:1.3)+'"><title>'+pText(p,settings.x,settings.y)+'</title></circle>'}
  }
  return s+'</svg>';
 }
 function selectedDetails(){
  const p=points.find(p=>p.id===selected);if(!p)return;
  const vals=Object.keys(METRICS).filter(k=>[settings.x,settings.y,'N5_loop127_A','K271_NZ_sasa_A2','interprotomer_contacts_fraction','ctd_core_A'].includes(k));
  $('cfFrame').value=selected;
  $('cfInspection').innerHTML='<h3>'+esc(p.time_ps)+' ps</h3><span class="conf-pill '+(p.checkpoint?'yes':'')+'">'+(p.checkpoint?'Exact atomic checkpoint recovered':'Numerical summary only')+'</span><p>'+esc(condLabel(p.genotype,p.redox)+' · seed '+p.seed)+'</p><dl>'+vals.map(k=>'<dt>'+esc(METRICS[k].name)+'</dt><dd>'+fmt(metricValue(p,k,settings.chain))+' '+esc(METRICS[k].unit)+'</dd>').join('')+'</dl>'+(p.checkpoint?'<p class="source">Coordinate set '+esc(p.checkpoint.coordKey)+' · step '+esc(p.checkpoint.step)+' · fit RMSD '+fmt(p.checkpoint.coreFitRMSD_A,3)+' Å</p><a href="'+esc(p.checkpoint.driveFile)+'" target="_blank" rel="noopener">Inspect original checkpoint archive</a><p class="source">SHA-256 '+esc(p.checkpoint.sha256.slice(0,16))+'…</p>':'<p class="source">No exact geometry recovered at this timestamp. This point cannot be played as an atomic frame; it remains useful as a measured structural summary.</p>');
 }
 function render(){
  if(!loaded)return;
  settings={x:$('cfX').value,y:$('cfY').value,chain:$('cfChain').value,mode:$('cfMode').value,n:+$('cfBins').value,window:$('cfWindow').value};
  A=loaded.states.find(x=>x.key===$('cfA').value);B=loaded.states.find(x=>x.key===$('cfB').value);if(!A||!B)return;
  const keep=p=>settings.window==='all'||(settings.window==='early'?p.time_ps<=250:p.time_ps>=255);
  const project=s=>s.rows.filter(keep).map(p=>({...p,x:metricValue(p,settings.x,settings.chain),y:metricValue(p,settings.y,settings.chain)})).filter(p=>Number.isFinite(p.x)&&Number.isFinite(p.y));
  const pa=project(A),pb=project(B);points=A.key===B.key?pa:[...pa,...pb];
  if(!points.some(p=>p.id===selected))selected=points.find(p=>p.checkpoint)?.id||points[0]?.id;
  let ext=extentFor(points),ba=buildBins(pa,ext,settings.n),bb=buildBins(pb,ext,settings.n);
  let isLog=settings.mode==='log',max=Math.max(...[...ba,...bb].map(b=>isLog?(b.log??0):b.p));
  $('cfPlots').innerHTML=landscape(A,pa,ba,ext,max,settings.mode,settings.n)+landscape(B,pb,bb,ext,max,settings.mode,settings.n);
  $('cfScale').innerHTML=settings.mode==='scatter'?'Both panels use identical axes. No density interpolation or smoothed contours.':'<span>'+ (isLog?'0 · most frequent':'0%')+'</span><span class="conf-gradient">'+Array.from({length:12},(_,i)=>'<i style="background:'+heat(i/11)+'"></i>').join('')+'</span><span>'+(isLog?fmt(max,2)+' · rarer occupied bins':fmt(100*max,1)+'% of the condition’s displayed points')+'</span><span>Blank bins: unobserved.</span>';
  $('cfTraces').innerHTML='<p class="source">Solid line = '+esc(A.label)+' · dashed = '+esc(B.label)+'; colors identify seeds.</p>'+trace('x')+trace('y');
  $('cfFrame').innerHTML=opts(points.map(p=>[p.id,condLabel(p.genotype,p.redox)+' · '+p.seed+' · '+p.time_ps+' ps'+(p.checkpoint?' [checkpoint]':'')]));
  selectedDetails();
  let rows=[A,B].flatMap(state=>[12217,84743].map(seed=>{let ps=points.filter(p=>p.condition===state.key&&p.seed===seed);return [state.label,seed,ps.length,fmt(median(ps.map(p=>p.x))),fmt(median(ps.map(p=>p.y))),ps.filter(p=>p.checkpoint).length]}));
  $('cfTable').innerHTML='<table><thead><tr>'+['Condition','Seed','Summary rows','Median '+axisLabel(settings.x),'Median '+axisLabel(settings.y),'Exact checkpoints'].map(x=>'<th>'+esc(x)+'</th>').join('')+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(v=>'<td>'+esc(v)+'</td>').join('')+'</tr>').join('')+'</tbody></table>';
  $('cfMeaning').innerHTML='<b>'+esc(METRICS[settings.x].name)+':</b> '+esc(METRICS[settings.x].why)+'<br><b>'+esc(METRICS[settings.y].name)+':</b> '+esc(METRICS[settings.y].why)+(isLog?'<br><b>Not free energy:</b> negative log share is only a transform of empirical sampled counts.':'')+(A.key===B.key?'<br>You selected the same condition twice; change one to compare different states.':'');
 }
 async function init(){
  if(ready){render();return}
  if(!loaded){const r=await fetch('data/trajectory.json');if(!r.ok)throw Error('Could not load archived trajectory summaries');const d=await r.json();loaded=prepareLandscape(d);$('cfSource').href=d.summarySource.frames;}
  $('cfStats').innerHTML=stat(loaded.rows.length,'Actual summary rows')+stat(loaded.states.length,'Redox / genotype states')+stat(loaded.checkpoints.size,'Recovered atomic checkpoints')+stat(loaded.rows.length/40,'State / seed replicas');
  const os=opts(loaded.states.map(s=>[s.key,s.label]));$('cfA').innerHTML=os;$('cfB').innerHTML=os;$('cfA').value=condKey('WT_holo','oxidized');$('cfB').value=condKey('P187S_5EA2_holo','oxidized');
  const ms=opts(Object.keys(METRICS).map(k=>[k,axisLabel(k)]));$('cfX').innerHTML=ms;$('cfY').innerHTML=ms;$('cfX').value='N5_loop127_A';$('cfY').value='K271_NZ_sasa_A2';
  ['cfA','cfB','cfX','cfY','cfMode','cfBins','cfChain','cfWindow'].forEach(id=>$(id).onchange=render);
  $('cfFrame').onchange=()=>{selected=$('cfFrame').value;render()};
  for(const id of ['cfPlots','cfTraces'])$(id).onclick=e=>{let p=e.target.closest('[data-cf-id]');if(p){selected=p.dataset.cfId;render()}};
  $('cfTrajectory').onclick=()=>open('trajectory');$('cfPocket').onclick=()=>open('pocketdynamics');
  $('cfExport').onclick=()=>{const header=['condition','genotype','redox','seed','time_ps',settings.x+'_'+settings.chain,settings.y+'_'+settings.chain,'checkpoint_url'],tsv=[header.join('\t'),...points.map(p=>[p.condition,p.genotype,p.redox,p.seed,p.time_ps,p.x,p.y,p.checkpoint?.driveFile??''].join('\t'))].join('\n');const u=URL.createObjectURL(new Blob([tsv],{type:'text/tab-separated-values'})),a=document.createElement('a');a.href=u;a.download='nqo1-conformation-samples.tsv';a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)};
  ready=true;render();
 }
 return{init,stop(){}};
}
