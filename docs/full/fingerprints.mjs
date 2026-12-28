const $=id=>document.getElementById(id),esc=v=>String(v??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(v,k=2)=>v==null||!Number.isFinite(v)?'—':v.toFixed(k);
const json=n=>fetch('data/'+n+'.json').then(r=>{if(!r.ok)throw Error(n+' '+r.status);return r.json()});
export function fingerprintReader(index,buffer){
 const view=new DataView(buffer);
 if(buffer.byteLength!==index.leads.reduce((s,l)=>s+l.byteLength,0))throw Error('Fingerprint byte length mismatch');
 const cell=(lead,placement,atom,col)=>{
   if(!lead||placement<0||placement>=index.placements.length||atom<0||atom>=lead.nAtoms||col<0||col>=lead.nColumns)return {dist:null,partner:null};
   const n=lead.nAtoms*lead.nColumns,start=lead.offset+placement*n*3,flat=atom*lead.nColumns+col,d=view.getUint16(start+flat*2,true);
   return {dist:d===index.missing?null:d/index.scale,partner:d===index.missing?null:index.nameCodes[view.getUint8(start+2*n+flat)]};
 };
 return {cell};
}
export function placementIndex(index,g,i,m){return g==='archive'?0:index.placements.findIndex(p=>p.group===g&&p.frame===i&&p.mode===m)}
const stat=(v,k)=>'<div class="metric"><b>'+esc(v)+'</b><span>'+esc(k)+'</span></div>';
const atomColor={C:'#bad0d8',N:'#7aacf8',O:'#fb8989',S:'#f6d078',P:'#f6a36c',F:'#86d9a1',Cl:'#a2d6a0',Br:'#d0aa87',I:'#be9bea'};
function dColor(v,mode,cut){
 if(v==null)return '#243448';
 if(mode==='recurrence'){let t=v/6;return `rgb(${Math.round(25+22*t)},${Math.round(43+104*t)},${Math.round(64+65*t)})`;}
 if(mode==='archiveDelta'||mode==='transferDelta'){
   const t=Math.min(1,Math.abs(v)/3);
   return v<0?`rgb(${Math.round(32+3*t)},${Math.round(54+91*t)},${Math.round(69+55*t)})`:`rgb(${Math.round(38+111*t)},${Math.round(54+11*t)},${Math.round(69+42*t)})`;
 }
 if(v<2.4)return '#943e49';
 if(v<=cut)return '#287c72';
 if(v<=cut+1.5)return '#4b624c';
 return '#293d50';
}
export function makeFingerprints({leads,openPage}={}){
 let data,rd,pairs,loaded,lead,group='oxP',frame=0,mode='local',atom=0,col=0,metric='distance',cut=4.5,rx=-.35,ry=.65,selectedPair=null,hits=[],drag=null,resize;
 const byKey=new Map((leads||[]).map(l=>[l.key,l]));
 let indexByKey;
 const pos=(m=mode,g=group,i=frame)=>placementIndex(data,g,i,m);
 const get=(a,c,m=mode,g=group,i=frame,l=lead)=>rd.cell(l,pos(m,g,i),a,c);
 const residueName=(j,g=group,l=lead)=>(g==='archive'?l.resNames:l.groupResNames[g]||l.resNames)[j];
 const isContact=v=>v!==null&&v<=cut;
 const currentLabel=()=>group==='archive'?'Saved archive':data.groups.find(g=>g.key===group)?.label+' · '+data.groups.find(g=>g.key===group)?.times[frame]+' ps';
 function groupOptions(){
   $('fpGroup').innerHTML='<option value="archive">Saved receptor / pose</option>'+data.groups.map(g=>`<option value="${esc(g.key)}">${esc(g.label)}</option>`).join('');
   $('fpGroup').value=group;
 }
 function frameOptions(){
   const g=data.groups.find(g=>g.key===group);$('fpFrame').innerHTML=g?g.times.map((t,i)=>`<option value="${i}">${t} ps</option>`).join(''):'<option>Saved pose</option>';
   if(g)$('fpFrame').value=frame;
   $('fpFrame').disabled=!g;$('fpMode').disabled=!g;
   for(const o of $('fpMetric').options)o.disabled=!g&&o.value!=='distance';
   if(!g){metric='distance';$('fpMetric').value=metric}
 }
 function leadOptions(){
   const q=$('fpSearch').value.toLowerCase().trim(), filtered=data.leads.filter(x=>[x.id,x.key,...(byKey.get(x.key)?.aliases||[])].some(v=>String(v).toLowerCase().includes(q)));
   const chosen=lead&&!filtered.includes(lead)?[lead,...filtered]:filtered;
   $('fpLead').innerHTML=chosen.map(r=>`<option value="${esc(r.key)}">${esc(r.id)} · ${esc(r.site)} (${r.nAtoms} atoms)</option>`).join('');if(lead)$('fpLead').value=lead.key;
 }
 function chooseLead(key){
   const l=indexByKey.get(key);if(!l)return;lead=l;atom=0;col=Math.max(0,l.columns.indexOf(l.referenceContacts[0]));
   rx=-.35;ry=.65;selectedPair=null;leadOptions();pairOptions();render();
 }
 function pairOptions(){
   const list=pairs.filter(p=>p.frame==='same archived receptor'&&(p.parent===lead.key||p.candidate===lead.key)&&indexByKey.has(p.parent)&&indexByKey.has(p.candidate));
   $('fpPair').innerHTML=list.length?list.map((p,i)=>`<option value="${i}">${esc(p.id)}</option>`).join(''):'<option>No exact same-receptor matched pair</option>';
   $('fpPair').disabled=!list.length;$('fpPairLink').disabled=!list.length;selectedPair=list[0]||null;
   $('fpPair').onchange=()=>{selectedPair=list[+$('fpPair').value]||null;pairTable()};
 }
 function calc(a,c){
   const now=get(a,c).dist,old=get(a,c,'archive','archive',0).dist;
   if(metric==='distance')return now;
   if(metric==='archiveDelta')return now==null||old==null?null:now-old;
   if(metric==='transferDelta'){const l=get(a,c,'local').dist,g=get(a,c,'global').dist;return l==null||g==null?null:l-g}
   const d=data.groups.find(x=>x.key===group);if(!d)return null;let n=0,seen=0;
   d.times.forEach((_,i)=>{const v=get(a,c,mode,group,i).dist;if(v!=null){seen++;if(isContact(v))n++}});
   return seen===d.times.length?n:null;
 }
 function columns(){
   const scope=$('fpScope').value;
   return lead.columns.map((k,j)=>j).filter(j=>{
    let k=lead.columns[j];if(j===col)return true;
    if(scope==='A'||scope==='B')return k.startsWith(scope+':');
    if(scope==='FAD')return k.startsWith('FAD');
    if(scope==='near'){if(metric==='recurrence')return lead.elements.some((_,a)=>calc(a,j)>0);return lead.elements.some((_,a)=>isContact(get(a,j).dist)||isContact(get(a,j,'archive','archive',0).dist))}
    return true;
   });
 }
 function renderMatrix(){
   const cc=columns();let html='<table class="fpTable"><thead><tr><th>Ligand<br>atom</th>'+cc.map(j=>`<th class="${j===col?'fpChosen':''}"><button data-fpcol="${j}">${esc(lead.columns[j])}<small>${esc(residueName(j))}</small></button></th>`).join('')+'</tr></thead><tbody>';
   for(let i=0;i<lead.nAtoms;i++){
    html+=`<tr class="${i===atom?'fpChosen':''}"><td><button class="fpStickyAtom" data-fpatom="${i}" style="color:${atomColor[lead.elements[i]]||'#ced8dd'}">${lead.elements[i]}${i+1}</button></td>`;
    for(const j of cc){const v=calc(i,j),c=get(i,j).dist,l=get(i,j).partner;const label=v==null?'—':metric==='recurrence'?v+'/6':metric==='distance'?fmt(v,1):(v>=0?'+':'')+fmt(v,1);
      html+=`<td><button class="fpCell ${i===atom&&j===col?'fpSelected':''} ${i===atom?'fpRow':''}" data-fpa="${i}" data-fpc="${j}" title="${esc(lead.elements[i]+(i+1)+' × '+lead.columns[j]+' '+residueName(j)+' · '+fmt(c,3)+' Å to '+(l||'missing'))}" style="background:${dColor(v,metric,cut)}">${label}</button></td>`;
    }html+='</tr>';
   }
   $('fpMatrix').innerHTML=html+'</tbody></table>';
   const sw=(c,t)=>`<span><i class="fpColorKey" style="background:${c}"></i>${t}</span>`;
   $('fpLegend').innerHTML=metric==='distance'?sw('#943e49','<2.4 Å (possible close clash)')+sw('#287c72','≤ '+cut.toFixed(1)+' Å')+sw('#4b624c','near outside cutoff')+sw('#293d50','farther'):metric==='recurrence'?sw(dColor(0,metric,cut),'0/6')+sw(dColor(3,metric,cut),'3/6')+sw(dColor(6,metric,cut),'6/6')+'<span>Sampled checkpoint count, not residence probability</span>':sw(dColor(-3,metric,cut),'closer (−3 Å or less)')+sw(dColor(0,metric,cut),'≈ unchanged')+sw(dColor(3,metric,cut),'farther (+3 Å or more)')+'<span>Color is signed distance difference, not benefit</span>';
 }
 function stats(){
   let oldN=0,newN=0,both=0,lost=0,gain=0,fadMin=Infinity,missing=0;
   for(let a=0;a<lead.nAtoms;a++)for(let j=0;j<lead.nColumns;j++){
     let old=get(a,j,'archive','archive',0).dist,v=get(a,j).dist,ca=isContact(old),cb=isContact(v);
     oldN+=+ca;newN+=+cb;
     if(v==null||old==null){missing++;continue}
     both+=+(ca&&cb);lost+=+(ca&&!cb);gain+=+(!ca&&cb);
     if(lead.columns[j].startsWith('FAD'))fadMin=Math.min(fadMin,v);
   }
   $('fpStats').innerHTML=stat(oldN+' → '+newN,'Near atom-residue pairs (archive → chosen)')+stat(both,'Retained at cutoff')+stat(lost+' / '+gain,'Lost / gained at cutoff')+stat(fmt(fadMin)+' Å','Closest FAD atom');
   const l=byKey.get(lead.key);
   $('fpLeadInfo').textContent=lead.id+' · '+currentLabel()+' · '+lead.nColumns+' residue/cofactor columns · '+(group==='archive'?'native archive pose':mode==='local'?'local transfer':'whole-dimer fixed transfer')+' · '+missing+' missing cells across archive/current comparison. Pose source: '+(l?.pose?.source||'saved exact pose')+'.';
 }
 function select(a,c){
   if(a!=null)atom=+a;if(c!=null)col=+c;
   renderMatrix();atomButtons();drawLigand();detail();pairTable();
   const q=$('fpMatrix').querySelector('.fpSelected');if(q)q.scrollIntoView({block:'nearest',inline:'nearest'});
 }
 function atomButtons(){
   $('fpAtoms').innerHTML=lead.elements.map((e,i)=>`<button data-fpatom="${i}" class="${i===atom?'fpChosen':''}" style="color:${atomColor[e]||'#ced8dd'}">${esc(e)}${i+1}</button>`).join('');
 }
 function drawLigand(){
   if(!lead)return;const cv=$('fpLigandCanvas'),w=cv.clientWidth,h=cv.clientHeight;if(!w||!h)return;
   const l=byKey.get(lead.key);if(!l?.pose)return;const dpr=Math.min(devicePixelRatio||1,2);cv.width=w*dpr;cv.height=h*dpr;const c=cv.getContext('2d');c.setTransform(dpr,0,0,dpr,0,0);c.clearRect(0,0,w,h);
   let a=l.pose.atoms,center=a.reduce((s,p)=>s.map((v,i)=>v+p[i]/a.length),[0,0,0]),rad=Math.max(1,...a.map(p=>Math.hypot(p[0]-center[0],p[1]-center[1],p[2]-center[2]))),scale=Math.min(w,h)*.34/rad,cx=Math.cos(rx),sx=Math.sin(rx),cy=Math.cos(ry),sy=Math.sin(ry);
   let pp=a.map((p,i)=>{let [x,y,z]=p.slice(0,3).map((v,j)=>v-center[j]);let xx=cy*x+sy*z,zz=-sy*x+cy*z;let yy=cx*y-sx*zz;zz=sx*y+cx*zz;return {x:w/2+scale*xx,y:h/2-scale*yy,z:zz,i,e:p[3]}});
   c.lineCap='round';for(const b of l.pose.bonds){const p=pp[b[0]],q=pp[b[1]];if(!p||!q)continue;c.strokeStyle='#7893a4';c.lineWidth=b[2]>1?4:3;c.beginPath();c.moveTo(p.x,p.y);c.lineTo(q.x,q.y);c.stroke()}
   hits=pp.slice().sort((a,b)=>a.z-b.z);for(const p of hits){let r=p.i===atom?12:8.5;c.fillStyle=atomColor[p.e]||'#b9c7d0';c.strokeStyle=p.i===atom?'#f9d875':'#132c3b';c.lineWidth=p.i===atom?3:1.5;c.beginPath();c.arc(p.x,p.y,r,0,Math.PI*2);c.fill();c.stroke();c.fillStyle='#081926';c.font='bold 10px system-ui';c.textAlign='center';c.textBaseline='middle';c.fillText(p.i+1,p.x,p.y)}
 }
 function detail(){
   const a=get(atom,col),b=get(atom,col,'archive','archive',0),fixed=get(atom,col,'global'),local=get(atom,col,'local'),diff=a.dist!=null&&b.dist!=null?a.dist-b.dist:null,delta=fixed.dist!=null&&local.dist!=null?local.dist-fixed.dist:null;
   $('fpCellTitle').textContent=lead.elements[atom]+(atom+1)+' × '+lead.columns[col]+' '+residueName(col);
   $('fpCellSub').textContent='Nearest saved atom: '+(b.partner||'missing')+' · nearest chosen atom: '+(a.partner||'missing')+' · '+currentLabel();
   $('fpCellStats').innerHTML=stat(fmt(b.dist)+' Å','Archived distance')+stat(fmt(a.dist)+' Å','Chosen distance')+stat((diff!=null&&diff>=0?'+':'')+fmt(diff)+' Å','Chosen − archive')+stat(group==='archive'?'—':(delta!=null&&delta>=0?'+':'')+fmt(delta)+' Å','Local − fixed transfer');
   let charts='';
   for(const g of data.groups){
    const vs=['global','local'].map(m=>g.times.map((_,i)=>get(atom,col,m,g.key,i).dist));
    const ys=[cut,b.dist,...vs.flat()].filter(x=>x!=null),min=Math.max(0,Math.min(...ys)-.5),max=Math.max(min+1,Math.max(...ys)+.5),xx=i=>30+i*224/5,yy=v=>116-(v-min)/(max-min)*90;
    const line=(arr,clr,m)=>{let p='';let last=false;arr.forEach((v,i)=>{if(v==null){last=false;return}p+=(last?' L ':' M ')+xx(i)+' '+yy(v);last=true});return `<path d="${p}" stroke="${clr}" stroke-width="2" fill="none"/>`+arr.map((v,i)=>v==null?'':`<circle cx="${xx(i)}" cy="${yy(v)}" r="${group===g.key&&frame===i&&m===mode?5.5:3.6}" stroke="#10223a" stroke-width="1.2" fill="${clr}" data-fpg="${esc(g.key)}" data-fpframe="${i}" data-fpmode="${m}"><title>${esc(g.times[i]+' ps · '+m+' '+fmt(v,3)+' Å')}</title></circle>`).join('')};
    const counts=vs.map(v=>v.filter(isContact).length);
    charts+=`<article class="fpTimeCard"><h4>${esc(g.label)}</h4><svg viewBox="0 0 275 146" role="img" aria-label="Selected atom to residue distance by recovered frame"><line x1="30" y1="${yy(cut)}" x2="254" y2="${yy(cut)}" stroke="#c5b575" stroke-dasharray="4 3"/><text x="29" y="${yy(cut)-4}" fill="#d5c796" font-size="9" text-anchor="start">${cut.toFixed(1)} Å cutoff</text>${b.dist==null?'':`<line x1="30" y1="${yy(b.dist)}" x2="254" y2="${yy(b.dist)}" stroke="#b9c5cf" stroke-dasharray="2 5"/>`}${line(vs[0],'#ef9bc2','global')}${line(vs[1],'#66d3c5','local')}<line x1="30" x2="254" y1="117" y2="117" stroke="#4a6073"/>${[0,2,5].map(i=>`<text x="${xx(i)}" y="131" text-anchor="middle" font-size="10" fill="#a9c4d0">${g.times[i]}</text>`).join('')}<text x="5" y="20" font-size="10" fill="#d0e0e8">${fmt(max,1)} Å</text><text x="5" y="116" font-size="10" fill="#d0e0e8">${fmt(min,1)} Å</text><text x="142" y="145" font-size="9" fill="#92a8b8" text-anchor="middle">recovered time (ps)</text></svg><p><span style="color:#ef9bc2">● Fixed ${counts[0]}/6</span> · <span style="color:#66d3c5">● Local ${counts[1]}/6</span></p></article>`;
   }
   $('fpTimes').innerHTML=charts;
 }
 function analogCell(other,a,k,m=mode,g=group,i=frame){
   const c=other.columns.indexOf(k);if(c<0)return {dist:null,partner:null,outside:true};
   return get(a,c,m,g,i,other);
 }
 function pairTable(){
   const p=selectedPair;if(!p){$('fpPairData').innerHTML='<p class="source">No retained same-frame exact-map pair for this ligand. No invented analog geometry.</p>';return}
   const par=indexByKey.get(p.parent),cand=indexByKey.get(p.candidate),k=lead.columns[col],isPar=p.parent===lead.key;
   $('fpPairData').innerHTML=`<div class="fpPairGrid"><figure><img src="${esc(p.parentDiagram)}" alt="Numbered exact parent structure"><figcaption>${esc(par.id)} · ${par.nAtoms} heavy atoms</figcaption></figure><figure><img src="${esc(p.candidateDiagram)}" alt="Numbered exact candidate structure"><figcaption>${esc(cand.id)} · ${cand.nAtoms} heavy atoms</figcaption></figure></div><p class="fpDef">${esc(p.kind)} · ${p.shared} mapped heavy atoms · native mapped-atom RMSD ${fmt(p.nativeRmsd)} Å · ${p.nearOptimal} near-optimal mapping(s). Compare distance to <b>${esc(k)} ${esc(residueName(col))}</b> in ${esc(currentLabel())}; rows highlight the selected atom if mapped.</p><div class="fpPairTable"><table><thead><tr><th>Parent atom · Candidate atom</th><th>Archive parent → candidate (Å)</th><th>Chosen parent → candidate (Å)</th><th>Chosen Δ (Å)</th></tr></thead><tbody>${p.map.map(([pa,ca])=>{
    const pi=pa-1,ci=ca-1,x0=analogCell(par,pi,k,'archive','archive',0),y0=analogCell(cand,ci,k,'archive','archive',0),x=analogCell(par,pi,k),y=analogCell(cand,ci,k),d=x.dist!=null&&y.dist!=null?y.dist-x.dist:null;
    const cell=v=>v.outside?'outside 8Å union':fmt(v.dist);
    const selected=(isPar?pi:ci)===atom;
    return `<tr class="${selected?'fpChosen':''}"><td><button data-fpatom="${isPar?pi:ci}">${esc(par.elements[pi])}${pa} ↔ ${esc(cand.elements[ci])}${ca}</button></td><td>${cell(x0)} → ${cell(y0)}</td><td>${cell(x)} → ${cell(y)}</td><td class="${d<0?'fpGain':'fpLoss'}">${d!=null&&d>=0?'+':''}${fmt(d)}</td></tr>`
   }).join('')}</tbody></table></div><p class="source">A changed mapped-atom distance can be caused by a different archived pose or local anchor alignment, not just changed chemistry. Local fits are computed separately for each molecule; global placement is the common dimer frame. Nearest atoms may differ between compounds. “Outside 8Å union” is not a zero distance.</p>`;
 }
 function render(){
   if(!lead)return;frameOptions();$('fpMode').value=mode;$('fpMetric').value=metric;$('fpCutoffLabel').textContent=cut.toFixed(1)+' Å';stats();renderMatrix();atomButtons();drawLigand();detail();pairTable();
 }
 function exportCSV(){
   let lines=['lead_key,ligand_atom,element,residue,residue_name,group,frame,time_ps,placement,distance_A,nearest_atom'];
   for(let i=0;i<data.placements.length;i++){const p=data.placements[i];for(let a=0;a<lead.nAtoms;a++)for(let c=0;c<lead.nColumns;c++){let x=rd.cell(lead,i,a,c);lines.push([lead.key,a+1,lead.elements[a],lead.columns[c],residueName(c,p.group),p.group,p.frame??'',p.time??'',p.mode,x.dist??'',x.partner??''].join(','))}}
   const obj=URL.createObjectURL(new Blob([lines.join('\n')],{type:'text/csv'}));const link=document.createElement('a');link.href=obj;link.download=lead.id+'-atom-residue-fingerprints.csv';link.click();setTimeout(()=>URL.revokeObjectURL(obj),1000);
 }
 function attachEvents(){
   $('fpSearch').oninput=leadOptions;$('fpLead').onchange=()=>chooseLead($('fpLead').value);
   $('fpGroup').onchange=()=>{group=$('fpGroup').value;frame=0;render()};
   $('fpFrame').onchange=()=>{frame=+$('fpFrame').value;render()};$('fpMode').onchange=()=>{mode=$('fpMode').value;render()};
   $('fpMetric').onchange=()=>{metric=$('fpMetric').value;renderMatrix()};
   $('fpScope').onchange=renderMatrix;$('fpCutoff').oninput=()=>{cut=+$('fpCutoff').value;render()};
   $('fpMatrix').onclick=e=>{let t=e.target.closest('button');if(!t)return;if(t.dataset.fpa!=null)select(t.dataset.fpa,t.dataset.fpc);else if(t.dataset.fpatom!=null)select(t.dataset.fpatom);else if(t.dataset.fpcol!=null)select(null,t.dataset.fpcol)};
   for(const id of ['fpAtoms','fpPairData'])$(id).onclick=e=>{let t=e.target.closest('[data-fpatom]');if(t)select(t.dataset.fpatom)};
   $('fpTimes').onclick=e=>{let t=e.target.closest('[data-fpg]');if(!t)return;group=t.dataset.fpg;frame=+t.dataset.fpframe;mode=t.dataset.fpmode;$('fpGroup').value=group;render()};
   $('fpFullExport').onclick=exportCSV;$('fpEnsembleLink').onclick=()=>openPage?.('ensemble',lead.key);$('fpPocketLink').onclick=()=>openPage?.('pocketdynamics',lead.key);$('fpPairLink').onclick=()=>openPage?.('matched',lead.key);
   let cv=$('fpLigandCanvas');cv.onpointerdown=e=>{cv.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,0]};cv.onpointermove=e=>{if(!drag)return;let dx=e.clientX-drag[0],dy=e.clientY-drag[1];drag=[e.clientX,e.clientY,drag[2]+Math.hypot(dx,dy)];ry+=dx*.013;rx+=dy*.013;drawLigand()};
   cv.onpointerup=e=>{if(drag&&drag[2]<5){let b=cv.getBoundingClientRect(),x=e.clientX-b.left,y=e.clientY-b.top;let near=hits.slice().reverse().find(p=>Math.hypot(p.x-x,p.y-y)<16);if(near)select(near.i)}drag=null};cv.onpointercancel=()=>drag=null;
   cv.onkeydown=e=>{if(e.key==='ArrowLeft'||e.key==='ArrowRight'||e.key==='ArrowUp'||e.key==='ArrowDown'){e.preventDefault();if(e.key==='ArrowLeft')ry-=.2;if(e.key==='ArrowRight')ry+=.2;if(e.key==='ArrowUp')rx-=.2;if(e.key==='ArrowDown')rx+=.2;drawLigand()}};
   resize=new ResizeObserver(drawLigand);resize.observe(cv);
 }
 async function init(){
   if(!loaded)loaded=Promise.all([json('fingerprints-index'),fetch('data/fingerprints.bin').then(r=>{if(!r.ok)throw Error('fingerprints.bin '+r.status);return r.arrayBuffer()}),json('matched-pairs')]).then(([d,b,p])=>{
     data=d;rd=fingerprintReader(d,b);pairs=p;indexByKey=new Map(data.leads.map(r=>[r.key,r]));lead=data.leads.find(r=>r.id==='RA608')||data.leads[0];col=Math.max(0,lead.columns.indexOf(lead.referenceContacts[0]));
     $('fpTop').innerHTML=stat(data.leads.length,'Exact archived ligands')+stat('24 × 2','Recovered checkpoints × transfer modes')+stat(data.nCells.toLocaleString('en-US'),'Atom × residue distance cells')+stat('2','FAD sites followed');
     $('fpMethodsText').innerHTML='<p>'+esc(data.method)+'</p><p>'+esc(data.columnsRule)+'</p><p>Missing residues are blank, not zero. A 0.002 Å quantization is used for storage, and the display rounds further; near-threshold counts may differ at the quantization boundary. Six checkpoints per group are sparse snapshots, not independent measurements. Chemical pairs are exact archive-graph mappings; repeated mappings may be nonunique.</p><div class="fpHashList"><b>SHA-256 source files</b><br>'+Object.entries(data.sourceHashes).map(([k,v])=>esc(k)+' · '+esc(v)).join('<br>')+'<br>fingerprints.bin · '+esc(data.sha256)+'</div>';
     groupOptions();leadOptions();pairOptions();attachEvents();
   });await loaded;render();
 }
 return {init,stop:()=>{drag=null},select:async key=>{await init();chooseLead(key)}};
}
