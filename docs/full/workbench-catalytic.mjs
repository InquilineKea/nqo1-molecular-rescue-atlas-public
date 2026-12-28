// Native crystal structures and separate isolated redox structures. No docking or density inference.
const $=(p,s)=>p.querySelector(s), esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const xyz=a=>a.slice(0,3), sub=(a,b)=>a.map((x,i)=>x-b[i]), add=(a,b)=>a.map((x,i)=>x+b[i]), scale=(a,k)=>a.map(x=>x*k), dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), norm=a=>Math.hypot(...a), unit=a=>scale(a,1/(norm(a)||1)), cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]], avg=a=>a.length?scale(a.reduce(add,[0,0,0]),1/a.length):[0,0,0], dist=(a,b)=>norm(sub(xyz(a),xyz(b))), fmt=(x,d=2)=>Number.isFinite(x)?x.toFixed(d):'—';
const F_RING=new Set(['N1','C2','O2','N3','C4','O4','C4X','N5','C5X','C6','C7','C7M','C8','C8M','C9','C9A','N10','C10']), COV={C:.76,N:.71,O:.66,S:1.05,P:1.07,H:.31};
const elements={N:'#75b4ff',O:'#fc8277',P:'#ff9d5e',S:'#ffe08f',H:'#b7c7cf'};
export function inferBonds(atoms){let b=[];for(let i=0;i<atoms.length;i++)for(let j=i+1;j<atoms.length;j++){let d=dist(atoms[i],atoms[j]);if(d>.62&&d<=(COV[atoms[i][3]]||.8)+(COV[atoms[j][3]]||.8)+.30)b.push([i,j,1]);}return b;}
function ringAtoms(l){if(!l)return [];return l.name==='FAD'?l.atoms.filter(a=>F_RING.has(a[4])):l.name==='NAD'?l.atoms.filter(a=>['N1N','C2N','C3N','C4N','C5N','C6N','C7N','O7N','N7N'].includes(a[4])):l.atoms;}
export const CAT_STAGES=[
 {id:'8RFM-CD:D',title:'NAD(P)H donor',short:'Donor',formula:'NAD(P)H + FAD → NAD(P)⁺ + FADH⁻',note:'Nicotinamide C4 ↔ flavin N5; formal transfer of a hydride carries two reducing equivalents.'},
 {id:'8RFN-AB:A',title:'Exchange pocket',short:'Exchange',formula:'NAD(P)⁺ exits; quinone enters',note:'FAD-containing substrate-empty reference. Reduced chemical state here is illustrative, not a measured reduced conformation.'},
 {id:'1DXO-AC:A',title:'Quinone acceptor',short:'Quinone',formula:'FADH⁻ + Q + H⁺ → FAD + QH₂',note:'Duroquinone is deposited in this structure; N5 ↔ ring carbon is a distance proxy, not a reaction coordinate.'}
];
export function catalyticScene(model,s,view='pocket'){
 const chainMap=Object.fromEntries([...model.chains].map((c,i)=>[c,['A','B'][i]||c]));
 const lookup=new Map(model.residues.map(r=>[r.key,r]));
 const residues=model.residues.map(r=>({...r,deposited:r.key,key:chainMap[r.chain]+':'+r.canonical,chain:chainMap[r.chain],n:r.canonical})).filter(r=>r.n>=1);
 let atomRows=model.atoms.flatMap((p,i)=>{let l=model.labels[i],r=lookup.get(l.key);return r&&r.canonical>=1?[[...p,l.element,chainMap[r.chain],r.canonical,l.resname,l.atom]]:[]});
 const selectedFad=model.ligands.find(l=>l.name==='FAD'&&l.chain===s.chain);
 const selectedSub=s.ligand?model.ligands.find(l=>l.name===s.ligand&&l.chain===s.ligandChain):null;
 let core=selectedFad?ringAtoms(selectedFad):[s.n5], focus=s.target?scale(add(xyz(s.n5),xyz(s.target)),.5):avg(core.map(xyz));
 let ls=view==='ring'?[selectedFad,selectedSub].filter(Boolean):model.ligands;
 if(view==='ring')atomRows=[];
 let ligands=ls.map(l=>{
  let a=(view==='ring'?ringAtoms(l):l.atoms);
  return {name:l.name+' · deposited '+l.chain,chain:chainMap[l.chain],resname:l.name,atoms:a.map(p=>p.slice(0,4)),atomNames:a.map(p=>p[4]),bonds:inferBonds(a),color:l.name==='FAD'?'#f6c86a':l.name==='NAD'?'#83caff':'#73e5c1'};
 });
 const overlays=[]; if(s.target){overlays.push({kind:'line',from:xyz(s.n5),to:xyz(s.target),radius:.075,color:'#ffc773',label:'N5 ↔ '+s.target[4]+' · '+fmt(s.dist,3)+' Å'});overlays.push({kind:'sphere',center:xyz(s.target),radius:.32,color:'#78f0ce',label:s.ligand+' '+s.target[4]+' · '+s.ligandChain});}
 overlays.push({kind:'sphere',center:xyz(s.n5),radius:.32,color:'#ffe29d',label:'FAD N5 · '+s.chain});
 let residueColors={};for(let c of s.contacts)residueColors[chainMap[c.key.split(':')[0]]+':'+c.canonical]='#f1b465';
 const all = view==='dimer'?avg(atomRows.map(xyz)):focus;
 return {scene:{atoms:atomRows,ligands,chains:Object.values(chainMap),residues:view==='ring'?[]:residues,overlays,residueColors},center:all,radius:view==='ring'?6.2:view==='dimer'?30:9,metadata:{title:model.label+' · site '+s.chain,model:model.id,source:'https://www.rcsb.org/structure/'+model.pdb,site:s.id,sourceChainMap:chainMap,geometry:'Native deposited coordinates; canonical residue numbers; selected conformer. No simulated chemical trajectory.',distance:s.dist,approach:s.approach}};
}
function miniProjection(site,model){
 const fad=model.ligands.find(l=>l.name==='FAD'&&l.chain===site.chain), q=site.ligand&&model.ligands.find(l=>l.name===site.ligand&&l.chain===site.ligandChain);
 const ff=ringAtoms(fad),qq=q?ringAtoms(q):[], start=xyz(site.n5), end=site.target?xyz(site.target):add(start,[2,0,0]), x=unit(sub(end,start));
 let u=sub(avg(ff.map(xyz)),start), y=unit(sub(u,scale(x,dot(u,x))));if(norm(y)<.001)y=unit(cross(x,Math.abs(x[2])<.9?[0,0,1]:[0,1,0]));
 // Structural projection basis: x points from N5 towards observed ligand atom. No geometry transformation other than projection.
 let pos=a=>[dot(sub(xyz(a),start),x),dot(sub(xyz(a),start),y)];
 let pts=[...ff,...qq].map(pos), xmin=Math.min(...pts.map(p=>p[0]))-1.4,xmax=Math.max(...pts.map(p=>p[0]))+1.4,ymin=Math.min(...pts.map(p=>p[1]))-1.1,ymax=Math.max(...pts.map(p=>p[1]))+1.1,k=Math.min(280/(xmax-xmin),132/(ymax-ymin));
 let project=a=>{let p=pos(a);return [20+(p[0]-xmin)*k+(280-(xmax-xmin)*k)/2,18+(ymax-p[1])*k+(132-(ymax-ymin)*k)/2]};
 const p=project(start),r=site.target?project(end):null;let circles=[],lines=[];
 for(let [arr,name] of [[ff,'FAD'],[qq,site.ligand]]){let col=a=>elements[a[3]]||(name==='FAD'?'#f2c66c':'#99e9d9');for(let [i,j] of inferBonds(arr)){let a=project(arr[i]),b=project(arr[j]);lines.push('<line x1="'+a[0]+'" y1="'+a[1]+'" x2="'+b[0]+'" y2="'+b[1]+'" stroke="#617d85" stroke-width="2.1" stroke-linecap="round"/>');}for(let a of arr){let v=project(a);circles.push('<circle cx="'+v[0]+'" cy="'+v[1]+'" r="'+(a[4]==='N5'||a[4]===site.target?.[4]?4.2:3.2)+'" fill="'+col(a)+'"><title>'+esc(name+' '+a[4])+'</title></circle>');}}
 let label=(v,t,c,dy)=>'<text x="'+Math.max(34,Math.min(288,v[0]))+'" y="'+Math.max(11,Math.min(169,v[1]+dy))+'" text-anchor="middle" fill="'+c+'" font-size="10.5" font-weight="700">'+esc(t)+'</text>';
 let path=r?(site.stage==='donor'?[r,p]:[p,r]):null;
 const graphic='<svg viewBox="0 0 320 185" aria-label="Native flavin and substrate atom projection" role="img"><defs><radialGradient id="wc-glow"><stop stop-color="#f3c96f" stop-opacity=".2"/><stop offset="1" stop-color="#f3c96f" stop-opacity="0"/></radialGradient></defs><circle cx="'+p[0]+'" cy="'+p[1]+'" r="31" fill="url(#wc-glow)"/>'+ (r?'<line x1="'+p[0]+'" y1="'+p[1]+'" x2="'+r[0]+'" y2="'+r[1]+'" stroke="#f7d88f" stroke-width="1.2" stroke-dasharray="4 4"/><text x="'+((p[0]+r[0])/2)+'" y="'+((p[1]+r[1])/2-5)+'" fill="#ffe2a3" font-size="10" text-anchor="middle">'+fmt(site.dist,3)+' Å</text>':'')+lines.join('')+circles.join('')+label(p,'FAD N5','#ffe0a0',-12)+(r?label(r,site.ligand+' '+site.target[4],'#a0f7d7',17):'')+'<g data-wc-packet visibility="hidden"><circle r="8" cx="0" cy="0" fill="#9cf2ff" opacity=".18"/><circle r="2.7" cx="0" cy="-3.1" fill="#b9f4ff"/><circle r="2.7" cx="0" cy="3.1" fill="#b9f4ff"/></g><line x1="10" y1="175" x2="'+(10+k)+'" y2="175" stroke="#b2ccd4" stroke-width="1.3"/><text x="10" y="169" font-size="8.5" fill="#b2ccd4">1 Å</text></svg>';
 return {graphic,path};
}
export function makeCatalyticControls(container,{onSelect=()=>{}}={}){
 let models,land,quantum,loaded=null,current=null,model=null,mode='pocket',active=false,raf=0,start=0,playing=false,projection,selectedSpecies=null;
 const selectEl=()=>$(container,'[data-wc-site]'), stateEl=()=>$(container,'[data-wc-phase]');
 function populate(){
  container.innerHTML=`<div class="wc-cat"><header class="wc-cat-hero"><small>CATALYTIC CLOSE-UP · DEPOSITED ATOM GEOMETRY</small><h3>Follow the two-electron cycle.</h3><p>Rotate the shared structure while isolating the cofactor and its active-site partner.</p></header>
 <div class="wc-cat-steps">${CAT_STAGES.map((s,i)=>`<button data-wc-stage="${i}"><small>0${i+1}</small><b>${s.short}</b></button>`).join('')}</div>
 <label class="wc-cat-label">Experimental site<select data-wc-site></select></label>
 <div class="wc-cat-view" role="group" aria-label="Molecular focus"><button data-wc-view="pocket" aria-pressed="true">Pocket</button><button data-wc-view="ring" aria-pressed="false">Flavin rings</button><button data-wc-view="dimer" aria-pressed="false">Whole dimer</button></div>
 <div data-wc-summary class="wc-cat-info"></div>
 <div class="wc-cat-molecule" data-wc-mini></div>
 <div class="wc-cat-animation"><button data-wc-play>Play formal cycle</button><span data-wc-phase aria-live="off">Static deposited geometry</span></div>
 <div data-wc-chem class="wc-cat-chem"></div>
 <h4>Neighboring protein residues</h4><p class="wc-cat-caption">Click a deposit-mapped contact to move the main viewport. Distances are nearest heavy-atom contact geometry, not binding energetics.</p><div data-wc-contacts class="wc-cat-contacts"></div>
 <details class="wc-cat-details"><summary>Isolated aminochrome redox chemistry</summary><p>Inspect archived calculated species separately, not overlaying an invented bound pose. No volumetric electron-density grids were recovered.</p><select data-wc-q></select><button data-wc-isolated>Open isolated species in viewport</button><button data-wc-native>Return to native site</button><div data-wc-qinfo></div></details>
 <footer class="wc-cat-caption">Crystal entries differ in ligand, redox interpretation, fit and occupancy. No inferred electron density, transition state, kinetic rate or free energy is rendered. Bond display uses covalent-radius inference.</footer></div>`;
 let opt=land.sites.map(s=>`<option value="${esc(s.id)}">${esc(s.id)} · ${s.ligand?esc(s.ligand)+' '+fmt(s.dist,3)+' Å':'no substrate assigned'}${s.occupancy!=null?' · occ. '+s.occupancy:''}</option>`);
 selectEl().innerHTML=opt.join('');selectEl().onchange=()=>{halt();select(selectEl().value)};
 container.querySelectorAll('[data-wc-stage]').forEach(b=>b.onclick=()=>{halt();select(CAT_STAGES[+b.dataset.wcStage].id)});
 container.querySelectorAll('[data-wc-view]').forEach(b=>b.onclick=()=>{mode=b.dataset.wcView;container.querySelectorAll('[data-wc-view]').forEach(x=>x.setAttribute('aria-pressed',String(x===b)));if(current)emit();});
 $(container,'[data-wc-play]').onclick=()=>{playing?halt():play()};
 let species=quantum.species.filter(s=>['AC','AC_SET','AC_SET_min','AC_H0','AC_H1','AC_Hminus','AC_red'].includes(s.id));
 $(container,'[data-wc-q]').innerHTML=species.map(s=>`<option value="${esc(s.id)}">${esc(s.id)} · ${esc(s.role)} (${esc(s.formula)})</option>`).join('');
 $(container,'[data-wc-isolated]').onclick=()=>{halt();let s=species.find(s=>s.id===$(container,'[data-wc-q]').value);if(!s)return;selectedSpecies=s.id;let atoms=s.coordinates.map((p,i)=>[...p,s.atoms[i]]),center=avg(s.coordinates);onSelect({scene:{atoms:[],ligands:[{name:s.id+' · '+s.role,atoms,bonds:s.bonds}],chains:[],overlays:[]},center,radius:6,metadata:{title:'Isolated calculated '+s.id,geometry:'Archived isolated molecular calculation. Not a bound NQO1 pose.',source:s.source,formula:s.formula,charge:s.charge,spin:s.spin}});$(container,'[data-wc-qinfo]').textContent=s.id+' · '+s.formula+' · formal charge '+s.charge+' · spin '+s.spin+' · computed isolated coordinates, not a protein-bound structure.';};
 $(container,'[data-wc-native]').onclick=()=>{selectedSpecies=null;emit();$(container,'[data-wc-qinfo]').textContent='Returned to native deposited site.'};
 }
 function emit(centerOverride=null,radiusOverride=null){if(!current||!active)return;selectedSpecies=null;let payload=catalyticScene(model,current,mode);if(centerOverride)payload.center=centerOverride;if(radiusOverride)payload.radius=radiusOverride;onSelect(payload);}
 function build(){
  selectEl().value=current.id;let stage=CAT_STAGES.findIndex(x=>x.id===current.id);
  container.querySelectorAll('[data-wc-stage]').forEach(b=>b.setAttribute('aria-pressed',String(+b.dataset.wcStage===stage)));
  $(container,'[data-wc-summary]').innerHTML=`<div><small>PDB / original site</small><b>${esc(current.pdb)} · ${esc(current.chain)}</b></div><div><small>N5–target distance</small><b>${fmt(current.dist,3)}${current.dist==null?'':' Å'}</b></div><div><small>Angle above ring plane</small><b>${fmt(current.approach,1)}${current.approach==null?'':'°'}</b></div><div><small>Alt / occupancy</small><b>${current.ligand?esc(current.alt??'.')+' / '+esc(current.occupancy??'unknown'):'None assigned'}</b></div><a href="https://www.rcsb.org/structure/${esc(current.pdb)}" target="_blank" rel="noopener noreferrer">Open deposited structure</a><small>${esc(current.condition)} · original chains ${esc(model.chains)} mapped to A/B; canonical protein residue numbers.</small>`;
  projection=miniProjection(current,model);$(container,'[data-wc-mini]').innerHTML=projection.graphic;
  let info=stage>=0?CAT_STAGES[stage]:!current.ligand?CAT_STAGES[1]:current.stage==='donor'?CAT_STAGES[0]:current.stage==='quinone'?CAT_STAGES[2]:CAT_STAGES[1];$(container,'[data-wc-chem]').innerHTML='<b>'+esc(info.formula)+'</b><p>'+esc(info.note)+'</p>';
  $(container,'[data-wc-contacts]').innerHTML=current.contacts.map(c=>`<button data-wc-contact="${esc(c.key)}" data-wc-atom="${esc(c.atom)}" title="Deposited ${esc(c.key)} / canonical ${esc(c.canonical)}"><span>${esc(c.name)} ${esc(c.canonical)} <small>· ${esc(c.key.split(':')[0])}:${esc(c.atom)}</small></span><b>${fmt(c.distance,2)} Å</b></button>`).join('')||'<p class="wc-cat-caption">No contacts in stored neighborhood.</p>';
  container.querySelectorAll('[data-wc-contact]').forEach(b=>b.onclick=()=>{let i=model.labels.findIndex(l=>l.key===b.dataset.wcContact&&l.atom===b.dataset.wcAtom);if(i<0)return;mode='pocket';container.querySelectorAll('[data-wc-view]').forEach(x=>x.setAttribute('aria-pressed',String(x.dataset.wcView==='pocket')));emit(model.atoms[i],5.6);});
  stateEl().textContent='Static deposited geometry';
 }
 function select(id){if(!land||!active)return;let s=land.sites.find(x=>x.id===id)||land.sites.find(x=>x.id==='8RFM-CD:D');if(!s)return;current=s;model=models.find(x=>x.id===s.model);if(!model)return;selectedSpecies=null;build();emit();}
 function hidePacket(){let p=$(container,'[data-wc-packet]');if(p)p.setAttribute('visibility','hidden');}
 function halt(){playing=false;if(raf)cancelAnimationFrame(raf);raf=0;hidePacket();let b=$(container,'[data-wc-play]');if(b)b.textContent='Play formal cycle';let e=stateEl();if(e)e.textContent='Static deposited geometry';}
 function frame(t){if(!playing||!active){halt();return;}if(!start)start=t;const cycle=(t-start)%15000,step=Math.floor(cycle/5000),phase=(cycle-step*5000)/5000;let chosen=CAT_STAGES[step];if(current?.id!==chosen.id)select(chosen.id);let e=stateEl(),p=$(container,'[data-wc-packet]');if(projection?.path&&phase>.15&&phase<.8){let f=Math.min(1,Math.max(0,(phase-.15)/.65));f=f*f*(3-2*f);let a=projection.path[0],b=projection.path[1],v=a.map((x,i)=>x+(b[i]-x)*f);p?.setAttribute('transform','translate('+v.join(' ')+')');p?.setAttribute('visibility','visible');e.textContent='Formal 2e⁻ equivalent packet · illustrative';}else{hidePacket();e.textContent=step===1?'Substrate exchange · illustrative bookkeeping':phase>=.8?'Formal product state · no coordinate change':'Observed geometry · starting state';}raf=requestAnimationFrame(frame);}
 function play(){if(!current)return;playing=true;start=0;$(container,'[data-wc-play]').textContent='Pause formal cycle';raf=requestAnimationFrame(frame);}
 return {async init(){active=true;if(!loaded)loaded=Promise.all([fetch('data/catalysis.json').then(r=>{if(!r.ok)throw Error('catalytic coordinates');return r.json()}),fetch('data/catalytic-landscape.json').then(r=>{if(!r.ok)throw Error('site landscape');return r.json()}),fetch('data/quantum-redox.json').then(r=>{if(!r.ok)throw Error('isolated redox data');return r.json()})]).then(([m,l,q])=>{models=m;land=l;quantum=q;populate();});await loaded;if(active)select(current?.id||'8RFM-CD:D');},stop(){active=false;halt();},select(id){if(land){active=true;halt();select(id);}else return this.init().then(()=>select(id));}};
}
