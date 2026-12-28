// Pure geometry. All distances Å; no binding free energies, H bond assignment or kinetics.
export const ringNames=new Set(['N1','C2','O2','N3','C4','O4','C4X','N5','C5X','C6','C7','C7M','C8','C8M','C9','C9A','N10','C10']);
export const key=a=>a[4]+':'+a[5];
export const d2=(a,b)=>(a[0]-b[0])**2+(a[1]-b[1])**2+(a[2]-b[2])**2;
export const distance=(a,b)=>Math.sqrt(d2(a,b));
export const center=a=>[0,1,2].map(j=>a.reduce((s,p)=>s+p[j],0)/Math.max(1,a.length));
export const polar=a=>['N','O','S'].includes(String(a[3]).toUpperCase());
export function namedBonds(atoms,ccd){
 const m=new Map(atoms.map((a,i)=>[a[4],i]));
 if(m.size!==atoms.length||atoms.length!==53)throw Error('FAD identity mismatch');
 const out=ccd.bonds.map(([a,b])=>{if(!m.has(a)||!m.has(b))throw Error('FAD CCD atom absent: '+a+'/'+b);return [m.get(a),m.get(b),1]});
 if(out.length!==58||new Set(out.flatMap(b=>b.slice(0,2))).size!==53)throw Error('FAD CCD coverage mismatch');
 return out;
}
export function nativeScene(meta,raw,i,ccd){
 if(raw.length!==meta.nAtoms*meta.productionFrames*3||i<0||i>=meta.productionFrames||!Number.isInteger(i))throw Error('Native coordinate dimensions or frame invalid');
 const atoms=[],map=new Map();
 for(let j=0;j<meta.atoms.length;j++){
  const a=meta.atoms[j],k=(i*meta.nAtoms+j)*3,p=[raw[k],raw[k+1],raw[k+2],a.element];
  if(!p.slice(0,3).every(Number.isFinite))throw Error('Nonfinite archived atom');
  if(a.isFad){if(!map.has(a.chain))map.set(a.chain,{name:(meta.archive.redox==='reduced'?'FADR':'FAD')+' '+a.chain,site:a.chain,atoms:[]});map.get(a.chain).atoms.push([...p,a.name]);}
  else atoms.push([...p,a.chain,a.resn,a.res,a.name]);
 }
 const ligands=[...map.values()].map(l=>({...l,bonds:namedBonds(l.atoms,ccd),displayRadius:1.5,displaySingleBonds:true}));
 return {id:meta.key,title:meta.archive.genotype+' · '+meta.archive.redox,atoms,ligands,chains:['A','B'],time_ps:meta.frames[i].time_ps,kind:'native'};
}
export function staticScene(base,reference,lead){
 const fads=base.ligands.map(l=>{
  const r=reference.ligands.find(q=>q.name===l.name);
  if(!r||JSON.stringify(r.atoms)!==JSON.stringify(l.atoms))throw Error('Archived receptor FAD mismatch');
  return {...l,bonds:r.bonds,displaySingleBonds:true,displayRadius:1.15,displayColor:'#73d8b3'};
 });
 const p=lead.pose; if(!p?.atoms?.length||!p.bonds?.length)throw Error('No mapped archived pose');
 return {...base,id:lead.key,title:lead.id,kind:'static',ligands:[...fads,{name:lead.id,site:'lead',atoms:p.atoms.map((a,i)=>[...a.slice(0,4),a[3]+(i+1)]),bonds:p.bonds,displayRadius:1.65,displaySingleBonds:true}]};
}
export function targetOf(scene,site,ringOnly=false){
 const l=scene.ligands.find(a=>a.site===site); if(!l)throw Error('Target molecule absent');
 return {ligand:l,indices:l.atoms.map((a,j)=>j).filter(j=>!ringOnly||ringNames.has(l.atoms[j][4]))};
}
// For each protein residue, locate the exact closest ligand-heavy/protein-heavy pair.
// No arbitrary atom index matching between different molecules.
export function nearestContacts(scene,site,ringOnly=false){
 const {ligand,indices}=targetOf(scene,site,ringOnly);const map=new Map();
 for(let j=0;j<scene.atoms.length;j++){
  const a=scene.atoms[j];if(a[3]==='H')continue;
  const k=key(a);let row=map.get(k);
  for(const t of indices){
    const b=ligand.atoms[t];if(b[3]==='H')continue;const sq=d2(a,b);
    if(!row||sq<row.sq){row={key:k,res:a[6],pi:j,li:t,sq,polar:polar(a)&&polar(b)};map.set(k,row)}
  }
 }
 return [...map.values()].map(({sq,...r})=>({...r,d:Math.sqrt(sq)})).sort((a,b)=>a.d-b.d);
}
export function frameContacts(scenes,site,ringOnly=false){
 const rows=scenes.map(s=>nearestContacts(s,site,ringOnly)),by=rows.map(r=>new Map(r.map(x=>[x.key,x])));return {rows,by};
}
export function contactStats(series,key,cutoff){
 const values=series.by.map(m=>m.get(key)?.d).filter(Number.isFinite);if(!values.length)return null;
 const sorted=[...values].sort((a,b)=>a-b),med=(sorted[Math.floor((sorted.length-1)/2)]+sorted[Math.ceil((sorted.length-1)/2)])/2;
 return {n:values.length,inside:values.filter(x=>x<=cutoff).length,median:med,min:sorted[0],max:sorted.at(-1),values};
}
export function fixedPairTrace(scenes,site,pair){
 return scenes.map(s=>distance(s.atoms[pair.pi],targetOf(s,site).ligand.atoms[pair.li]));
}
export function dashLine(a,b,color,label,width=.04){
 const d=distance(a,b),n=Math.max(1,Math.ceil(d/.32)),v=[0,1,2].map(i=>b[i]-a[i]),out=[];
 for(let i=0;i<n;i+=2){const from=a.slice(0,3).map((p,j)=>p+v[j]*i/n),to=a.slice(0,3).map((p,j)=>p+v[j]*Math.min(i+1,n)/n);out.push({kind:'line',from,to,color,width,label})}
 return out;
}
