import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {residueRecord,trackColor} from './dist/workbench-tracks.mjs';
import {computeResponse} from './dist/allostery.mjs';
let read=n=>JSON.parse(readFileSync('dist/data/'+n+'.json'));
let d=read('workbench-tracks'),uniprot=read('workbench-tracks-uniprot'),a=read('aa-index'),t=read('trajectory'),alo=read('allostery-index');
assert.equal(d.keys.length,548);
assert.equal(new Set(d.keys).size,548);
assert.equal(d.referenceSequence,uniprot.sequence);
assert.equal(d.referenceSequence.length,274);
assert.equal(d.referenceSequence[186],'P');
assert.equal(d.models.archive.rows['A:187'].aa,'S');
assert.equal(d.models.double.rows['A:80'].aa,'R');
assert.equal(d.models.double.rows['B:247'].aa,'Q');
assert.equal(residueRecord(d,'archive','oxP','A:187','A:1').hasCoordinates,false);
assert.equal(residueRecord(d,'archive','oxP','A:187','A:1').sasa,null);
assert.equal(residueRecord(d,'archive','oxP','A:187','A:187').curated.some(f=>f.type==='Natural variant'),true);
assert.ok(residueRecord(d,'archive','oxP','A:187','A:126').curated.some(f=>f.ligand==='substrate'));
let modelCells=0;
for(let m of a.models){
 let md=d.models[m.id],orig=read('aa-'+m.id);
 assert.equal(md.nResidues,orig.residues.length);
 assert.equal(Object.keys(md.rows).length,orig.residues.length);
 for(let r of orig.residues){
  let val=md.rows[r.key];assert.equal(r.aa,val.aa);assert.equal(r.ss,val.ss);
  assert.ok(Number.isFinite(val.sasa)&&val.sasa>=0);
  if(val.sc!==null)assert.ok(val.sc<=val.sasa+0.011);
  if(val.nz!==null)assert.ok(val.nz<=val.sc+0.011);
  assert.equal(val.ifKeys.length,val.ifc);
  for(let k of val.ifKeys){assert.notEqual(k[0],r.chain);assert.ok(md.rows[k]?.ifKeys.includes(r.key))}
  assert.ok(val.fad.every(x=>x>=0&&Number.isFinite(x)));
  modelCells++;
 }
}
let r=read('aa-archive');for(let key of ['A:80','A:187','B:247','B:271']){
 let at=r.residues.find(x=>x.key===key).atoms.map(i=>r.atoms[i].slice(0,3));
 for(let j=0;j<2;j++){
 let ans=Math.min(...at.flatMap(a=>r.ligands[j].atoms.map(q=>Math.hypot(...a.map((x,i)=>x-q[i])))));
 assert.ok(Math.abs(ans-d.models.archive.rows[key].fad[j])<0.00051);
 }
}
for(let g of t.coordinateSets){
 for(let [i,j] of g.caIndices.entries()){
  let at=g.atoms[j],k=at.chain+':'+at.resn;
  if(d.keys.includes(k))assert.equal(d.md[g.key].rows[k],g.rmsf_A[i]);
  else assert.ok(at.resn<=0);
 }
}
let count=0;
for(let m of alo.models){
 let buf=readFileSync('dist/data/'+m.file);
 let raw=new Int16Array(buf.buffer,buf.byteOffset,buf.byteLength/2);
 for(let k of ['A:187','B:247']){
 let res=computeResponse(raw,m,[m.keys.indexOf(k)]);
 for(let i=0;i<m.keys.length;i++){assert.ok(Math.abs(res.mag[i]-d.models[m.id].mechanics.loads[k][m.keys[i]])<5.1e-9);count++}
 }
}
for(let track of ['seq','ss','curated','land','fad','pocket','ifc','sasa','rmsf','mechanics']){
 let c=trackColor(d,'archive','oxP','A:187',track,'A:187');
 assert.match(c,/^#[0-9a-f]{6}$/i);
}
console.log('PASS: 548 canonical sequence positions,',modelCells,'exact model-residue records,',count,'independent compliance checks, all RMSF identity joins, FAD distances, reciprocal contacts and SASA bounds.');
