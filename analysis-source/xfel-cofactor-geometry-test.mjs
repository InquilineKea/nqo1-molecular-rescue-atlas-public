import assert from 'node:assert/strict';
import fs from 'node:fs';
const data=JSON.parse(fs.readFileSync(new URL('../docs/full/data/xfel-cofactor-geometry.json',import.meta.url)));
assert.equal(data.sources.length,6);
assert.equal(data.slots.length,25);
assert.equal(data.slots.filter(r=>r.pair).length,12);
let n=0;
for(const row of data.slots){
 assert.equal(row.cofactor.length,53);
 assert.equal(new Set(row.cofactor.map(a=>a[0])).size,53);
 assert.ok(row.cofactor.some(a=>a[0]==='N5'&&Math.hypot(...a.slice(1,4))<1e-8));
 if(!row.pair){assert.equal(row.ligand.length,0);assert.equal(row.planeAngle,null);continue;}
 const lig=row.ligand.find(a=>a[0]===row.pair.to),n5=row.cofactor.find(a=>a[0]==='N5');
 const d=Math.hypot(...lig.slice(1,4).map((v,i)=>v-n5[i+1]));
 assert.ok(Math.abs(d-row.pair.angstrom)<0.00015);
 assert.ok(row.planeAngle>=0&&row.planeAngle<=90);
 assert.ok(row.contacts.every(c=>c.distance<=4.5));
 const pair=data.matrices.find(m=>m.id===row.pdb).ligands.find(l=>l.chain===row.ligandChain);
 assert.equal(pair.closestFAD,row.chain);
 assert.equal(pair.distances[row.chain],row.pair.angstrom);
 assert.equal(Math.min(...Object.values(pair.distances)),row.pair.angstrom);
 if(row.ligandName==='NAD'){assert.equal(row.pair.to,'C4N');assert.deepEqual(row.ligandOcc,[.5,.5]);}
 n++;
}
const trap=data.matrices.find(m=>m.id==='9EZT').ligands.find(l=>l.chain==='C');
assert.equal(trap.closestFAD,'D');
assert.ok(Math.abs(trap.distances.D-4.1092)<1e-8);
assert.ok(Math.abs(trap.distances.C-26.3128)<1e-8);
assert.equal(data.sources.find(s=>s.id==='9EZR').delay,data.sources.find(s=>s.id==='9ID0').delay);
assert.equal(data.matrices.flatMap(m=>m.ligands.flatMap(l=>Object.values(l.distances))).length,48);
console.log('Six deposits, 25 views, 12 reconstructed pair distances, 48 matrix distances and cross-chain trap verified.');
