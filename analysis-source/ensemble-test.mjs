import fs from 'node:fs';
import assert from 'node:assert/strict';
import {groupStats,transform} from './dist/ensemble.mjs';
const d=JSON.parse(fs.readFileSync('dist/data/ensemble-audit.json')), p=JSON.parse(fs.readFileSync('dist/data/pocket-dynamics.json'));
assert.equal(d.leads.length,56);assert.equal(d.contrasts.length,12);
let n=0,cleanG=0,cleanL=0;
for(const l of d.leads){
 let p0=p.ligands.find(r=>r.key===l.key);assert.ok(p0);
 for(const g of d.groups){
  assert.equal(l.groups[g.key].length,6);
  for(let i=0;i<6;i++){
   let c=l.groups[g.key][i];assert.equal(c.global.hard,p0.alignedClearance[g.key][i].hardOverlapAtoms);
   assert.ok(Math.abs(c.global.minGap-p0.alignedClearance[g.key][i].minGap_A)<.0011);
   for(const m of ['global','local']){assert.equal(c[m].hard,c[m].hardIndices.length);assert.equal(c[m].retained,c[m].contactDistances.filter(v=>v!=null&&v<=4.5).length);assert.equal(c[m].contactDistances.length,l.referenceContacts.length)}
   let a=transform([1,2,3],c.R,c.t),b=transform([2,4,6],c.R,c.t);assert.ok(Math.abs(Math.hypot(...b.map((v,j)=>v-a[j]))-Math.sqrt(14))<1e-6);
   n++;cleanG+=!c.global.hard;cleanL+=!c.local.hard;
  }
  assert.equal(groupStats(l,g.key,'local').total,6);
 }
}
assert.equal(n,1344);assert.equal(cleanG,72);assert.equal(cleanL,305);
console.log('PASS: 1,344 old/new pose transfers, matching global overlap and gaps, rigid distance preservation, 12 seed contrasts.');
