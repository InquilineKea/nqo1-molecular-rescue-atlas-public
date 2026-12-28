import fs from 'node:fs';
import assert from 'node:assert/strict';
import crypto from 'node:crypto';
import {voxelCoordinates} from './dist/workbench-cavities.mjs';
const p='dist/data/',d=JSON.parse(fs.readFileSync(p+'pocket-dynamics.json')),r=JSON.parse(fs.readFileSync(p+'workbench-egress.json'));
assert.equal(crypto.createHash('sha256').update(fs.readFileSync(p+'pocket-dynamics.json')).digest('hex'),r.sourcePocketSHA256);
let total=0,valid=0,steps=0,blocked=0,empty=0;
for(const g of d.groups)for(let fi=0;fi<g.nFrames;fi++)for(const probe of ['1.4','2.4']){
 const row=d.results.find(x=>x.key===g.key).frames[fi].probes[probe];
 for(const [k,s] of d.sites.entries()){
  const rr=r.rows[g.key][fi][probe][s.id],ids=row.candidateVoxels.filter((_,j)=>(row.siteBits[j]>>>k)&1);total++;
  assert.equal(rr.count,ids.length);
  assert(rr.accessible<=rr.count);
  if(rr.status==='route'){
   valid++;assert(rr.accessible>0);assert(ids.includes(rr.ids[0]));assert.equal(rr.ids.length,rr.length_A+1);assert.equal(rr.clearance.length,rr.length_A);
   const end=voxelCoordinates(rr.ids.at(-1),d.grid);assert(end.some((x,i)=>x===0||x===d.grid.shape[i]-1));
   assert.equal(new Set(rr.ids).size,rr.ids.length);
   for(let i=0;i<rr.length_A;i++){let a=voxelCoordinates(rr.ids[i],d.grid),b=voxelCoordinates(rr.ids[i+1],d.grid);assert.equal(a.reduce((s,v,j)=>s+Math.abs(v-b[j]),0),1);assert(rr.clearance[i]+1e-6>=+probe);steps++}
   assert.equal(rr.min_A,Math.min(...rr.clearance));assert.equal(rr.clearance[rr.constrictionIndex],rr.min_A);
  } else if(rr.status==='no-candidate'){empty++;assert.equal(ids.length,0)}else{blocked++;assert(rr.count>0);assert.equal(rr.accessible,0)}
 }
}
console.log('PASS '+total+' selections; '+valid+' exterior routes, '+blocked+' disconnected, '+empty+' empty; '+steps+' continuous-clearance tagged grid edges, exact provenance and mask starts.')
