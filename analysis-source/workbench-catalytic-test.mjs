import fs from 'node:fs';
import assert from 'node:assert/strict';
import {catalyticScene,CAT_STAGES,inferBonds} from './dist/workbench-catalytic.mjs';
const models=JSON.parse(fs.readFileSync('dist/data/catalysis.json')),land=JSON.parse(fs.readFileSync('dist/data/catalytic-landscape.json'));
let count=0,total=0;
for(let s of land.sites){let model=models.find(m=>m.id===s.model);assert(model);let p=catalyticScene(model,s), ring=catalyticScene(model,s,'ring');assert.equal(p.scene.chains.length,2);assert(p.scene.atoms.every(a=>a[5]>=1&&a.length===8));assert(p.scene.residues.every(a=>a.n>=1));assert.equal(ring.scene.atoms.length,0);assert(ring.scene.ligands.length>=1);assert(p.scene.overlays.some(a=>a.kind==='sphere'&&a.center.every((v,i)=>v===s.n5[i])));let fad=model.ligands.find(l=>l.name==='FAD'&&l.chain===s.chain), n5=fad.atoms.find(a=>a[4]==='N5');assert.deepEqual(n5.slice(0,3),s.n5.slice(0,3));if(s.target){let l=model.ligands.find(x=>x.name===s.ligand&&x.chain===s.ligandChain),target=l.atoms.find(x=>x[4]===s.target[4]);assert.deepEqual(target.slice(0,3),s.target.slice(0,3));let d=Math.hypot(...n5.slice(0,3).map((x,i)=>x-target[i]));assert(Math.abs(d-s.dist)<.0016);let line=p.scene.overlays.find(x=>x.kind==='line');assert.deepEqual(line.from,n5.slice(0,3));assert.deepEqual(line.to,target.slice(0,3));count++;}
for(let l of p.scene.ligands){assert(l.bonds.every(([a,b])=>a>=0&&b<l.atoms.length&&a<b));total+=l.bonds.length;}}
assert.equal(count,12);assert.equal(land.sites.length,24);for(let stage of CAT_STAGES)assert(land.sites.some(s=>s.id===stage.id));
console.log('PASS 24 native sites / 12 exact target distances / '+total+' inferred display bonds / all canonical chain mapping and ring selection verified.');
