import fs from 'node:fs';import assert from 'node:assert/strict';import crypto from 'node:crypto';
import {direction,applyMode} from './dist/multiscale17.mjs';
let path='dist/data/',read=x=>JSON.parse(fs.readFileSync(path+x)),sha=x=>crypto.createHash('sha256').update(fs.readFileSync(path+x)).digest('hex'),d=read('multiscale17.json');assert.equal(d.models.length,9);assert.equal(d.comparisons.length,36);let samples=0,maxErr=0,largest=0;
for(let m of d.models){assert(m.positiveSpectrum.length>3000);assert.equal(m.modes.length,200);assert.equal(m.nulls,6);assert(m.maxResidual<1e-7);assert(m.orthogonality<1e-8);assert.equal(sha(m.binary),m.sha256);assert.equal(sha('aa-'+m.id+'.json'),m.sourceSHA256);
 let a=read('aa-'+m.id+'.json'),b=fs.readFileSync(path+m.binary),bin=new Int16Array(b.buffer,b.byteOffset,b.byteLength/2);assert.equal(bin.length,200*m.beads.length*3);
 assert.equal(m.atomMap.length,m.nAtoms);assert(m.atomMap.every(x=>x>=0&&x<m.beads.length));let ranks=m.modes.map(x=>x.rank);assert.equal(new Set(ranks).size,200);
 for(let [i,x] of m.modes.entries()){
   assert(Math.abs(Object.values(x.categories).reduce((s,v)=>s+v,0)-1)<1e-8);assert(x.effectiveBeads>=1-1e-8&&x.effectiveBeads<=m.beads.length+1e-8);assert(Math.abs(m.positiveSpectrum[x.rank-1]-x.eigenvalue)<1e-12);
   let v=direction(m,bin,i),sum=0,prob=[];for(let j=0;j<m.beads.length;j++){let p=m.beads[j].mass*(v[j*3]**2+v[j*3+1]**2+v[j*3+2]**2);prob.push(p);sum+=p}
   assert(Math.abs(sum-1)<3e-4);let eff=sum*sum/prob.reduce((s,p)=>s+p*p,0);maxErr=Math.max(maxErr,Math.abs(eff-x.effectiveBeads));assert(Math.abs(eff-x.effectiveBeads)/x.effectiveBeads<.001);largest=Math.max(largest,eff);
   if([0,63,127,150,199].includes(i)){let scene=applyMode(a,m,v,.3),rest=applyMode(a,m,v,0);assert.deepEqual(rest.atoms,a.atoms);assert.deepEqual(rest.ligands,a.ligands);let all=x=>[...x.atoms,...x.ligands.flatMap(l=>l.atoms)],orig=all(a),moved=all(scene);assert.equal(orig.length,moved.length);assert(Math.abs(Math.max(...orig.map((x,j)=>Math.hypot(x[0]-moved[j][0],x[1]-moved[j][1],x[2]-moved[j][2])))-.3)<1e-6);samples++}
 }
}
for(let r of d.comparisons){assert(r.commonBackbone>=530);assert.equal(r.bands.length,5);for(let b of r.bands){assert(b.rmsip>=0&&b.rmsip<=1);assert(Math.abs(Math.sqrt(b.anglesDegrees.reduce((s,v)=>s+Math.cos(v*Math.PI/180)**2,0)/b.anglesDegrees.length)-b.rmsip)<1e-9)}}
console.log('PASS: 1800 sampled directions; '+samples+' full coordinate scenes; 36 model pairs, 180 subspace bands; max decoded participation error '+maxErr+' beads; largest effective '+largest)
