import assert from 'node:assert/strict';
import fs from 'node:fs';
import crypto from 'node:crypto';
import {AtomisticDynamics} from './dist/atomistic-dynamics-core.mjs';
const p='dist/data/',meta=JSON.parse(fs.readFileSync(p+'atomistic-network.json'));
const f=n=>{const b=fs.readFileSync(p+n);return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.length))};
for(const [n,sha] of Object.entries(meta.files))assert.equal(crypto.createHash('sha256').update(fs.readFileSync(p+n)).digest('hex'),sha);
assert.equal(meta.nAtoms,4414);assert.equal(meta.nModes,50);assert.equal(meta.nZero,6);assert.ok(meta.maxEigenResidual<1e-4);
let ref=f('atomistic-reference.f32'),vec=f('atomistic-modes.f32'),edges=f('atomistic-edges.f32');
assert.equal(edges.length,meta.nEdges*4);assert.equal(vec.length,meta.nAtoms*3*meta.nModes);
for(let i=0;i<edges.length;i+=4){assert.ok(Number.isInteger(edges[i])&&edges[i]>=0&&edges[i]<meta.nAtoms);assert.ok(Number.isInteger(edges[i+1])&&edges[i+1]>=0&&edges[i+1]<meta.nAtoms);assert.ok(edges[i+2]>.3&&edges[i+3]>0)}
const d=()=>new AtomisticDynamics(meta,ref,vec,edges);let a=d(),b=d();
let m=a.reset({band:'mixed',amplitude:.12,seed:187}),m2=b.reset({band:'mixed',amplitude:.12,seed:187});assert.deepEqual(m.q,m2.q);assert.ok(m.bondMax<=.071);
a.configure({kind:'linear',damping:0});let E0=a.metrics().harmonicE;for(let i=0;i<40;i++)a.step(.15,5);assert.ok(Math.abs(a.metrics().harmonicE-E0)/E0<1e-10);
b.configure({kind:'nonlinear',damping:.01});for(let i=0;i<40;i++){m=b.step(.15,5);assert.ok(Number.isFinite(m.E));assert.ok(!m.guard)}
let target=meta.atomKeys.flatMap((x,i)=>x==='A:187'?[i]:[]);assert.ok(target.length>0);assert.ok(b.impulse(target,[1,0,0],.35));
b.configure({clampIndices:target,clampK:.3});for(let i=0;i<5;i++)m=b.step(.15,2);assert.ok(m.clampEnergy>=0&&Number.isFinite(m.E));assert.ok(m.bondMax<.18);
console.log('PASS 50 eigenvectors, six rigid null modes, exact source hashes, deterministic reset, conservative linear energy, stable nonlinear mixed motion and localized impulse/clamp.');
