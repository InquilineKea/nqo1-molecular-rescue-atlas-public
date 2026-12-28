import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {CORNERS,SEEDS,READOUTS,buildGrid,summarize,contrast,getValue} from './dist/suppressor.mjs';
const data=JSON.parse(readFileSync('./dist/data/trajectory.json','utf8'));
assert.equal(data.replicas.length,16);assert.equal(data.replicas.reduce((s,r)=>s+r.frames.length,0),640);
const eq=(a,b,eps=1e-8)=>assert.ok(Math.abs(a-b)<eps,a+' != '+b);
let tests=0;
for(const seed of SEEDS){
 for(const metric of READOUTS){
  for(const chain of (metric.chain?['A','B','mean']:['mean'])){
   const grid=buildGrid(data,'oxidized',seed,metric,chain);
   assert.ok(grid.complete);assert.equal(grid.rows.length,40);assert.equal(grid.rows[0].t,155);assert.equal(grid.rows.at(-1).t,350);
   const frames=CORNERS.map(g=>data.replicas.find(r=>r.seed===seed&&r.redox==='oxidized'&&r.genotype===g).frames);
   for(let i=0;i<40;i++){
    const y=frames.map(r=>{const x=r.find(f=>f.time_ps===grid.rows[i].t);return metric.chain?(chain==='mean'?(x['A_'+metric.id]+x['B_'+metric.id])/2:x[chain+'_'+metric.id]):x[metric.id]});
    assert.deepEqual(grid.rows[i].y,y);eq(grid.rows[i].j,(y[3]-y[2])-(y[1]-y[0]));
   }
   const s=summarize(grid,155,350,'mean');eq(s.j,s.meanJ);eq(s.j,s.h1-s.h0);eq(s.j,s.e1-s.e0);eq(s.j,s.d-s.add);
   const t=summarize(grid,205,205,'mean');assert.equal(t.n,1);eq(t.j,grid.rows.find(r=>r.t===205).j);
   const med=summarize(grid,155,350,'median');eq(med.j,med.d-med.b-med.c+med.a);assert.equal(med.n,40);
   tests++;
   const reduced=buildGrid(data,'reduced',seed,metric,chain);assert.deepEqual(reduced.available,[true,true,false,false]);assert.equal(reduced.rows.length,40);const rr=summarize(reduced,155,350);assert.equal(rr.j,null);assert.equal(rr.e0,null);assert.equal(rr.add,null);assert.ok(Number.isFinite(rr.h0));assert.equal(rr.n,40);
  }
 }
}
assert.deepEqual(contrast([1,2,3,6]),{a:1,b:2,c:3,d:6,h0:1,h1:3,e0:2,e1:4,add:4,j:2,joint:5});
const loop=READOUTS.find(m=>m.id==='loop127_rmsd_A'),s=SEEDS.map(seed=>summarize(buildGrid(data,'oxidized',seed,loop),155,350,'mean'));
eq(s[0].j,.7035,.0001);eq(s[1].j,.8730,.0001);
for(const z of s)assert.ok(z.h0<0&&z.e0<0);
const k=READOUTS.find(m=>m.id==='K271_NZ_sasa_A2'),u=SEEDS.map(seed=>summarize(buildGrid(data,'oxidized',seed,k),155,350));
eq(u[0].j,6.9061,.0001);eq(u[1].j,-23.3384,.0001);
console.log('PASS',tests,'seed × metric × chain suites; 40 exact timepoints each; all reduced corners absent are withheld; identities, single snapshots and median arithmetic verified.');
// Minimal headless control/HTML smoke test, in addition to numerical tests above.
const {makeSuppressor}=await import('./dist/suppressor.mjs');
let nodes={};class N{constructor(id){this.id=id;this.value='';this.handlers={};this.hidden=false}set innerHTML(s){this._html=s;if(this.id==='supMetric'||this.id==='supStart'||this.id==='supEnd'||this.id==='supTime'){this.value=(s.match(/<option value="([^"]+)"/)||[])[1]||''}}get innerHTML(){return this._html||''}addEventListener(k,v){this.handlers[k]=v}}
global.document={getElementById(id){return nodes[id]??=(new N(id))}};
for(const [k,v] of Object.entries({supRedox:'oxidized',supEstimator:'mean',supChain:'mean',supSeed:'both'}))document.getElementById(k).value=v;
global.fetch=async()=>({ok:true,json:async()=>data});
const lab=makeSuppressor({});await lab.init();
assert.ok(nodes.supSummary.innerHTML.includes('+'+s[0].j.toFixed(3))&&nodes.supSummary.innerHTML.includes('+'+s[1].j.toFixed(3)));
assert.ok(nodes.supTraces.innerHTML.includes('Additive expectation'));
nodes.supRedox.value='reduced';nodes.supRedox.handlers.change();assert.ok(nodes.supSummary.innerHTML.includes('Incomplete factorial coverage')&&nodes.supCards.innerHTML.includes('Not archived'));
nodes.supRedox.value='oxidized';nodes.supRedox.handlers.change();nodes.supEstimator.value='frame';nodes.supTime.value='205';nodes.supEstimator.handlers.change();
assert.ok(nodes.supCards.innerHTML.includes('1 matched time')&&nodes.supStartLabel.hidden);
console.log('PASS headless DOM control smoke: default full-window J, incomplete reduced arm, exact timestamp.');
