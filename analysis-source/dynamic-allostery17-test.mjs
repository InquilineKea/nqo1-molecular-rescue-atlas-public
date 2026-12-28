import fs from 'node:fs';import assert from 'node:assert/strict';import {graphRoute} from './dist/dynamic-allostery17.mjs';
const d=JSON.parse(fs.readFileSync('dist/data/dynamic-allostery17.json'));
for(const g of d.groups){
 const i=g.nodes.findIndex(n=>n.key==='A:187'), j=g.nodes.findIndex(n=>n.key==='A:271');
 for(const th of [.5,1]) for(const corr of [true,false]){
  let r=graphRoute(g,i,j,{threshold:th,correlation:corr});
  assert(r&&r.path[0]===i&&r.path.at(-1)===j);
  assert(r.edges.every(e=>e[2]+1e-6>=th));
  assert(r.edges.every((e,k)=>e.slice(0,2).includes(r.path[k])&&e.slice(0,2).includes(r.path[k+1])));
  assert(new Set(r.path).size===r.path.length);
 }
 for(let f=0;f<g.nFrames;f++){
  let r=graphRoute(g,i,j,{threshold:.5,frame:f});if(r)assert(r.edges.every(e=>e[8][f]&&e[2]>=.5));
 }
}
console.log('8 matched native sets: route thresholds, native frame contact masks, no loops, endpoint identities passed');
