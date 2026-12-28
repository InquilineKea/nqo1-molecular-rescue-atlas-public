import assert from 'node:assert/strict';
import fs from 'node:fs';
import {dist} from './dist/model.mjs';
let read=n=>JSON.parse(fs.readFileSync('dist/data/'+n+'.json','utf8')),d=read('two-site'),ls=new Map(read('leads').map(x=>[x.key,x])),i=read('interference');
assert.equal(d.pairs.length,1540);assert.equal(d.leads.length,56);
assert.equal(new Set(d.pairs.map(x=>x.i+','+x.j)).size,d.pairs.length);
let cross=0,same=0;
for(let p of d.pairs){
 let a=d.leads[p.i],b=d.leads[p.j],x=ls.get(a.key).pose.atoms,y=ls.get(b.key).pose.atoms,mn=Infinity,ov=-Infinity,hard=0,soft=0;
 for(let A of x)for(let B of y){let z=dist(A,B),v=d.radii[A[3].toUpperCase()]+d.radii[B[3].toUpperCase()]-z;mn=Math.min(mn,z);ov=Math.max(ov,v);hard+=v>=.6-1e-10;soft+=v>=.25-1e-10;}
 assert.ok(Math.abs(mn-p.minDist)<=.000501);assert.ok(Math.abs(ov-p.maxOverlap)<=.000501);assert.equal(hard,p.hardPairs);assert.equal(soft,p.softPairs);
 for(let n of ['loop','fad','substrate']){let k=0,f=0,v=Infinity;for(let frame of i.frames){let A=i.leads[a.key].frames[frame.id][n],B=i.leads[b.key].frames[frame.id][n];if(!A||!B)continue;k++;f+=(A.hardOverlapPairs+B.hardOverlapPairs)>0;v=Math.min(v,A.minDistance,B.minDistance)}assert.equal(k,p[n].evaluated);assert.equal(f,p[n].flagged);assert.ok(Math.abs(v-p[n].min)<=.000501)}
 if(a.site===b.site){same++;assert.ok(hard>0)}else{cross++;assert.equal(hard,0)}
}
assert.equal(cross,831);assert.equal(same,709);
for(let r of d.factorial.contrasts){let [a,b,c,e]=['empty','RA','DE','both'].map(k=>Number(r[k]));assert.ok(Math.abs(e-b-c+a-Number(r.factorial_difference))<1e-8)}
assert.equal(ls.get(d.factorial.keyA).id,'RA608');assert.equal(ls.get(d.factorial.keyB).id,'DE05');
assert.ok(d.compatibility.filter(x=>[x.ligand_1,x.ligand_2].includes('Glue_12')).every(x=>!x.exactLabelJoin));
console.log('PASS: exact distance/overlap recomputation for 1540 unordered poses; 831 cross-site clear, 709 same-site flagged; matched public overlays and exact factorial arithmetic verified.');
