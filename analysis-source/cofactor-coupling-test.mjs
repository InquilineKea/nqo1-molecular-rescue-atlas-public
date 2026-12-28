import assert from 'node:assert/strict';
import fs from 'node:fs';
import crypto from 'node:crypto';
import {valueAt,footprint,metric,summary,pearson,spearman,lagged,factorial,median,redoxPairs,median} from '../docs/full/cofactor-coupling-core.mjs';
const base=new URL('../docs/full/data/',import.meta.url),read=f=>fs.readFileSync(new URL(f,base)),json=f=>JSON.parse(read(f)),sha=b=>crypto.createHash('sha256').update(b).digest('hex'),array=b=>new Float32Array(b.buffer,b.byteOffset,b.length/4);
const idx=json('cofactor-coupling/index.json');assert.equal(idx.replicas.length,17);assert.deepEqual(idx.shape,[2,2,40,549]);assert.equal(idx.ringNames.length,18);
let checks=0,frames=0,samples=0,medRows=[];
for(const rec of idx.replicas){const k=rec.key,n=rec.residues.length,b=read('cofactor-coupling/'+rec.file),raw=array(b),mbytes=read('full-replicas/'+k+'.json'),m=JSON.parse(mbytes),coords=read('full-replicas/'+m.coordinates),xyz=array(coords);
 assert.equal(n,549);assert.deepEqual(rec.residues,m.residues);assert.equal(sha(b),rec.contactSha256);assert.equal(sha(coords),rec.coordinateSha256);assert.equal(sha(mbytes),rec.metadataSha256);assert.equal(raw.length,2*2*40*n);assert.ok(raw.every(v=>Number.isFinite(v)&&v>=0));assert.ok(Object.values(rec.values).every(v=>v.length===40&&v.every(Number.isFinite)));
 for(const site of ['C','D'])for(const zone of ['ring','nonring','whole']){
  const f=footprint(raw,n,site,zone,4.5);assert.equal(f.retention[0],1);assert.equal(f.turnover[0],0);
  const A=metric(rec,raw,site+':count:A',4.5,zone),B=metric(rec,raw,site+':count:B',4.5,zone);assert.deepEqual(f.count,A.map((v,t)=>v+B[t]));
  for(const t of [0,17,39]){
   const fab=m.atoms.flatMap((p,i)=>p.isFad&&p.chain===site&&(zone==='whole'||idx.ringNames.includes(p.name)===(zone==='ring'))?[i]:[]);
   for(const res of ['A:80','A:187','B:247','B:271']){const j=rec.residues.indexOf(res),pa=m.atoms.flatMap((p,i)=>!p.isFad&&p.chain+':'+p.resn===res?[i]:[]);assert.ok(j>=0&&pa.length&&fab.length);let min=Infinity;for(const i of pa)for(const l of fab){const u=(t*m.nAtoms+i)*3,v=(t*m.nAtoms+l)*3;min=Math.min(min,Math.hypot(xyz[u]-xyz[v],xyz[u+1]-xyz[v+1],xyz[u+2]-xyz[v+2]))}assert.ok(Math.abs(valueAt(raw,n,site,zone,t,j)-min)<.00001);checks++}
  }
  samples+=40;
 }
 assert.ok(rec.values['C:bend'].every(v=>v>=0&&v<=90));assert.ok(rec.values['D:bend'].every(v=>v>=0&&v<=90));frames+=40;
 medRows.push({...rec,v:median(rec.values['C:bend']),x:median(rec.values['C:bend']),y:median(rec.values['D:bend'])});
 console.log(k, 'C bend',median(rec.values['C:bend']).toFixed(3),'D bend',median(rec.values['D:bend']).toFixed(3),'r(C bend, A clamp)',summary(rec.values['C:bend'],rec.values['A:clamp']).r?.toFixed(3));
}
assert.equal(frames,680);assert.equal(pearson([1,2,3],[9,7,5]),-1);assert.equal(pearson([1,1,1],[1,2,3]),null);assert.equal(spearman([1,2,2,3],[4,3,3,2]),-1);assert.equal(lagged([0,2,1,3],[9,0,2,1],1),1);
const f1=factorial(medRows,'oxidized',12217),f2=factorial(medRows,'oxidized',84743);
assert.ok(Number.isFinite(f1.J)&&Number.isFinite(f2.J));assert.equal(factorial(medRows,'reduced',12217).J,null);assert.equal(factorial(medRows,'reduced',84743).J,null);
console.log({frames,samples,independentMinimumChecks:checks,oxidizedMedianRingBendInteraction:[f1.J,f2.J],lowEvidenceReducedDouble:'held'});

const pairs=redoxPairs(medRows);assert.equal(pairs.length,10);assert.equal(pairs.filter(q=>Number.isFinite(q.dx)&&Number.isFinite(q.dy)).length,7);assert.ok(pairs.filter(q=>Number.isFinite(q.dx)).every(q=>q.dx>0&&q.dy>0));console.log('14/14 paired site medians increase in reduced archived models; missing contrasts held.');
