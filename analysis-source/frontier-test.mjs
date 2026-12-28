import assert from 'node:assert/strict';
import fs from 'node:fs';
import {pareto,getEvidence} from './dist/frontier.mjs';
const read=f=>JSON.parse(fs.readFileSync('dist/data/'+f+'.json'));
const d=read('frontier'),r=d.rows;
assert.equal(r.length,362);assert.equal(r.filter(x=>x.pose).length,56);assert.equal(new Set(r.map(x=>x.key)).size,r.length);
assert.equal(r.filter(x=>x.lowMode).length,9);assert.equal(r.filter(x=>x.torsion).length,2);
const e=read('ensemble-audit');
for(const l of e.leads){const row=r.find(x=>x.key===l.key);
 for(const [g,fs] of Object.entries(l.groups))for(const k of ['global','local']){
   const a=getEvidence(row,k+'Clear',g),n=fs.filter(f=>f[k].hard===0).length;assert.equal(a.pass,n);assert.equal(a.n,fs.length);assert.ok(Math.abs(a.value-100*n/fs.length)<1e-10);
 }
}
const ra=r.find(x=>x.id==='RA608'),de=r.find(x=>x.id==='CAT_DE_014');
assert.equal(getEvidence(ra,'localClear','oxP').pass,3);
assert.equal(getEvidence(de,'localClear','oxP').pass,3);
assert.equal(getEvidence(de,'shieldNZ','oxP').value,26.636);
assert.equal(getEvidence(de,'tx_DILI','oxP'),null);
assert.equal(getEvidence(ra,'tx_DILI','oxP').value,Math.max(...read('toxicology').byKey[ra.key].publicRecords.map(a=>a.values.DILI)));
assert.equal(pareto(r,'shieldNZ','localClear'),null);
assert.equal(pareto(r,'tx_DILI','localClear'),null);
const front=pareto(r,'loopClear','localClear');
assert.ok(front instanceof Set&&front.size>0);
for(const k of front){const a=r.find(x=>x.key===k);assert.ok(!r.some(b=>getEvidence(b,'loopClear')&&getEvidence(b,'localClear')&&getEvidence(b,'loopClear').value>=getEvidence(a,'loopClear').value&&getEvidence(b,'localClear').value>=getEvidence(a,'localClear').value&&(getEvidence(b,'loopClear').value>getEvidence(a,'loopClear').value||getEvidence(b,'localClear').value>getEvidence(a,'localClear').value)))}
console.log('PASS 362 exact states, 56 exact pose × 4 conditions × 2 fit denominators, exact key joins, no missing or descriptive-axis Pareto classification. Default frontier:',[...front].map(k=>r.find(x=>x.key===k).id).join(', '));
