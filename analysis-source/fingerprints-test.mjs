import fs from 'node:fs';
import assert from 'node:assert/strict';
import crypto from 'node:crypto';
import {fingerprintReader,placementIndex} from './dist/fingerprints.mjs';
const read=k=>JSON.parse(fs.readFileSync('dist/data/'+k+'.json'));
const idx=read('fingerprints-index'), audit=read('ensemble-audit'), poses=read('leads'), pairs=read('matched-pairs');
const b=fs.readFileSync('dist/data/fingerprints.bin');
assert.equal(crypto.createHash('sha256').update(b).digest('hex'),idx.sha256);
for(const [file,hash] of Object.entries(idx.sourceHashes))assert.equal(crypto.createHash('sha256').update(fs.readFileSync('dist/data/'+file)).digest('hex'),hash);
const reader=fingerprintReader(idx,b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength)), by=new Map(idx.leads.map(l=>[l.key,l]));
assert.equal(idx.leads.length,56);assert.equal(idx.placements.length,49);
let count=0,nearCheck=0,missing=0,pairChecks=0;
for(const l of idx.leads){
 const p=poses.find(x=>x.key===l.key).pose,o=audit.leads.find(x=>x.key===l.key);
 assert.equal(l.nAtoms,p.atoms.length);assert.equal(l.nColumns,l.columns.length);assert.equal(l.byteLength,l.nAtoms*l.nColumns*49*3);
 assert(l.columns.includes('FAD-1')&&l.columns.includes('FAD-2'));
 for(const g of idx.groups){
  assert.equal(g.times.length,6);
  for(let i=0;i<6;i++)for(const m of ['global','local']){
   const z=placementIndex(idx,g.key,i,m),old=o.groups[g.key][i][m];
   assert(z>=1);
   o.referenceContacts.forEach((k,j)=>{
    const c=l.columns.indexOf(k);assert(c>=0);
    const vs=Array.from({length:l.nAtoms},(_,a)=>reader.cell(l,z,a,c).dist).filter(x=>x!=null);
    const v=vs.length?Math.min(...vs):null,w=old.contactDistances[j];
    if(w==null)assert.equal(v,null);else assert(v!=null&&Math.abs(v-w)<=.0011, [l.id,k,z,v,w].join(' '));
    nearCheck++;
   });
  }
 }
 let fad=Infinity;
 for(let a=0;a<l.nAtoms;a++)for(let c=0;c<l.nColumns;c++){
  for(let z=0;z<49;z++){
   const v=reader.cell(l,z,a,c);
   assert(v.dist===null||Number.isFinite(v.dist)&&v.dist>=0&&v.partner!=null);
   if(v.dist==null)missing++;
   count++;
   if(z===0&&l.columns[c].startsWith('FAD')&&v.dist!=null)fad=Math.min(fad,v.dist);
  }
 }
 assert(Math.abs(fad-p.min_FAD_A)<=.012, [l.id,fad,p.min_FAD_A].join(' '));
}
assert.equal(count,idx.nCells);
for(const p of pairs.filter(x=>x.frame==='same archived receptor')){
 const a=by.get(p.parent),b=by.get(p.candidate);assert(a&&b);const pa=poses.find(x=>x.key===a.key).pose,ca=poses.find(x=>x.key===b.key).pose;
 assert.equal(p.parentN,a.nAtoms);assert.equal(p.candidateN,b.nAtoms);
 for(const [i,j] of p.map){assert(i>=1&&i<=a.nAtoms&&j>=1&&j<=b.nAtoms);assert.equal(a.elements[i-1],b.elements[j-1]);pairChecks++}
 const rms=(q,r)=>Math.max(...q.map((v,i)=>Math.max(...v.slice(0,3).map((w,j)=>Math.abs(w-r[i][j])))));
 assert(rms(p.coords.parent,pa.atoms)<=.0011);assert(rms(p.coords.candidate,ca.atoms)<=.0011);
}
console.log('PASS: '+count+' atom-residue cells, '+nearCheck+' cross-audit nearest-residue checks, '+pairChecks+' exact same-frame mapped atom identities, SHA-256 integrity; '+missing+' explicit missing cells.');
