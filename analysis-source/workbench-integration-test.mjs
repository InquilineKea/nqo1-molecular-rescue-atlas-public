import assert from 'node:assert/strict';
import fs from 'node:fs';
const base='dist/data/';
globalThis.fetch=async url=>{try{let p='dist/'+url,b=fs.readFileSync(p);return {ok:true,json:async()=>JSON.parse(b.toString()),arrayBuffer:async()=>b.buffer.slice(b.byteOffset,b.byteOffset+b.length)}}catch{return {ok:false,status:404}}};
const {loadWorkbenchCheckpoint,nearestResidueContacts,transformXYZ}=await import('./dist/workbench.mjs');
const t=JSON.parse(fs.readFileSync(base+'trajectory.json')),p=JSON.parse(fs.readFileSync(base+'pocket-dynamics.json')),l=JSON.parse(fs.readFileSync(base+'leads.json')),a=JSON.parse(fs.readFileSync(base+'aa-archive.json'));
let count=0;
for(const g of t.coordinateSets)for(let i=0;i<g.nFrames;i++){
 const m=await loadWorkbenchCheckpoint(g.key,i),pg=p.groups.find(x=>x.key===g.key),f=pg.frames[i].fit;
 assert.equal(m.atoms.length+m.ligands.reduce((s,x)=>s+x.atoms.length,0),g.nAtoms);
 assert.equal(m.ligands.length,2);assert.equal(m.group,g.key);assert.equal(m.time,g.frames[i].time_ps);
 const bin=fs.readFileSync(base+g.coordinates),xyz=new Float32Array(bin.buffer.slice(bin.byteOffset,bin.byteOffset+bin.length));
 let j=g.atoms.findIndex(x=>!x.isFad),k=(i*g.nAtoms+j)*3,expected=transformXYZ([xyz[k],xyz[k+1],xyz[k+2]],f.R,f.t);
 for(let q=0;q<3;q++)assert.ok(Math.abs(expected[q]-m.atoms[0][q])<1e-7);count++;
}
const ra=l.find(r=>r.id==='RA608'),contacts=nearestResidueContacts(a.atoms,ra.pose.atoms);assert.ok(contacts.some(x=>x.k==='A:134'));assert.ok(contacts.every(x=>x.d<=4.5));assert.equal(new Set(contacts.map(x=>x.k)).size,contacts.length);
const html=fs.readFileSync('dist/index.html','utf8'),section=fs.readFileSync('dist/workbench-section.html','utf8');for(const m of section.matchAll(/\bid="([^"]+)"/g))assert.equal((html.match(new RegExp('id="'+m[1]+'"','g'))||[]).length,1,m[1]);assert.ok(html.includes('data-page="workbench"'));assert.ok(html.includes('id="wbBridge"'));
console.log('PASS: '+count+' exact registered checkpoint scenes; FAD atom counts, pose contacts, workbench unique DOM IDs and bridge.');
