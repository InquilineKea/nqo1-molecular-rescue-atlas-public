import fs from 'node:fs';
import assert from 'node:assert/strict';
import {createRequire} from 'node:module';
import {encodeProteinPdb, encodeLigandPdb,secondaryStructureRecords,RENDERER_VERSION} from './dist/workbench-renderer.mjs';
const require=createRequire(import.meta.url),NGL=require('./dist/vendor/ngl-2.5.0/ngl.js');
// NGL's actual Blob/PDB loader in Node with a minimal standard FileReader adapter.
globalThis.FileReader=class{
 async readAsArrayBuffer(b){this.result=await b.arrayBuffer();this.onload?.({target:this});this.onloadend?.({target:this})}
 async readAsText(b){this.result=await b.text();this.onload?.({target:this});this.onloadend?.({target:this})}
};
const load=name=>JSON.parse(fs.readFileSync('dist/data/'+name+'.json'));
const files=['aa-archive','aa-wtprep','aa-mut4prep','aa-double','aa-mutsame'];
let atoms=0,ss=0,mapped=0;
for(const name of files){
 const scene=load(name),pdb=encodeProteinPdb(scene);
 assert.equal(pdb.split('\n').filter(s=>s.startsWith('ATOM  ')).length,scene.atoms.length);
 const s=await NGL.autoLoad(new Blob([pdb]),{ext:'pdb'});
 assert.equal(s.atomCount,scene.atoms.length,name+' atoms');
 let i=0;
 s.eachAtom(a=>{
   const orig=scene.atoms[i++];
   assert.equal(a.chainname,orig[4],name+' chain atom '+i);
   assert.equal(a.resno,orig[5],name+' resno atom '+i);
   assert.equal(a.atomname,orig[7],name+' atom name '+i);
   for(const [k,j] of [['x',0],['y',1],['z',2]])assert.ok(Math.abs(a[k]-orig[j])<0.0006,name+' '+k+' atom '+i);
 });
 assert.equal(i,scene.atoms.length);
 const ssMap=new Map(scene.residues.map(r=>[r.key,r.ss]));
 s.eachResidue(r=>{
   const src=ssMap.get(r.chainname+':'+r.resno);
   if(['H','E'].includes(src)){assert.equal(r.sstruc,src.toLowerCase(),name+' secondary '+r.chainname+':'+r.resno);ss++}
 });
 assert.ok(secondaryStructureRecords(scene).length>10);
 atoms+=i;
}
for(const lig of load('structure-archive').ligands){
 const s=await NGL.autoLoad(new Blob([encodeLigandPdb(lig)]),{ext:'pdb',inferBonds:'none'});
 assert.equal(s.atomCount,lig.atoms.length);assert.equal(s.bondCount,lig.bonds.length);
 let i=0;s.eachAtom(a=>{const orig=lig.atoms[i++];assert.ok(Math.abs(a.x-orig[0])<0.0006);assert.ok(Math.abs(a.y-orig[1])<0.0006);assert.ok(Math.abs(a.z-orig[2])<0.0006)});mapped+=s.bondCount;
}
for(const frame of load('catalysis')){
 frame.atoms=frame.atoms.map((a,i)=>{const b=frame.labels[i];const [ch,n]=b.key.split(':');return [...a,b.element,ch,+n,b.resname,b.atom]});
 const s=await NGL.autoLoad(new Blob([encodeProteinPdb(frame)]),{ext:'pdb'});
 assert.equal(s.atomCount,frame.atoms.length);
 let i=0;s.eachAtom(a=>{const orig=frame.atoms[i++];assert.equal(a.chainname,orig[4]);assert.equal(a.resno,orig[5]);assert.equal(a.atomname,orig[7])});
}
console.log('PASS',RENDERER_VERSION,'actual NGL parser:',atoms,'atoms,',ss,'source H/E classifications,',mapped,'explicit FAD bonds; all catalytic source chain/atom identities retained.');
const archive=await NGL.autoLoad(new Blob([encodeProteinPdb(load('aa-archive'))]),{ext:'pdb'});
const surface=new NGL.MolecularSurface(archive).getSurface({type:'sas',probeRadius:1.4,scaleFactor:1.0,smooth:2,radiusParams:{type:'vdw',scale:1,size:1}});
assert.ok(surface.position.length>10_000&&surface.index.length>10_000);
const sh=new NGL.Shape('test',{disableImpostor:true});
sh.addMesh([0,0,0, 1,0,0, 0,1,0],[1,0,0, 1,0,0, 1,0,0],new Uint32Array([0,1,2]));sh.addArrow([0,0,0],[0,0,1],[1,1,0],.1);
assert.ok(sh.getBufferList().length>=2);
console.log('PASS actual NGL SAS triangulation:',surface.position.length/3,'vertices,',surface.index.length/3,'triangles; custom mesh and arrow buffers.');
