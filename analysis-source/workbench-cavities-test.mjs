import assert from 'node:assert/strict';
import fs from 'node:fs';
import {voxelCoordinates,voxelId,voxelCenter,exposedVoxelMesh,selectCandidates,sectionAreas} from './dist/workbench-cavities.mjs';
const d=JSON.parse(fs.readFileSync('dist/data/pocket-dynamics.json','utf8'));
const spacing=d.grid.spacing_A,voxelVol=spacing**3,grid=d.grid;
function volume(mesh){
 let sum=0;
 for(const f of mesh.faces){
  assert(f.length===3&&f.every(x=>Number.isInteger(x)&&x>=0&&x<mesh.vertices.length));
  const [a,b,c]=f.map(i=>mesh.vertices[i]);
  sum+=a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
 }
 return sum/6;
}
const unit=exposedVoxelMesh([0],grid);assert.equal(unit.faces.length,12);assert.equal(unit.vertices.length,8);assert.equal(volume(unit),voxelVol);assert.equal(exposedVoxelMesh([0,1],grid).faces.length,20);assert.equal(volume(exposedVoxelMesh([0,1],grid)),2*voxelVol);
assert.equal(voxelId(voxelCoordinates(12456,grid),grid),12456);
for(let k=0;k<3;k++)assert.equal(voxelCenter(0,grid)[k],grid.origin_A[k]);
let cases=0,meshCases=0;
for(const group of d.groups)for(let frame=0;frame<group.nFrames;frame++)for(const probe of d.method.probes_A.map(String)){
 const row=d.results.find(g=>g.key===group.key).frames[frame].probes[probe];
 for(const site of ['all',...d.sites.map(s=>s.id)]){
  const k=d.sites.findIndex(s=>s.id===site),rec=selectCandidates(d,{group:group.key,frame,site,probe,mode:'local'});
  const expected=k<0?row.totalCandidateVolume_A3:row.siteMetrics[k].volume_A3;
  assert.equal(rec.summary.volume_A3,expected);
  assert.equal(rec.summary.sealed_A3,k<0?row.sealedVolume_A3:row.siteMetrics[k].sealed_A3);
  assert.equal(rec.summary.solventConnected_A3,expected-rec.summary.sealed_A3);
  assert.equal(rec.time_ps,group.frames[frame].time_ps);
  assert.equal(rec.source,group.frames[frame].source);
  for(let axis=0;axis<3;axis++)assert.equal(sectionAreas(rec.layers,grid,axis).reduce((a,b)=>a+b,0)*spacing,expected);
  cases++;
  const connected=selectCandidates(d,{group:group.key,frame,site,probe,mode:'connected'});
  assert(connected.summary.volume_A3>=expected);if(k>=0){const components=new Set(row.siteMetrics[k].components);const ids=row.candidateVoxels.filter((_,i)=>components.has(row.componentIds[i]));assert.equal(connected.summary.volume_A3,ids.length*voxelVol);}
  cases++;
  const recur=selectCandidates(d,{group:group.key,frame,site,probe,mode:'recurrence'}),rr=d.recurrence[group.key.startsWith('ox')?'oxP':'redP'][probe];
  assert.equal(recur.summary.mutantOnly_A3,k<0?rr.pOnly.length*voxelVol:rr.regionPOne[k]);
  assert.equal(recur.summary.wtOnly_A3,k<0?rr.wOnly.length*voxelVol:rr.regionWOne[k]);
  cases++;
  if(site==='all'||site==='pose-RA608')for(const mode of [rec,connected,recur])for(const l of mode.layers){
   const mesh=exposedVoxelMesh(l.ids,grid,{color:l.color,label:l.name});
   assert.equal(mesh.voxelCount,l.ids.length);
   assert.equal(volume(mesh),l.ids.length*voxelVol);
   meshCases++;
  }
 }
}
console.log('PASS:',cases,'archive selection cases; '+meshCases+' meshes with exact signed volume, index bounds and outward winding; slice areas conserved.');
