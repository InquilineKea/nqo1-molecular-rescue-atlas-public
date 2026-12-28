import assert from 'node:assert/strict';
import fs from 'node:fs';import {createRequire} from 'node:module';
import {GPU_PRESETS,LIGHTING_PRESETS,lightingParameters,encodeProteinPdb} from './dist/workbench-renderer.mjs';
const NGL=createRequire(import.meta.url)('./dist/vendor/ngl-2.5.0/ngl.js');
globalThis.FileReader=class {async readAsArrayBuffer(b){this.result=await b.arrayBuffer();this.onload?.({target:this});this.onloadend?.({target:this})} async readAsText(b){this.result=await b.text();this.onload?.({target:this});this.onloadend?.({target:this})}};
assert.equal(2**GPU_PRESETS.ultra.sampleLevel,16);
assert.equal(2**GPU_PRESETS.high.sampleLevel,4);
assert.ok(GPU_PRESETS.ultra.subdiv>GPU_PRESETS.high.subdiv);
assert.ok(GPU_PRESETS.ultra.radialSegments>GPU_PRESETS.high.radialSegments);
assert.equal(GPU_PRESETS.ultra.cartoonQuality,'auto');
assert.equal(GPU_PRESETS.ultra.atomQuality,'auto');
const scene=JSON.parse(fs.readFileSync('dist/data/aa-archive.json'));
const s=await NGL.autoLoad(new Blob([encodeProteinPdb(scene)]),{ext:'pdb'});
const counts=[];
for(const k of ['balanced','high','ultra']){
 const p=GPU_PRESETS[k];
 const r=new NGL.MolecularSurface(s).getSurface({type:'sas',probeRadius:1.4,scaleFactor:p.surfaceScale,smooth:p.surfaceSmooth,radiusParams:{type:'vdw',scale:1,size:1}});
 counts.push([k,r.position.length/3,r.index.length/3]);
}
assert.ok(counts[2][1]>counts[1][1]&&counts[1][1]>counts[0][1]);console.log('PASS actual NGL quality-driven SAS geometry vertices/triangles:',counts);

// Native stage lighting parameter contracts: separate appearance from geometry quality.
const cinematic=lightingParameters('cinematic',true,'ultra');
assert.equal(cinematic.cameraType,'perspective');assert.equal(cinematic.cameraFov,30);
assert.equal(cinematic.fogNear,43);assert.equal(cinematic.backgroundColor,'#030a13');
assert.equal(cinematic.lightColor,'#fff1d8');assert.equal(cinematic.ambientColor,'#96b6ee');
assert.equal(lightingParameters('cinematic',false,'ultra').fogNear,99.5);
assert.equal(lightingParameters('white',undefined,'high').cameraType,'orthographic');
assert.equal(lightingParameters('scientific',undefined,'balanced').backgroundColor,'#ffffff');
assert.equal(lightingParameters('balanced',true,'ultra').lightIntensity,GPU_PRESETS.ultra.lightIntensity);
assert.equal(lightingParameters('studio',undefined).fogNear,99.5);
assert.ok(Object.values(LIGHTING_PRESETS).every(p=>p.fogFar>p.fogNear&&p.cameraFov>15&&p.cameraFov<120));
console.log('PASS genuine NGL stage lighting, depth-cue toggle, scientific orthographic projection and quality separation.');
