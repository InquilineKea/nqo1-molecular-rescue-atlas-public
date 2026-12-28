import assert from 'node:assert/strict';
import {probeGPU} from './dist/workbench-gpu.mjs';
const nullProbe=probeGPU(()=>({getContext:()=>null}));
assert.equal(nullProbe.best,null);assert.match(nullProbe.conclusion,/unavailable/);
function mock(renderer,{rendered=true,masked=false}={}){let released=false;let ctx={RENDERER:1,VENDOR:2,MAX_TEXTURE_SIZE:3,COLOR_BUFFER_BIT:4,RGBA:5,UNSIGNED_BYTE:6,getExtension:n=>n==='WEBGL_debug_renderer_info'?(masked?null:{UNMASKED_RENDERER_WEBGL:11,UNMASKED_VENDOR_WEBGL:12}):n==='WEBGL_lose_context'?{loseContext(){released=true}}:null,getParameter:k=>k===1||k===11?renderer:k===2||k===12?'Test vendor':8192,clearColor(){},clear(){},readPixels(x,y,w,h,t,u,buf){buf.set(rendered?[64,128,191,255]:[0,0,0,0])}};return {probe:()=>({getContext:()=>ctx}),released:()=>released}}
let g=mock('NVIDIA GeForce RTX');let p=probeGPU(g.probe);assert.ok(p.best.rendered&&!p.best.software&&g.released());assert.equal(p.best.maxTextureSize,8192);
let s=probeGPU(mock('ANGLE (Google, SwiftShader)').probe);assert.ok(s.best.software);
let m=probeGPU(mock('WebKit WebGL',{masked:true}).probe);assert.match(m.conclusion,/identity is hidden/);
let bad=probeGPU(mock('GPU',{rendered:false}).probe);assert.match(bad.conclusion,/pixel test failed/);
console.log('PASS unavailable, hardware-reported, software, masked, failed pixel-test branches and local context release.');
