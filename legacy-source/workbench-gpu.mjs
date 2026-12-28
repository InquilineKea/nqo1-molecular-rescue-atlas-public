// Local-only diagnostic. No profiling data leave this browser.
export function probeGPU(makeCanvas=()=>document.createElement('canvas')){
 const results=[];
 for(const type of ['webgl2','webgl']){
  let canvas,gl;try{
   canvas=makeCanvas();canvas.width=2;canvas.height=2;
   gl=canvas.getContext(type,{alpha:false,preserveDrawingBuffer:true,antialias:false});
   if(!gl){results.push({type,available:false,error:'Browser denied the context'});continue}
   const ext=gl.getExtension('WEBGL_debug_renderer_info'),renderer=ext?String(gl.getParameter(ext.UNMASKED_RENDERER_WEBGL)||''):String(gl.getParameter(gl.RENDERER)||''),vendor=ext?String(gl.getParameter(ext.UNMASKED_VENDOR_WEBGL)||''):String(gl.getParameter(gl.VENDOR)||''),texture=gl.getParameter(gl.MAX_TEXTURE_SIZE);
   gl.clearColor(.25,.5,.75,1);gl.clear(gl.COLOR_BUFFER_BIT);const pixel=new Uint8Array(4);gl.readPixels(0,0,1,1,gl.RGBA,gl.UNSIGNED_BYTE,pixel);
   const rendered=Math.abs(pixel[0]-64)<=2&&Math.abs(pixel[1]-128)<=2&&Math.abs(pixel[2]-191)<=2,software=/swiftshader|llvmpipe|softpipe|software|basic render|disabled/i.test(renderer+' '+vendor);
   results.push({type,available:true,rendered,vendor,renderer,unmasked:Boolean(ext),maxTextureSize:texture,software,classification:software?'Software graphics':ext?'Reported GPU renderer':'Renderer identity masked'});
   gl.getExtension('WEBGL_lose_context')?.loseContext();if(rendered)break;
  }catch(e){results.push({type,available:false,error:e.message||String(e)});try{gl?.getExtension('WEBGL_lose_context')?.loseContext()}catch{}}
 }
 const best=results.find(r=>r.available&&r.rendered)||results.find(r=>r.available)||null;
 return {results,best,conclusion:!best?'WebGL unavailable in this browser':!best.rendered?'WebGL context created but pixel test failed':best.software?'WebGL works, but reports software rendering':best.unmasked?'WebGL pixel test passed on the reported GPU':'WebGL pixel test passed; GPU identity is hidden by browser privacy settings'};
}
