/**
 * Local NGL 2.5.0 renderer for the NQO1 workbench.
 * PDB used as an in-memory interchange format, not an external request.
 * Preserves 0.001 Å coordinate precision, canonical residue IDs and mapped atom names.
 * Source SS annotations become PDB HELIX/SHEET records; if none are provided
 * NGL assigns secondary structure from deposited coordinates.
 */
const VENDOR_URL = new URL('./vendor/ngl-2.5.0/ngl.js', import.meta.url);
let nglPromise;
export const RENDERER_VERSION = 'NGL 2.5.0';
/* Native NGL viewer-constants: sampleLevel 0/2/4 = 1/4/16 jittered passes.
 * Balanced NGL may produce 8x still sampling automatically while stationary.
 * Render Ultra preserves actual coordinates and uses real extra sampling/detail.
 */
export const GPU_PRESETS=Object.freeze({
  balanced:Object.freeze({nglQuality:'medium',cartoonQuality:'medium',atomQuality:'medium',sampleLevel:0,subdiv:6,radialSegments:10,sphereDetail:1,surfaceScale:1.25,surfaceSmooth:2,lightIntensity:1.1,ambientIntensity:.62}),
  high:Object.freeze({nglQuality:'high',cartoonQuality:'high',atomQuality:'high',sampleLevel:2,subdiv:12,radialSegments:20,sphereDetail:2,surfaceScale:1.75,surfaceSmooth:2,lightIntensity:1.22,ambientIntensity:.53}),
  ultra:Object.freeze({nglQuality:'high',cartoonQuality:'auto',atomQuality:'auto',sampleLevel:4,subdiv:18,radialSegments:24,sphereDetail:3,surfaceScale:2.5,surfaceSmooth:3,lightIntensity:1.35,ambientIntensity:.46})
});
/* Actual NGL Stage controls, not SSAO/shadow-map postprocessing.
 * The NGL directional light follows the camera; cool/warm ambient/key colors
 * and scene-relative depth fog change contrast without adding false geometry.
 */
export const LIGHTING_PRESETS=Object.freeze({
  balanced:Object.freeze({background:'#08131e',lightColor:'#ffffff',ambientColor:'#dce9ff',lightIntensity:1.1,ambientIntensity:.62,fogNear:60,fogFar:100,cameraType:'perspective',cameraFov:35,depthCue:true,legend:'Neutral contrast'}),
  cinematic:Object.freeze({background:'#030a13',lightColor:'#fff1d8',ambientColor:'#96b6ee',lightIntensity:1.45,ambientIntensity:.34,fogNear:43,fogFar:100,cameraType:'perspective',cameraFov:30,depthCue:true,legend:'Warm camera-directional light / cool fill and depth cue'}),
  studio:Object.freeze({background:'#101923',lightColor:'#fafbff',ambientColor:'#e5eaff',lightIntensity:1.23,ambientIntensity:.69,fogNear:78,fogFar:100,cameraType:'perspective',cameraFov:35,depthCue:false,legend:'Neutral studio, low haze'}),
  scientific:Object.freeze({background:'#ffffff',lightColor:'#ffffff',ambientColor:'#f3f4ff',lightIntensity:1,ambientIntensity:.77,fogNear:92,fogFar:100,cameraType:'orthographic',cameraFov:35,depthCue:false,legend:'White orthographic scientific figure'})
});
function lightingKey(v){v=String(v||'balanced').toLowerCase();if(['white','publication','figure','paper'].includes(v))return 'scientific';if(['neutral','default'].includes(v))return 'balanced';if(['movie','cinema','depth'].includes(v))return 'cinematic';return LIGHTING_PRESETS[v]?v:'balanced'}
export function lightingParameters(name,depthCue,quality='balanced',defaultBackground=LIGHTING_PRESETS.balanced.background){
  const key=lightingKey(name),p=LIGHTING_PRESETS[key],g=GPU_PRESETS[qualityKey(quality)];
  const fog=depthCue??p.depthCue;
  return {backgroundColor:key==='balanced'?defaultBackground:p.background,lightColor:p.lightColor,ambientColor:p.ambientColor,lightIntensity:key==='balanced'?g.lightIntensity:p.lightIntensity,ambientIntensity:key==='balanced'?g.ambientIntensity:p.ambientIntensity,fogNear:fog?p.fogNear:99.5,fogFar:p.fogFar,cameraType:p.cameraType,cameraFov:p.cameraFov};
}
function qualityKey(v){v=String(v||'balanced').toLowerCase();return GPU_PRESETS[v]?v:'balanced'}
function getNGL(){
  if(globalThis.NGL?.Stage)return Promise.resolve(globalThis.NGL);
  if(!nglPromise)nglPromise=new Promise((resolve,reject)=>{
    const script=document.createElement('script');
    script.src=VENDOR_URL.href;
    script.async=true;
    script.addEventListener('load',()=>globalThis.NGL?.Stage?resolve(globalThis.NGL):reject(new Error('Local NGL library failed to initialize.')));
    script.addEventListener('error',()=>reject(new Error('Local NGL renderer failed to load.')));
    document.head.append(script);
  });
  return nglPromise;
}
const finite3=v=>v != null&&v.length>=3&&[+v[0],+v[1],+v[2]].every(Number.isFinite);
const xyz=v=>[+v[0],+v[1],+v[2]];
const clamped=(v,lo,hi)=>Math.max(lo,Math.min(hi,v));
function col(v,fallback=0xcee4eb){
  if(Number.isFinite(v))return v>>>0;
  if(Array.isArray(v)&&v.length>=3){const k=v.some(x=>x>1)?1:255;return (clamped(Math.round(v[0]*k),0,255)<<16)|(clamped(Math.round(v[1]*k),0,255)<<8)|clamped(Math.round(v[2]*k),0,255);}
  if(typeof v==='string'){
    let a=v.trim().replace(/^#/,'').replace(/^0x/,'');
    if(/^[\da-f]{3}$/i.test(a))a=a.replace(/./g,c=>c+c);
    if(/^[\da-f]{6}$/i.test(a))return parseInt(a,16);
  }
  return fallback;
}
function rgb(v){const k=col(v);return [(k>>16&255)/255,(k>>8&255)/255,(k&255)/255]}
const pad=(v,n,align='right')=>align==='left'?String(v).slice(0,n).padEnd(n):String(v).slice(-n).padStart(n);
const sanitize=(v,n)=>String(v??'').replace(/[\r\n]/g,'').slice(0,n);
function atomName(nm,el){
  const s=sanitize(nm,4).trim()||el;
  return (s.length<4&&el.length===1&&!/^\d/.test(s))?(' '+s).padEnd(4):s.padEnd(4);
}
function pdbRecord(serial,a,{hetero=false,chain='A',resn=1,resName='LIG',name,altloc=' ',occupancy=1}={}){
  const element=(String(a[3]||'C').toUpperCase().match(/^[A-Z]{1,2}$/)||['C'])[0];
  const coords=xyz(a);
  if(!finite3(coords)||coords.some(v=>v>=9999.999||v<=-999.999))throw new Error('Atom coordinates not representable in local PDB.');
  const atom=atomName(name||a[7]||a[4]||element,element),res=sanitize(resName,3).toUpperCase()||'UNK';
  return (hetero?'HETATM':'ATOM  ')+pad(serial,5)+' '+atom+pad(altloc==='.'?' ':altloc,1,'left')+pad(res,3)+' '+pad(chain,1,'left')+pad(resn,4)+'    '+coords.map(v=>pad(v.toFixed(3),8)).join('')+pad((Number.isFinite(+occupancy)?clamped(+occupancy,0,1):1).toFixed(2),6)+pad('0.00',6)+'          '+pad(element,2)+'  ';
}
function metadataResidues(scene){
  const raw=scene.residues||[];
  const list=Array.isArray(raw)?raw:Object.values(raw);
  return list.filter(r=>r&&r.ss&&Number.isFinite(+r.n)&&String(r.chain||'').length===1).map(r=>({chain:r.chain,n:+r.n,ss:String(r.ss).toUpperCase(),name:r.name||'UNK'}));
}
export function secondaryStructureRecords(scene){
  const byChain=new Map();
  for(const r of metadataResidues(scene)){if(!byChain.has(r.chain))byChain.set(r.chain,[]);byChain.get(r.chain).push(r)}
  const out=[];
  let idx=1;
  function write(start,end,kind){
    if(!start||!end)return;
    const row=new Array(80).fill(' ');
    const put=(at,s,n,align='left')=>{const v=pad(s,n,align);for(let i=0;i<n;i++)row[at+i]=v[i]};
    if(kind==='H'){
      put(0,'HELIX ',6);put(7,idx,3,'right');put(11,idx,3,'right');put(15,start.name,3);put(19,start.chain,1);put(21,start.n,4,'right');put(27,end.name,3);put(31,end.chain,1);put(33,end.n,4,'right');put(38,1,2,'right');put(71,end.n-start.n+1,5,'right');
    }else{
      put(0,'SHEET ',6);put(7,1,3,'right');put(11,idx,3,'right');put(14,1,2,'right');put(17,start.name,3);put(21,start.chain,1);put(22,start.n,4,'right');put(28,end.name,3);put(32,end.chain,1);put(33,end.n,4,'right');put(38,0,2,'right');
    }
    out.push(row.join(''));idx++;
  }
  for(const rs of byChain.values()){
    rs.sort((a,b)=>a.n-b.n);
    let start=null,prev=null,kind=null;
    for(const r of rs){
      let k=/^[HGI]/.test(r.ss)?'H':/^[EB]/.test(r.ss)?'E':null;
      if(k!==kind||(prev&&r.n!==prev.n+1)){if(kind)write(start,prev,kind);start=k?r:null;kind=k;}
      prev=r;
    }
    if(kind)write(start,prev,kind);
  }
  return out;
}
export function encodeProteinPdb(scene){
  let serial=1,lastChain=null;
  const lines=['HEADER    NQO1 LOCAL ARCHIVE COORDINATES',...secondaryStructureRecords(scene)];
  for(const a of scene.atoms||[]){
    if(!Array.isArray(a)||a.length<8||!finite3(a))throw new Error('Expected protein atom [x,y,z,element,chain,residue,resName,atomName].');
    const ch=String(a[4]),rn=Number(a[5]);
    if(ch.length!==1||!Number.isInteger(rn)||rn<-999||rn>9999)throw new Error('Invalid canonical PDB residue or chain.');
    if(lastChain!==null&&lastChain!==ch)lines.push('TER');
    lastChain=ch;
    lines.push(pdbRecord(serial++,a,{chain:ch,resn:rn,resName:a[6],name:a[7]}));
  }
  if(serial>1)lines.push('TER');
  return lines.join('\n')+'\nEND\n';
}
export function encodeLigandPdb(lig){
  const atoms=lig.atoms||[];
  const short=(String(lig.name??'').match(/^(FAD|NAD|DQ[N]?|NDP|NQO)/i)||[])[0];
  const resName=short?short.toUpperCase().padEnd(3,'X'):'LIG';
  const lines=['HEADER    LOCAL LIGAND GEOMETRY'];
  atoms.forEach((a,j)=>{
    if(!Array.isArray(a)||a.length<4||!finite3(a))throw new Error('Expected ligand atom [x,y,z,element].');
    const atomId=(typeof a[4]==='string'&&a[4].length<=4&&a[4].trim()&&a[4]!=='.')?a[4]:String(a[3]||'C')+(j+1);
    lines.push(pdbRecord(j+1,a,{hetero:true,chain:'L',resn:1,resName,name:atomId,altloc:typeof a[5]==='string'?a[5]:' ',occupancy:Number.isFinite(a[6])?a[6]:1}));
  });
  for(const b of lig.bonds||[]){
    const i=+b[0],j=+b[1],order=+b[2]||1;
    if(!Number.isInteger(i)||!Number.isInteger(j)||i<0||j<0||i>=atoms.length||j>=atoms.length||i===j)throw new Error('Invalid ligand bond atom index.');
    // PDB CONECT has integer orders: aromatic/noninteger order is retained as a single visual link.
    let n=Number.isInteger(order)?clamped(order,1,3):1;
    lines.push('CONECT'+pad(i+1,5)+pad(j+1,5).repeat(n));
  }
  return lines.join('\n')+'\nEND\n';
}
const chainCols=[0x48afd0,0xcb91da,0x6bd2ad,0xf4ba66,0x8ca3f4,0xef889a];
function proteinSig(scene){
  return (scene.atoms||[]).map(a=>a.slice(3,8).join(':')).join('|')+';ss='+metadataResidues(scene).map(r=>r.chain+':'+r.n+':'+r.ss).join('|');
}
function ligandSig(l){return String(l.name)+';'+String(l.displayColor||'')+';'+(l.atoms||[]).map(a=>a.slice(3).join(':')).join('|')+';'+JSON.stringify(l.bonds||[])}
function positions(a){return Float32Array.from(a.flatMap(x=>xyz(x)))}
function moleculeCenter(a){let v=[0,0,0];if(!a?.length)return v;for(const x of a){v[0]+=+x[0];v[1]+=+x[1];v[2]+=+x[2]}return v.map(x=>x/a.length)}
function normalizeRepresentation(name){
  const v=String(name||'cartoon').toLowerCase().replace(/\s/g,'');
  if(['ball-and-stick','ballandstick','ball+stick','sticks','balls'].includes(v))return 'ball+stick';
  if(['surface','solvent','sas','molecularsurface','cartoon+surface','cartoon-surface'].includes(v))return 'surface';
  if(['spacefill','vdw','van-der-waals'].includes(v))return 'spacefill';
  if(['cartoon','ribbon','ribbons'].includes(v))return 'cartoon';
  if(['licorice','backbone','trace','tube'].includes(v))return v;
  return 'cartoon';
}
/**
 * createStructureViewport(container, callbacks) -> shared NGL stage controller.
 * loadScene(scene,{preserveCamera,focus}={}) is asynchronous. Existing matching
 * topologies update in-place (retains molecular camera during checkpoint playback).
 * All molecular files are local blobs; no external runtime network request.
 */
export async function createStructureViewport(container,{onPick,onStatus,onCameraChange,onContextLost,background='#08131e',quality='balanced',lighting='balanced'}={}){
  if(typeof container==='string')container=document.getElementById(container)||document.querySelector(container);
  if(!container||container.nodeType!==1)throw new Error('Molecular viewport requires its container element.');
  const NGL=await getNGL().catch(e=>{onStatus?.(e.message);throw e});
  let stage,preset=qualityKey(quality),detail=GPU_PRESETS[preset],lightMode=lightingKey(lighting),depthCue=LIGHTING_PRESETS[lightMode].depthCue,labelsVisible=true,capturePending=false;
  try{
    stage=new NGL.Stage(container,{quality:detail.nglQuality,sampleLevel:0,workerDefault:false,impostor:true,...lightingParameters(lightMode,depthCue,preset,background),clipNear:0,clipFar:100,clipDist:1,clipMode:'scene',clipScale:'relative',hoverTimeout:350});
    if(!stage.viewer?.renderer||!stage.viewerControls)throw new Error('WebGL context unavailable. Enable hardware acceleration or try a WebGL-capable browser; the archived 2D viewer remains available.');
  }catch(e){
    onStatus?.(e.message);try{stage?.dispose()}catch{}
    throw e;
  }
  container.dataset.renderer=RENDERER_VERSION;
  const status=message=>onStatus?.(message);
  let protein=null,ligandComponents=[],overlayComponents=[],chosen=null,baseRep=null,surfaceRep=null,selectedRep=null,selectionLabel=null,pocketRep=null,pocketKeys=[],pocketStyle='line',cartoonOpacity=1,cartoonScale=null;
  let lastScene=null,pSig='',lSig=[],representation='cartoon',colorMode='chain',surfaceOpacity=0,overlayData=[],residueColors={},chainMap=new Map(),ssByKey=new Map(),disposed=false,requestToken=0,loadQueue=Promise.resolve(),selectedKey=null;
  let cameraListeners=new Set();
  let ignoreCameraEvents=false;
  let refreshTimer=0,samplingTimer=0,liveSamples=0;
  // Preserve high-quality stills, but keep camera drag and checkpoint playback cheap.
  // A stationary Ultra frame can use 16 jitter passes; moving views use one pass.
  function adaptSampling(){
    if(disposed)return;
    clearTimeout(samplingTimer);
    if(liveSamples!==0){liveSamples=0;stage.setParameters({sampleLevel:0});}
    if(detail.sampleLevel>0)samplingTimer=setTimeout(()=>{if(!disposed&&liveSamples!==detail.sampleLevel){liveSamples=detail.sampleLevel;stage.setParameters({sampleLevel:liveSamples});stage.viewer.requestRender()}},500);
  }
  const nativeCanvas=stage.viewer.renderer.domElement;
  const lost=e=>{clearTimeout(samplingTimer);status('WebGL context lost. Recovering with a safe renderer.');onContextLost?.(e)};
  nativeCanvas?.addEventListener('webglcontextlost',lost);
  const defaultChain=ch=>chainMap.get(ch)??chainCols[0];
  const schemeId=NGL.ColormakerRegistry.addScheme(function(){
    this.atomColor=function(a){
      const ch=a.chainname||a.chainid||'A',key=ch+':'+a.resno;
      if(colorMode==='custom'||colorMode==='residue'||colorMode==='track')return col(residueColors[key],defaultChain(ch));
      if(colorMode==='cinema')return ch===(lastScene?.chains?.[0]||'A')?0x7794bd:0x526f98;
      if(colorMode==='secondary'||colorMode==='ss')return ({H:0x65c6b1,G:0x65c6b1,I:0x65c6b1,E:0xf1ce79,B:0xf1ce79,L:0x8293b2})[ssByKey.get(key)]||0x8293b2;
      return defaultChain(ch);
    };
  },'NQO1 shared residue palette');
  const colorScheme=()=>colorMode==='element'||colorMode==='cpk'?'element':schemeId;
  const removeComp=c=>{if(c)try{stage.removeComponent(c)}catch{}};
  const removeRep=r=>{if(r)try{r.dispose()}catch{}};
  function newStyles(){
    removeRep(baseRep);removeRep(surfaceRep);removeRep(selectedRep);removeRep(selectionLabel);removeRep(pocketRep);pocketRep=null;
    baseRep=surfaceRep=selectedRep=selectionLabel=null;
    if(!protein)return;
    const name=representation==='surface'?'cartoon':representation;
    baseRep=protein.addRepresentation(name,{sele:'protein',colorScheme:colorScheme(),quality:name==='cartoon'?detail.cartoonQuality:detail.atomQuality,subdiv:detail.subdiv,radialSegments:detail.radialSegments,sphereDetail:detail.sphereDetail,disableImpostor:false,opacity:representation==='surface'?.72:name==='cartoon'?cartoonOpacity:1,radiusScale:name==='cartoon'?(cartoonScale??(colorMode==='cinema'?1.05:.86)):1,aspectRatio:colorMode==='cinema'?2.0:1.5,scale:1.0,smoothSheet:true,wireframe:false,multipleBond:'symmetric'});
    if(representation==='surface'||surfaceOpacity>0){
      surfaceRep=protein.addRepresentation('surface',{sele:'protein',colorScheme:colorScheme(),surfaceType:'sas',probeRadius:1.4,smooth:detail.surfaceSmooth,scaleFactor:detail.surfaceScale,useWorker:false,disablePicking:true,opacity:surfaceOpacity>0?surfaceOpacity:.40,opaqueBack:false,side:'double',quality:detail.nglQuality});
    }
    refreshPocket();
    if(selectedKey)highlight(selectedKey,false);
  }
  function refreshPocket(){
    removeRep(pocketRep);pocketRep=null;
    if(!protein||!pocketKeys.length||pocketStyle==='off')return;
    const sele=pocketKeys.map(k=>{const [ch,n]=k.split(':');return n+':'+ch}).join(' OR ');
    const style=pocketStyle==='licorice'?'licorice':'line';
    pocketRep=protein.addRepresentation(style,{sele,colorScheme:'element',opacity:style==='line'?.82:.88,linewidth:1.6,radiusScale:.68,quality:detail.atomQuality,radialSegments:detail.radialSegments,disableImpostor:false,multipleBond:'off'});
  }
  function setCartoonStyle({opacity=1,width=null}={}){
    cartoonOpacity=clamped(+opacity,0,1);cartoonScale=width==null?null:clamped(+width,.1,2);
    if(representation==='cartoon')baseRep?.setParameters({opacity:cartoonOpacity,radiusScale:cartoonScale??(colorMode==='cinema'?1.05:.86)});
    stage.viewer.requestRender();
  }
  function setPocketResidues(keys=[],style='line'){
    const safe=[...new Set(keys)].filter(k=>/^[A-Za-z]:-?\d+$/.test(k)).sort(),next=['line','licorice','off'].includes(style)?style:'line';
    if(next===pocketStyle&&safe.join('|')===pocketKeys.join('|'))return;
    pocketKeys=safe;pocketStyle=next;refreshPocket();stage.viewer.requestRender();
  }
  function ligandStyle(lig,i){const v=lig.displayColor||(colorMode==='cinema'?(/FAD/i.test(lig.name)?'#29c889':/NAD|DQN/i.test(lig.name)?'#f9bf54':i%2?'#24b8f7':'#ff8f32'):null);return v?{colorScheme:'uniform',colorValue:col(v)}:{colorScheme:'element'}}
  function setColorMode(mode){
    const old=colorMode;colorMode=String(mode||'chain').toLowerCase();
    if((old==='cinema')!==(colorMode==='cinema'))newStyles();
    else{baseRep?.setParameters({colorScheme:colorScheme()});surfaceRep?.setParameters({colorScheme:colorScheme()});}
    ligandComponents.forEach(({component,lig},i)=>component.eachRepresentation(r=>r.setParameters(ligandStyle(lig,i))));
    stage.viewer.requestRender();
  }
  function highlight(key,fly=true){
    selectedKey=key||null;
    removeRep(selectedRep);removeRep(selectionLabel);selectedRep=selectionLabel=null;
    if(!protein||!key)return false;
    const [chain,rn]=String(key).split(':');
    if(chain?.length!==1||!/^[-]?\d+$/.test(rn||''))return false;
    const list=(lastScene?.atoms||[]).filter(a=>String(a[4])===chain&&Number(a[5])===Number(rn));
    if(!list.length)return false;
    const sele=rn+':'+chain;
    selectedRep=protein.addRepresentation('ball+stick',{sele,colorScheme:'element',radiusScale:1.55,aspectRatio:1.65,quality:detail.atomQuality,sphereDetail:detail.sphereDetail,radialSegments:detail.radialSegments,disableImpostor:false,multipleBond:'symmetric'});
    // One true NGL atom-anchored label only; canonical chain and residue identity,
    // exported by the native molecular PNG renderer (unlike floating HTML).
    if(labelsVisible)selectionLabel=protein.addRepresentation('label',{sele:sele+' and .CA',labelType:'format',labelFormat:'%(chainname)s:%(resno)d %(resname)s',colorScheme:'uniform',labelGrouping:'residue',showBorder:true,borderWidth:.17,showBackground:true,backgroundOpacity:.86,backgroundMargin:.45,fontWeight:'bold',fontFamily:'sans-serif',fixedSize:true,scale:1.17,zOffset:1.0,...labelTheme()});
    if(fly){const ca=list.find(a=>a[7]==='CA');focus(ca?xyz(ca):moleculeCenter(list),11);}
    stage.viewer.requestRender();
    return true;
  }
  function focus(center,radius=14){
    if(center&&typeof center==='object'&&!Array.isArray(center)&&!ArrayBuffer.isView(center)){
      radius=center.radius??radius;center=center.center??center.position??center.point;
    }
    if(!finite3(center))return false;
    // Approximate radius-derived camera distance, consistent across viewers.
    const target=xyz(center),fov=(stage.parameters.cameraFov||35)*Math.PI/180;
    const aspect=Math.max(.5,(stage.viewer.width||1)/(stage.viewer.height||1));
    const distance=Math.max(3,(Math.max(1,+radius||14)/Math.sin(fov/2))*Math.max(1,1/aspect));
    stage.viewerControls.center(target);
    stage.viewerControls.distance(distance);
    return true;
  }
  function facePocket(center,proteinCenter,radius=12){
    if(!finite3(center)||!finite3(proteinCenter))return false;
    focus(center,radius);
    let orientation=getCamera();if(!orientation)return false;
    const unit=v=>{let n=Math.hypot(...v);return n>1e-8?v.map(x=>x/n):[0,0,1]},cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
    const z=unit(center.map((x,i)=>x-proteinCenter[i])), y0=Math.abs(z[1])>.95?[1,0,0]:[0,1,0],x=unit(cross(y0,z)),y=unit(cross(z,x));
    // NGL orientation is camera-scale rotation with translation; preserve center and distance.
    const scale=Math.hypot(orientation[0],orientation[1],orientation[2])||1;
    const next=[x[0]*scale,y[0]*scale,z[0]*scale,0,x[1]*scale,y[1]*scale,z[1]*scale,0,x[2]*scale,y[2]*scale,z[2]*scale,0,...orientation.slice(12,16)];
    if(setCamera(next)){focus(center,radius);return true}return false;
  }
  function getCamera(){
    if(disposed)return null;
    // NGL changes quaternion before updating its matrix on the next draw.
    stage.viewer.rotationGroup?.updateMatrix?.();
    return Array.from(stage.viewerControls.getOrientation().elements);
  }
  function setCamera(state){
    const a=state?.orientation??state?.elements??state;
    if(disposed||!a||a.length!==16||!Array.from(a).every(Number.isFinite))return false;
    ignoreCameraEvents=true;
    try{stage.viewerControls.orient(Array.from(a),true);}finally{ignoreCameraEvents=false}
    return true;
  }
  function cameraChanged(){
    if(disposed)return;adaptSampling();if(ignoreCameraEvents)return;
    const a=getCamera();
    onCameraChange?.(a);
    for(const fn of cameraListeners)fn(a.slice());
  }
  stage.viewerControls.signals.changed.add(cameraChanged);
  stage.signals.clicked.add(picking=>{
    if(!picking)return;
    const a=picking.atom||picking.closestBondAtom;
    if(a){
      const comp=ligandComponents.find(x=>x.component===picking.component);
      const ch=a.chainname||a.chainid||'A',n=a.resno;
      const point=[a.x,a.y,a.z];
      if(comp){const j=a.index;onPick?.({kind:'ligand',key:comp.lig.name+':'+(j+1),ligand:comp.lig.name,index:j,atomName:a.atomname,element:a.element,position:point});}
      else {onPick?.({kind:'protein',key:ch+':'+n,chain:ch,residue:n,resn:n,resName:a.resname,atomName:a.atomname,position:point});}
    }
  });
  function setOverlay(overlays=[]){
    overlayData=overlays||[];
    for(const c of overlayComponents)removeComp(c);
    overlayComponents=[];
    const groups=new Map();
    const items=Array.isArray(overlayData)?overlayData:[overlayData];
    for(const o0 of items){
      if(!o0)continue;
      // Common agent overlay shapes use vertices/faces; accept packed arrays too.
      const o=o0.mesh&&typeof o0.mesh==='object'?{...o0,...o0.mesh,kind:'mesh'}:o0;
      let kind=o.kind||o.type;
      if(!kind&&o.vertices&&o.faces)kind='mesh';
      const opacity=clamped(Number.isFinite(+o.opacity)?+o.opacity:1,0,1);
      const key=opacity.toFixed(2);
      if(opacity<=0)continue;
      if(!groups.has(key))groups.set(key,{shape:new NGL.Shape('Research overlay · '+key,{disableImpostor:true,radialSegments:detail.radialSegments,sphereDetail:detail.sphereDetail}),opacity,count:0});
      const group=groups.get(key),sh=group.shape,c=rgb(o.color||'#f8d683'),label=String(o.label||o.name||'');
      try{
        if(kind==='mesh'){
          const v=o.vertices??o.positions??o.position,f=o.faces??o.indices??o.index;
          if(!v?.length||!f?.length)continue;
          const vp=(Array.isArray(v)&&Array.isArray(v[0]))?Float32Array.from(v.flat()):Float32Array.from(v);
          let fp=(Array.isArray(f)&&Array.isArray(f[0]))?Uint32Array.from(f.flat()):Uint32Array.from(f);
          if(vp.length%3||fp.length%3||[...fp].some(i=>i>=vp.length/3))continue;
          const colors=new Float32Array(vp.length);
          for(let j=0;j<colors.length;j+=3){colors[j]=c[0];colors[j+1]=c[1];colors[j+2]=c[2]}
          const normals=o.normals?Float32Array.from(Array.isArray(o.normals[0])?o.normals.flat():o.normals):undefined;
          sh.addMesh(vp,colors,fp,normals,label);group.count++;
        }else if(kind==='sphere'){
          const p=o.center||o.position||o.point||o.xyz;
          if(!finite3(p))continue;
          sh.addSphere(xyz(p),c,Math.max(.02,+o.radius||.35),label);group.count++;
          if(o.showLabel===true&&label)sh.addText(xyz(p),c,.57,label);
        }else if(['line','arrow','cylinder','segment','vector','distance'].includes(kind)){
          const a=o.from||o.start||o.a||o.position1,b=o.to||o.end||o.b||o.position2;
          if(!finite3(a)||!finite3(b)||xyz(a).every((x,i)=>x===+b[i]))continue;
          const rad=Math.max(.018,+o.radius||+o.width||.09);
          if(kind==='arrow'||kind==='vector')sh.addArrow(xyz(a),xyz(b),c,rad,label);
          else sh.addCylinder(xyz(a),xyz(b),c,rad,label);
          if(o.showLabel===true&&label)sh.addText(xyz(a).map((x,i)=>(x+(+b[i]))/2),c,.6,label);
          group.count++;
        }else if(kind==='text'||kind==='label'){
          const a=o.position||o.center||o.point;
          if(finite3(a)&&label){sh.addText(xyz(a),c,+o.size||.7,label);group.count++}
        }else if(kind==='polyline'||kind==='path'){
          const ps=o.points||o.vertices;
          if(Array.isArray(ps))for(let i=1;i<ps.length;i++)if(finite3(ps[i-1])&&finite3(ps[i])){
            sh.addCylinder(xyz(ps[i-1]),xyz(ps[i]),c,Math.max(.02,+o.radius||.09),label);group.count++;
          }
        }
      }catch(e){console.warn('Skipped malformed local NGL overlay',kind,e);}
    }
    for(const {shape,opacity,count} of groups.values())if(count){
      const c=stage.addComponentFromObject(shape);
      c.addRepresentation('buffer',{opacity,side:'double',disablePicking:true});
      overlayComponents.push(c);
    }
    stage.viewer.requestRender();
  }
  async function loadProtein(scene){
    const signature=proteinSig(scene);
    if(protein&&signature===pSig&&protein.structure.atomCount===scene.atoms.length){
      protein.structure.updatePosition(positions(scene.atoms),true);return;
    }
    removeComp(protein);protein=null;selectedRep=selectionLabel=baseRep=surfaceRep=pocketRep=null;
    if(!scene.atoms?.length){pSig='';return}
    protein=await stage.loadFile(new Blob([encodeProteinPdb(scene)],{type:'text/plain'}),{ext:'pdb',defaultRepresentation:false,firstModelOnly:true});
    if(disposed){removeComp(protein);protein=null;return}
    pSig=signature;
    newStyles();
  }
  async function loadLigands(ligs){
    const signatures=ligs.map(ligandSig);
    if(signatures.length===lSig.length&&signatures.every((v,i)=>v===lSig[i])&&ligandComponents.every((x,i)=>x.component.structure.atomCount===ligs[i].atoms.length)){
      ligandComponents.forEach((x,i)=>{x.lig=ligs[i];x.component.structure.updatePosition(positions(ligs[i].atoms),true)});
      return;
    }
    for(const obj of ligandComponents)removeComp(obj.component);
    ligandComponents=[];
    for(const lig of ligs){
      if(!lig?.atoms?.length)continue;
      const c=await stage.loadFile(new Blob([encodeLigandPdb(lig)],{type:'text/plain'}),{ext:'pdb',defaultRepresentation:false,inferBonds:lig.bonds?.length?'none':'all',firstModelOnly:true});
      if(disposed){removeComp(c);return}
      c.addRepresentation('ball+stick',{...ligandStyle(lig,ligandComponents.length),radiusScale:lig.displayRadius||1.5,aspectRatio:1.8,quality:detail.atomQuality,sphereDetail:detail.sphereDetail,radialSegments:detail.radialSegments,disableImpostor:false,multipleBond:lig.displaySingleBonds||lig.displayColor||lig.atoms.some(a=>a.length<5)?'off':'symmetric',opacity:1.0});
      ligandComponents.push({component:c,lig});
    }
    lSig=signatures;
  }
  async function actuallyLoad(scene,opts={},version){
    if(disposed||version!==requestToken)return false;
    adaptSampling();
    if(!scene||!Array.isArray(scene.atoms))throw new Error('Invalid molecular scene.');
    const before=lastScene?getCamera():null;
    const oldColors=residueColors;
    residueColors=scene.residueColors||{};
    const chains=(Array.isArray(scene.chains)?scene.chains:[]).filter(c=>typeof c==='string');
    for(const x of scene.atoms||[])if(!chains.includes(x[4]))chains.push(x[4]);
    chainMap=new Map(chains.map((c,i)=>[c,chainCols[i%chainCols.length]]));
    ssByKey=new Map(metadataResidues(scene).map(r=>[r.chain+':'+r.n,r.ss]));
    lastScene=scene;
    status('Loading local NGL molecular coordinates…');
    await loadProtein(scene);
    await loadLigands((scene.ligands||[]).filter(l=>l?.atoms?.length));
    if(disposed||version!==requestToken)return false;
    if(oldColors!==residueColors) setColorMode(colorMode);
    setOverlay(scene.overlays||[]);
    if(before&&opts.preserveCamera!==false)setCamera(before);
    else reset();
    if(selectedKey)highlight(selectedKey,false);
    if(opts.focus)focus(opts.focus.center??opts.focus,opts.focus.radius);
    status(RENDERER_VERSION+' WebGL · '+preset+' · '+scene.atoms.length.toLocaleString()+' protein atoms · '+(scene.ligands||[]).filter(l=>l?.atoms?.length).length+' molecular ligands');
    stage.viewer.requestRender();
    return true;
  }
  function loadScene(scene,options={}){
    const version=++requestToken;
    const p=loadQueue.catch(()=>{}).then(()=>actuallyLoad(scene,options,version));
    loadQueue=p.catch(e=>{status('Molecular scene error: '+e.message);throw e});
    // Ensure error is still delivered to caller, avoid a second floating rejection.
    loadQueue.catch(()=>{});
    return p;
  }
  function updateCoordinates(scene,{colors=false}={}){
    if(disposed||!lastScene||!scene?.atoms||proteinSig(scene)!==pSig)return false;
    const ligs=(scene.ligands||[]).filter(l=>l?.atoms?.length),signatures=ligs.map(ligandSig);
    if(signatures.length!==lSig.length||!signatures.every((x,i)=>x===lSig[i]))return false;
    if(protein&&protein.structure.atomCount===scene.atoms.length)protein.structure.updatePosition(positions(scene.atoms),true);
    else if(scene.atoms.length)return false;
    ligandComponents.forEach((x,i)=>{x.lig=ligs[i];x.component.structure.updatePosition(positions(ligs[i].atoms),true)});
    const hadOverlay=(lastScene?.overlays||[]).length;lastScene=scene;adaptSampling();if((scene.overlays||[]).length||hadOverlay)setOverlay(scene.overlays||[]);
    if(colors&&scene.residueColors){residueColors=scene.residueColors;setColorMode(colorMode)}
    stage.viewer.requestRender();return true;
  }
  function reset(){
    if(!lastScene)return;
    if(protein)protein.autoView(0);
    else stage.autoView(0);
    stage.viewer.requestRender();
  }
  function setClip(value){
    const front=value&&typeof value==='object'?value.near??value.front??0:value;
    const back=value&&typeof value==='object'?value.far??value.back??100:100;
    const f=clamped(Number(front)||0,0,99.5);
    stage.setParameters({clipMode:'scene',clipScale:'relative',clipNear:f,clipFar:clamped(Number(back)||100,f+.5,100)});
  }
  function labelTheme(){
    return lightMode==='scientific'?{colorValue:0x203449,borderColor:0xffffff,backgroundColor:0xffffff}:{colorValue:0xffeb9f,borderColor:0x09101d,backgroundColor:0x09101d};
  }
  function setLighting(value){
    if(disposed)return lightMode;
    const next=lightingKey(value?.preset??value?.name??value);
    const oldFov=stage.parameters.cameraFov||35,orientation=getCamera();
    // User-provided depthCue flag overrides the preset default.
    lightMode=next;depthCue=typeof value?.depthCue==='boolean'?value.depthCue:LIGHTING_PRESETS[next].depthCue;
    const p=lightingParameters(lightMode,depthCue,preset,background);
    stage.setParameters(p);
    // Preserve approximate framing across focal-length changes using NGL's camera orientation scale.
    if(orientation){
      const ratio=Math.tan(oldFov*Math.PI/360)/Math.tan(p.cameraFov*Math.PI/360);
      for(const i of [0,1,2,4,5,6,8,9,10])orientation[i]*=ratio;
      setCamera(orientation);
    }
    selectionLabel?.setParameters(labelTheme());
    status(RENDERER_VERSION+' WebGL · '+preset+' · '+LIGHTING_PRESETS[lightMode].legend+(depthCue?' · depth cue on':' · depth cue off'));
    stage.viewer.requestRender();return lightMode;
  }
  function setDepthCue(enabled){
    depthCue=Boolean(enabled);
    const p=lightingParameters(lightMode,depthCue,preset,background);
    stage.setParameters({fogNear:p.fogNear,fogFar:p.fogFar});
    return depthCue;
  }
  function setLabels(enabled){labelsVisible=Boolean(enabled);if(selectedKey)highlight(selectedKey,false);return labelsVisible;}
  function setQuality(name){
    const next=qualityKey(name);
    if(disposed||next===preset)return preset;
    preset=next;detail=GPU_PRESETS[next];
    const orientation=getCamera();
    liveSamples=0;stage.setParameters({quality:detail.nglQuality,sampleLevel:0,impostor:true,...lightingParameters(lightMode,depthCue,preset,background)});
    newStyles();
    // Existing cofactor/candidate components retain coordinates; change visual detail only.
    for(const {component} of ligandComponents)component.eachRepresentation(r=>{if(r.getType()==='ball+stick')r.setParameters({quality:detail.atomQuality,sphereDetail:detail.sphereDetail,radialSegments:detail.radialSegments,disableImpostor:false})});
    setOverlay(overlayData);if(orientation)setCamera(orientation);adaptSampling();
    status(RENDERER_VERSION+' WebGL · '+preset+' · responsive motion / up to '+(2**detail.sampleLevel)+' still sampling passes · native DPI');
    stage.viewer.requestRender();return preset;
  }
  async function captureImage(options={}){
    if(disposed)throw Error('Viewport no longer available.');
    if(capturePending)throw Error('An image is already rendering.');
    // NGL uses its genuine tiled PNG export. Keep dimensions conservative enough
    // for browser Canvas allocation; never change live DPR/picking correspondence.
    const requested=Math.floor(+options.factor|| (preset==='ultra'?3:2));
    const native=stage.viewer.renderer.domElement;
    const width=native.width||stage.viewer.width||1,height=native.height||stage.viewer.height||1;
    const maxFactor=Math.max(1,Math.min(4,Math.floor(8192/Math.max(width,height)),Math.floor(Math.sqrt(28_000_000/(width*height)))));
    const factor=clamped(requested,1,maxFactor);
    capturePending=true;status('Exporting actual molecular PNG · '+factor+'× native viewport (tiled renderer)…');
    try{
      const blob=await stage.makeImage({factor,antialias:options.antialias!==false,transparent:options.transparent===true,trim:options.trim===true,onProgress:options.onProgress});
      status(RENDERER_VERSION+' WebGL · '+preset+' · PNG export complete ('+factor+'× native scale)');
      return blob;
    }finally{capturePending=false}
  }
  function setSurface(value=.4){
    const next=value===false||value===null?0:value===true?.4:value&&typeof value==='object'?clamped(+value.opacity||0,0,1):clamped(+value||0,0,1);
    if(next===surfaceOpacity)return;surfaceOpacity=next;newStyles();
  }
  const resize=()=>{if(!disposed&&container.clientWidth>0&&container.clientHeight>0)stage.handleResize()};
  const ro=typeof ResizeObserver!=='undefined'?new ResizeObserver(()=>{clearTimeout(refreshTimer);refreshTimer=setTimeout(resize,40)}):null;
  ro?.observe(container);
  status(RENDERER_VERSION+' WebGL ready · '+preset);
  return {
    engine:RENDERER_VERSION,stage,qualityAvailable:true,setQuality,getQuality:()=>preset,captureImage,setLighting,getLighting:()=>lightMode,setDepthCue,getDepthCue:()=>depthCue,setLabels,
    loadScene,updateCoordinates,
    setRepresentation(name){const next=normalizeRepresentation(name);if(next===representation)return;representation=next;newStyles();adaptSampling();stage.viewer.requestRender()},
    setColorMode,
    setResidueColors(map){residueColors=map||{};setColorMode('custom')},
    setSurface,setOverlay,setPocketResidues,setCartoonStyle,
    selectResidue(key,options={}){return highlight(key,options===false?false:options.focus!==false)},
    setFocusResidue(key){return highlight(key,true)},
    focus,facePocket,reset,setClip,getCamera,setCamera,
    subscribeCamera(fn){cameraListeners.add(fn);return ()=>cameraListeners.delete(fn)},
    resize,
    dispose(){disposed=true;requestToken++;clearTimeout(refreshTimer);clearTimeout(samplingTimer);nativeCanvas?.removeEventListener('webglcontextlost',lost);ro?.disconnect();cameraListeners.clear();NGL.ColormakerRegistry.removeScheme(schemeId);stage.dispose();delete container.dataset.renderer}
  };
}
