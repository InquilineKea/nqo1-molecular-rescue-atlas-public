import {withNativeSolvent} from './native-solvent17.mjs';
import {mountMultiscale17} from './multiscale17.mjs';
import {createStructureViewport,encodeProteinPdb} from './workbench-renderer.mjs';
import {createSoftwareViewport} from './workbench-software.mjs';
import {probeGPU} from './workbench-gpu.mjs';
import {makeResidueTracks} from './workbench-tracks.mjs';
import {makeCavityControls} from './workbench-cavities.mjs';
import {makeComparisonControls,covalentDisplayBonds,checkpointScene} from './workbench-comparison.mjs';
import {makeAtomisticControls} from './workbench-atomistic.mjs';
import {makeEmpiricalMotionControls} from './workbench-empirical.mjs';
import {makeCatalyticControls} from './workbench-catalytic.mjs';
import {makeBiologicalContext} from './workbench-context.mjs';

const $=id=>document.getElementById(id), esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c])), fmt=(v,n=2)=>Number.isFinite(v)?v.toFixed(n):'—';
const dist=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
const centerOf=atoms=>atoms.length?atoms.reduce((s,p)=>[s[0]+p[0]/atoms.length,s[1]+p[1]/atoms.length,s[2]+p[2]/atoms.length],[0,0,0]):null;
const jsonCache=new Map(), binCache=new Map();
function data(name){if(!jsonCache.has(name))jsonCache.set(name,fetch('data/'+name+'.json').then(r=>{if(!r.ok)throw Error('Missing '+name);return r.json()}));return jsonCache.get(name)}
function binary(name){if(!binCache.has(name))binCache.set(name,fetch('data/'+name).then(r=>{if(!r.ok)throw Error('Missing '+name);return r.arrayBuffer()}).then(b=>new Float32Array(b)));return binCache.get(name)}
export function transformXYZ(p,R,t){return [0,1,2].map(j=>p[0]*R[0][j]+p[1]*R[1][j]+p[2]*R[2][j]+t[j])}
function residueKey(a){return a[4]+':'+a[5]}
export function nearestResidueContacts(atoms,pose,cut=4.5){let by=new Map();for(let a of atoms)for(let i=0;i<pose.length;i++){let b=pose[i],d=dist(a,b);if(d>cut)continue;let k=residueKey(a),q=by.get(k);if(!q||d<q.d)by.set(k,{k,d,a,b,atom:i})}return [...by.values()].sort((a,b)=>a.d-b.d)}
export async function loadWorkbenchCheckpoint(group,frame){
 const [trajectory,pockets]=await Promise.all([data('trajectory'),data('pocket-dynamics')]);
 const g=trajectory.coordinateSets.find(x=>x.key===group),pg=pockets.groups.find(x=>x.key===group);if(!g||!pg||!pg.frames[frame])throw Error('Unavailable checkpoint '+group+'/'+frame);
 const arr=await binary(g.coordinates);const scene=checkpointScene(g,pg,arr,frame);return {...scene,id:'checkpoint:'+group+':'+frame,time:scene.time_ps};
}
export function makeStructureWorkbench({leads,openPage}){
 let active=false,preferSoftware=false,gpuFailure='',lastGpuReport=null,setupPromise,aaIndex,trajectory,pockets,reference,ensemble,tracks,controllers={},mode='structure',selected='A:187',modelId='archive',leadKey=leads.find(l=>l.id==='RA608')?.key||'',secondKey='',lastByMode={},views=[],sceneModels=[],renderTag=0,queue=Promise.resolve(),syncTimer,lastCameras=[],cameraGuard=false,trackColors=null,posePlacement='global',lastCenter=null,lastRadius=12,measureMode=false,measurement=null,activeView=0;
 const leadMap=new Map(leads.map(x=>[x.key,x])),panelIds={structure:'wbStructurePanel',cavities:'wbCavityPanel',comparison:'wbComparePanel',empirical:'wbEmpiricalPanel',atomistic:'wbAtomisticPanel',multiscale:'wbMultiscalePanel',native:'wbNativePanel',catalytic:'wbCatalyticPanel',context:'wbContextPanel'};
 function status(s){$('wbEngine').textContent=/software/i.test(s||'')?'Software preview · WebGL disabled':s||'NGL molecular renderer'}
 function error(e){$('wbError').hidden=false;$('wbError').innerHTML='<b>3D renderer unavailable.</b> '+esc(e?.message||e)+'<p>Try a WebGL-enabled browser or open the existing coordinate explorer, which remains available.</p><button id="wbLegacy">Open coordinate explorer</button>';$('wbLegacy').onclick=()=>openPage('explore');status('WebGL unavailable');}
 async function setup(){
  [aaIndex,trajectory,pockets,reference,ensemble]=await Promise.all([data('aa-index'),data('trajectory'),data('pocket-dynamics'),data('structure-archive'),data('ensemble-audit')]);
  $('wbModel').innerHTML=aaIndex.models.map(m=>'<option value="'+esc(m.id)+'">'+esc(m.title)+'</option>').join('')+pockets.groups.map(g=>'<optgroup label="'+esc(g.label+' · actual MD checkpoints')+'">'+g.frames.map((f,i)=>'<option value="checkpoint:'+g.key+':'+i+'">'+esc(f.time_ps+' ps')+'</option>').join('')+'</optgroup>').join('');
  $('wbLead').innerHTML='<option value="">None</option>'+leads.filter(l=>l.pose).map(l=>'<option value="'+esc(l.key)+'">'+esc(l.id+' · '+l.pose.site)+'</option>').join('');$('wbLead').value=leadKey;
  tracks=makeResidueTracks($('wbResidueTracks'),{onSelect:key=>selectResidue(key,true),onColor:(map,name)=>{if(map&&Object.keys(map).length){trackColors=map;views.forEach(v=>{v.setResidueColors?.(map);v.setColorMode('custom')});$('wbColor').value='custom';if([...$('wbTrackColor').options].some(o=>o.value===name))$('wbTrackColor').value=name}}});
  await tracks.init();
  $('wbTrackColor').innerHTML='<option value="">No custom track</option>'+[['ss','Secondary structure'],['fad','FAD contact distance'],['rmsf','Recovered trajectory RMSF'],['mechanics','Mechanical response'],['pocket','Pocket membership'],['ifc','Dimer interface'],['sasa','Solvent-accessible area'],['land','Functional landmarks']].map(([v,l])=>'<option value="'+v+'">'+l+'</option>').join('');
  controllers.cavities=makeCavityControls($('wbCavityPanel'),{onSelect:async payload=>{lastByMode.cavities=payload;if(active&&mode==='cavities')try{await cavityScene(payload)}catch(e){error(e)}}});
  controllers.comparison=makeComparisonControls($('wbComparePanel'),{onSelect:payload=>{lastByMode.comparison=payload;if(active&&mode==='comparison')return compareScene(payload)}});
  controllers.atomistic=makeAtomisticControls($('wbAtomisticPanel'),{onSelect:payload=>{lastByMode.atomistic=payload;if(active&&mode==='atomistic')return atomisticScene(payload)},onFrame:(scene,metrics)=>{if(active&&mode==='atomistic')return atomisticFrame(scene,metrics)}});
  controllers.multiscale=mountMultiscale17($('wbMultiscalePanel'),{onSelect:payload=>{lastByMode.multiscale=payload;if(active&&mode==='multiscale')return multiscaleScene(payload)},onFrame:(scene,metrics)=>{if(active&&mode==='multiscale')return multiscaleFrame(scene,metrics)}});
  controllers.empirical=makeEmpiricalMotionControls($('wbEmpiricalPanel'),{onSelect:payload=>{lastByMode.empirical=payload;if(active&&mode==='empirical')return empiricalScene(payload)}});
  controllers.catalytic=makeCatalyticControls($('wbCatalyticPanel'),{onSelect:payload=>{lastByMode.catalytic=payload;if(active&&mode==='catalytic')return catScene(payload)}});
  controllers.context=makeBiologicalContext($('wbContextPanel'),{onSelectResidue:key=>selectResidue(key,true),openPage});
  document.querySelectorAll('[data-wb-mode]').forEach(b=>b.onclick=()=>chooseMode(b.dataset.wbMode).catch(error));
  $('wbModel').onchange=()=>{modelId=$('wbModel').value;structureScene().catch(error)};
  $('wbLead').onchange=()=>{leadKey=$('wbLead').value;secondKey='';structureScene().catch(error)};
  for(let id of ['wbPharm','wbContacts','wbFad'])$(id).onchange=()=>structureScene().catch(error);
  $('wbRep').onchange=()=>views.forEach(v=>v.setRepresentation($('wbRep').value));
  $('wbQuality').onchange=()=>{if(preferSoftware||lastGpuReport?.best?.software){updateGpuUI();return}try{views.forEach(v=>v.setQuality?.($('wbQuality').value));qualityNote()}catch(e){gpuFailure=e.message;recoverSoftware(e.message)}};
  $('wbNativeSolvent').onchange=()=>nativeScene().catch(error);
  $('wbGpuTest').onclick=()=>{lastGpuReport=probeGPU();updateGpuUI();renderGpuReport(lastGpuReport)};
  $('wbGpuRetry').onclick=()=>retryGPU();
  $('wbGpuSoftware').onclick=()=>recoverSoftware('Software preview selected by user.');
  $('wbGpuCopy').onclick=async()=>{let text=JSON.stringify({renderer:preferSoftware?'software preview':'NGL',failure:gpuFailure,report:lastGpuReport},null,2);try{await navigator.clipboard.writeText(text);$('wbGpuCopy').textContent='Copied local report'}catch{$('wbGpuResult').insertAdjacentHTML('beforeend','<pre>'+esc(text)+'</pre>')}};

  $('wbCapture').onclick=async()=>{try{let v=views[0];if(!v?.captureImage)throw Error('Image capture unavailable for this renderer');let profile=$('wbQuality').value,factor=preferSoftware?1:profile==='ultra'?4:profile==='high'?2:1;let b=await v.captureImage({factor});if(!b)throw Error('No image returned');let url=URL.createObjectURL(b),a=document.createElement('a');a.href=url;a.download='NQO1-'+(sceneModels[0]?.id||'structure')+'-'+profile+'.png';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);$('wbQualityNote').textContent='Snapshot exported. Output dimensions are bounded by the renderer’s safe image size.'}catch(e){$('wbQualityNote').textContent='Capture unavailable: '+e.message}};
  $('wbSurface').onchange=()=>views.forEach(v=>v.setSurface?.($('wbSurface').checked?+$('wbSurfaceOpacity').value/100:false));$('wbSurfaceOpacity').oninput=()=>{$('wbSurfaceVal').textContent=$('wbSurfaceOpacity').value+'%';if($('wbSurface').checked)views.forEach(v=>v.setSurface?.(+$('wbSurfaceOpacity').value/100))};
  $('wbColor').onchange=()=>views.forEach(v=>v.setColorMode($('wbColor').value));
  $('wbCinema').onclick=()=>{$('wbColor').value='cinema';trackColors=null;$('wbRep').value='cartoon';$('wbLighting').value='cinematic';$('wbSurface').checked=true;$('wbSurfaceOpacity').value='19';$('wbSurfaceVal').textContent='19%';$('wbDepthCue').checked=true;views.forEach(v=>{v.setRepresentation('cartoon');v.setColorMode('cinema');v.setLighting?.({preset:'cinematic',depthCue:true});v.setSurface?.(.19)});let pose=sceneModels[0]?.scene?.ligands?.find(l=>!/FAD|NAD|DQN/i.test(l.name));if(pose){let center=centerOf(pose.atoms);views[0]?.facePocket?.(center,centerOf(sceneModels[0].scene.atoms),11);syncFrom(0)}};
  $('wbClip').oninput=()=>{$('wbClipVal').textContent=$('wbClip').value+'%';views.forEach(v=>v.setClip(+$('wbClip').value))};
  $('wbReset').onclick=()=>{views[0]?.reset();syncFrom(0)};
  $('wbFocus').onclick=()=>{if(selected)selectResidue(selected,true);else if(lastCenter)focus(lastCenter,lastRadius)};
  $('wbTrackColor').onchange=()=>{let name=$('wbTrackColor').value;if(!name){trackColors=null;views.forEach(v=>v.setColorMode('chain'));$('wbColor').value='chain';return}let map=tracks.colors?.(name);if(map&&Object.keys(map).length){trackColors=map;views.forEach(v=>{v.setResidueColors?.(map);v.setColorMode('custom')});$('wbColor').value='custom'}else{$('wbStructureInfo').insertAdjacentHTML('beforeend','<p class="source">This track has no supported 3D color values in the current state.</p>')}};
  document.querySelectorAll('[data-wb-res]').forEach(b=>b.onclick=()=>selectResidue(b.dataset.wbRes,true));
  document.querySelectorAll('[data-wb-region]').forEach(b=>b.onclick=()=>{let reg=aaIndex.regions.find(r=>r.id===b.dataset.wbRegion);if(!reg)return;let a=sceneModels[0]?.scene?.atoms||[],keys=new Set(reg.keys),p=centerOf(a.filter(x=>keys.has(residueKey(x))));if(p){selected=null;focus(p,15);$('wbSelection').textContent=reg.short||reg.name;$('wbResidueReadout').innerHTML='<h3>'+esc(reg.name)+'</h3><p>'+esc(reg.note||'Archived region definition.')+'</p>'}});
  document.querySelectorAll('[data-wb-fad]').forEach(b=>b.onclick=()=>{let l=(sceneModels[0]?.scene?.ligands||[]).filter(x=>/FAD/i.test(x.name))[+b.dataset.wbFad-1];if(l){selected=null;focus(centerOf(l.atoms),10);$('wbSelection').textContent=l.name;$('wbResidueReadout').innerHTML='<h3>'+esc(l.name)+'</h3><p>Actual cofactor coordinates in this displayed structure.</p>'}});
  document.querySelectorAll('[data-wb-link]').forEach(b=>b.onclick=()=>openPage(b.dataset.wbLink,b.dataset.wbLink==='allostery'?selected||leadKey:leadKey||null));
  $('wbLighting').onchange=()=>views.forEach(v=>v.setLighting?.({preset:$('wbLighting').value,depthCue:$('wbDepthCue').checked}));$('wbDepthCue').onchange=()=>views.forEach(v=>v.setDepthCue?.($('wbDepthCue').checked));
  $('wbLabels').onchange=()=>{views.forEach(v=>v.setLabels?.($('wbLabels').checked));decorateAll()};
  $('wbMeasure').onclick=()=>{measureMode=!measureMode;measurement=null;$('wbMeasure').textContent=measureMode?'Ruler active · pick two atoms':'Measure two atoms';$('wbMeasure').setAttribute('aria-pressed',String(measureMode));$('wbMeasureResult').textContent=measureMode?'Choose two atoms in the same panel.':'Pick two atoms in the same scene.';decorateAll()};
  $('wbClearMeasure').onclick=()=>{measurement=null;measureMode=false;$('wbMeasure').textContent='Measure two atoms';$('wbMeasure').setAttribute('aria-pressed','false');$('wbMeasureResult').textContent='Ruler cleared.';decorateAll()};
  $('wbFreeze').onclick=()=>{controllers[mode]?.stop?.();$('wbBookmarkStatus').textContent='Playback frozen at the currently rendered state.'};
  $('wbSceneSave').onclick=()=>saveFile(JSON.stringify({schema:'NQO1 scene snapshot 1',note:'Exact displayed coordinate arrays and source metadata; interpolated scenes explicitly marked. No predicted clinical efficacy.',mode,selected,leadKey,modelId,quality:$('wbQuality').value,cameras:views.map(v=>v.getCamera?.()),models:sceneModels},null,2),'nqo1-'+mode+'-scene.json','application/json');
  $('wbProteinPdb').onclick=()=>{let scene=sceneModels[activeView]?.scene||sceneModels[0]?.scene;if(!scene?.atoms?.length){$('wbBookmarkStatus').textContent='No protein coordinates in this scene; use scene JSON.';return}saveFile(encodeProteinPdb(scene),'nqo1-'+(scene.id||mode)+'-protein.pdb','chemical/x-pdb')};
  document.querySelectorAll('[data-wb-story]').forEach(b=>b.onclick=()=>story(b.dataset.wbStory).catch(error));
  $('wbBookmarkSave').onclick=()=>saveBookmark();$('wbBookmarkRestore').onclick=()=>restoreBookmark().catch(error);$('wbBookmarkRemove').onclick=()=>removeBookmark();refreshBookmarks();
  status('Molecular renderer initializing');
 }
 async function getModel(id){
   if(id.startsWith('checkpoint:')){let [,g,f]=id.split(':');return loadWorkbenchCheckpoint(g,+f)}
   let m=await data('aa-'+id);
   return {id,title:m.title,atoms:m.atoms,ligands:m.ligands.map((l,i)=>({...l,bonds:l.bonds||((id==='archive'&&reference.ligands[i]?.atoms.length===l.atoms.length)?reference.ligands[i].bonds:covalentDisplayBonds(l.atoms))})),chains:['A','B'],residues:m.residues,source:m.source,note:m.note};
 }
 function overlayPose(model,l){
  if(!l?.pose)return null;
  let p=l.pose;
  if(model.group&&posePlacement==='local'){let r=ensemble.leads.find(x=>x.key===l.key)?.groups?.[model.group]?.[model.frame];if(r)p={...p,atoms:p.atoms.map(a=>[...transformXYZ(a,r.R,r.t),a[3]])}}
  return {name:l.id,atoms:p.atoms,bonds:p.bonds||[]};
 }
 function qualityNote(){
  $('wbQualityNote').textContent=preferSoftware?'GPU-only profiles disabled: software preview is using exact coordinates. Retry WebGL after opening in a graphics-accelerated browser.':$('wbQuality').value==='ultra'?'Ultra: detailed meshes, up to 16 still sampling passes, responsive motion and bounded 4× tiled capture.':$('wbQuality').value==='high'?'High: detailed geometry, four stationary sampling passes and 2× tiled capture.':'Balanced: responsive molecular inspection.';
 }
 function updateGpuUI(){
   const blocked=preferSoftware||lastGpuReport?.best?.software===true;for(const o of [...$('wbQuality').options])o.disabled=blocked&&o.value!=='balanced';
   if(blocked)$('wbQuality').value='balanced';
   $('wbEngine').closest('.wbBadge').classList.toggle('wbFallback',preferSoftware);
   qualityNote();if(!preferSoftware&&lastGpuReport?.best?.software)$('wbQualityNote').textContent='Browser reports software WebGL; GPU-only profiles disabled. Try regular Chrome or Edge with graphics acceleration.';
   if(preferSoftware){$('wbGpuDetails').open=true;$('wbEngine').textContent='Software preview · GPU unavailable';}
   if(!lastGpuReport)$('wbGpuResult').innerHTML=preferSoftware?'<b>WebGL renderer did not initialize.</b> '+esc(gpuFailure||'This browser did not supply a usable WebGL context.')+'<p>Test the browser to distinguish disabled WebGL, a software GPU, or a rendering issue.</p>':'<b>NGL initialized.</b> Test WebGL if you want to see the browser-reported renderer. Hardware capacity alone does not determine frame rate.';
 }
 function renderGpuReport(r){
   let b=r.best;$('wbGpuResult').innerHTML='<b>'+esc(r.conclusion)+'</b><p>'+r.results.map(x=>esc(x.type)+': '+(x.available?(x.rendered?'pixel test passed':'pixel test failed'):esc(x.error||'unavailable'))).join(' · ')+'</p>'+(b?'<div class="wbPills"><span>'+esc(b.classification||'Unknown renderer')+'</span><span>'+esc(b.renderer||'Not reported')+'</span><span>Max texture '+esc(b.maxTextureSize||'not reported')+'</span></div>':'<p>Opening a Site in an embedded or cloud browser can deny WebGL before NGL starts. Use the same private Site URL in Chrome or Edge on this device.</p>')+(gpuFailure?'<p>Last renderer error: '+esc(gpuFailure)+'</p>':'');
 }
 async function retryGPU(){
   lastGpuReport=probeGPU();renderGpuReport(lastGpuReport);
   if(!lastGpuReport.best?.rendered){gpuFailure=lastGpuReport.conclusion;updateGpuUI();renderGpuReport(lastGpuReport);return}
   preferSoftware=false;gpuFailure='';$('wbQuality').value='balanced';updateGpuUI();const models=sceneModels.slice();destroy();
   if(models.length){await requestRender(models,{center:lastCenter,radius:lastRadius});if(selected)selectResidue(selected,false)}
   else await chooseMode(mode);
   renderGpuReport(lastGpuReport);
 }
 function recoverSoftware(message){
   if(!active)return;gpuFailure=message||'WebGL rendering failed';preferSoftware=true;updateGpuUI();let models=sceneModels.slice();destroy();
   if(models.length)requestRender(models,{center:lastCenter,radius:lastRadius});else chooseMode(mode).catch(error);
 }
 function saveFile(content,filename,type){let blob=content instanceof Blob?content:new Blob([content],{type}),url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=filename;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000)}
 function extras(i,scene){
   let out=[];
   if($('wbLabels')?.checked&&scene.atoms?.length){
     let ids=new Map([[80,'H80 · E05'],[127,'Y127 · entrance'],[187,'187 · mutation'],[247,'E247'],[262,'K262'],[271,'K271 · tail']]);
     for(let a of scene.atoms){if(a[7]==='CA'&&a[4]===(selected?.startsWith('B:')?'B':'A')&&ids.has(+a[5]))out.push({kind:'text',position:[a[0],a[1],a[2]],label:ids.get(+a[5])+' '+a[4],color:'#f2dc9c',size:.75})}
   }
   if(measurement?.view===i){let a=measurement.a,b=measurement.b;out.push({kind:'sphere',center:a.position,radius:.42,color:'#ffda80',opacity:1,label:a.label});if(b)out.push({kind:'sphere',center:b.position,radius:.42,color:'#ffda80',opacity:1,label:b.label},{kind:'line',from:a.position,to:b.position,color:'#ffe190',width:.13,showLabel:true,label:fmt(dist(a.position,b.position),3)+' Å'})}
   return out;
 }
 function decorateAll(){for(let i=0;i<views.length;i++){let sc=sceneModels[i]?.scene;if(sc)views[i].setOverlay?.([...(sc.overlays||[]),...extras(i,sc)])}}
 function pickMeasurement(p,i){
   if(!measureMode||!Array.isArray(p?.position)||p.position.length<3)return false;
   const a={position:p.position.slice(0,3),label:[p.key||p.resName,p.atomName].filter(Boolean).join(' ')||'Atom'};
   if(!measurement||measurement.b||measurement.view!==i){measurement={view:i,a};$('wbMeasureResult').textContent='1: '+a.label+' · choose second atom in this panel.'}
   else{measurement.b=a;let d=dist(measurement.a.position,a.position);$('wbMeasureResult').textContent=measurement.a.label+' ↔ '+a.label+' = '+fmt(d,3)+' Å in displayed coordinates.';measureMode=false;$('wbMeasure').setAttribute('aria-pressed','false');$('wbMeasure').textContent='Measure two atoms'}
   decorateAll();return true
 }
 const bookmarkKey='nqo1-workbench-bookmarks-v14';
 function bookmarks(){try{return JSON.parse(localStorage.getItem(bookmarkKey)||'[]')}catch{return[]}}
 function refreshBookmarks(){let rows=bookmarks();$('wbBookmark').innerHTML='<option value="">'+(rows.length?'Choose a saved view':'No saved views')+'</option>'+rows.map((x,i)=>'<option value="'+i+'">'+esc(x.name)+'</option>').join('')}
 function saveBookmark(){
   let name=$('wbBookmarkName').value.trim()||$('wbSceneTitle').textContent||'Molecular view',rows=bookmarks(),pc=lastByMode.cavities,cmp=lastByMode.comparison,cat=lastByMode.catalytic;
   let recipe={name,mode,model:modelId,lead:leadKey,secondLead:secondKey,residue:selected,placement:posePlacement,camera:views[0]?.getCamera?.()||null,settings:Object.fromEntries(['wbRep','wbColor','wbQuality','wbClip','wbLighting','wbPharm','wbSurfaceOpacity'].map(id=>[id,$(id).value])),checks:Object.fromEntries(['wbSurface','wbFad','wbContacts','wbLabels','wbDepthCue'].map(id=>[id,$(id).checked]))};
   if(mode==='cavities'&&pc)Object.assign(recipe,{group:pc.group,frame:pc.frame,site:pc.site,probe:pc.probe});
   if(mode==='comparison'&&cmp){recipe.compare={mode:cmp.mode,a:cmp.models[0]?.id,b:cmp.models[1]?.id,c:cmp.models[2]?.id,phase:cmp.summary?.phase==null?null:cmp.summary.phase*100};if(cmp.mode==='md')Object.assign(recipe.compare,{group:cmp.models[1]?.scene?.group,frame:cmp.models[1]?.scene?.frame})}
   if(mode==='catalytic'&&cat?.metadata?.site)recipe.site=cat.metadata.site;if(mode==='empirical'&&lastByMode.empirical?.metadata)Object.assign(recipe,{group:lastByMode.empirical.metadata.group,frame:lastByMode.empirical.metadata.frame});
   let at=rows.findIndex(r=>r.name===name);if(at>=0)rows[at]=recipe;else rows.push(recipe);if(rows.length>30)rows.shift();
   try{localStorage.setItem(bookmarkKey,JSON.stringify(rows));refreshBookmarks();$('wbBookmark').value=String(rows.findIndex(x=>x.name===name));$('wbBookmarkStatus').textContent='Saved “'+name+'” locally.'}catch(e){$('wbBookmarkStatus').textContent='Unable to save view: '+e.message}
 }
 async function restoreBookmark(){let x=bookmarks()[+$('wbBookmark').value];if($('wbBookmark').value===''||!x)return;for(let [id,v] of Object.entries(x.settings||{}))if($(id))$(id).value=v;for(let [id,v] of Object.entries(x.checks||{}))if($(id))$(id).checked=v;let o={...x};if(x.model?.startsWith('checkpoint:')){let [,g,f]=x.model.split(':');o.group=g;o.frame=+f}else if(x.mode==='cavities'){o.group=x.group;o.frame=x.frame}await open(o);await queue;if(x.camera){views[0]?.setCamera?.(x.camera);syncFrom(0)}$('wbBookmarkStatus').textContent='Restored “'+x.name+'”.'}
 function removeBookmark(){let k=$('wbBookmark').value;if(k==='')return;let rows=bookmarks();rows.splice(+k,1);try{localStorage.setItem(bookmarkKey,JSON.stringify(rows));refreshBookmarks();$('wbBookmarkStatus').textContent='Saved view removed.'}catch(e){$('wbBookmarkStatus').textContent=e.message}}
 async function story(key){
    const exact=id=>leads.find(l=>l.id===id)?.key;
    if(key==='whole'){await open({model:'archive',lead:'',pharm:'',mode:'structure'});views[0]?.reset();return}
    if(key==='remote'){await open({lead:exact('RA608'),model:'archive',pharm:'remote'});return}
    if(key==='degron'){await open({lead:exact('CAT_DE_014'),model:'archive',pharm:'degron'});return}
    if(key==='cavity'){await open({mode:'cavities',lead:exact('RA608'),group:'oxP',frame:0,site:'pose-RA608',probe:'1.4'});return}
    if(key==='mechanics'){await open({mode:'atomistic'});return}
    if(key==='empirical'){await open({mode:'empirical',group:'oxP',frame:0});return}
    if(key==='double'){await open({mode:'comparison',compare:{mode:'static',a:'wtprep',b:'mutsame',c:'double'}});return}
    if(key==='donor'||key==='acceptor'){await open({mode:'catalytic',site:key==='donor'?'8RFM-CD:D':'1DXO-AC:A'});return}
 }
 function queryOverlay(model){
  let q=$('wbPharm').value;if(!q)return [];
  let obj=q==='ligand'?aaIndex.poseFeatures.find(x=>x.key===leadKey):aaIndex.queries.find(x=>x.id===q);
  if(!obj)return [];
  const palette={Acc:'#72bdff',Acceptor:'#72bdff',Don:'#fc777d',Donor:'#fc777d',Aro:'#e7a1ff',Aromatic:'#e7a1ff',Hyd:'#f4cc7a',Hydrophobe:'#f4cc7a',Cat:'#58d7b0',Ani:'#f79a9a'};
  let transfer=q==='ligand'&&model?.group&&posePlacement==='local'?ensemble.leads.find(l=>l.key===leadKey)?.groups?.[model.group]?.[model.frame]:null;return (obj.features||[]).filter(x=>x.pos).map(x=>{let p=transfer?transformXYZ(x.pos,transfer.R,transfer.t):x.pos;return {kind:'sphere',center:p,radius:x.radius||.7,color:palette[x.role]||'#a8d1c6',opacity:.38,label:x.role,position:p}});
 }
 async function structureScene(){
  const my=++renderTag;let m=await getModel(modelId);if(my!==renderTag||!active||!['structure','context'].includes(mode))return;
  let l=leadMap.get(leadKey),pose=overlayPose(m,l),second=overlayPose(m,leadMap.get(secondKey)),ligands=$('wbFad').checked?[...m.ligands]:[],overlays=queryOverlay(m),contacts=[];
  if(pose){ligands.push(pose);contacts=nearestResidueContacts(m.atoms,pose.atoms);if($('wbContacts').checked)overlays.push(...contacts.slice(0,10).map(c=>({kind:'line',from:c.a.slice(0,3),to:c.b.slice(0,3),color:'#f4c86c',width:.08,label:c.k+' '+fmt(c.d)+' Å'})))}
  if(second)ligands.push(second);
  let scene={...m,ligands,overlays,residueColors:trackColors||undefined};
  if(!modelId.startsWith('checkpoint:'))tracks.setState?.(modelId);else tracks.setState?.(m.group||'archive');
  let note=(m.note||'Aligned archived structure.')+(pose?(modelId==='archive'?' Exact archived pose.':' Rigid '+(m.group?posePlacement+' checkpoint transfer':'aligned transfer')+' of archived pose; no relaxation.'):'')+(second?' Two rigid archived poses, not demonstrated co-occupancy.':'');
  $('wbSceneTitle').textContent=m.title;$('wbSceneDetail').textContent=note;$('wbLensLabel').textContent=mode==='context'?'PUBLIC BIOLOGICAL CONTEXT · STRUCTURE':'ATOM-RESOLVED STRUCTURE';
  $('wbStructureInfo').innerHTML='<div class="wbSceneNote"><strong>'+esc(m.title)+'</strong><div class="wbPills"><span>'+m.atoms.length.toLocaleString()+' protein atoms</span><span>'+ligands.length+' displayed ligands/cofactors</span></div><p>'+esc(note)+'</p></div>'+(pose?'<h3>'+esc(pose.name)+'</h3><p class="source">'+esc(l.key)+'</p><div class="wbPills"><span>'+pose.atoms.length+' heavy atoms</span><span>'+contacts.length+' residues ≤4.5 Å</span></div><p class="source">'+contacts.slice(0,7).map(c=>esc(c.k)+' '+fmt(c.d)+' Å').join(' · ')+'</p>':'');
  return requestRender([{id:m.id,label:m.title,scene}],{center:null});
 }
 async function cavityScene(payload){
  if(!payload||!active||mode!=='cavities')return;let gen=++renderTag,m=await loadWorkbenchCheckpoint(payload.group,+payload.frame);if(gen!==renderTag||!active||mode!=='cavities')return;
  let pose=overlayPose(m,leadMap.get(leadKey)),ligands=[...m.ligands];if(pose)ligands.push(pose);
  let meshes=payload.meshes?.length?payload.meshes:payload.mesh?[payload.mesh]:[];
  $('wbLensLabel').textContent='PROBE-ACCESSIBLE GEOMETRY · SAVED MD CHECKPOINT';$('wbSceneTitle').textContent=m.title+' · '+payload.site;$('wbSceneDetail').textContent='Actual aligned protein checkpoint. Cavity mesh is a geometric probe-center mask; it is not an experimentally measured pocket volume or binding energy.';
  tracks.setState?.(m.group||'archive');return requestRender([{id:m.id,label:m.title,scene:{...m,ligands,overlays:[...meshes,...(payload.routeOverlays||[]),...queryOverlay(m)]}}],{center:payload.center,radius:16});
 }
 function compareScene(payload){if(!payload?.models?.length||!active||mode!=='comparison')return;
  $('wbLensLabel').textContent='SYNCHRONIZED MULTISTATE GEOMETRY';$('wbSceneTitle').textContent='WT · P187S · candidate rescue';$('wbSceneDetail').textContent=typeof payload.summary==='string'?payload.summary:'Linked cameras and exact matched coordinates. Interpolated morphs and real MD checkpoint frames remain separate.';
  if(payload.preferredColorMode)$('wbColor').value=payload.preferredColorMode;tracks.setState?.(payload.models[1]?.scene?.group|| (aaIndex.models.some(m=>m.id===payload.models[1]?.id)?payload.models[1].id:'archive'));if(payload.selectionOnly&&views.length===payload.models.length){sceneModels=payload.models;views.forEach((v,i)=>v.setOverlay?.(payload.models[i].scene.overlays||[]));if(payload.selectedResidue)selectResidue(payload.selectedResidue,true);return}return requestRender(payload.models,{center:null,preserve:true});
 }
 let networkFrame=0;
 function atomisticScene(payload){
   if(!payload?.scene||!active||mode!=='atomistic')return;
   networkFrame=0;
   $('wbLensLabel').textContent='COUPLED ALL-HEAVY-ATOM MECHANICAL SURROGATE';$('wbSceneTitle').textContent='P187S · modeled nonlinear spring network';$('wbSceneDetail').textContent='50 retained directions of the 13,242-coordinate heavy-atom directional spring model. Arbitrary model time; no solvent, chemistry or validated force-field MD.';
   $('wbColor').value='custom';tracks.setState?.('archive');return requestRender([{id:payload.scene.id,label:'Modeled NQO1 mechanical response',scene:payload.scene}],{center:null,preserve:true});
 }
 async function atomisticFrame(scene,metrics){
   if(!active||mode!=='atomistic'||!views[0]||sceneModels[0]?.id!==scene.id)return;
   sceneModels[0].scene=scene;networkFrame++;
   let v=views[0],colors=networkFrame%3===0;
   try{if(!v.updateCoordinates?.(scene,{colors}))await v.loadScene(scene);if(colors&&scene.residueColors&&$('wbColor').value==='custom'){v.setResidueColors?.(scene.residueColors)}}
   catch(e){if(!preferSoftware)recoverSoftware(e.message);else error(e)}
 }
 function multiscaleScene(payload){
   if(!payload?.scene||!active||mode!=='multiscale')return;
   networkFrame=0;
   $('wbLensLabel').textContent='MULTISCALE BACKBONE & SIDE-CHAIN MECHANICS';$('wbSceneTitle').textContent=payload.metadata?.title||payload.scene.title;
   $('wbSceneDetail').textContent=payload.metadata?.note||'Geometric centroid mode, not a physical MD trajectory. Group translations do not model side-chain torsions.';
   $('wbColor').value='custom';trackColors=null;tracks.setState?.(payload.metadata?.model||'archive');
   return requestRender([{id:payload.scene.id,label:'Selected multiscale model direction',scene:payload.scene}],{center:null,preserve:true});
 }
 async function multiscaleFrame(scene,metrics){
   if(!active||mode!=='multiscale'||!views[0])return;
   if(sceneModels[0]?.id!==scene.id){return multiscaleScene({scene,metadata:{model:metrics.model}})}
   sceneModels[0].scene=scene;networkFrame++;
   const v=views[0],colors=networkFrame%3===0;
   try{if(!v.updateCoordinates?.(scene,{colors}))await v.loadScene(scene);if(colors&&scene.residueColors&&$('wbColor').value==='custom')v.setResidueColors?.(scene.residueColors);if(networkFrame%4===0)v.setOverlay?.(scene.overlays||[])}
   catch(e){if(!preferSoftware)recoverSoftware(e.message);else error(e)}
 }
 function empiricalScene(payload){
   if(!payload?.scene||!active||mode!=='empirical')return;
   $('wbLensLabel').textContent='ATOMISTIC OBSERVATIONS · MULTISCALE PROTEIN MOTION';$('wbSceneTitle').textContent=payload.metadata?.title||payload.scene.title||'Recovered atomic checkpoint';$('wbSceneDetail').textContent=payload.metadata?.note||'Actual native checkpoint; not an interpolated physical trajectory.';if(payload.metadata?.colorMode)$('wbColor').value=payload.metadata.colorMode;tracks.setState?.(payload.metadata?.group||'archive');
   return requestRender([{id:payload.scene.id||'empirical',label:payload.metadata?.label||'Atomistic motion',scene:payload.scene}],{center:payload.center||null,radius:payload.radius||32,preserve:true});
 }
 function catScene(payload){if(!payload?.scene||!active||mode!=='catalytic')return;
  $('wbLensLabel').textContent='FAD · DONOR–ACCEPTOR GEOMETRY';$('wbSceneTitle').textContent=payload.metadata?.title||payload.scene.title||'Catalytic site';$('wbSceneDetail').textContent=payload.metadata?.note||'Authentic deposited structural positions; redox animation is a reaction schematic, not an observed electron trajectory.';
  tracks.setState?.('archive');return requestRender([{id:'catalytic',label:payload.metadata?.label||'Catalytic close-up',scene:payload.scene}],{center:payload.center,radius:payload.radius||9});
 }
 function destroy(){for(let v of views){try{v.dispose()}catch{}}views=[];lastCameras=[];$('wbViewportGrid').innerHTML=''}
 async function ensureViews(n){
   if(views.length===n)return;destroy();
   let grid=$('wbViewportGrid');
   function shells(){grid.classList.toggle('wbTriple',n>1);grid.innerHTML=Array.from({length:n},(_,i)=>'<div class="wbViewportShell"><div class="wbViewport" id="wbViewport'+i+'"></div><div class="wbViewLabel" id="wbViewLabel'+i+'"></div></div>').join('')}
   async function createAll(software){
     shells();
     for(let i=0;i<n;i++){
      let options={quality:$('wbQuality').value,lighting:$('wbLighting').value,onPick:p=>{activeView=i;if(pickMeasurement(p,i))return;if(p?.key&&/^[AB]:\d+$/.test(p.key))selectResidue(p.key,false,i);else if(p?.position){selected=null;$('wbSelection').textContent=(p.resName||p.ligand||'Ligand')+' '+p.atomName;$('wbResidueReadout').innerHTML='<h3>'+esc((p.resName||p.ligand||'Ligand')+' · '+p.atomName)+'</h3><p>Selected deposited atom.</p>'}},onStatus:s=>{if(typeof s==='string')status(s)},onCameraChange:()=>syncFrom(i),onContextLost:()=>setTimeout(()=>{if(active&&!preferSoftware)recoverSoftware('The browser lost its WebGL context while drawing.');},0)};
      let v=software?await createSoftwareViewport($('wbViewport'+i),options):await createStructureViewport($('wbViewport'+i),options);views.push(v);
     }
   }
   try{await createAll(preferSoftware)}catch(e){if(preferSoftware)throw e;gpuFailure=e.message;preferSoftware=true;destroy();await createAll(true)}
   status(preferSoftware?'Software coordinate preview':views[0]?.engine?views[0].engine+' · WebGL':'NGL WebGL molecular graphics');updateGpuUI();
 }
 let cameraSyncToken=0;function syncFrom(i){if(cameraGuard||views.length<2||!$('wbSync').checked||!views[i])return;let c=views[i].getCamera?.();if(!c)return;cameraGuard=true;let token=++cameraSyncToken;views.forEach((v,j)=>{if(i!==j)v.setCamera?.(c)});requestAnimationFrame(()=>{if(token===cameraSyncToken)cameraGuard=false})}
 function requestRender(models,{center=null,radius=12,preserve=false}={}){
  const serial=++renderTag;queue=queue.catch(()=>{}).then(async()=>{if(!active||serial!==renderTag)return;let old=preserve&&views[0]?.getCamera?.();try{await ensureViews(models.length);if(!active||serial!==renderTag)return;sceneModels=models;activeView=0;measurement=null;for(let i=0;i<views.length;i++){let v=views[i],m=models[i];$('wbViewLabel'+i).textContent=m.label||m.id;v.setQuality?.($('wbQuality').value);v.setLighting?.({preset:$('wbLighting').value,depthCue:$('wbDepthCue').checked});v.setLabels?.($('wbLabels').checked);v.setRepresentation($('wbRep').value);v.setColorMode($('wbColor').value);v.setClip(+$('wbClip').value);v.setSurface?.($('wbSurface').checked?+$('wbSurfaceOpacity').value/100:false);await v.loadScene(m.scene);if(center)v.focus(center,radius);else if(old)v.setCamera(old);if(trackColors&&mode!=='comparison'){v.setResidueColors?.(trackColors)}v.setOverlay?.([...(m.scene.overlays||[]),...extras(i,m.scene)])}if(active&&serial===renderTag){$('wbError').hidden=true;updateGpuUI();if(center){lastCenter=center;lastRadius=radius}if(views.length>1)syncFrom(0)}}catch(e){if(!preferSoftware){gpuFailure=e.message;preferSoftware=true;updateGpuUI();destroy();setTimeout(()=>{if(active)requestRender(models,{center,radius})},0)}else error(e)}});
  return queue;
 }
 function focus(p,r){if(!p)return;lastCenter=p;lastRadius=r;views.forEach(v=>v.focus(p,r));syncFrom(0)}
 function selectResidue(key,focusIt=true,sourceView=0){
  if(!/^[AB]:\d+$/.test(key))return;selected=key;tracks?.select?.(key,{scroll:true});if(mode==='comparison')controllers.comparison?.selectResidue?.(key,false);if(mode==='atomistic')controllers.atomistic?.selectResidue?.(key);
  for(let i=0;i<views.length;i++){try{views[i].selectResidue(key,{focus:focusIt&&i===sourceView})}catch{}}
  let a=sceneModels[sourceView]?.scene?.atoms||sceneModels[0]?.scene?.atoms||[],aa=a.find(x=>residueKey(x)===key&&x[7]==='CA')||a.find(x=>residueKey(x)===key);
  $('wbSelection').textContent=key+(aa?' '+aa[6]:' · unavailable');
  const info=tracks?.getResidue?.(key),reg=aaIndex?.regions?.filter(r=>r.keys?.includes(key))||[],lig=sceneModels[sourceView]?.scene?.ligands||[];
  let min=aa?Math.min(...a.filter(x=>residueKey(x)===key).flatMap(x=>lig.flatMap(l=>l.atoms.map(y=>dist(x,y))))):NaN;
  $('wbResidueReadout').innerHTML='<h3>'+esc(key)+(aa?' · '+esc(aa[6]):' · absent in current scene')+'</h3><div class="wbResidueInfo"><div><small>Positions in scene</small><b>'+a.filter(x=>residueKey(x)===key).length+'</b></div><div><small>Nearest visible ligand atom</small><b>'+fmt(min)+' Å</b></div></div><p>'+esc(reg.map(r=>r.short||r.name).join(' · ')||'No named archived pocket assignment.')+'</p><button data-wb-reslink="aa">Residue-level archive</button> <button data-wb-reslink="allostery">Mechanical perturbation</button>';
  $('wbResidueReadout').querySelectorAll('[data-wb-reslink]').forEach(b=>b.onclick=()=>openPage(b.dataset.wbReslink,key));
  if(focusIt&&aa){lastCenter=aa.slice(0,3);lastRadius=11;if(measureMode)pickMeasurement({position:aa.slice(0,3),key,atomName:aa[7]},sourceView);syncFrom(sourceView)}decorateAll()
 }
 let nativePayload=null;
 async function nativeScene(){
   if(!nativePayload)return;
   const {scene,metadata}=nativePayload;
   $('wbLensLabel').textContent='NATIVE OPENMM CHECKPOINT · ALIGNED PROTEIN & FAD';
   $('wbSceneTitle').textContent=metadata.title||scene.title||'Saved native MD checkpoint';
   $('wbSceneDetail').textContent=metadata.note||'Exact saved coordinates in an aligned reference frame; no interpolated physical motion.';
   $('wbNativeNote').textContent=$('wbSceneTitle').textContent+' · '+$('wbSceneDetail').textContent;
   $('wbColor').value='chain';trackColors=null;tracks.setState?.('archive');
   let display=scene,solvent=null;
   if(metadata.group&&metadata.group.endsWith('2')){const s=await data('native-solvent17');solvent=s.groups.find(g=>g.key===metadata.group)?.frames[metadata.frame];if(solvent&&solvent.time_ps!==scene.time_ps)solvent=null}
   if(!active||mode!=='native'||nativePayload?.scene!==scene)return;
   $('wbNativeSolventWrap').hidden=!solvent;
   $('wbNativeSolventStats').textContent=solvent?solvent.hydrogenatedWaters.length+' actual water molecules within 6 Å of FAD; '+solvent.ionShell.length+' nearby ions; '+solvent.proteinShellWaterCount+' water oxygens within 3.5 Å of protein/FAD. Selected snapshot only, not residence times.':'Solvent coordinates not recovered for this displayed seed.';
   if(solvent&&$('wbNativeSolvent').checked){display=withNativeSolvent(scene,solvent);$('wbSceneDetail').textContent=$('wbSceneDetail').textContent.replace('solvent excluded from this display.','native FAD-adjacent solvent subset shown.');}
   return requestRender([{id:scene.id||'native',label:metadata.title||'Recovered checkpoint',scene:display}],{center:null,preserve:true});
 }
 async function chooseMode(next,opts={}){
   if(next==='native'&&!nativePayload){openPage('dynamic17');return}if(!panelIds[next])next='structure';let prev=mode;mode=next;for(let k of Object.keys(controllers)){if(k!==next)controllers[k]?.stop?.()}
   document.querySelectorAll('[data-wb-mode]').forEach(b=>b.setAttribute('aria-selected',String(b.dataset.wbMode===mode)));Object.entries(panelIds).forEach(([k,id])=>$(id).hidden=k!==mode);
   $('wbSync').closest('label').hidden=mode!=='comparison';if(mode==='comparison')$('wbColor').value='custom';else if(prev==='comparison')$('wbColor').value='chain';
   if(mode==='native'){await nativeScene();return}if(mode==='structure'||mode==='context'){if(mode==='context')await controllers.context.init();await structureScene();return}
   let c=controllers[mode];if(!c)return;await c.init();
   if(mode==='cavities'){if(opts.site)await c.selectSite?.(opts.site);if(opts.group!=null)await c.setFrame?.(opts.group,+opts.frame||0);if(opts.probe){let p=$('wbCavityPanel').querySelector('[data-cv=probe]');if(p){p.value=String(opts.probe);p.dispatchEvent(new Event('change'))}}if(lastByMode.cavities)await cavityScene(lastByMode.cavities)}
   if(mode==='comparison'&&opts.compare)await c.select?.(opts.compare);else if(mode==='comparison'&&opts.group)await c.select?.({group:opts.group,frame:+opts.frame||0});if(mode==='comparison'&&lastByMode.comparison)await compareScene(lastByMode.comparison);
   if(mode==='multiscale'&&opts.multiscaleModel)await c.select?.({model:opts.multiscaleModel,direction:opts.multiscaleDirection});if(mode==='empirical'&&opts.group)await c.select?.({group:opts.group,frame:+opts.frame||0});if(mode==='empirical'&&lastByMode.empirical)await empiricalScene(lastByMode.empirical);if(mode==='catalytic'&&opts.site)await c.select?.(opts.site);if(mode==='catalytic'&&lastByMode.catalytic)await catScene(lastByMode.catalytic);
 }
 async function init(){active=true;if(!setupPromise)setupPromise=setup();await setupPromise;await chooseMode(mode);if(!syncTimer)syncTimer=setInterval(()=>{if(!active||views.length<2||!$('wbSync').checked)return;let cs=views.map(v=>v.getCamera?.()).map(c=>c?JSON.stringify(c):null);if(lastCameras.length===cs.length){let changed=cs.findIndex((x,i)=>x!==lastCameras[i]);if(changed>=0)syncFrom(changed)}lastCameras=views.map(v=>{let c=v.getCamera?.();return c?JSON.stringify(c):null})},250);}
 async function open(opts={}){
   if(typeof opts==='string')opts=/^[AB]:\d+$/.test(opts)?{residue:opts}:{lead:opts};
   active=true;if(!setupPromise)setupPromise=setup();await setupPromise;
   if(opts.nativeScene){nativePayload={scene:opts.nativeScene,metadata:opts.nativeMetadata||{}};opts={...opts,mode:'native'};}
   if(opts.lead===''){leadKey='';$('wbLead').value=''}else if(opts.lead&&leadMap.get(opts.lead)?.pose){leadKey=opts.lead;$('wbLead').value=leadKey}if(opts.secondLead&&leadMap.get(opts.secondLead)?.pose)secondKey=opts.secondLead;else secondKey='';
   if(opts.group){modelId='checkpoint:'+opts.group+':'+(+opts.frame||0);posePlacement=opts.placement||'global'}else if(opts.model&&aaIndex.models.some(x=>x.id===opts.model))modelId=opts.model;else if(opts.lead)modelId='archive';
   if(typeof opts.pharm==='string')$('wbPharm').value=opts.pharm;$('wbModel').value=modelId;await chooseMode(opts.mode||'structure',opts);if(opts.residue){await queue;selectResidue(opts.residue,true)}else if(opts.lead&&opts.mode!=='cavities'){await queue;let l=sceneModels[0]?.scene?.ligands?.find(x=>x.name===leadMap.get(leadKey)?.id);if(l)focus(centerOf(l.atoms),13)}
 }
 function stop(){active=false;renderTag++;for(let c of Object.values(controllers))c.stop?.();clearInterval(syncTimer);syncTimer=null;destroy()}
 return {init,open,stop,selectResidue};
}
