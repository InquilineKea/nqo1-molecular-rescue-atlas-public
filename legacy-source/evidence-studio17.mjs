const cards=[
 {id:'native17',n:'01',type:'ARCHIVED SIMULATION',color:'#70dfba',title:'Native simulation recovery',badge:'10 native force-field systems',desc:'Force-field systems, coordinate trajectories, topology, cofactors and solvent. Inspect what has actually been recovered and authenticated.',question:'Can the original dynamics be replayed, rather than approximated?'},
 {id:'multiscale17',n:'02',type:'CALCULATED MECHANICS',color:'#78b8f1',title:'Multiscale mode atlas',badge:'1,800 visualizable directions · 9 models',desc:'Explore localized and collective motions, compare matched structural states and distinguish backbone movement from side-chain degrees of freedom.',question:'Which motions are localized, and which involve both protomers?'},
 {id:'ligandmechanics17',n:'03',type:'CALCULATED PERTURBATION',color:'#ffc984',title:'Ligand mechanics',badge:'56 exact poses · 432 admitted placements',desc:'Compare exact archived ligand placements against the same unbound reference under explicit geometric model assumptions.',question:'Which pocket perturbations influence the FAD loop, seam and CTD?'},
 {id:'dynamic17',n:'04',type:'ARCHIVED COORDINATE ANALYSIS',color:'#c4aaff',title:'Dynamic allostery',badge:'48 actual snapshots · 2 seeds per state',desc:'Examine observed time-dependent contacts and directional correlations. Repeatability is judged separately from model-based compliance.',question:'Which communication patterns persist between independent replicas?'},
 {id:'redox17',n:'05',type:'ARCHIVED QUANTUM CHEMISTRY',color:'#f39db3',title:'Redox reaction workbench',badge:'28 ORCA runs · 52 IRC frames',desc:'Inspect computed reaction paths and electronic descriptors, with exact sources, explicit missing density grids and separate catalytic context.',question:'What chemistry was actually calculated, and where is the evidence incomplete?'}
];
export function mountEvidenceStudio17(container,{openPage}={}){
 container.innerHTML='<div class="r17hero"><p class="kicker">V17 · PHYSICAL EVIDENCE &amp; MODEL VALIDATION</p><h2>From motion to mechanism.</h2><p><a class="r17full" href="full-replicas.html">Open the complete native replica observatory · 17 verified ZIPs / 680 frames</a></p><p>Start with the original data, then test what simplified models can and cannot tell us. These five lenses keep recovered simulations, geometric mechanics, and quantum calculations separate.</p><div class="r17legend"><span><i style="--c:#70dfba"></i> archived coordinates / parameters</span><span><i style="--c:#78b8f1"></i> geometric calculation</span><span><i style="--c:#f39db3"></i> quantum calculation</span></div></div><div class="r17cards">'+cards.map(c=>'<article style="--accent:'+c.color+'"><p class="kicker">'+c.n+' · '+c.type+'</p><h3>'+c.title+'</h3><span class="r17badge">'+c.badge+'</span><p>'+c.desc+'</p><strong>'+c.question+'</strong><button data-r17="'+c.id+'">Open workspace</button></article>').join('')+'</div><div class="panel r17boundary"><h3>How to interpret these different evidence layers</h3><div><section><b>Native MD</b><p>Saved snapshots and parameterized systems retain original atom identities. Sparse frames cannot resolve fast vibration spectra or establish equilibrium.</p></section><section><b>Mechanical models</b><p>Eigenvectors and responses are numerical properties of a chosen elastic model. They can suggest experiments, but are not measured molecular frequencies or binding free energies.</p></section><section><b>Quantum chemistry</b><p>A computed reaction path is conditional on method, species, solvation and protonation. Isolated-molecule pathways are not proof of enzymatic catalytic kinetics.</p></section></div><button data-r17="workbench">Return to shared 3D molecular viewport</button></div>';
 container.querySelectorAll('[data-r17]').forEach(b=>b.onclick=()=>openPage?.(b.dataset.r17));
 return {stop(){}};
}
export function lazyResearchLab(id, filename, exportName, options){
 let instance, pending, token=0;
 return {async init(){
   if(instance){await instance.init?.(); return}
   if(pending)return pending;
   const el=document.getElementById(id), current=++token, slot=document.createElement('div');
   el.replaceChildren(slot); slot.innerHTML='<div class="panel"><p class="kicker">READING EVIDENCE</p>Loading workspace…</div>';
   const task=(async()=>{let m=await import(filename);if(current!==token)return;const mounted=await m[exportName](slot,options);if(current!==token){(mounted?.stop||mounted?.dispose)?.call(mounted);return;}instance=mounted||{};await instance.init?.();await instance.ready;})();
   pending=task;
   try{await task}finally{if(pending===task)pending=null}
 },stop(){token++;(instance?.stop||instance?.dispose)?.call(instance);instance=null;pending=null;}};
}
