/** Original OpenMM systems, checkpoint-derived coordinates and bounded native solvent slices. */
const esc=v=>String(v??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmt=(x,k=0)=>Number(x).toLocaleString('en-US',{maximumFractionDigits:k});
const mb=x=>fmt(x/1e6,1)+' MB';
const link=(u,t)=>`<a href="${esc(u)}" rel="noopener noreferrer" target="_blank">${esc(t)} ↗</a>`;
const genome=x=>x.replace('_5EA2','').replace('_holo','').replaceAll('_',' + ');
const name=s=>genome(s.genotype)+' · '+s.redox;
export function validateNativeManifest(d,slices){
 if(d.systems.length!==10||d.archives.length!==17||d.sourcesVerified!==59||d.replicas.length!==18||slices.length!==4)throw Error('Native recovery counts are inconsistent');
 for(const s of d.systems){
  if(!s.files.every(f=>f.providerHashesMatch&&f.sha256.length===64))throw Error('Unverified original file');
  if(s.fad.length!==2||s.fad.some(f=>f.charge_e!==-2||f.atoms!==(s.redox==='reduced'?86:84)))throw Error('Cofactor identity mismatch');
  if(s.particles!==s.proteinAtoms+3*s.waterMolecules+s.sodiumIons+s.chlorideIons+s.fad.reduce((n,f)=>n+f.atoms,0))throw Error('Particle accounting failed');
  if(s.forces.length!==10||s.netCharge_e!==0||s.periodicBox_nm.length!==3)throw Error('Force-field invariant failed');
 }
 if(!d.parameterSources||d.parameterSources.files.length!==9||!d.parameterSources.files.every(f=>f.verified&&f.sha256.length===64))throw Error('Parameter source validation missing');
 if(d.coordinateSets.reduce((n,s)=>n+s.nFrames,0)!==24)throw Error('Unexpected native frame count');
 for(const s of slices){
  if(s.waterBonds.length!==s.waterMolecules*2||s.atoms.filter(a=>a.role==='water').length!==s.waterMolecules*3||!s.atoms.every(a=>a.xyz_A.every(Number.isFinite)))throw Error('Invalid slice geometry');
 }
 return true;
}
const roles={protein:'#7699b4',FAD:'#ffb85d',water:'#64d8ef',ion:'#bbf8af'};
function termRows(f){return Object.entries(f.termCounts).filter(([k,n])=>n>0).map(([k,n])=>`${esc(k)} ${fmt(n)}`).join(' · ')||'No per-particle list'}
export async function mountNativeRecovery17(container,{fetcher=fetch}={}){
 container.classList.add('native-recovery17');
 container.innerHTML='<p>Loading verified native force fields and solvent coordinates…</p>';
 const [r,q]=await Promise.all([fetcher('data/native-recovery.json'),fetcher('data/native-solvent-slices.json')]);
 if(!r.ok||!q.ok)throw Error('Native archive manifest unavailable');
 const [data,slices]=await Promise.all([r.json(),q.json()]);validateNativeManifest(data,slices);
 let sel=data.systems.findIndex(s=>s.genotype==='P187S_5EA2_holo'&&s.redox==='oxidized'), sliceIndex=0, yaw=.3,pitch=.4,zoom=1,drag=null,disposer=null;
 const initialSlice=slices.findIndex(s=>s.genotype==='P187S_5EA2_holo'&&s.redox==='oxidized');if(initialSlice>=0)sliceIndex=initialSlice;
 const totalChk=data.replicas.reduce((a,s)=>a+s.listedCheckpoints,0);
 container.innerHTML=`<header class="n17-header"><span>01 · recovered physical inputs</span><h2>Native simulation archive</h2><p>The exact original OpenMM systems are now available: explicit hydrogens, periodic solvent, ions, CHARMM bonded terms, CMAP and cofactor charges. These are archived model inputs; no dynamics were recomputed.</p></header>
 <div class="n17-kpis"><article><b>10 / 10</b><span>Solvated systems</span></article><article><b>59</b><span>Provider checksum verified files</span></article><article><b>${mb(data.bytesVerified)}</b><span>Recovered original source data</span></article><article><b>+24</b><span>Second-seed saved native frames</span></article></div>
 <div class="n17-cols"><section class="n17-card"><div class="n17-tag">SYSTEM INSPECTOR</div><label>Select original condition <select data-sys>${data.systems.map((s,i)=>`<option value="${i}" ${i===sel?'selected':''}>${esc(name(s))}</option>`).join('')}</select></label><div data-system></div></section>
 <section class="n17-card"><div class="n17-tag">NATIVE SOLVENT CLOSE-UP</div><h3>See the hydrated FAD pocket</h3><p>At the actual 350 ps checkpoint, water molecules within 8 Å of FAD C are plotted with original hydrogens and their covalent O–H edges. Surrounding protein atoms within 5 Å of the cofactor appear as blue-gray points. Drag to orbit; switch charge coloring to inspect fixed force-field partial charges.</p><label>Native checkpoint <select data-slice>${slices.map((s,i)=>`<option value="${i}" ${i===sliceIndex?'selected':''}>${esc(name(s))} · ${s.seed} / ${s.time_ps} ps</option>`).join('')}</select></label>
 <canvas data-solvent width="720" height="450" aria-label="Rotatable projection of actual FAD and nearby native solvent"></canvas>
 <div class="n17-legend"><span><i style="background:#ffb85d"></i>FAD</span><span><i style="background:#64d8ef"></i>Water O</span><span><i style="background:#fff"></i>Water H</span><span><i style="background:#7699b4"></i>Protein shell</span><span><i style="background:#bbf8af"></i>Ion</span></div>
 <div class="n17-controls"><label><input type="checkbox" data-water checked> Water</label><label><input type="checkbox" data-protein checked> Protein</label><label><input type="checkbox" data-charge> Charge colors</label><label>Zoom <input type="range" data-zoom min=".6" max="2" value="1" step=".05"></label><button data-reset>Reset orbit</button></div><div data-slice-note class="n17-note"></div><p class="n17-note">Fixed partial charges are model parameters, not density from QM or charge transfer. This is one actual snapshot, not an equilibrated solvent map.</p></section></div>
 <section class="n17-card"><div class="n17-tag">CONDITION COVERAGE</div><h3>Original systems and archived starting-state checks</h3><div class="n17-scroll"><table><thead><tr><th>Condition</th><th>Particles</th><th>Water molecules</th><th>Constraints</th><th>Na / Cl</th><th>Start max force (kJ/mol/nm)</th><th>XML</th></tr></thead><tbody>${data.systems.map(s=>`<tr><td>${esc(name(s))}</td><td>${fmt(s.particles)}</td><td>${fmt(s.waterMolecules)}</td><td>${fmt(s.constraints)}</td><td>${s.sodiumIons} / ${s.chlorideIons}</td><td>${fmt(s.parameterValidation.max_force_kJ_mol_nm,1)}</td><td>${link(s.files.find(f=>f.name==='system.xml').url,'Original')}</td></tr>`).join('')}</tbody></table></div><div class="n17-warn">Starting validation records report large maximum forces before archived dynamics and explicitly say cross-engine validation pending. These are starting-system checks, not measurements of final trajectory stability or rescue efficacy.</div></section>
 <section class="n17-card"><div class="n17-tag">SOURCE FORCE FIELD &amp; ARCHIVED CHECKS</div><h3>February 2026 CHARMM / CGenFF source recovered</h3><p>Verified original parameter archive, candidate FAD/FADR force-field XML and seven supporting source records: ${mb(data.parameterSources.totalBytes)} additional bytes, all provider hashes match. Tar inventory: ${data.parameterSources.sourceArchiveMembers} files. Candidate topology contains exact 84/86 atom FAD/FADR definitions.</p><div class="n17-scroll"><table><thead><tr><th>Exact original file</th><th>Size</th><th>SHA256</th></tr></thead><tbody>${data.parameterSources.files.map(f=>`<tr><td>${link(f.url,f.name)}</td><td>${mb(f.bytes)}</td><td><small style="overflow-wrap:anywhere">${f.sha256}</small></td></tr>`).join('')}</tbody></table></div><details><summary>Archived graph, parameter and cross-platform checks</summary><p>Reported by original archived campaign handoff; not recomputed here. ${esc(data.parameterSources.handoff.reportedProtocol)}</p><ul>${data.parameterSources.handoff.reportedChecks.map(x=>`<li>${esc(x)}</li>`).join('')}</ul><div class="n17-scroll"><table><thead><tr><th>Oxidation</th><th>Atoms</th><th>Bonds</th><th>Angles</th><th>Dihedrals</th><th>Improper terms</th></tr></thead><tbody>${Object.entries(data.parameterSources.graphAudit).map(([k,v])=>`<tr><td>${k}</td><td>${v.atoms}</td><td>${v.bonds}</td><td>${v.angles}</td><td>${v.dihedrals}</td><td>${v.impropers}</td></tr>`).join('')}</tbody></table></div></details><p class="n17-warn">A validated isolated cofactor conversion is not a validated rescue ligand or independent MD engine reproduction.</p></section>
 <section class="n17-card"><div class="n17-tag">RECOVERY STATUS</div><h3>Actual coordinate availability</h3><p>${fmt(totalChk)} individual checkpoints are listed across ${data.replicas.length} seed folders. New seed 84743: 24 recovered native checkpoints in four WT/P187S × oxidized/reduced groups. Full continuous trajectories are not yet recovered.</p><div class="n17-scroll"><table><thead><tr><th>Condition</th><th>Seed</th><th>Checkpoint timestamps (ps)</th><th>Listed</th><th>Newly recovered</th></tr></thead><tbody>${data.replicas.map(s=>`<tr><td>${link(s.folder,name(s))}</td><td>${s.seed}</td><td>${s.listedTimeRange_ps.join('–')}</td><td>${s.listedCheckpoints}</td><td>${s.recoveredCheckpoints}</td></tr>`).join('')}</tbody></table></div>
 <details><summary>17 complete replica ZIPs · ${(data.archiveBytes/1e9).toFixed(2)} GB listed</summary><p class="n17-warn">${esc(data.archiveError)} The folder listing contains no separate DCD/XTC per seed. The ZIPs are original archive links; their internal members have not been inspected. Download via authorized Google Drive directly on a local machine with sufficient disk space, then selectively import trajectory/topology files.</p><div class="n17-scroll"><table><thead><tr><th>Archive condition</th><th>Seed</th><th>Size</th><th>Direct Drive source</th></tr></thead><tbody>${data.archives.map(s=>`<tr><td>${esc(name(s))}</td><td>${s.seed}</td><td>${mb(s.bytes)}</td><td>${link(s.url,'Original ZIP')}</td></tr>`).join('')}</tbody></table></div></details>
 <details><summary>Method, provenance and validation limits</summary><ul>${data.limits.map(s=>`<li>${esc(s)}</li>`).join('')}</ul></details></section>`;
 const $=s=>container.querySelector(s);
 const showSystem=()=>{
  const s=data.systems[sel],v=s.parameterValidation;
  $('[data-system]').innerHTML=`<div class="n17-mini"><article><b>${fmt(s.particles)}</b><span>particles</span></article><article><b>${fmt(s.waterMolecules)}</b><span>water molecules</span></article><article><b>${s.netCharge_e} e</b><span>neutral system</span></article></div><p>OpenMM <strong>${esc(s.openmmVersion)}</strong> · ${s.periodicBox_nm.map((x,i)=>x[i].toFixed(3)).join(' × ')} nm box (serialized vectors) · ${fmt(s.constraints)} constraints</p>
   <div class="n17-fad">${s.fad.map(f=>`<article><span>Chain ${f.chain} · ${s.redox==='reduced'?'FADR':'FAD'}</span><b>${f.atoms} atoms · ${f.mass_Da.toFixed(3)} Da</b><small>${f.charge_e} e formal net partial charge · ${Object.entries(f.composition).map(([k,v])=>k+v).join(' ')}</small></article>`).join('')}</div>
   <div class="n17-scroll"><table><thead><tr><th>Force family</th><th>Serialized terms / parameters</th></tr></thead><tbody>${s.forces.map(f=>`<tr><td>${esc(f.name)}${f.type!==f.name?'<small>'+esc(f.type)+'</small>':''}</td><td>${termRows(f)}${f.cutoff?'<small>cutoff '+esc(f.cutoff)+' nm</small>':''}${f.energy?'<small>'+esc(f.energy)+'</small>':''}</td></tr>`).join('')}</tbody></table></div>
   <p class="n17-warn">Source parameter note: ${esc(v.parameter_note)}. Archived initial energy ${fmt(v.energy_kJ_mol,1)} kJ/mol; max force ${fmt(v.max_force_kJ_mol_nm,1)} kJ/mol/nm.</p>
   <details><summary>FAD per-atom mass and fixed partial charges</summary><div class="n17-scroll"><table><thead><tr><th>Chain</th><th>Atom</th><th>Mass (Da)</th><th>q (e)</th></tr></thead><tbody>${s.fad.flatMap(f=>f.atomParameters.map(a=>`<tr><td>${f.chain}</td><td>${esc(a.name)}</td><td>${fmt(a.mass_Da,3)}</td><td>${fmt(a.charge_e,6)}</td></tr>`)).join('')}</tbody></table></div></details>
   <details><summary>Verified source files, original SHA256</summary>${s.files.map(f=>`<p>${link(f.url,f.name)} · ${mb(f.bytes)}<code>${f.sha256}</code></p>`).join('')}</details>`;
 };
 const canvas=$('[data-solvent]'),ctx=canvas.getContext('2d');
 function redraw(){
  const slice=slices[sliceIndex], coords=slice.atoms.map(a=>{
    const [x,y,z]=a.xyz_A;const X=x*Math.cos(yaw)+z*Math.sin(yaw),Z=-x*Math.sin(yaw)+z*Math.cos(yaw);
    return [X,y*Math.cos(pitch)-Z*Math.sin(pitch),y*Math.sin(pitch)+Z*Math.cos(pitch)];
  });
  const radius=Math.max(1,...coords.map(x=>Math.hypot(...x)));const scale=Math.min(canvas.width,canvas.height)*.44/radius*zoom;
  const P=coords.map(([x,y,z])=>[canvas.width/2+x*scale,canvas.height/2-y*scale,z]);
  const visible=i=>{let a=slice.atoms[i];return !(a.role==='water'&&!$('[data-water]').checked||a.role==='protein'&&!$('[data-protein]').checked)};
  const charge=$('[data-charge]').checked;
  const gr=ctx.createRadialGradient(canvas.width*.45,canvas.height*.4,10,canvas.width/2,canvas.height/2,400);gr.addColorStop(0,'#18374b');gr.addColorStop(1,'#06131e');ctx.fillStyle=gr;ctx.fillRect(0,0,canvas.width,canvas.height);
  ctx.strokeStyle='#66d8ef55';ctx.lineWidth=1.3;ctx.beginPath();for(const [i,j] of slice.waterBonds)if(visible(i)){ctx.moveTo(P[i][0],P[i][1]);ctx.lineTo(P[j][0],P[j][1])}ctx.stroke();
  const order=P.map((p,i)=>i).sort((i,j)=>P[i][2]-P[j][2]);
  for(const i of order){if(!visible(i))continue;const [x,y,z]=P[i],a=slice.atoms[i];let col=roles[a.role];
    if(a.role==='water'&&a.element==='H')col='#e5f5ff';
    if(charge){const t=Math.min(1,Math.abs(a.q_e));col=a.q_e<0?`rgb(${Math.round(110+130*t)},${Math.round(180-130*t)},${Math.round(190-100*t)})`:`rgb(${Math.round(120-80*t)},${Math.round(180-30*t)},${Math.round(200+55*t)})`;}
    const rad=(a.role==='FAD'?4.4:a.role==='protein'?2.5:a.element==='H'?1.6:3)*zoom;
    ctx.globalAlpha=a.role==='protein'?.48:a.role==='water'?.78:1;
    ctx.fillStyle=col;ctx.beginPath();ctx.arc(x,y,rad,0,2*Math.PI);ctx.fill();
    if(a.role==='FAD'){ctx.strokeStyle='#fff2c080';ctx.lineWidth=.6;ctx.stroke();}
  }
  ctx.globalAlpha=1;ctx.fillStyle='#bacbd6';ctx.font='12px system-ui';ctx.fillText(charge?'Red = negative · Blue = positive fixed q':'Native FAD and solvent coordinates · orthographic projection',12,22);ctx.strokeStyle='#e3f2f9';ctx.beginPath();ctx.moveTo(12,canvas.height-17);ctx.lineTo(12+5*scale,canvas.height-17);ctx.stroke();ctx.fillText('5 Å',12,canvas.height-23);
  $('[data-slice-note]').innerHTML=`${slice.waterMolecules} exact water molecules · ${slice.atoms.length} atoms in displayed selection · ${link(slice.source.url,'Original checkpoint')}`;
 }
 $('[data-sys]').onchange=e=>{sel=+e.target.value;showSystem()};
 $('[data-slice]').onchange=e=>{sliceIndex=+e.target.value;redraw()};
 for(const key of ['water','protein','charge'])$('[data-'+key+']').onchange=redraw;
 $('[data-zoom]').oninput=e=>{zoom=+e.target.value;redraw()};
 $('[data-reset]').onclick=()=>{yaw=.3;pitch=.4;zoom=1;$('[data-zoom]').value=1;redraw()};
 canvas.onpointerdown=e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)};
 canvas.onpointermove=e=>{if(!drag)return;yaw+=(e.clientX-drag[0])*.009;pitch+=(e.clientY-drag[1])*.009;drag=[e.clientX,e.clientY];redraw()};
 canvas.onpointerup=canvas.onpointercancel=()=>{drag=null};
 showSystem();redraw();
 return {data,slices,dispose(){canvas.onpointerdown=canvas.onpointermove=canvas.onpointerup=canvas.onpointercancel=null;}};
}
