const $=id=>document.getElementById(id);
const F_RING=new Set(['N1','C2','O2','N3','C4','O4','C4X','N5','C5X','C6','C7','C7M','C8','C8M','C9','C9A','N10','C10']);
const NAD_RING=new Set(['N1N','C2N','C3N','C4N','C5N','C6N','C7N','O7N','N7N']);
const colors={FAD:'#ffce73',NAD:'#75e6dc',DQN:'#ff8ebc'};
const fmt=(n,p=2)=>n==null?'Not modeled':Number(n).toFixed(p);
const esc=s=>String(s).replace(/[&<>"']/g,k=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[k]));
const data=await fetch('./data/xfel-cofactor-geometry.json').then(r=>{if(!r.ok)throw Error('Data unavailable: '+r.status);return r.json()}).catch(err=>{$('status').textContent=err.message;$('status').className='status-error';return null});
if(data){
 const keyed=Object.fromEntries(data.slots.map(r=>[r.id,r]));
 const sources=Object.fromEntries(data.sources.map(r=>[r.id,r]));
 const label=r=>r.pdb+' · FAD '+r.chain+' · '+(r.ligandName?r.ligandName+' '+r.ligandChain:'no assigned ligand');
 const setOptions=id=>{$(id).innerHTML=data.slots.map(r=>'<option value="'+r.id+'">'+esc(label(r))+'</option>').join('')};
 setOptions('left');setOptions('right');
 $('matrix-id').innerHTML=data.sources.map(r=>'<option value="'+r.id+'">'+esc(r.title+' · '+r.id)+'</option>').join('');
 $('left').value='9EZR-D-D';$('right').value='9ID0-D-D';$('matrix-id').value='9EZT';
 const ringOnly=()=> $('ring-only').checked;
 let selectedAtom={left:null,right:null};
 function rotate(atom){
    let [x,y,z]=atom.slice(1,4),ry=+$('yaw').value*Math.PI/180,rx=+$('pitch').value*Math.PI/180;
    const a=x*Math.cos(ry)+z*Math.sin(ry),c=-x*Math.sin(ry)+z*Math.cos(ry),b=y*Math.cos(rx)-c*Math.sin(rx),d=y*Math.sin(rx)+c*Math.cos(rx);
    const scale=+$('zoom').value;
    return {x:250+a*scale,y:158-b*scale,z:d}
 }
 function draw(side,row){
    const groups=[['FAD',row.cofactor],...(row.ligandName?[[row.ligandName,row.ligand]]:[])];
    const marks=[],lines=[];
    for(const [kind,original] of groups){
      const chosen=original.filter(a=>!ringOnly()||kind==='DQN'||(kind==='FAD'?F_RING:NAD_RING).has(a[0]));
      const byName=Object.fromEntries(chosen.map(a=>[a[0],a]));
      const coords=Object.fromEntries(chosen.map(a=>[a[0],rotate(a)]));
      for(const [a,b] of data.connectivity[kind].bonds){
        if(!byName[a]||!byName[b])continue;
        let p=coords[a],q=coords[b];
        lines.push({z:(p.z+q.z)/2,svg:'<line x1="'+p.x+'" y1="'+p.y+'" x2="'+q.x+'" y2="'+q.y+'" stroke="'+colors[kind]+'" stroke-opacity=".62" stroke-width="2.3"/>'});
      }
      for(const a of chosen){
        const p=coords[a[0]],key=(kind==='FAD'&&a[0]==='N5')||(kind===row.ligandName&&a[0]===row.pair?.to);
        const active=selectedAtom[side]?.kind===kind&&selectedAtom[side]?.name===a[0];
        marks.push({z:p.z,svg:'<circle cx="'+p.x+'" cy="'+p.y+'" r="'+(key||active?5.6:3.5)+'" stroke="'+(active?'#fff':key?'#fff5d9':'#0b1723')+'" stroke-width="'+(key||active?1.8:.7)+'" fill="'+colors[kind]+'" tabindex="0" role="button" aria-label="'+kind+' '+esc(a[0])+'" data-kind="'+kind+'" data-name="'+esc(a[0])+'"><title>'+kind+' '+esc(a[0])+' · occupancy '+a[5]+' · B '+a[6]+' Å²</title></circle>'+ (key?'<text x="'+(p.x+7)+'" y="'+(p.y-8)+'" fill="#fff" font-size="12" pointer-events="none">'+kind+' '+a[0]+'</text>':'')})
      }
    }
    if(row.pair){
      const n=rotate(row.cofactor.find(a=>a[0]==='N5')),q=rotate(row.ligand.find(a=>a[0]===row.pair.to));
      lines.push({z:10000,svg:'<line x1="'+n.x+'" y1="'+n.y+'" x2="'+q.x+'" y2="'+q.y+'" stroke="#fff" stroke-width="1.5" stroke-dasharray="5 4" pointer-events="none"/><text x="'+((n.x+q.x)/2+5)+'" y="'+((n.y+q.y)/2+14)+'" fill="white" font-size="12" paint-order="stroke" stroke="#08131e" stroke-width="3">'+fmt(row.pair.angstrom)+' Å</text>'});
    }
    const bar=5*+$('zoom').value;
    const svg='<svg viewBox="0 0 500 320" role="group" aria-label="'+esc(label(row))+' atom projection"><path d="M10 296h'+bar+'" stroke="#fff" stroke-width="2"/><text x="10" y="312" fill="#fff" font-size="11">5 Å</text>'+lines.sort((a,b)=>a.z-b.z).map(x=>x.svg).join('')+marks.sort((a,b)=>a.z-b.z).map(x=>x.svg).join('')+'</svg>';
    $(side+'-view').innerHTML=svg;
 }
 function details(side,row){
    const src=sources[row.pdb];
    $(side+'-source').innerHTML='<a href="'+src.url+'">'+row.pdb+'</a> · '+fmt(src.resolution)+' Å resolution · '+esc(src.title);
    const cards=[
      ['Atom-pair distance',row.pair?fmt(row.pair.angstrom)+' Å':'Not modeled',row.pair?'N5 ↔ '+row.pair.to:'No ligand assigned by nearest geometry'],
      ['Ring angle',row.planeAngle==null?'Not modeled':fmt(row.planeAngle,1)+'°','Acute angle between least-squares ring planes'],
      ['Ligand occupancy',row.ligandOcc?row.ligandOcc.map(x=>fmt(x)).join('–'):'Not modeled','Deposited minimum–maximum, not population fraction'],
      ['Ligand mean B',row.ligandB==null?'Not modeled':fmt(row.ligandB,1)+' Å²','Mean over deposited heavy atoms; FAD N5 occupancy '+fmt(row.n5Occupancy)]
    ];
    $(side+'-metrics').innerHTML=cards.map(([a,b,c])=>'<div>'+a+'<b>'+b+'</b>'+c+'</div>').join('');
    $(side+'-contacts').innerHTML=row.contacts.length?'<p class="muted">Minimum ring-atom to residue-heavy-atom distances ≤ 4.5 Å; no hydrogen-bond or interaction-energy inference.</p><table><thead><tr><th>Residue</th><th>Atom pair</th><th>Å</th></tr></thead><tbody>'+row.contacts.map(c=>'<tr><td>'+esc(c.res)+'</td><td>'+esc(c.ligandAtom)+' ↔ '+esc(c.proteinAtom)+'</td><td>'+fmt(c.distance)+'</td></tr>').join('')+'</tbody></table>':'<p class="muted">No assigned NAD/DQN ring contacts to display.</p>';
    const pick=selectedAtom[side], group=pick?.kind==='FAD'?row.cofactor:row.ligand;
    const a=pick&&group.find(a=>a[0]===pick.name);
    $(side+'-atom').textContent=a?pick.kind+' '+a[0]+' · element '+a[4]+' · occupancy '+fmt(a[5])+' · B factor '+fmt(a[6])+' Å² · altloc '+(a[7]||'none')+' · local position '+a.slice(1,4).map(x=>fmt(x)).join(', ')+' Å':'Select any displayed atom to inspect its deposited metadata.';
 }
 function render(){
    for(const id of ['yaw','pitch','zoom'])$(id+'-value').textContent=$(id).value+(id==='zoom'?'':'°');
    let l=keyed[$('left').value],r=keyed[$('right').value];
    for(const [side,row] of [['left',l],['right',r]]){draw(side,row);details(side,row)}
    const sameType=l.pair&&r.pair&&l.ligandName===r.ligandName;
    $('difference').textContent=sameType?'Right minus left: Δ distance '+fmt(r.pair.angstrom-l.pair.angstrom)+' Å; Δ acute ring angle '+fmt(r.planeAngle-l.planeAngle,1)+'°. '+(l.pdb!==r.pdb&&l.delay===r.delay&&l.delay==='0.3 s'?'These are alternative refinements, not molecular motion.':'Descriptive comparison only; not a kinetic estimate.'):'Distances are shown individually. NAD C4N and closest DQN ring C are distinct metrics; a missing ligand has no distance.';
 }
 function pick(side,node){
     if(!node?.dataset?.kind)return;
     selectedAtom[side]={kind:node.dataset.kind,name:node.dataset.name};render()
 }
 for(const side of ['left','right']){
     $(side).addEventListener('change',()=>{selectedAtom[side]=null;render()});
     const panel=$(side+'-view');panel.addEventListener('click',e=>pick(side,e.target));panel.addEventListener('keydown',e=>{if(['Enter',' '].includes(e.key)){e.preventDefault();pick(side,e.target)}});
 }
 for(const id of ['yaw','pitch','zoom','ring-only'])$(id).addEventListener('input',render);
 $('reset').addEventListener('click',()=>{$('yaw').value=24;$('pitch').value=20;$('zoom').value=14;render()});
 const presets={early:['9EZR-D-D','9ID0-D-D'],chain:['9EZR-A-A','9EZR-B-B'],late:['9EZT-D-C','1DXO-A-A'],apo:['9EZQ-A-none','9EZR-A-A']};
 for(const b of document.querySelectorAll('[data-preset]'))b.addEventListener('click',()=>{[$('left').value,$('right').value]=presets[b.dataset.preset];selectedAtom={left:null,right:null};render()});
 function matrix(){
    const m=data.matrices.find(m=>m.id===$('matrix-id').value);
    $('matrix').innerHTML=m.ligands.length?'<table><thead><tr><th>Deposited ligand</th>'+['A','B','C','D'].map(c=>'<th>FAD '+c+'</th>').join('')+'<th>Inspect nearest pair</th></tr></thead><tbody>'+m.ligands.map(l=>'<tr><td>'+l.name+' '+l.chain+' · altloc '+(l.alt||'none')+'</td>'+['A','B','C','D'].map(c=>'<td class="num '+(c===l.closestFAD?'nearest':'')+'">'+fmt(l.distances[c])+'<div class="smallbar" style="width:'+Math.max(4,100/(1+l.distances[c]/5))+'%"></div></td>').join('')+'<td><button data-select="'+m.id+'-'+l.closestFAD+'-'+l.chain+'">Compare →</button></td></tr>').join('')+'</tbody></table>':'<p>No deposited NAD or DQN ligands in this structure. Cofactors remain selectable above.</p>';
 }
 $('matrix-id').addEventListener('change',matrix);
 $('matrix').addEventListener('click',e=>{let id=e.target.dataset.select;if(keyed[id]){$('right').value=id;selectedAtom.right=null;render();$('right').focus()}});
 const rows=data.slots.filter(r=>r.pair);
 $('all').innerHTML='<table><thead><tr><th>Deposit &amp; delay</th><th>FAD</th><th>Ligand author chain</th><th>Pair / Å</th><th>Plane angle</th><th>Occupancy</th><th>B / Å²</th><th>Inspect</th></tr></thead><tbody>'+rows.map(r=>'<tr><td><a href="'+sources[r.pdb].url+'">'+r.pdb+'</a> · '+r.delay+'</td><td>'+r.chain+'</td><td>'+r.ligandName+' '+r.ligandChain+'</td><td>'+r.pair.to+' / '+fmt(r.pair.angstrom)+'</td><td>'+fmt(r.planeAngle,1)+'°</td><td>'+r.ligandOcc.join('–')+'</td><td>'+fmt(r.ligandB,1)+'</td><td><button data-select="'+r.id+'">Compare →</button></td></tr>').join('')+'</tbody></table>';
 $('all').addEventListener('click',e=>{let id=e.target.dataset.select;if(keyed[id]){$('right').value=id;selectedAtom.right=null;render();$('right').focus()}});
 const csv=[['deposit','delay','fad_author_chain','ligand','ligand_author_chain','pair_ligand_atom','distance_angstrom','angle_deg','occupancy_min','occupancy_max','mean_B_angstrom_squared'],...rows.map(r=>[r.pdb,r.delay,r.chain,r.ligandName,r.ligandChain,r.pair.to,r.pair.angstrom,r.planeAngle,...r.ligandOcc,r.ligandB])].map(x=>x.join(',')).join('\n')+'\n';
 $('download-csv').href=URL.createObjectURL(new Blob([csv],{type:'text/csv'}));
 matrix();render();$('status').textContent='Loaded '+data.sources.length+' public coordinate deposits, '+data.slots.length+' cofactor/ligand views, '+rows.length+' modeled ligand placements. Distances computed from deposited coordinates; source checksums in JSON.';
}
