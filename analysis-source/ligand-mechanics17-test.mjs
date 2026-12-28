import fs from 'node:fs';
import crypto from 'node:crypto';
import assert from 'node:assert/strict';
import {fieldAt,summarizeLead,pairedDifferences,mountLigandMechanics17} from './dist/ligand-mechanics17.mjs';
const p='dist/data/',read=q=>JSON.parse(fs.readFileSync(p+q+'.json','utf8')),d=read('ligand-mechanics17'),a=read('ensemble-audit');
const b=fs.readFileSync(p+d.binary.path),buffer=b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength),sha=f=>crypto.createHash('sha256').update(fs.readFileSync(p+f)).digest('hex');
assert.equal(d.frames.length,25);assert.equal(d.leads.length,56);assert.equal(d.canonical.length,548);
assert.equal(sha(d.binary.path),d.binary.sha256);for(const [f,h] of Object.entries(d.sources))assert.equal(sha(f),h);
let count=0,hold=0,paircount=0,offsets=[];
for(const L of d.leads){
 let ref=a.leads.find(l=>l.key===L.key);assert.equal(L.rows.length,49);assert.equal(L.parameterStatus.startsWith('UNVALIDATED'),true);
 for(const q of L.rows){
  const f=d.frames.find(f=>f.key===q.frame);assert.ok(f);
  assert.equal(f.nonRigidModes,3*f.nResidues-6);assert.ok(f.inverseResidual<1e-7);
  if(q.placement!=='archive'){let old=ref.groups[f.group][f.frame][q.placement];assert.equal(q.hardAtoms,old.hard);assert.ok(Math.abs(q.minGap-old.minGap)<.0002)}
  assert.equal(q.contacts.length,new Set(q.contacts.map(c=>c.residue)).size);
  assert.ok(q.contacts.every(c=>d.canonical.includes(c.residue)||['B:-2','B:-1','B:0'].includes(c.residue)));assert.ok(q.contacts.every(c=>c.distance<=4.5));
  if(q.status==='modeled'){
    assert.equal(q.hardAtoms,0);assert.equal(q.rigidRank,6);assert.ok(q.rigidResidual<1e-7);assert.ok(q.contacts.length>=7&&q.constraintRank>0);assert.equal(q.values.length,3);
    offsets.push(q.byteOffset);count++;
    let prev=null;
    for(let i=0;i<3;i++){
      let field=fieldAt(d,buffer,q,i),v=q.values[i];assert.equal(field.length,548);
      assert.ok([...field].every(v=>Number.isNaN(v)||v>=0&&v<=100+1e-5));
      if(prev)assert.ok([...field].every((x,j)=>Number.isNaN(x)||x+1e-6>=prev[j]));prev=field;
      assert.ok(v.globalPctReduction>=0&&v.globalPctReduction<=100);assert.ok(v.seamPctReduction>=0&&v.seamPctReduction<=100);
      assert.ok(Object.values(v.regions).every(z=>z.n>0&&z.before>=z.after&&z.after>=0&&z.pctReduction>=0&&z.pctReduction<=100));
      assert.ok(Object.values(v.loadResponsePctChange).every(z=>Object.values(z).every(Number.isFinite)));
      if(i>0)assert.ok(v.seamPctReduction+1e-6>=q.values[i-1].seamPctReduction);
    }
  }else {assert.equal(fieldAt(d,buffer,q,1),null);assert.equal(q.byteOffset,undefined);hold++}
 }
 let pairs=pairedDifferences(L,'FAD loop',1);assert.equal(pairs.length,24);paircount+=pairs.filter(p=>Number.isFinite(p.diff)).length;
 assert.equal(summarizeLead(L,'FAD loop').total,49);assert.equal(summarizeLead(L,'FAD loop',1,'archive').total,1);
}
assert.equal(count+hold,56*49);assert.equal(offsets.length*3*548*4,b.length);assert.deepEqual(offsets.sort((a,b)=>a-b),Array.from({length:count},(_,i)=>i*3*548*4));
const R=d.leads.find(q=>q.id==='RA608');const qa=R.rows.find(q=>q.frame==='archive');assert.ok(qa.directSolveRelativeError<1e-8&&Number.isFinite(qa.directSolveRelativeError));
console.log('PASS geometry recheck, free rigid ligand elimination, direct matched solve, monotone trace reduction, binary offsets, missingness, source digests:',count,'modeled',hold,'held',paircount,'matched global/local pairs');
for(const id of ['RA608','R501','CAT_DE_014','DE05']){
 let L=d.leads.find(x=>x.id===id),r=L.rows.find(q=>q.frame==='archive'); console.log(id,r.status, r.values?.[1].regions['FAD loop'],r.values?.[1].regions.CTD,'dimer opening',r.values?.[1].seamPctReduction,'model placements',summarizeLead(L,'FAD loop').n);
}
// Exercise the mount paths on a deterministic DOM event/test double. Real browser integration
// remains parent QA; this smoke catches missing selectors, state, row and callback logic.
class Stub {
 constructor(){this.innerHTML='';this.value='';this.listeners={};this.classList={add(){}};this.children=new Map()}
 querySelector(q){if(!this.children.has(q))this.children.set(q,new Stub());return this.children.get(q)}
 addEventListener(k,f){this.listeners[k]=f}
 removeEventListener(k){delete this.listeners[k]}
 contains(){return true}
 scrollIntoView(){}
}
const oldfetch=globalThis.fetch;
globalThis.fetch=async url=>({ok:true,json:async()=>d,arrayBuffer:async()=>buffer});
let root=new Stub(),opens=[],selected=[];
let inst=mountLigandMechanics17(root,{openPage:(...a)=>opens.push(a),onSelect:k=>selected.push(k)});
await inst.ready;
const E=k=>root.querySelector('[data-lm17='+k+']');
assert.match(E('gate').innerHTML,/RA608/);
assert.match(E('detail').innerHTML,/Residue-level compliance map/);
assert.match(E('sensitivity').innerHTML,/checkpoint pairs/);
function change(k,v){let e=E(k);e.value=v;e.onchange()}
function click(action,ds={}){root.listeners.click({target:{closest:()=>({dataset:{lm17Action:action,...ds}})}})}
change('strength','2');assert.match(E('detail').innerHTML,/global trace reduction/);
const held=R.rows.find(q=>q.status!=='modeled');change('frame',held.frame);change('placement',held.placement);assert.match(E('detail').innerHTML,/No compliance estimate admitted/);
const modeled=R.rows.find(q=>q.status==='modeled'&&q.frame!=='archive');click('selectFrame',{frame:modeled.frame,placement:modeled.placement});assert.match(E('detail').innerHTML,/Residue-level compliance map/);
click('residue',{key:'A:134'});assert.equal(selected.at(-1),'A:134');assert.match(E('detail').innerHTML,/A:134 currently shows/);
click('workbench');assert.equal(opens.at(-1)[0],'workbench');assert.equal(opens.at(-1)[1].residue,'A:134');assert.equal(opens.at(-1)[1].placement,modeled.placement);
click('selectLead',{key:d.leads.find(q=>q.id==='R501').key});assert.match(E('gate').innerHTML,/R501/);change('group','archive');assert.match(E('ranking').innerHTML,/1\/1/);
inst.stop();assert.equal(root.listeners.click,undefined);globalThis.fetch=oldfetch;
console.log('PASS module mount, lead/frame/strength/placement selectors, held state, linked residue/workbench, summary/ranking, cleanup.');
