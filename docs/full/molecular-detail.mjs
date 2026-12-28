import {dist,centroid,CPK} from './model.mjs';
const VDW={C:1.70,N:1.55,O:1.52,S:1.80,P:1.80,F:1.47,Cl:1.75,Br:1.85};
const COV={C:.76,N:.71,O:.66,S:1.05,P:1.07,F:.57,Cl:1.02,Br:1.2};
const key=(r)=>r.key;
export function prepAtomic(pos,labels,res){
 const lookup=new Map(res.map((r,i)=>[r.key,i])),by=new Map(),bonds=[],owner=labels.map(a=>lookup.get(a.key)??-1);
 labels.forEach((a,i)=>{let list=by.get(a.key)||[];list.push(i);by.set(a.key,list)});
 function maybe(i,j){const ei=labels[i].element,ej=labels[j].element,d=dist(pos[i],pos[j]);if(d>.63&&d<=(COV[ei]||.8)+(COV[ej]||.8)+.31)bonds.push([i,j])}
 for(let ids of by.values())for(let i=0;i<ids.length;i++)for(let j=i+1;j<ids.length;j++)maybe(ids[i],ids[j]);
 for(let i=1;i<res.length;i++){let a=res[i-1],b=res[i];if(a.chain!==b.chain||a.n+1!==b.n)continue;let c=(by.get(a.key)||[]).find(j=>labels[j].atom==='C'),n=(by.get(b.key)||[]).find(j=>labels[j].atom==='N');if(c!==undefined&&n!==undefined)maybe(c,n)}
 return {owner,bonds,labels,base:pos};
}
export function normalAtomic(m){let labels=m.atoms.map(a=>({key:a[4]+':'+a[5],element:a[3],atom:a[7]}));return prepAtomic(m.atoms.map(a=>a.slice(0,3)),labels,m.residues)}
// Keep each residue as a rigid group whose Cα follows the elastic-network vector.
// This is a display transport only; internal coordinates are not simulated.
export function transport(atom,rest,now){return atom.base.map((p,i)=>{let j=atom.owner[i];return j<0?p:p.map((v,k)=>v+now[j][k]-rest[j][k])})}
export function focusTarget(panel,focus){if(focus==='all')return {};if(focus==='fad'){let l=(panel.ligands||[]).find(l=>l.name.startsWith('FAD'));if(l)return {center:centroid(l.atoms),rad:15}}let i=panel.res.findIndex(r=>r.key===focus);return i>=0?{center:panel.rest[i],rad:16}:{}}
export function displacementColor(d,lim){let t=Math.min(1,d/Math.max(.01,lim));let r=Math.round(55+200*t),g=Math.round(164+55*t-100*t*t),b=Math.round(220-175*t);return '#'+[r,g,b].map(x=>Math.max(0,Math.min(255,x)).toString(16).padStart(2,'0')).join('')}
export function atomVisual(panel,opts,pr,scale,col){
 let arr=[],r=panel.atomic,xyz=panel.heavy;if(!r||!xyz||opts.repr==='ribbon')return arr;
 let isFull=opts.repr==='space'||opts.repr==='sticks',lig=(panel.ligands||[]).filter(l=>l.name!=='FAD').flatMap(l=>l.atoms),focus=opts.focus?.includes(':')?panel.res.findIndex(r=>r.key===opts.focus):-1;
 let hot=new Set(panel.res.map((res,i)=>[res,i]).filter(([res,i])=>focus>=0?dist(panel.rest[i],panel.rest[focus])<=10:([80,127,162,187,247,262,271].some(n=>Math.abs(res.n-n)<=1)||panel.anchors?.has(i)||dist(panel.pos[i],panel.rest[i])>.6||lig.some(a=>dist(a,panel.rest[i])<6))).map(a=>a[1]));
 let use=i=>(!opts.cut||dist(xyz[i],opts.center)<=opts.cut)&&(isFull||hot.has(r.owner[i])),color=i=>{let a=r.labels[i],j=r.owner[i],rr=panel.res[j];if(opts.color==='motion'&&rr)return displacementColor(dist(panel.pos[j],panel.rest[j]),opts.limit);if(opts.color==='element'||a.element!=='C')return CPK[a.element]||'#abb9c7';return rr?col(rr):'#b6c7c9'};
 for(let i=0;i<xyz.length;i++){if(!use(i))continue;let p=pr(xyz[i]),e=r.labels[i].element,rad=opts.repr==='space'?(VDW[e]||1.65):.37;arr.push({z:p[2],p,r:Math.max(1,Math.min(30,scale*rad*p[3])),color:color(i),opacity:opts.repr==='space'?1:.93,kind:'bead'})}
 if(opts.repr!=='space')for(let [i,j] of r.bonds){if(!use(i)||!use(j))continue;let a=pr(xyz[i]),b=pr(xyz[j]),mid=a.map((v,k)=>(v+b[k])/2),w=Math.max(1,scale*.29);arr.push({z:(a[2]+mid[2])/2,a,b:mid,ww:w,color:color(i),opacity:.89,kind:'bond'},{z:(b[2]+mid[2])/2,a:mid,b,ww:w,color:color(j),opacity:.89,kind:'bond'})}
 return arr;
}
