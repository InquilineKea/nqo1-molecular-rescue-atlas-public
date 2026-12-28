import assert from 'node:assert/strict';
import fs from 'node:fs';
import {encodeLigandPdb,encodeProteinPdb} from '../docs/full/workbench-renderer.mjs';
const d=n=>JSON.parse(fs.readFileSync(new URL('../docs/full/data/'+n+'.json',import.meta.url)));
const base=d('aa-archive'),ref=d('structure-archive'),pairs=d('matched-pairs').filter(p=>p.frame==='same archived receptor'&&p.coords);
assert.equal(pairs.length,55);
assert.equal(base.atoms.length,4308);
assert.equal(Array.from(new Set(base.atoms.map(a=>a[4]))).sort().join(''),'AB');
for(const f of base.ligands){const a=ref.ligands.find(x=>x.name===f.name);assert.deepEqual(a.atoms,f.atoms);assert.equal(a.bonds.length,58);assert.match(encodeLigandPdb({...f,bonds:a.bonds}),/CONECT/)}
for(const p of pairs){for(const side of ['parent','candidate']){let a=p.coords[side],b=p.coords[side+'Bonds'];assert(a.every(x=>x.length>=4&&x.slice(0,3).every(Number.isFinite)));assert(b.every(([i,j])=>i>=0&&j>=0&&i<a.length&&j<a.length));assert.match(encodeLigandPdb({name:side,atoms:a,bonds:b}),/CONECT/)}
let rms=Math.sqrt(p.map.reduce((s,[a,b])=>s+p.coords.parent[a-1].slice(0,3).reduce((v,x,i)=>v+(x-p.coords.candidate[b-1][i])**2,0),0)/p.map.length);assert(Math.abs(rms-p.nativeRmsd)<.002,p.id)}
assert.match(encodeProteinPdb(base),/HELIX/);console.log('PASS 55 native pairs, 4,308 receptor atoms, both named FAD bond maps and all mapped native RMSDs');
