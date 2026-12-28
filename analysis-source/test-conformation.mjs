import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import { METRICS, prepareLandscape, metricValue, buildBins } from './dist/conformation.mjs';
const data=JSON.parse(readFileSync('dist/data/trajectory.json','utf8')),p=prepareLandscape(data);
assert.equal(p.rows.length,640);assert.equal(p.states.length,8);assert.equal(p.checkpoints.size,24);assert.equal(p.rows.filter(r=>r.checkpoint).length,24);
assert.equal(new Set(p.rows.map(r=>r.id)).size,640);
for(const s of p.states){assert.equal(s.rows.length,80);assert.equal(new Set(s.rows.map(r=>r.seed)).size,2);for(const r of s.rows)for(const k in METRICS)for(const c of ['A','B','mean'])assert.ok(Number.isFinite(metricValue(r,k,c)),[r.id,k,c].join(' '))}
for(let n of [6,10,15]){const pts=p.rows.map(r=>({x:metricValue(r,'N5_loop127_A'),y:metricValue(r,'K271_NZ_sasa_A2')})),extent={xmin:Math.min(...pts.map(x=>x.x)),xmax:Math.max(...pts.map(x=>x.x)),ymin:Math.min(...pts.map(x=>x.y)),ymax:Math.max(...pts.map(x=>x.y))};const b=buildBins(pts,extent,n);assert.equal(b.reduce((t,r)=>t+r.n,0),640);assert.ok(Math.abs(b.reduce((t,r)=>t+r.p,0)-1)<1e-10);assert.ok(b.filter(r=>!r.n).every(r=>r.log===null));assert.ok(b.filter(r=>r.n).every(r=>Math.abs(r.log+Math.log(r.p))<1e-10))}
const median=x=>{let a=x.sort((x,y)=>x-y);return(a[Math.floor((a.length-1)/2)]+a[Math.ceil((a.length-1)/2)])/2};
for(const s of p.states){let val=[12217,84743].map(seed=>{let r=s.rows.filter(p=>p.seed===seed);return ['N5_loop127_A','K271_NZ_sasa_A2','interprotomer_contacts_fraction','ctd_core_A'].map(k=>median(r.map(p=>metricValue(p,k))).toFixed(3))});console.log(s.label,JSON.stringify(val),s.rows.filter(p=>p.checkpoint).length)}
console.log('PASS: 640 distinct rows; 16 replicas; 24 exact checkpoint joins; all metrics finite; every displayed bin count and normalized share conserved.')
// Exercise the rendered UI controller at its public init entry point with a
// deterministic lightweight DOM stub (full browser preview handled by parent).
const controls=new Map(),defaults={cfChain:'mean',cfMode:'occupancy',cfBins:'10',cfWindow:'all'};
globalThis.document={getElementById(id){if(!controls.has(id)) controls.set(id,{value:defaults[id]??'',innerHTML:'',href:''});return controls.get(id)}};
globalThis.fetch=async()=>({ok:true,json:async()=>data});
const {makeConformation}=await import('./dist/conformation.mjs');
let opened='';const lab=makeConformation({openPage:id=>opened=id});await lab.init();
const el=id=>controls.get(id);
assert.match(el('cfPlots').innerHTML,/80 summaries · 2 seeds/);assert.match(el('cfTable').innerHTML,/10\.57/);assert.match(el('cfInspection').innerHTML,/Exact atomic checkpoint recovered/);
el('cfMode').value='log';el('cfMode').onchange();assert.match(el('cfMeaning').innerHTML,/Not free energy/);assert.match(el('cfScale').innerHTML,/rarer occupied bins/);
el('cfB').value='oxidized|P187S_H80R_E247Q_holo';el('cfB').onchange();assert.match(el('cfPlots').innerHTML,/0 exact checkpoints/);el('cfFrame').value='oxidized|P187S_H80R_E247Q_holo|12217|155';el('cfFrame').onchange();assert.match(el('cfInspection').innerHTML,/Numerical summary only/);
el('cfWindow').value='late';el('cfWindow').onchange();assert.match(el('cfPlots').innerHTML,/40 summaries · 2 seeds/);
el('cfTrajectory').onclick();assert.equal(opened,'trajectory');lab.stop();
console.log('PASS: public init renders real default plots, log mode, summary-only suppressor, late window, linked route.');
