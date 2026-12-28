import assert from 'node:assert/strict';
import fs from 'node:fs';
import {exactGeometryRMS,comparison} from './dist/redox17.mjs';
const d=JSON.parse(fs.readFileSync(new URL('./dist/data/redox17.json',import.meta.url)));
const manifest=JSON.parse(fs.readFileSync(new URL('./redox17-source-manifest.json',import.meta.url)));
const near=(a,b,t=.00001)=>assert.ok(Math.abs(a-b)<t,`${a} != ${b}`);
assert.equal(d.runs.length,28);assert.equal(d.frames.length,52);assert.equal(d.atoms.length,64);assert.equal(d.tsIndex,31);assert.equal(d.coordinates.length,52);assert.equal(d.coordinates.every(f=>f.length===64),true);
const groups=d.runs.reduce((n,r)=>n+Object.keys(r.pop).length,0);assert.equal(groups,82);
const sum=a=>a.reduce((s,v)=>s+v,0),run=id=>d.runs.find(r=>r.id===id);
for(const r of d.runs){
 const s=manifest[r.id+'.out'];assert.equal(r.blob_sha,s.sha);assert.equal(r.coordinates.length,64);assert.ok(r.coordRMSA<.11);
 for(const p of Object.values(r.pop)){assert.equal(p.charge.length,64);assert.equal(p.spin.length,64);near(sum(p.charge),0,.005);near(sum(p.spin),1,.005);near(sum(p.groupCharge),sum(p.charge));near(sum(p.groupSpin),sum(p.spin));near(p.groupSpin[2],p.spin[38]);near(p.groupCharge[2],p.charge[38])}
}
for(const state of ['R','TS','P']){const rs=d.runs.filter(r=>r.state===state);assert.ok(rs.length>0);for(const r of rs)near(exactGeometryRMS(rs[0].coordinates,r.coordinates),0,.000001)}
const A=run('ts_from_r2react'),B=run('ts_from_r2prod');assert.equal(exactGeometryRMS(A.coordinates,B.coordinates),0);near((A.energyEh-B.energyEh)*627.509474,.320178,.00002);
near(A.pop.mulliken.groupSpin[0],.018997);near(B.pop.mulliken.groupSpin[0],.972779);near(run('r2scan_ts').pop.mulliken.groupSpin[0],.488661);
near(run('r2scan50_ts').relativeEnergyKcal,15.73155,.0001);near(run('r2scan_ts').relativeEnergyKcal,6.425946,.0001);near(run('ts_final_wb97mv').relativeEnergyKcal,15.64328,.0001);
const c=comparison(A,B,'mulliken','spin');assert.equal(c.delta.length,64);near(sum(c.delta),0,.0001);assert.ok(c.deltaLim>0.1);assert.equal(comparison(A,run('ts_final_wb97mv'),'hirshfeld','spin'),null);
for(const fr of d.frames){near(fr.qH,fr.d1-fr.d2,1e-12);assert.ok(fr.oo>2&&fr.oo<4);assert.ok(fr.angle>=0&&fr.angle<=180)}
near(d.frames[d.tsIndex].e,Math.max(...d.frames.map(x=>x.e)));assert.equal(d.archive.ircHash,manifest['irc_path.json'].sha);assert.ok(d.archive.gridSearchStatus.includes('No independently retrievable'));
console.log('redox17: original-source inventory, frame geometry, 28 runs, 82 population analyses, matched energies, 11 same-geometry TS branches, missingness and comparison checks passed.');
