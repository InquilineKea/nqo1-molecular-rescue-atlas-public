import fs from 'node:fs';
import assert from 'node:assert/strict';
import {buildPlot,csvMeasurements} from './dist/calibration.mjs';
const data=JSON.parse(fs.readFileSync(new URL('./dist/data/calibration.json',import.meta.url)));
const leads=JSON.parse(fs.readFileSync(new URL('./dist/data/leads.json',import.meta.url)));
assert.equal(data.datasets.length,26);
assert.equal(new Set(data.datasets.map(d=>d.id)).size,26);
assert.equal(data.datasets.flatMap(d=>d.points).length,99);
for(const d of data.datasets){
 assert.ok(data.sources[d.source]?.doi);
 assert.ok(d.unit&&d.locator&&d.method);
 for(const scale of ['linear','log']) assert.ok(!/\bNaN\b|\bInfinity\b/.test(buildPlot(d,scale)));
}
const pts=id=>data.datasets.find(d=>d.id===id).points;
assert.equal(pts('bp_mena_eff')[3].value/pts('bp_mena_eff')[2].value,30/9);
assert.equal(pts('sup247_kd')[5].value,10);
assert.equal(pts('sup80_kd')[1].bound,'<');
assert.equal(pts('nam_ki')[2].value,null);
assert.equal(pts('sup80_fad')[2].value,3);
assert.equal(pts('sup247_fad')[3].value,6);
assert.equal(leads.find(l=>l.key==='SKZKXVWQIHWABR-UHFFFAOYSA-N').id,'BPPSA');
assert.equal(leads.find(l=>l.key==='DFPAKSUCGFBDDF-UHFFFAOYSA-N').id,'H4593');
assert.ok(!leads.filter(l=>['SKZKXVWQIHWABR-UHFFFAOYSA-N','DFPAKSUCGFBDDF-UHFFFAOYSA-N'].includes(l.key)).some(l=>l.pose));
assert.equal(csvMeasurements(data).split('\n').length,100);
console.log('Calibration PASS: 26 panels, 99 measurement rows, exact aliases, explicit missing/censored values, chart scales, CSV');
