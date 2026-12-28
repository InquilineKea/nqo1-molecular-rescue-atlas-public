import assert from 'node:assert/strict';
import fs from 'node:fs';
const html=fs.readFileSync('dist/index.html','utf8'), app=fs.readFileSync('dist/app.mjs','utf8');
const ids=['confspace','frontier','suppressor','fingerprints','calibration'];
for(const id of ids){
 assert.equal((html.match(new RegExp('id="'+id+'"','g'))||[]).length,1,id);
 assert.ok(html.includes('data-page="'+id+'"'),id+' navigation');
 assert.ok(app.includes(id+":'validation'"),id+' category');
}
for(const name of ['conformation','frontier','suppressor','fingerprints','calibration']){
 assert.ok(fs.existsSync('dist/'+name+'.mjs'));
 assert.ok(fs.existsSync('dist/'+name+'.css'));
 assert.ok(html.includes('href="'+name+'.css"'));
 const section=fs.readFileSync('dist/'+name+'-section.html','utf8');
 const innerIds=[...section.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);
 for(const id of innerIds)assert.equal((html.match(new RegExp('id="'+id+'"','g'))||[]).length,1,'duplicate '+id);
}
assert.ok(app.includes('openAtlas'));
console.log('PASS: all five validation pages, unique new DOM IDs, grouped navigation, source and stylesheet links.');
