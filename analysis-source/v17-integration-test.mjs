import fs from 'node:fs';
import assert from 'node:assert/strict';
import {mountEvidenceStudio17,lazyResearchLab} from './dist/evidence-studio17.mjs';
const html=fs.readFileSync('dist/index.html','utf8'),app=fs.readFileSync('dist/app.mjs','utf8'),wb=fs.readFileSync('dist/workbench.mjs','utf8');
const pages=['evidence17','native17','multiscale17','ligandmechanics17','dynamic17','redox17'];
for(const id of pages){
 assert.equal((html.match(new RegExp('id="'+id+'"','g'))||[]).length,1,id+' section');
 assert.ok(html.includes('data-page="'+id+'"'),id+' navigation');
 assert.ok(app.includes(id+":'research17'"),id+' category');
 assert.ok(app.slice(app.lastIndexOf("const initial")).includes("'"+id+"'"),id+' deep link');
}
const entries={native17:['native-recovery17','mountNativeRecovery17'],multiscale17:['multiscale17','mountMultiscale17'],ligandmechanics17:['ligand-mechanics17','mountLigandMechanics17'],dynamic17:['dynamic-allostery17','mountDynamicAllostery17'],redox17:['redox17','mountRedox17']};
for(const [id,[file,fn]] of Object.entries(entries)){
 const m=await import('./dist/'+file+'.mjs');assert.equal(typeof m[fn],'function',id+' mount');
 assert.ok(fs.existsSync('dist/'+file+'.css'),'style '+file);
 assert.ok(html.includes('href="'+file+'.css"'),'linked CSS '+file);
}
for(const mode of ['native','multiscale']){
 assert.ok(html.includes('data-wb-mode="'+mode+'"'));assert.ok(wb.includes("mode==='"+mode+"'"));assert.ok(wb.includes(mode+"Scene("));
}
let clickRecord=[], fake={innerHTML:'',querySelectorAll(){return pages.slice(1).map(id=>({dataset:{r17:id},set onclick(f){f()}}))}};
mountEvidenceStudio17(fake,{openPage:id=>clickRecord.push(id)});
assert.deepEqual(clickRecord,pages.slice(1));for(const p of pages.slice(1))assert.ok(fake.innerHTML.includes('data-r17="'+p+'"'));
const ids=[...html.matchAll(/\bid="([^"]+)"/g)].map(m=>m[1]);const dup=ids.filter((x,i)=>ids.indexOf(x)<i);assert.equal(dup.length,0,dup.join(','));
assert.equal(typeof lazyResearchLab,'function');console.log('PASS v17 navigation, exact module entry points, CSS, six deep links, clickable evidence studio, native/multiscale viewport bridge, unique DOM IDs.');
