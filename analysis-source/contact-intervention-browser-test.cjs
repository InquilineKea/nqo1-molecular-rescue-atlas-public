const assert=require('node:assert/strict');
(async()=>{const port=process.env.CDP_PORT||'18941',host='http://127.0.0.1:'+port;
const tab=await(await fetch(host+'/json/new?about:blank',{method:'PUT'})).json(),ws=new WebSocket(tab.webSocketDebuggerUrl);await new Promise(r=>ws.onopen=r);let id=0,pending=new Map,errors=[];ws.onmessage=e=>{let m=JSON.parse(e.data);if(m.id){let q=pending.get(m.id);if(q){pending.delete(m.id);m.error?q.reject(m.error):q.resolve(m.result)}}else if(m.method==='Runtime.exceptionThrown')errors.push(m.params.exceptionDetails.exception?.description||m.params.exceptionDetails.text)};
const call=(method,params={})=>new Promise((resolve,reject)=>{pending.set(++id,{resolve,reject});ws.send(JSON.stringify({id,method,params}))});
const js=async expression=>{let r=await call('Runtime.evaluate',{expression,returnByValue:true,awaitPromise:true});if(r.exceptionDetails)throw Error(JSON.stringify(r.exceptionDetails).slice(0,1000));return r.result.value};
const wait=async expr=>{for(let i=0;i<180;i++){if(await js(expr))return;await new Promise(r=>setTimeout(r,150))}throw Error('Timeout '+expr+' '+JSON.stringify(errors)+' '+await js('document.querySelector("#status")?.textContent'))};
const set=(sel,v)=>js('(()=>{let x=document.querySelector('+JSON.stringify(sel)+');x.value='+JSON.stringify(v)+';x.dispatchEvent(new Event("input",{bubbles:true}))})()');
try{const url=process.argv[2]||'http://127.0.0.1:19035/full/';await call('Page.enable');await call('Runtime.enable');await call('Page.navigate',{url:url+'contact-intervention.html?mode=interaction&site=C&residue=B%3A107'});
 await wait('window.__contactIntervention?.state.ready===true');assert.equal(await js('__contactIntervention.state.rows.length'),549);
 assert.equal(await js('__contactIntervention.state.rows.filter(r=>r.direction).length'),4);
 assert.equal(await js('__contactIntervention.state.rows.filter(r=>r.direction&&r.halves&&r.thresholds).length'),1);
 assert.equal(await js('__contactIntervention.state.rows.find(r=>r.residue==="B:107").bySeed[0].effect'),-35);
 assert.equal(await js('__contactIntervention.state.rows.find(r=>r.residue==="B:107").bySeed[1].effect'),-7.5);
 assert.match(await js('document.querySelector("#selectedSummary").textContent'),/same direction/i);assert.match(await js('document.querySelector("#selectedSummary").textContent'),/exceeds its physical/);assert.match(await js('document.querySelector("#detail").textContent'),/132\.5 %.*−?|132\.5 %/);
 assert.equal(await js('document.querySelectorAll("#map rect[data-res]").length'),1098);
 assert.match(await js('document.querySelector("#detail a").href'),/residue=B%3A107/);
 await set('#frame','23');assert.equal(await js('document.querySelector("#time").textContent'),'270 ps');assert.match(await js('document.querySelector("#detail a").href'),/frame=23.*residue=B%3A107/);
 await set('#filter','strict');assert.equal(await js('document.querySelectorAll("#rows button[data-select]").length'),1);
 await set('#redox','reduced');assert.equal(await js('__contactIntervention.state.rows.filter(r=>r.rating==="held").length'),549);
 assert.ok(await js('document.querySelector("#design").textContent.includes("MISSING")'));
 await set('#mode','e247');assert.equal(await js('__contactIntervention.state.rows.filter(r=>r.bySeed[0].effect!==null&&r.bySeed[1].effect===null).length'),549);
 await set('#mode','redox');await set('#genotype','WT_holo');assert.equal(await js('__contactIntervention.state.rows.filter(r=>r.matched).length'),549);
 await set('#metric','distance');assert.equal(await js('__contactIntervention.state.rows[0].thresholds'),null);
 await set('#site','D');await set('#zone','whole');assert.equal(await js('__contactIntervention.state.site'),'D');
 await js('document.querySelector("#map rect[data-res=\\"B:187\\"]").dispatchEvent(new MouseEvent("click",{bubbles:true}))');assert.equal(await js('__contactIntervention.state.selected'),'B:187');
 assert.match(await js('document.querySelector("#selectedTitle").textContent'),/B:187.*P187S/);
 await call('Emulation.setDeviceMetricsOverride',{width:390,height:844,deviceScaleFactor:1,mobile:true});await wait('innerWidth===390');let dims=await js('[document.documentElement.scrollWidth,innerWidth]');assert.ok(dims[0]<=dims[1]+1,'overflow '+dims);assert.deepEqual(errors,[]);
 console.log('PASS public residue atlas: 549 identities, matched factorial, strict sensitivity, missing corners, redox, site/zone, frame links, map, mobile',dims);
 if(process.env.TEST_ATOMIC==='1'){
    const link=await js('document.querySelector("#detail a").href');
    await call('Page.navigate',{url:link});await wait('window.__atomicStudio?.selected?.key==="B:187"');
    assert.equal(await js('__atomicStudio.frame'),23);
    assert.equal(await js('__atomicStudio.selected.key'),'B:187');
    console.log('PASS actual linked 3D viewer selected residue and frame');
 }
}finally{ws.close();await fetch(host+'/json/close/'+tab.id).catch(()=>{})}
})().catch(e=>{console.error(e);process.exit(1)});
