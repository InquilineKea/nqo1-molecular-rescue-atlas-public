/** Honest CPU fallback: true coordinates projected onto 2D canvas, not NGL/GPU. */
const ENGINE='Software coordinate preview (WebGL unavailable)';
export const SOFTWARE_LIGHTING=Object.freeze({
 balanced:{bg1:'#1b3043',bg2:'#07121e',fog:'#07121e',highlight:1.34,shade:.54,edge:.72,depthCue:true,fade:.21,near:.60,caption:'#a9c4d6'},
 cinematic:{bg1:'#192e46',bg2:'#03080f',fog:'#081527',highlight:1.48,shade:.42,edge:.58,depthCue:true,fade:.45,near:.42,caption:'#aac6e0'},
 studio:{bg1:'#273846',bg2:'#121a23',fog:'#101923',highlight:1.22,shade:.68,edge:.85,depthCue:false,fade:.22,near:.74,caption:'#d1e3ee'},
 scientific:{bg1:'#ffffff',bg2:'#ffffff',fog:'#ffffff',highlight:1.19,shade:.72,edge:.72,depthCue:false,fade:.24,near:.84,caption:'#35475c'}
});
function lightKey(v){v=String(v||'balanced').toLowerCase();if(['white','publication','figure','paper'].includes(v))return 'scientific';if(['neutral','default'].includes(v))return 'balanced';if(['movie','cinema','depth'].includes(v))return 'cinematic';return SOFTWARE_LIGHTING[v]?v:'balanced'}
function parts(c){let m=String(c).match(/^#([\da-f]{6})$/i);if(m){let i=parseInt(m[1],16);return [i>>16&255,i>>8&255,i&255]}m=String(c).match(/^rgb\((\d+),\s*(\d+),\s*(\d+)\)$/i);return m?m.slice(1).map(Number):[170,195,216]}
function mix(c,d,t){const a=parts(c),b=parts(d),x=Math.max(0,Math.min(1,t));return '#'+a.map((v,i)=>Math.round(v*(1-x)+b[i]*x).toString(16).padStart(2,'0')).join('')}

const rgb={C:'#bdc9d6',N:'#6baaff',O:'#ff7779',P:'#fbc56d',S:'#f6de6b',H:'#eef2ff',F:'#8ce0bf',Cl:'#8ce0bf',CL:'#8ce0bf'};
const vdw={C:1.7,N:1.55,O:1.52,P:1.8,S:1.8,H:1.2,F:1.47};
const cov={C:.77,N:.75,O:.66,P:1.07,S:1.05,H:.31,F:.57};
const palette=['#46bbdb','#be94e8','#69d1b0','#f3bc73'];
const clamp=(x,a,b)=>Math.min(b,Math.max(a,x)),finite=a=>a&&a.length>=3&&[+a[0],+a[1],+a[2]].every(Number.isFinite);
const center=atoms=>{const n=atoms.length||1;return [0,1,2].map(j=>atoms.reduce((s,a)=>s+(+a[j]||0),0)/n)};
function css(v,def='#b1c7d9'){if(typeof v==='string'&&/^#?[\da-f]{6}$/i.test(v))return '#'+v.replace(/^#/,'');if(Array.isArray(v)){let z=v.some(x=>x>1)?1:255;return 'rgb('+v.slice(0,3).map(x=>Math.round(clamp(x*z,0,255))).join(',')+')'}if(Number.isFinite(v))return '#'+(v>>>0).toString(16).padStart(6,'0').slice(-6);return def}
function shade(c,f){let m=c.match(/^#([\da-f]{6})$/i);if(!m)return c;let v=parseInt(m[1],16);return 'rgb('+[v>>16&255,v>>8&255,v&255].map(x=>Math.round(clamp(x*f,0,255))).join(',')+')'}
const key=a=>a[4]+':'+a[5];
function inferBonds(atoms){let b=[];for(let i=0;i<atoms.length;i++)for(let j=i+1;j<atoms.length;j++){let a=atoms[i],c=atoms[j],d=Math.hypot(a[0]-c[0],a[1]-c[1],a[2]-c[2]);if(d>.48&&d<(cov[a[3]]||.78)+(cov[c[3]]||.78)+.38)b.push([i,j,1])}return b}
export async function createSoftwareViewport(container,{onPick,onStatus,onCameraChange,lighting='balanced'}={}){
  if(typeof container==='string')container=document.querySelector(container);
  if(!container)throw Error('Missing software coordinate container');
  const canvas=document.createElement('canvas');canvas.style.cssText='width:100%;height:100%;display:block;touch-action:none;cursor:grab';canvas.setAttribute('aria-label','Software molecular coordinate preview: drag to rotate, wheel to zoom, click atoms or residue trace.');canvas.tabIndex=0;container.replaceChildren(canvas);container.dataset.renderer=ENGINE;
  const ctx=canvas.getContext('2d');if(!ctx)throw Error('Software canvas unavailable');
  let scene=null,ss=new Map(),chainMap=new Map(),residueColors={},groups=[],ca=[],ligands=[],overlays=[],selected=null,colorMode='chain',repr='cartoon',surface=0,clip=0,clipFar=100,disposed=false,lightMode=lightKey(lighting),light=SOFTWARE_LIGHTING[lightMode],depthCue=light.depthCue,labelsVisible=true;
  let cam={yaw:-.45,pitch:.22,radius:31,center:[0,0,0]},drag=null,raf=0,hits=[],listeners=new Set();
  const status=()=>onStatus?.(ENGINE+(surface||repr==='surface'?' · coarse projected atom envelope, not SAS mesh':' · actual coordinates and secondary-structure traces')+' · '+lightMode+' approximate lighting'+(depthCue?' / depth tint':''));
  const getCamera=()=>[cam.yaw,cam.pitch,cam.radius,...cam.center];
  const changed=()=>{drawSoon();onCameraChange?.(getCamera());for(const f of listeners)f(getCamera())};
  function setCamera(c){if(Array.isArray(c)&&c.length===6&&c.every(Number.isFinite)){cam={yaw:c[0],pitch:c[1],radius:c[2],center:c.slice(3)};drawSoon();return true}return false}
  function chainColor(a){return chainMap.get(a[4])||palette[0]}
  function atomColor(a){if(key(a)===selected)return '#f4d67f';if(colorMode==='custom'||colorMode==='residue'||colorMode==='track')return css(residueColors[key(a)],chainColor(a));if(colorMode==='element'||colorMode==='cpk')return rgb[a[3]]||'#becbd7';if(colorMode==='ss'||colorMode==='secondary')return ({H:'#63ceb0',G:'#63ceb0',I:'#63ceb0',E:'#f6cc6d',B:'#f6cc6d'})[ss.get(key(a))]||'#91a4bb';return chainColor(a)}
  function project(a,W,H,scale){let x=a[0]-cam.center[0],y=a[1]-cam.center[1],z=a[2]-cam.center[2],cy=Math.cos(cam.yaw),sy=Math.sin(cam.yaw),cx=Math.cos(cam.pitch),sx=Math.sin(cam.pitch),u=x*cy+z*sy,w=-x*sy+z*cy;let v=y*cx-w*sx,d=y*sx+w*cx;return [W/2+scale*u,H/2-scale*v,d]}
  function drawSoon(){if(!disposed&&!raf)raf=requestAnimationFrame(()=>{raf=0;draw()})}
  function draw(){
    if(disposed)return;let W=canvas.clientWidth||container.clientWidth||320,H=canvas.clientHeight||container.clientHeight||240,dpr=Math.min(1.5,devicePixelRatio||1);
    let w=Math.round(W*dpr),h=Math.round(H*dpr);if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h}ctx.setTransform(dpr,0,0,dpr,0,0);
    const bg=ctx.createRadialGradient(W*.47,H*.42,10,W*.5,H*.5,Math.max(W,H)*.72);bg.addColorStop(0,light.bg1);bg.addColorStop(1,light.bg2);ctx.fillStyle=bg;ctx.fillRect(0,0,W,H);
    if(!scene){ctx.fillStyle=light.caption;ctx.font='14px system-ui';ctx.fillText('Loading archived molecular coordinates…',18,H/2);return}
    const scale=Math.min(W,H)*.46/Math.max(2,cam.radius),p=a=>project(a,W,H,scale),jobs=[];hits=[];
    const ds=ca.map(a=>p(a)[2]);let lo=ds.length?Math.min(...ds):-cam.radius,hi=ds.length?Math.max(...ds):cam.radius;let dz=Math.max(1,hi-lo),depthOK=z=>z<=hi-dz*clip/100&&z>=lo+dz*(100-clipFar)/100;
    // Painter-depth color tint only. This is a software preview, not an occlusion solver.
    const depthTint=(c,z)=>depthCue?mix(c,light.fog,light.fade*clamp(((hi-z)/dz-light.near)/(1-light.near),0,1)):c;
    const inView=q=>q[0]>-50&&q[0]<W+50&&q[1]>-50&&q[1]<H+50;
    function push(z,fn){if(depthOK(z))jobs.push({z,fn})}
    function segment(a,b,c,width=2,alpha=1,arrow=false){let A=p(a),B=p(b);if(!depthOK(A[2])||!depthOK(B[2]))return;const z=(A[2]+B[2])/2;push(z,()=>{ctx.globalAlpha=alpha;ctx.lineCap='round';ctx.lineJoin='round';ctx.strokeStyle=shade(depthTint(c,z),light.edge+.32*(z-lo)/dz);ctx.lineWidth=width+2;ctx.beginPath();ctx.moveTo(A[0],A[1]);ctx.lineTo(B[0],B[1]);ctx.stroke();ctx.strokeStyle=depthTint(c,z);ctx.lineWidth=width;ctx.beginPath();ctx.moveTo(A[0],A[1]);ctx.lineTo(B[0],B[1]);ctx.stroke();if(arrow){let d=Math.hypot(B[0]-A[0],B[1]-A[1]);if(d>1){let x=(B[0]-A[0])/d,y=(B[1]-A[1])/d,r=width*.8;ctx.fillStyle=depthTint(c,z);ctx.beginPath();ctx.moveTo(B[0]+x*r,B[1]+y*r);ctx.lineTo(B[0]-x*r-y*r,B[1]-y*r+x*r);ctx.lineTo(B[0]-x*r+y*r,B[1]-y*r-x*r);ctx.closePath();ctx.fill()}}ctx.globalAlpha=1})}
    function dot(a,r,c,alpha=1,pick=null){let q=p(a);if(!depthOK(q[2])||!inView(q))return;let z=q[2],R=Math.max(1.4,r*scale);push(z,()=>{ctx.globalAlpha=alpha;const g=ctx.createRadialGradient(q[0]-R*.28,q[1]-R*.3,R*.08,q[0],q[1],R);let tinted=depthTint(c,z);g.addColorStop(0,shade(tinted,light.highlight));g.addColorStop(.7,tinted);g.addColorStop(1,shade(tinted,light.shade));ctx.fillStyle=g;ctx.beginPath();ctx.arc(q[0],q[1],R,0,Math.PI*2);ctx.fill();ctx.globalAlpha=1});if(pick)hits.push({q,R:Math.max(7,R),pick})}
    function pickProtein(a){return {kind:'protein',key:key(a),chain:a[4],residue:+a[5],resn:+a[5],resName:a[6],atomName:a[7],position:a.slice(0,3)}}
    // CA trace uses archived secondary-structure classification when present; gaps never bridged.
    if(!['ball+stick','spacefill','licorice','sticks','ball-and-stick'].includes(repr)){
      for(let i=0;i<ca.length;i++){const a=ca[i],b=ca[i+1],k=ss.get(key(a))||'L',next=b&&ss.get(key(b))||'L';if(b&&a[4]===b[4]&&Number(b[5])===Number(a[5])+1&&Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2])<5.2){const r=repr==='backbone'?.36:/^[HGI]/.test(k)?.98:/^[EB]/.test(k)?1.05:.43;segment(a,b,atomColor(a),Math.max(1.5,scale*r),1,/^[EB]/.test(k)&&!/^[EB]/.test(next))}
      const q=p(a);if(inView(q)&&depthOK(q[2]))hits.push({q,R:Math.max(7,2*scale),pick:pickProtein(a)});if(key(a)===selected)dot(a,.75,'#ffe8a5',1,pickProtein(a))}
    }
    if(surface>0||repr==='surface'){
      const alpha=surface||.34;for(const a of scene.atoms)dot(a,vdw[a[3]]||1.7,atomColor(a),alpha*.32);
    }else if(['ball+stick','spacefill','licorice','sticks','ball-and-stick'].includes(repr)){
      for(const g of groups){let b=repr==='spacefill'?[]:inferBonds(g);for(const [i,j] of b)segment(g[i],g[j],atomColor(g[i]),Math.max(1,scale*.18),.85);for(const a of g)dot(a,repr==='spacefill'?(vdw[a[3]]||1.7):.37,atomColor(a),1,pickProtein(a))}
    }
    if(selected){let q=groups.find(g=>key(g[0])===selected);if(q){for(const [a,b] of inferBonds(q))segment(q[a],q[b],'#f8d68e',Math.max(1.5,scale*.22));for(const a of q)dot(a,.5,rgb[a[3]]||'#f8d68e',1,pickProtein(a))}}
    for(const lig of ligands){for(const b of lig.bonds){const a=lig.atoms[b[0]],v=lig.atoms[b[1]];if(a&&v)segment(a,v,'#e5c686',Math.max(1.4,scale*.25))}lig.atoms.forEach((a,i)=>dot(a,.5,rgb[a[3]]||'#e8cd90',1,{kind:'ligand',key:lig.name+':'+(i+1),resName:lig.name,atomName:a[4]||a[3]+(i+1),index:i,position:a.slice(0,3)}))}
    for(const o0 of overlays){if(!o0)continue;const o=o0.mesh?{...o0,...o0.mesh,kind:'mesh'}:o0,kind=o.kind||o.type,c=css(o.color,'#f5c775'),alpha=o.opacity??.75;
      if(kind==='mesh'){
        let vs=o.vertices||o.positions,fs=o.faces||o.indices;if(!vs||!fs)continue;if(!Array.isArray(vs[0])){vs=Array.from({length:vs.length/3},(_,i)=>[vs[i*3],vs[i*3+1],vs[i*3+2]])}if(!Array.isArray(fs[0]))fs=Array.from({length:fs.length/3},(_,i)=>[fs[i*3],fs[i*3+1],fs[i*3+2]]);let ps=vs.map(p);
        for(const f of fs){let a=ps[f[0]],b=ps[f[1]],c3=ps[f[2]];if(!a||!b||!c3||![a,b,c3].every(q=>depthOK(q[2])))continue;let z=(a[2]+b[2]+c3[2])/3;push(z,()=>{ctx.globalAlpha=alpha;ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.lineTo(c3[0],c3[1]);ctx.closePath();ctx.fillStyle=shade(depthTint(c,z),light.edge+.32*(z-lo)/dz);ctx.fill();ctx.globalAlpha=1})}
      }else if(kind==='sphere'){let a=o.center||o.position||o.point;if(finite(a))dot(a,+o.radius||.4,c,alpha)}
      else if(['line','arrow','vector','distance','cylinder','segment'].includes(kind)){let a=o.from||o.start||o.a,b=o.to||o.end||o.b;if(finite(a)&&finite(b))segment(a,b,c,Math.max(1,scale*(+o.width||+o.radius||.1)*2),alpha,kind==='arrow'||kind==='vector')}
      else if(kind==='polyline'||kind==='path'){let ps=o.points||o.vertices||[];for(let i=1;i<ps.length;i++)segment(ps[i-1],ps[i],c,Math.max(1,scale*(+o.radius||.1)*2),alpha)}
    }
    jobs.sort((a,b)=>a.z-b.z);for(let j of jobs)j.fn();
    const chosen=selected&&ca.find(a=>key(a)===selected);if(chosen&&labelsVisible){let q=p(chosen);if(depthOK(q[2])){ctx.font='bold 12px system-ui';let label=selected+' '+chosen[6];ctx.fillStyle=lightMode==='scientific'?'#fffffff0':'#07121edb';ctx.fillRect(q[0]+7,q[1]-24,ctx.measureText(label).width+12,21);ctx.fillStyle=lightMode==='scientific'?'#29394f':'#ffe6a5';ctx.fillText(label,q[0]+13,q[1]-10)}}
    ctx.fillStyle=light.caption;ctx.font='10px system-ui';ctx.fillText('SOFTWARE · TRUE COORDINATES',9,H-9);
    ctx.strokeStyle=light.caption;ctx.lineWidth=1.5;ctx.beginPath();ctx.moveTo(W-10-scale*5,H-12);ctx.lineTo(W-10,H-12);ctx.stroke();ctx.textAlign='right';ctx.fillText('5 Å',W-10,H-16);ctx.textAlign='left';
  }
  function focus(p,r=14){if(p&&p.center){r=p.radius||r;p=p.center}if(!finite(p))return;cam.center=p.slice(0,3).map(Number);cam.radius=Math.max(2,+r||14);changed()}
  function reset(){if(!scene)return;const a=scene.atoms.length?scene.atoms:ligands.flatMap(l=>l.atoms),c=center(a);cam.center=c;cam.radius=Math.max(12,...a.map(x=>Math.hypot(x[0]-c[0],x[1]-c[1],x[2]-c[2])))*1.06;changed()}
  async function loadScene(s,{preserveCamera=true}={}){const old=scene;scene=s;ss=new Map((Array.isArray(s.residues)?s.residues:Object.values(s.residues||{})).map(r=>[r.key||r.chain+':'+r.n,r.ss]));residueColors=s.residueColors||{};const chains=[...new Set(s.atoms.map(a=>a[4]))];chainMap=new Map(chains.sort().map((x,i)=>[x,palette[i%palette.length]]));const m=new Map();for(const a of s.atoms){let k=key(a);if(!m.has(k))m.set(k,[]);m.get(k).push(a)}groups=[...m.values()];ca=s.atoms.filter(a=>a[7]==='CA').sort((a,b)=>String(a[4]).localeCompare(String(b[4]))||a[5]-b[5]);ligands=(s.ligands||[]).map(l=>({...l,bonds:l.bonds?.length?l.bonds:inferBonds(l.atoms||[])}));overlays=s.overlays||[];if(!old||!preserveCamera)reset();status();drawSoon();return true}
  function selectResidue(k,opt={}){selected=k;let a=ca.find(a=>key(a)===k);if(a&&opt!==false&&opt.focus!==false)focus(a,10);else drawSoon();return !!a}
  canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);drag={x:e.clientX,y:e.clientY,dx:0,dy:0,id:e.pointerId};canvas.style.cursor='grabbing'};
  canvas.onpointermove=e=>{if(!drag||drag.id!==e.pointerId)return;let dx=e.clientX-drag.x,dy=e.clientY-drag.y;drag.dx+=Math.abs(dx);drag.dy+=Math.abs(dy);drag.x=e.clientX;drag.y=e.clientY;cam.yaw+=dx*.009;cam.pitch=clamp(cam.pitch+dy*.009,-Math.PI/2,Math.PI/2);changed()};
  canvas.onpointerup=e=>{if(drag&&drag.dx+drag.dy<5){let r=canvas.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top,hit=hits.filter(h=>Math.hypot(x-h.q[0],y-h.q[1])<=h.R).sort((a,b)=>Math.hypot(x-a.q[0],y-a.q[1])-Math.hypot(x-b.q[0],y-b.q[1])||b.q[2]-a.q[2])[0];if(hit){onPick?.(hit.pick)}}drag=null;canvas.style.cursor='grab'};
  canvas.onpointercancel=()=>{drag=null;canvas.style.cursor='grab'};canvas.addEventListener('wheel',e=>{e.preventDefault();cam.radius=clamp(cam.radius*Math.exp(e.deltaY*.001),2,100);changed()},{passive:false});
  canvas.onkeydown=e=>{if(['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','-'].includes(e.key)){e.preventDefault();if(e.key==='ArrowLeft')cam.yaw-=.12;if(e.key==='ArrowRight')cam.yaw+=.12;if(e.key==='ArrowUp')cam.pitch=clamp(cam.pitch-.12,-1.55,1.55);if(e.key==='ArrowDown')cam.pitch=clamp(cam.pitch+.12,-1.55,1.55);if(e.key==='+')cam.radius=Math.max(2,cam.radius*.9);if(e.key==='-')cam.radius=Math.min(100,cam.radius*1.1);changed()}};
  const ro=typeof ResizeObserver!=='undefined'?new ResizeObserver(drawSoon):null;ro?.observe(container);status();drawSoon();
  function setLighting(v){lightMode=lightKey(v?.preset??v?.name??v);light=SOFTWARE_LIGHTING[lightMode];depthCue=typeof v?.depthCue==='boolean'?v.depthCue:light.depthCue;container.dataset.lighting=lightMode;status();drawSoon();return lightMode}
  return {engine:ENGINE,qualityAvailable:false,setLighting,getLighting:()=>lightMode,setDepthCue(v){depthCue=Boolean(v);status();drawSoon();return depthCue},getDepthCue:()=>depthCue,setLabels(v){labelsVisible=Boolean(v);drawSoon();return labelsVisible},setQuality(){onStatus?.(ENGINE+' · Gaming GPU presets require WebGL');return 'unavailable'},getQuality(){return 'unavailable'},captureImage(){return new Promise((resolve,reject)=>{draw();canvas.toBlob(b=>b?resolve(b):reject(Error('Software canvas PNG export failed')),'image/png')})},loadScene,setRepresentation(name){repr=String(name||'cartoon').toLowerCase();status();drawSoon()},setColorMode(v){colorMode=v;drawSoon()},setResidueColors(v){residueColors=v||{};colorMode='custom';drawSoon()},setSurface(v){surface=v===true?.4:v===false?0:clamp(+v||0,0,1);status();drawSoon()},setOverlay(v){overlays=v||[];drawSoon()},selectResidue,setFocusResidue:selectResidue,focus,reset,setClip(v){clip=clamp(+(typeof v==='object'?v.near||v.front:v)||0,0,99);clipFar=clamp(+(typeof v==='object'?v.far||v.back:100)||100,clip+1,100);drawSoon()},getCamera,setCamera,subscribeCamera(fn){listeners.add(fn);return()=>listeners.delete(fn)},resize:drawSoon,dispose(){disposed=true;ro?.disconnect();if(raf)cancelAnimationFrame(raf);listeners.clear();canvas.remove();delete container.dataset.renderer;delete container.dataset.lighting}}
}
