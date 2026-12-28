import {AtomisticDynamics} from './atomistic-dynamics-core.mjs';
let sim,timer,steps=5,dt=.15,band='mixed',amplitude=.12;
const url=n=>new URL('./data/'+n,import.meta.url);
const arr=n=>fetch(url(n)).then(r=>{if(!r.ok)throw Error(n+' '+r.status);return r.arrayBuffer()}).then(b=>new Float32Array(b));
function stop(){clearInterval(timer);timer=null}
function emit(metrics){let coords=sim.pos.slice();self.postMessage({type:'frame',metrics,coords},[coords.buffer]);if(metrics.guard)stop()}
function tick(){try{emit(sim.step(dt,steps))}catch(e){stop();self.postMessage({type:'error',message:e.message})}}
self.onmessage=async e=>{const a=e.data;try{
 if(a.type==='init'){stop();let [meta,ref,modes,edges]=await Promise.all([fetch(url('atomistic-network.json')).then(r=>r.json()),arr('atomistic-reference.f32'),arr('atomistic-modes.f32'),arr('atomistic-edges.f32')]);sim=new AtomisticDynamics(meta,ref,modes,edges);self.postMessage({type:'ready',meta});emit(sim.reset({band,amplitude}));}
 else if(!sim)return;
 else if(a.type==='config'){sim.configure(a);if(Number.isFinite(+a.steps))steps=Math.max(1,Math.min(18,+a.steps));if(Number.isFinite(+a.dt))dt=Math.max(.03,Math.min(.4,+a.dt));}
 else if(a.type==='reset'){stop();band=a.band||band;amplitude=Number.isFinite(+a.amplitude)?+a.amplitude:amplitude;emit(sim.reset({band,amplitude,seed:+a.seed||187,singleMode:a.singleMode==null?null:+a.singleMode}));}
 else if(a.type==='play'){if(!timer&&!sim.guard)timer=setInterval(tick,100)}
 else if(a.type==='pause')stop();
 else if(a.type==='step'){stop();tick();}
 else if(a.type==='impulse'){sim.impulse(a.indices,a.direction,+a.strength||.2);emit(sim.metrics());}
}catch(err){stop();self.postMessage({type:'error',message:String(err.message||err)})}};
