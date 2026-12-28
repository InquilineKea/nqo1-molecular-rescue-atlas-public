// Reduced full-heavy-atom central-spring surrogate. Time, stiffness and energy are model units.
const norm=a=>Math.sqrt(a.reduce((s,x)=>s+x*x,0));
export function seeded(seed){let a=seed>>>0;return ()=>{a=(1664525*a+1013904223)>>>0;return (a+.5)/4294967296}}
export class AtomisticDynamics{
 constructor(meta,reference,modes,edges){this.meta=meta;this.ref=reference;this.basis=modes;this.edges=edges;this.n=meta.nAtoms;this.d=this.n*3;this.m=meta.nModes;this.eig=meta.modes.map(m=>m.eigenvalue);this.q=new Float64Array(this.m);this.v=new Float64Array(this.m);this.pos=new Float32Array(this.d);this.force=new Float64Array(this.d);this.fq=new Float64Array(this.m);this.time=0;this.clampIndices=[];this.clampK=0;this.damping=.01;this.kind='nonlinear';this.paused=false;this.guard='';this.reconstruct()}
 reconstruct(){this.pos.set(this.ref);for(let m=0;m<this.m;m++){let q=this.q[m];if(Math.abs(q)<1e-13)continue;let k=m*this.d;for(let i=0;i<this.d;i++)this.pos[i]+=q*this.basis[k+i]}return this.pos}
 metrics(){let rms=0,max=0,bondMax=0,bondRms=0,U=0,largest=0;for(let i=0;i<this.d;i+=3){let d=Math.hypot(this.pos[i]-this.ref[i],this.pos[i+1]-this.ref[i+1],this.pos[i+2]-this.ref[i+2]);rms+=d*d;max=Math.max(max,d)}
  for(let e=0;e<this.edges.length;e+=4){let a=3*this.edges[e],b=3*this.edges[e+1],len=Math.hypot(this.pos[a]-this.pos[b],this.pos[a+1]-this.pos[b+1],this.pos[a+2]-this.pos[b+2]),x=len-this.edges[e+2];U+=.5*this.edges[e+3]*x*x;if(e/4<this.meta.nCovalent){bondMax=Math.max(bondMax,Math.abs(x));bondRms+=x*x}largest=Math.max(largest,Math.abs(x))}
  let K=0,Eh=0,modal=[];for(let j=0;j<this.m;j++){let e=.5*(this.v[j]**2+this.eig[j]*this.q[j]**2);K+=.5*this.v[j]**2;Eh+=e;modal.push(e)}
  let clampEnergy=0;for(let a of this.clampIndices){let i=3*a;clampEnergy+=.5*this.clampK*((this.pos[i]-this.ref[i])**2+(this.pos[i+1]-this.ref[i+1])**2+(this.pos[i+2]-this.ref[i+2])**2)}
  return {time:this.time,rms:Math.sqrt(rms/this.n),max,bondMax,bondRms:Math.sqrt(bondRms/this.meta.nCovalent),E:U+K+clampEnergy,harmonicE:Eh,U,K,clampEnergy,modal,q:Array.from(this.q),guard:this.guard,kind:this.kind}
 }
 reset({band='mixed',amplitude=.12,seed=187,singleMode=null}={}){
  this.q.fill(0);this.v.fill(0);this.time=0;this.paused=false;this.guard='';let rand=seeded(seed),indices=[];
  if(band==='collective'){indices=this.meta.modes.filter(x=>x.band==='soft-end'&&x.effective_atoms>30).map(x=>x.index-1)}
  else if(band==='soft'){indices=this.meta.modes.filter(x=>x.band==='soft-end'&&x.effective_atoms<10).map(x=>x.index-1)}
  else if(band==='stiff'){indices=this.meta.modes.filter(x=>x.band==='stiff-end').map(x=>x.index-1)}
  else if(band==='middle'){indices=this.meta.modes.filter(x=>x.band==='intermediate band').map(x=>x.index-1)}
  else{indices=this.meta.modes.filter(x=>(x.band==='soft-end'&&x.effective_atoms>25)||x.band==='intermediate band'||x.band==='stiff-end').map(x=>x.index-1)}
  if(Number.isInteger(singleMode)&&singleMode>=0&&singleMode<this.m)indices=[singleMode];if(!indices.length)indices=[0];
  // Equal initial energy per chosen mode; collective displacement naturally dominates.
  for(const m of indices){let w=Math.sqrt(this.eig[m]),ph=rand()*2*Math.PI;this.q[m]=Math.cos(ph)/w;this.v[m]=Math.sin(ph)}
  this.reconstruct();let met=this.metrics(),upper=Math.min(amplitude/(met.rms||1),.65/(met.max||1)),originalQ=this.q.slice(),originalV=this.v.slice();
  function applyScale(self,s){for(let m=0;m<self.m;m++){self.q[m]=originalQ[m]*s;self.v[m]=originalV[m]*s}self.reconstruct();return self.metrics()}
  let best=upper,out=applyScale(this,best);
  if(out.bondMax>.07){let lo=0,hi=upper;for(let i=0;i<10;i++){let mid=(lo+hi)/2,q=applyScale(this,mid);if(q.bondMax<=.07)lo=mid;else hi=mid}best=lo;out=applyScale(this,best)}
  return out
 }
 configure({kind,damping,clampIndices,clampK}={}){if(kind)this.kind=kind;if(Number.isFinite(+damping))this.damping=Math.max(0,Math.min(.3,+damping));if(Array.isArray(clampIndices))this.clampIndices=clampIndices.filter(i=>Number.isInteger(i)&&i>=0&&i<this.n);if(Number.isFinite(+clampK))this.clampK=Math.max(0,Math.min(3,+clampK))}
 impulse(indices,direction,strength=.2){
  if(!indices?.length)return false;let proj=new Float64Array(this.m),d=norm(direction)||1;
  for(let m=0;m<this.m;m++){let k=m*this.d;for(let a of indices)for(let j=0;j<3;j++)proj[m]+=this.basis[k+3*a+j]*direction[j]/d/Math.sqrt(indices.length)}
  let n=norm(proj);if(n<1e-9)return false;for(let m=0;m<this.m;m++)this.v[m]+=strength*proj[m]/n;this.paused=false;this.guard='';return true
 }
 // Kicks from true central-spring forces minus harmonic reference, projected onto selected directions.
 residual(){
  this.fq.fill(0);if(this.kind==='linear'&&!this.clampIndices.length)return this.fq;
  this.force.fill(0);this.reconstruct();
  if(this.kind==='nonlinear'){
   for(let e=0;e<this.edges.length;e+=4){let i=3*this.edges[e],j=3*this.edges[e+1],x=this.pos[j]-this.pos[i],y=this.pos[j+1]-this.pos[i+1],z=this.pos[j+2]-this.pos[i+2],r=Math.hypot(x,y,z);if(r<1e-6)continue;let k=this.edges[e+3]*(r-this.edges[e+2])/r;this.force[i]+=k*x;this.force[i+1]+=k*y;this.force[i+2]+=k*z;this.force[j]-=k*x;this.force[j+1]-=k*y;this.force[j+2]-=k*z}
  }
  if(this.clampK>0)for(let a of this.clampIndices){let i=3*a;for(let j=0;j<3;j++)this.force[i+j]-=this.clampK*(this.pos[i+j]-this.ref[i+j]);}
  for(let m=0;m<this.m;m++){let p=0,k=m*this.d;for(let i=0;i<this.d;i++)p+=this.basis[k+i]*this.force[i];this.fq[m]=p+(this.kind==='nonlinear'?this.eig[m]*this.q[m]:0)}
  return this.fq
 }
 step(dt=.15,n=4){if(this.paused)return this.metrics();
   const damping=Math.exp(-this.damping*dt/2);
   for(let it=0;it<n;it++){
    let f=this.residual();for(let m=0;m<this.m;m++){this.v[m]=(this.v[m]+.5*dt*f[m])*damping;}
    // Exact harmonic propagation, then nonlinear residual kick (operator splitting).
    for(let m=0;m<this.m;m++){let w=Math.sqrt(this.eig[m]),c=Math.cos(w*dt),s=Math.sin(w*dt),q=this.q[m],v=this.v[m];this.q[m]=q*c+v*s/w;this.v[m]=v*c-q*w*s}
    f=this.residual();for(let m=0;m<this.m;m++)this.v[m]=this.v[m]*damping+.5*dt*f[m];
    this.time+=dt;
   }
   this.reconstruct();let out=this.metrics();
   if(!Number.isFinite(out.E)||out.max>1.6||out.bondMax>.18||out.rms>.65){this.paused=true;this.guard='Stopped at validity guard: deformation or covalent strain exceeded surrogate range. Reset at a smaller amplitude.';out.guard=this.guard}
   return out
 }
}
