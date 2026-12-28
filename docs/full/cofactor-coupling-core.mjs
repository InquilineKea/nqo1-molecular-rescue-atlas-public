// Descriptive sample statistics; no significance test, no physical rate or causal inference.
export const mean=x=>x.reduce((s,v)=>s+v,0)/x.length;
export function quantile(x,q){if(!x.length)return null;const a=[...x].sort((x,y)=>x-y),p=(a.length-1)*q,k=Math.floor(p);return a[k]+(a[Math.ceil(p)]-a[k])*(p-k)}
export const median=x=>quantile(x,.5);
export function pearson(a,b){
 if(a.length!==b.length||a.length<3||!a.every(Number.isFinite)||!b.every(Number.isFinite))return null;
 const ma=mean(a),mb=mean(b);let xx=0,yy=0,xy=0;
 for(let i=0;i<a.length;i++){let x=a[i]-ma,y=b[i]-mb;xx+=x*x;yy+=y*y;xy+=x*y}
 return xx>1e-16&&yy>1e-16?Math.max(-1,Math.min(1,xy/Math.sqrt(xx*yy))):null;
}
export function ranks(a){const p=a.map((x,i)=>[x,i]).sort((x,y)=>x[0]-y[0]),out=new Array(a.length);for(let i=0;i<p.length;){let j=i+1;while(j<p.length&&p[j][0]===p[i][0])j++;for(let k=i;k<j;k++)out[p[k][1]]=(i+j-1)/2+1;i=j}return out}
export const spearman=(a,b)=>pearson(ranks(a),ranks(b));
export const diff=x=>x.slice(1).map((v,i)=>v-x[i]);
export function lagged(a,b,l){const i=Math.max(0,-l),j=Math.max(0,l),n=a.length-Math.abs(l);return n<3?null:pearson(a.slice(i,i+n),b.slice(j,j+n))}
export function summary(a,b){return {r:pearson(a,b),rho:spearman(a,b),early:pearson(a.slice(0,20),b.slice(0,20)),late:pearson(a.slice(20),b.slice(20)),diff:pearson(diff(a),diff(b)),lags:Array.from({length:9},(_,i)=>lagged(a,b,i-4))}}
export function valueAt(raw,n,site,zone,t,i){
 const a=raw[(((site==='D'?1:0)*2)*40+t)*n+i],b=raw[(((site==='D'?1:0)*2+1)*40+t)*n+i];
 return zone==='ring'?a:zone==='nonring'?b:Math.min(a,b);
}
export function footprint(raw,n,site,zone,cut,indices){
 const rows=indices??Array.from({length:n},(_,i)=>i),sets=Array.from({length:40},(_,t)=>new Set(rows.filter(i=>valueAt(raw,n,site,zone,t,i)<=cut)));
 const occupancy=rows.map(i=>({i,n:sets.reduce((s,t)=>s+Number(t.has(i)),0)}));
 const jaccard=(a,b)=>{const union=new Set([...a,...b]);return union.size?[...a].filter(v=>b.has(v)).length/union.size:1};
 return {sets,occupancy,count:sets.map(s=>s.size),retention:sets.map(s=>jaccard(s,sets[0])),turnover:sets.map((s,t)=>t?1-jaccard(s,sets[t-1]):0)};
}
export function metric(rec,raw,key,cut,zone='ring'){
 if(key in rec.values)return rec.values[key];
 if(key.startsWith('min:')){const [,site,res]=key.split(':'),fullkey=key.split(':').slice(2).join(':'),i=rec.residues.indexOf(fullkey);return i<0?null:Array.from({length:40},(_,t)=>valueAt(raw,rec.residues.length,site,zone,t,i))}
 const [site,kind,chain]=key.split(':'),N=rec.residues.length,ix=chain?rec.residues.flatMap((r,i)=>r.startsWith(chain+':')?[i]:[]):null;
 if(!['C','D'].includes(site)||!['count','retention','turnover'].includes(kind))throw Error('Unknown metric '+key);
 return footprint(raw,N,site,zone,cut,ix)[kind];
}
export function factorial(rows,redox,seed){
 const names=['P187S_5EA2_holo','P187S_H80R_holo','P187S_E247Q_holo','P187S_H80R_E247Q_holo'];
 const r=names.map(g=>rows.find(q=>q.redox===redox&&q.seed===seed&&q.genotype===g)?.v??null);
 return {r,J:r.every(Number.isFinite)?r[3]-r[2]-r[1]+r[0]:null};
}

export function redoxPairs(rows){
 const keys=[...new Set(rows.map(r=>r.genotype+'|'+r.seed))];
 return keys.map(key=>{const [genotype,seed]=key.split('|'),ox=rows.find(r=>r.genotype===genotype&&r.seed===+seed&&r.redox==='oxidized'),red=rows.find(r=>r.genotype===genotype&&r.seed===+seed&&r.redox==='reduced'),delta=k=>Number.isFinite(ox?.[k])&&Number.isFinite(red?.[k])?red[k]-ox[k]:null;return {genotype,seed:+seed,ox,red,dx:delta('x'),dy:delta('y')}})
}
