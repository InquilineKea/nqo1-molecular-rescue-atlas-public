// Descriptive window sensitivity over archived 40-frame native replica descriptor arrays.
export const contrasts={
 'p-wt':{label:'P187S − WT',terms:[['P187S_5EA2_holo',1],['WT_holo',-1]]},
 'h-p':{label:'P187S+H80R − P187S',terms:[['P187S_H80R_holo',1],['P187S_5EA2_holo',-1]]},
 'e-p':{label:'P187S+E247Q − P187S',terms:[['P187S_E247Q_holo',1],['P187S_5EA2_holo',-1]]},
 'double-p':{label:'P187S+H80R+E247Q − P187S',terms:[['P187S_H80R_E247Q_holo',1],['P187S_5EA2_holo',-1]]},
 'j':{label:'Suppressor factorial J = HE − H − E + P',terms:[['P187S_H80R_E247Q_holo',1],['P187S_H80R_holo',-1],['P187S_E247Q_holo',-1],['P187S_5EA2_holo',1]]}
};
export const seeds=[12217,84743];
export function summarize(xs,method='median'){if(!xs.length||!xs.every(Number.isFinite))return null;if(method==='mean')return xs.reduce((s,v)=>s+v,0)/xs.length;const a=[...xs].sort((x,y)=>x-y);return (a[Math.floor((a.length-1)/2)]+a[Math.ceil((a.length-1)/2)])/2}
export function series(data,key,redox,seed,c){
 return contrasts[c].terms.map(([genotype,sign])=>{const rec=data.replicas.find(r=>r.genotype===genotype&&r.redox===redox&&r.seed===seed);return {genotype,sign,values:rec?.values?.[key]??null,times:rec?.times??null}});
}
export function effect(inputs,start,n,method='median'){
 if(!Number.isInteger(start)||!Number.isInteger(n)||start<0||n<1||start+n>40)return null;
 let v=0;for(const r of inputs){if(!r.values||r.values.length!==40)return null;const q=summarize(r.values.slice(start,start+n),method);if(q===null)return null;v+=r.sign*q;}return v;
}
export function sweep(inputs,n,method='median'){return Array.from({length:41-n},(_,start)=>effect(inputs,start,n,method))}
export const sign=(x,margin=0)=>x===null||!Number.isFinite(x)?null:x>margin?1:x< -margin?-1:0;
export function compare(a,b,margin=0){
 const both=a.map((v,i)=>[sign(v,margin),sign(b[i],margin)]).filter(([x,y])=>x!==null&&y!==null);
 return {n:both.length, same:both.filter(([x,y])=>x!==0&&x===y).length,opposite:both.filter(([x,y])=>x*y===-1).length,ambiguous:both.filter(([x,y])=>x===0||y===0).length};
}
export function extent(a){const v=a.filter(Number.isFinite);return v.length?[Math.min(...v),Math.max(...v)]:[null,null]}
