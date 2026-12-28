import {valueAt,median,mean} from './cofactor-coupling-core.mjs';
export const seeds=[12217,84743];
export const genotypes={
 'WT_holo':'WT',
 'P187S_5EA2_holo':'P187S',
 'P187S_H80R_holo':'P187S + H80R',
 'P187S_E247Q_holo':'P187S + E247Q',
 'P187S_H80R_E247Q_holo':'P187S + H80R + E247Q'
};
const P='P187S_5EA2_holo',W='WT_holo',H='P187S_H80R_holo',E='P187S_E247Q_holo',D='P187S_H80R_E247Q_holo';
export const comparisons={
 mutation:{label:'P187S − WT',genes:[W,P],coeff:[-1,1]},
 h80:{label:'H80R on P187S − P187S',genes:[P,H],coeff:[-1,1]},
 e247:{label:'E247Q on P187S − P187S',genes:[P,E],coeff:[-1,1]},
 double:{label:'Double suppressor − P187S',genes:[P,D],coeff:[-1,1]},
 interaction:{label:'H80R × E247Q factorial residual',genes:[P,H,E,D],coeff:[1,-1,-1,1]},
 closerH:{label:'WT-like contact shift · H80R',genes:[W,P,H],closer:true},
 closerE:{label:'WT-like contact shift · E247Q',genes:[W,P,E],closer:true},
 closerD:{label:'WT-like contact shift · double',genes:[W,P,D],closer:true},
 redox:{label:'Reduced − oxidized (same construct)',genes:[],coeff:[-1,1],redox:true}
};
export const windows={full:[0,40],early:[0,20],late:[20,40]};
export function makeDesign(records,mode,redox,genotype){
 const comparison=comparisons[mode];if(!comparison)throw Error('Unknown contrast');
 const terms=comparison.redox?['oxidized','reduced'].map(z=>({redox:z,genotype})):comparison.genes.map(g=>({redox,genotype:g}));
 return {comparison,terms,seeds:seeds.map(seed=>({seed,corners:terms.map(t=>records.find(r=>r.seed===seed&&r.redox===t.redox&&r.genotype===t.genotype)??null)}))};
}
export function series(record,raw,site,zone,residue){
 if(!record||!raw)return null;const i=record.residueIndex?.[residue]??record.residues.indexOf(residue);
 if(i<0||i===undefined)return null;return Array.from({length:40},(_,t)=>valueAt(raw,record.residues.length,site,zone,t,i));
}
export function measurement(values,cut,metric,window){
 if(!values||values.length!==40||!values.every(Number.isFinite))return null;
 const w=windows[window];if(!w)throw Error('Unknown time window');
 const s=values.slice(...w);
 return metric==='distance'?median(s):100*mean(s.map(x=>Number(x<=cut)));
}
export function contrast(values,comparison){
 if(!values.every(Number.isFinite))return null;
 if(comparison.closer)return Math.abs(values[1]-values[0])-Math.abs(values[2]-values[0]);
 return values.reduce((a,b,i)=>a+b*comparison.coeff[i],0);
}
const sign=v=>Number.isFinite(v)?(Math.abs(v)<1e-8?0:Math.sign(v)):0;
const consistent=a=>a.length>0&&sign(a[0])!==0&&a.every(v=>sign(v)===sign(a[0]));
export function residueEffect(design,raws,site,zone,residue,cut=4.5,metric='occupancy',window='full'){
 const bySeed=design.seeds.map(({seed,corners})=>{
   const curves=corners.map(r=>series(r,r&&raws.get(r.key),site,zone,residue));
   const calc=(c,w)=>curves.map(s=>measurement(s,c,metric,w));
   const v=calc(cut,window),effect=contrast(v,design.comparison);
   const early=contrast(calc(cut,'early'),design.comparison),late=contrast(calc(cut,'late'),design.comparison);
   const cutoff=[cut-.5,cut,cut+.5].map(c=>contrast(calc(c,window),design.comparison));
   // Occupancy lives in [0,100]. When the additive prediction lies outside
   // this support, the residual must have a nonzero sign regardless of mechanism.
   const expected=design.comparison===comparisons.interaction&&v.slice(0,3).every(Number.isFinite)?v[1]+v[2]-v[0]:null;
   const forced=metric==='occupancy'&&Number.isFinite(expected)?Math.min(100,Math.max(0,expected))-expected:null;
   return {seed,values:v,effect,early,late,cutoff,expected,forced,beyondBound:Number.isFinite(effect)&&Number.isFinite(forced)?effect-forced:null,missing:corners.map((r,i)=>r&&curves[i]?null:i).filter(i=>i!==null)};
 });
 const effects=bySeed.map(x=>x.effect),matched=effects.every(Number.isFinite),direction=consistent(effects);
 const halves=direction&&consistent(bySeed.flatMap(x=>[x.effect,x.early,x.late]));
 const thresholds=metric==='distance'?null:direction&&consistent(bySeed.flatMap(x=>x.cutoff));
 const rating=!matched?'held':direction?'concordant':effects.every(x=>sign(x)===0)?'unchanged':'discordant';
 return {residue,bySeed,matched,direction,halves,thresholds,rating,lowerMagnitude:direction?Math.min(...effects.map(Math.abs)):null,medianEffect:matched?median(effects):null};
}
export function prepareRecords(records){
 return records.map(r=>({...r,residueIndex:Object.fromEntries(r.residues.map((id,i)=>[id,i]))}));
}
export function region(residue){
 const [,p]=residue.split(':'),n=Number(p),out=[];
 if(n>=153&&n<=166)out.push('FAD loop / clamp');
 if(n>=186&&n<=192)out.push('P187S hinge');
 if(n>=239&&n<=263)out.push('cross-dimer segment');
 if(n>=265&&n<=274)out.push('distal tail / clamp');
 if(n===80)out.push('H80R');
 if(n===187)out.push('P187S');
 if(n===247)out.push('E247Q');
 if(n===271)out.push('K271');
 return out.join(' · ')||'—';
}
export function rankRows(rows,mode='concordance'){
 const mag=r=>Math.max(0,...r.bySeed.map(s=>Number.isFinite(s.effect)?Math.abs(s.effect):0));
 if(mode==='magnitude')return [...rows].sort((a,b)=>mag(b)-mag(a)||a.residue.localeCompare(b.residue,undefined,{numeric:true}));
 if(mode==='sequence')return [...rows].sort((a,b)=>a.residue.localeCompare(b.residue,undefined,{numeric:true}));
 return [...rows].sort((a,b)=>Number(b.direction)-Number(a.direction)||(b.lowerMagnitude??0)-(a.lowerMagnitude??0)||mag(b)-mag(a)||a.residue.localeCompare(b.residue,undefined,{numeric:true}));
}
