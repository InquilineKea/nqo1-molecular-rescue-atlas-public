export const spec=[
{id:'RA',name:'Remote allosteric groove',tag:'RA · replicated poses',color:'#78e1cc',kind:'pose',aliases:['RA608','RA10_B44','CAT_RA_075'],note:'Remote groove stabilized occupancy in two P187S templates; RA608 cross-frame pose RMSD 1.89 Å in the earlier discrimination analysis. This is reproducibility, not binding or activity.'},
{id:'DE',name:'Distal CTD / K271 degron',tag:'DE · turnover hypothesis',color:'#efbe7e',kind:'pose',aliases:['CAT_DE_014','DE05','DE22'],note:'K271 and exposed CTD hydrophobes motivate a shielding mechanism. CAT_DE_014 had geometric proxy shielding in the archived LowMode analysis; degradation and enzyme function remain unmeasured.'},
{id:'CS',name:'Core–CTD seam',tag:'CS · bridging hypothesis',color:'#c4a7f8',kind:'pose',aliases:['Glue_08','CS19'],note:'Glue_08 was a seam candidate, with 4-aminoquinazoline and microstate liabilities. CS19 is a related campaign comparator, but mapped distal CTD in recovered poses; do not label it seam-bound without geometry. DUBTAC route held for missing exit vector.'},
{id:'FAD',name:'Flavin & catalytic region',tag:'2 recovered FAD cofactors',color:'#ffe1a0',kind:'cofactor',note:'FAD occupies the dimer-associated sites. Inhibitors can increase stability while compromising turnover. FAD and inhibitor molecules in crystal models are experimental coordinates; archive FAD SDFs are modeled coordinates.'},
{id:'E05',name:'E05 · His80 second shell',tag:'Proposed · site anchor',color:'#f39ed1',kind:'residue',res:[80],aliases:['H5617','RA02'],note:'His80 is a structural landmark for a second-shell hypothesis; the precise E05 pocket and F033 pose are not recovered. H5617 is 5,6-dihydroxyindole, an oxidation-prone fragment. RA02 has a verified remote pose, not a verified E05 pose. A second-shell intervention must preserve FAD/catalysis.'},
{id:'variant',name:'P187S destabilizing substitution',tag:'Residue 187',color:'#f18a9f',kind:'residue',res:[187],note:'The variant weakens FAD affinity and disrupts core–CTD interactions. Static P187S structures can appear remarkably WT-like; the biologically relevant change may involve dynamics and occupancy.'},
{id:'suppressor',name:'E247Q / CTD suppressor',tag:'Residue 247',color:'#93b3fa',kind:'residue',res:[247],note:'E247Q and H80R are published suppressor controls; the H80R crystal is available separately. The archive failed to reproduce an E247Q mobility signature across independent parents. No simulated residue-color map is a causal allosteric network.'},
{id:'cryptic',name:'Transient pocket neighborhood',tag:'Hypothesis · not verified E09',color:'#82bde9',kind:'residue',res:[186,187,188,189,211,270,271],note:'Earlier ensemble scan nominated residues 186–189, 211, 270–271. Shared WT/P187S fragment placements weakened mutation selectivity. E09 failed in a static holo frame; precise E09 geometry is not recovered and is not conflated with this neighborhood.'},
{id:'interface',name:'E02 dimer-interface region',tag:'Rejected design direction',color:'#7c93ac',kind:'residue',res:[106,107,108,109,110,111,114,168,169,171,172],note:'Archived candidate neighborhood; current E02 chemistry failed its controls. It is included as a negative result, not a validated or currently druggable pocket.'}
];
export const CPK={C:'#b6cbd0',N:'#7199ff',O:'#f47d76',S:'#f3c961',P:'#ffac68',F:'#8bde97',Cl:'#87d897',Br:'#cc8b81',I:'#b889d5',H:'#e2edf6'};
export const radii={C:1.7,N:1.55,O:1.52,P:1.8,S:1.8,Cl:1.75,Br:1.85,F:1.47,I:1.98};
export const centroid=pts=>pts.length?[0,1,2].map(i=>pts.reduce((s,p)=>s+p[i],0)/pts.length):[0,0,0];
export const dist=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
export const n=v=>v===''||v===null||v===undefined||!Number.isFinite(Number(v))?null:Number(v);
export const fmt=(v,k=2)=>n(v)===null?'—':n(v).toFixed(k);
export const jResidual=y=>y[3]-y[1]-y[2]+y[0];
export function siteForPose(lead){return lead?.pose?.site??null}
export function exactContacts(structure,pose,cut=4){
 if(!pose)return [];
 const map=new Map();
 for(let i=0;i<structure.atoms.length;i++){let a=structure.atoms[i];for(let j=0;j<pose.atoms.length;j++){let b=pose.atoms[j],d=dist(a,b);if(d<=cut){let key=a[4]+':'+a[5];let old=map.get(key);if(!old||d<old.d)map.set(key,{key,d,a,b,atom:a[7],residue:a[6]})}}}
 return [...map.values()].sort((a,b)=>a.d-b.d)
}
