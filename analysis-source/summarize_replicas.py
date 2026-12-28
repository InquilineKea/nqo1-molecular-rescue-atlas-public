#!/usr/bin/env python3
from pathlib import Path
import json, numpy as np, csv
ROOT=Path(__file__).resolve().parent
P=(ROOT if (ROOT/'dist/data/native-recovery.json').exists() else ROOT/'atlas-v17/nqo1-atlas')/'dist/data/full-replicas'
idx=json.loads((P/'index.json').read_text());stats=[];maps={}
for rec in idx['replicas']:
 k=rec['key'];d=json.loads((P/(k+'.json')).read_text());X=np.fromfile(P/d['coordinates'],dtype='<f4').reshape(d['productionFrames'],d['nAtoms'],3)
 ca=np.array([i for i,a in enumerate(d['atoms']) if a['name']=='CA' and not a['isFad']]);C=X[:,ca,:].astype(float);n=len(ca);occ=np.zeros((n,n),dtype=float)
 for f in C:
  s=(f*f).sum(1);ds=s[:,None]+s[None,:]-2*f@f.T;occ+=ds<64
 occ/=len(C);r=np.fromfile(P/d['dccFile'],dtype='<i2').reshape(n,n)/10000
 label=d['residues'];assert len(label)==n
 maps[k]=(label,occ,r)
 H=X.reshape(len(X),-1).astype(float);H-=H.mean(0);w=np.linalg.eigvalsh(H@H.T);w=w[w>1e-8][::-1];share=w/w.sum()
 fields=['coreRMSD_A','wholeCA_RMSD_A','fadLoop_RMSD_A','entrance_RMSD_A','hinge_RMSD_A','CTD_RMSD_A','hydrationCount','volume_nm3']
 sums={f:{'median':float(np.median([x[f] for x in d['frames']])), 'min':float(np.min([x[f] for x in d['frames']])), 'max':float(np.max([x[f] for x in d['frames']]))} for f in fields}
 stats.append({'key':k,'redox':d['archive']['redox'],'genotype':d['archive']['genotype'],'seed':d['archive']['seed'],'frames':len(X),'checkpointCount':d['checkpointCount'],'median':{f:x['median'] for f,x in sums.items()},'range':sums,'pcaVarianceShare':share[:10].tolist(),'pcaRank':len(w),'maxNPZError_A':max(f['nativeComparisonMaxError_A'] for f in d['frames'])})
replicates=[]
for red,geno in sorted({(x['redox'],x['genotype']) for x in stats}):
 subset=[x for x in stats if x['redox']==red and x['genotype']==geno];subset.sort(key=lambda x:x['seed'])
 if len(subset)!=2:continue
 a,b=(maps[x['key']] for x in subset);common=sorted(set(a[0])&set(b[0]));ma=[a[0].index(k) for k in common];mb=[b[0].index(k) for k in common];A=a[1][np.ix_(ma,ma)];B=b[1][np.ix_(mb,mb)];R=a[2][np.ix_(ma,ma)];S=b[2][np.ix_(mb,mb)];cross=np.array([k[0] for k in common]);inter=cross[:,None]!=cross[None,:]
 mask=np.triu((A>=.5)&(B>=.5)&(abs(R)>=.5)&(abs(S)>=.5)&(R*S>0),1);hits=[]
 for i,j in zip(*np.where(mask&inter)):
  hits.append({'pair':[common[i],common[j]],'occupancy':[float(A[i,j]),float(B[i,j])],'dcc':[float(R[i,j]),float(S[i,j])],'priority':float(min(A[i,j],B[i,j])*min(abs(R[i,j]),abs(S[i,j])))})
 hits.sort(key=lambda r:r['priority'],reverse=True)
 replicates.append({'redox':red,'genotype':geno,'seeds':[x['seed'] for x in subset],'commonCA':len(common),'pairedStrong':int(mask.sum()),'interprotomerStrong':int((mask&inter).sum()),'topInterprotomer':hits})
out={'replicas':stats,'replicateComparisons':replicates,'method':'Complete saved production snapshots, 155–350 ps each 5 ps. Cα distance <8 Å, both seeds contact occupancy >=50%, both |DCC| >=0.5 and same sign. Descriptive thresholds, not statistical significance or causal allostery. PCA computed on whole aligned archived protein+FAD heavy atoms, sample variance only.'}
(P/'comparison.json').write_text(json.dumps(out,separators=(',',':')))
print('17 replica outputs/',sum(x['frames'] for x in stats),'production frames /',sum(x['checkpointCount'] for x in stats),'archive checkpoint members')
for x in replicates:print(x['redox'],x['genotype'],x['pairedStrong'],x['interprotomerStrong'],x['topInterprotomer'][:2])
