"""Cache-only dimer correlation atlas. Scalar Gaussian network model (GNM).
C = (L+11'/N)^-1 - 11'/N. A virtual ligand hub with equal springs at
m observed geometric contact residues is eliminated analytically:
Delta L = k*(I_m - 11'/m). No solvent, ligand chemistry, calibrated rates,
or evidence of functional rescue. Experimental trajectory correlations and
archived LowMode conformer RMSD correlations are separate data types.
"""
import json, pathlib, collections, hashlib, itertools
import numpy as np
import pandas as pd
p=pathlib.Path('dist/data');s=pathlib.Path('source-data')
a=json.loads((p/'aa-index.json').read_text())
regions=[
('FAD loop','57–66',list(range(57,67)), '#6bc4df'),
('H80 / E05','75–93',list(range(75,94)), '#bfa0f4'),
('Core','1–224 excluding named regions',None,'#93acc4'),
('Entrance','127–134',list(range(127,135)), '#71e2c7'),
('Recognition','150–170',list(range(150,171)), '#f5c57b'),
('RA groove','134–139, 178–184, 220–224',list(range(134,140))+list(range(178,185))+list(range(220,225)), '#68bfed'),
('P187S hinge','184–192',list(range(184,193)), '#ff879e'),
('CTD','225–274',list(range(225,275)), '#ecad77'),
('CTD cleavage','235–237',list(range(235,238)), '#ef91b4'),
('E247','246–248',list(range(246,249)), '#cabeff'),
('Distal tail','254–273',list(range(254,274)), '#f3af62')]
# Core excludes every specified region; overlapping named CTD subregions intentionally retained as distinct views.
exclude=set().union(*(set(x[2] or []) for x in regions))
regions=[(n,r,nums if nums is not None else [i for i in range(1,225) if i not in exclude],c) for n,r,nums,c in regions]
def get(id):return json.loads((p/f'aa-{id}.json').read_text())
def coords(a):return np.array([x[:3] for x in a])
def atom_dist(atoms,points):
 if not len(points):return np.full(len(atoms),np.inf)
 return np.linalg.norm(atoms[:,None,:]-points[None,:,:],axis=2).min(axis=1)
def contact_indices(m,points,cut=4.0):
 d=atom_dist(coords(m['atoms']),np.array(points))
 return [i for i,r in enumerate(m['residues']) if min(d[r['atoms']])<=cut]
def lap_hub(L,ids,k):
 n=len(ids)
 if n<2:return
 L[np.ix_(ids,ids)]+=k*(np.eye(n)-np.ones((n,n))/n)
def corr(C):
 d=np.sqrt(np.maximum(np.diag(C),1e-15));return np.clip(C/d[:,None]/d[None,:],-1,1)
def solve_hub(C,ids,k):
 if len(ids)<2 or k<=0:return C.copy()
 U=C[:,ids];U=U-U.mean(axis=1,keepdims=True)
 S=U[ids,:];S=S-S.mean(axis=0,keepdims=True)
 K=np.eye(len(ids))/k+S
 return C-U@np.linalg.solve(K,U.T)
def avg_reg(C,W):return corr(W@C@W.T)
def finite(x):return None if not np.isfinite(x) else round(float(x),5)
models=['wtprep','mutsame','archive','mut4prep','double']
cutoffs=[7,8,10];out=[];all_summary=[]
for mid in models:
 m=get(mid);rr=m['residues'];n=len(rr);xyz=coords([m['atoms'][r['ca']] for r in rr])
 d=np.linalg.norm(xyz[:,None,:]-xyz[None,:,:],axis=2)
 region_list=[]
 for ch in 'AB':
  for nm,r,nums,co in regions:
   keys=[i for i,x in enumerate(rr) if x['chain']==ch and x['n'] in set(nums)]
   if keys:region_list.append({'label':ch+' '+nm,'chain':ch,'region':nm,'range':r,'indices':keys,'color':co})
 W=np.zeros((len(region_list),n))
 for i,r in enumerate(region_list):W[i,r['indices']]=1/len(r['indices'])
 support=[]
 for q in a['queries']:
  pts=[x['pos'] for x in q['features']];ids=contact_indices(m,pts)
  support.append({'id':'query:'+q['id'],'label':q['name'],'type':'native query · virtual hub','indices':ids,'features':[{'id':str(i+1),'role':x['role'],'indices':contact_indices(m,[x['pos']])} for i,x in enumerate(q['features'])]})
 for q in a['poseFeatures']:
  ids=contact_indices(m,[x[:3] for x in q['atoms']])
  support.append({'id':'pose:'+q['key'],'label':q['id']+' · '+q['site'],'type':'archived pose · virtual hub','indices':ids,'features':[]})
 fad_support=[]
 for lig in m['ligands']:
  if lig['name'].startswith('FAD'):
   ids=contact_indices(m,[x[:3] for x in lig['atoms']],4.5);fad_support.append(ids)
 base=[]
 for cut in cutoffs:
  adj=(d<=cut)&(d>0);L=np.diag(adj.sum(1).astype(float))-adj.astype(float)
  for f in fad_support:lap_hub(L,f,.45)
  eig=np.linalg.eigvalsh(L)
  assert np.sum(abs(eig)<1e-7)==1,(mid,cut,eig[:8])
  J=np.ones((n,n))/n;C=np.linalg.solve(L+J,np.eye(n))-J;C=(C+C.T)/2
  assert np.max(abs(C.sum(1)))<1e-7
  assert np.min(np.diag(C))>0
  path=f'correlation-{mid}-{cut}.bin'
  C.astype('<f4').tofile(p/path)
  base.append({'cutoff':cut,'file':path,'n':n,'edges':int(adj.sum()//2),'lambda2':float(eig[1]),'maxResidual':float(np.max(np.abs(L@C-(np.eye(n)-J))))})
  if cut==8:
   rb=avg_reg(C,W)
   for j,q in enumerate(support):
    ids=q['indices'];D=solve_hub(C,ids,.6)
    # Mathematical gate: perturbation covariance PSD, symmetric and no increased diagonal under positive stiffness.
    assert np.min(np.diag(C)-np.diag(D))>=-1e-9
    if j<3 and len(ids)>1:
     L2=L.copy();lap_hub(L2,ids,.6)
     true=np.linalg.solve(L2+J,np.eye(n))-J;assert np.max(abs(D-true))<1e-7
    dR=avg_reg(D,W)-rb
    # Exclude diagonal and pairs whose groups overlap (e.g. CTD vs distal).
    pairs=[(abs(dR[i,j]),i,j) for i in range(len(region_list)) for j in range(i+1,len(region_list)) if not set(region_list[i]['indices'])&set(region_list[j]['indices'])]
    u,i,j=max(pairs);all_summary.append({'model':mid,'id':q['id'],'label':q['label'],'contacts':len(ids),'meanMSFChangePercent':round(float(100*(np.trace(D)/np.trace(C)-1)),4),'maxRegionDelta':round(float(dR[i,j]),5),'pair':[region_list[i]['label'],region_list[j]['label']]})
 out.append({'id':mid,'title':m['title'],'genotype':m['genotype'],'residues':[{'key':r['key'],'name':r['name'],'aa':r['aa'],'chain':r['chain'],'n':r['n']} for r in rr],'regions':region_list,'support':support,'base':base,'fadAnchors':[len(ids) for ids in fad_support]})
 print(mid,n,len(support),[v['edges'] for v in base],flush=True)
# Actual archived 40-frame regional displacement correlations, not C-alpha DCCM.
md=pd.read_csv(s/'REGIONAL_DISPLACEMENT_CORRELATION.csv')
mdlabels=sorted(set(md.left)|set(md.right),key=lambda x:(x[0],['core','loop57','loop127','cleavage','ctd','distal'].index(x.split('_')[1])))
mdrows=[]
for (rx,gt,se),df in md.groupby(['redox','genotype','seed']):
 mat=np.full((len(mdlabels),len(mdlabels)),np.nan);np.fill_diagonal(mat,1)
 for r in df.itertuples():i=mdlabels.index(r.left);j=mdlabels.index(r.right);mat[i,j]=mat[j,i]=r.correlation
 mdrows.append({'redox':rx,'genotype':gt,'seed':int(se),'n':int(df.frames.iloc[0]),'matrix':[[finite(x) for x in row] for row in mat]})
# LowMode independent seed conformer RMSD correlations. Do not pool wide-pilot or seed groups.
low=pd.read_csv(s/'v4/ensemble_displacement.csv')
low=low[low.batch=='targeted'];ordered=list(dict.fromkeys(low.region));lowlabels=[ch+' '+r for ch in 'AB' for r in ordered];lowrows=[]
for (system,seed),df in low.groupby(['system','seed']):
 df=df.copy();df['regionKey']=df.chain+' '+df.region
 x=df.pivot(index='native_frame',columns='regionKey',values='regional_heavy_RMSD_A').reindex(columns=lowlabels)
 # Pearson per system/seed; only >=3 conformers, constant quantities masked. No p-values.
 R=x.corr(min_periods=3).values
 lowrows.append({'system':system,'seed':int(seed),'n':len(x),'matrix':[[finite(v) for v in row] for row in R],'constantRegions':[k for k in x.columns if x[k].nunique()<2]})
# exact pairs with explicit removed counterpart, each same seed recorded separately
pairs=[]
for name,label in [('RA608_I6_M1','RA608 · remote'),('DE_P187S_4CF6_DE05_mode_1','DE05 · degron'),('Dicoumarol_5FUQ','Dicoumarol · inhibition control')]:
 for seed in [79021,88103]:
  b=next((r for r in lowrows if r['system']==name and r['seed']==seed),None);a0=next((r for r in lowrows if r['system']==name+'_removed' and r['seed']==seed),None)
  if a0 and b:pairs.append({'label':label,'seed':seed,'present':b,'removed':a0})
data={'modelNote':'New scalar Gaussian network model; equal Cα contact springs at selected cutoff; each FAD hub k=0.45, eliminated analytically. Pharmacophore/pose virtual hub connects all residues with a heavy atom within 4 Å of any selected feature center or ligand heavy atom. No measured forces, no directionality, affinity or physical displacement. Query exclusion spheres do not act as springs. Cα alignment and residue identities from AA explorer.','models':out,'summary':all_summary,'md':{'labels':mdlabels,'rows':mdrows,'source':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'},'lowmode':{'labels':lowlabels,'rows':lowrows,'pairs':pairs,'source':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'},'sources':{f:hashlib.sha256((s/f).read_bytes()).hexdigest() for f in ['REGIONAL_DISPLACEMENT_CORRELATION.csv','v4/ensemble_displacement.csv','v4/independent_seed_geometry.csv']}}
(p/'correlation-index.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False))
print('models',len(out),'supports',len(all_summary),'MD',len(mdrows),'LowMode',len(lowrows),'native paired',len(pairs));print('default RA608',[(x['model'],x['label'],x['contacts'],x['maxRegionDelta'],x['pair']) for x in all_summary if x['id']=='query:remote'])
