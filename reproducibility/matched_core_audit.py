"""Reanalysis of existing 680 heavy-atom production snapshots, no new simulations.
Independent cross-state common-atom mapping and rigid fitting; conditional
block uncertainty is descriptive and not a substitute for independent runs.
"""
from pathlib import Path
import numpy as np, json, hashlib, csv, re, os
def cdist(a,b):return np.sqrt(np.sum((a[:,None,:]-b[None,:,:])**2,axis=-1))
ROOT=Path(os.environ.get('NQO1_ATLAS_ROOT',Path(__file__).resolve().parent.parent))
D=ROOT/'dist/data/full-replicas'; TOP=Path(os.environ.get('NQO1_TOPOLOGY_DIR','topology'))
OUT=D/'matched-core-audit';OUT.mkdir(exist_ok=True)
RNG=np.random.default_rng(20261228); NBOOT=1200; BLOCKS=[4,8,12]; DT=5
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def base_ca(p):
 x={}
 for l in p.read_text().splitlines():
  if l.startswith('ATOM  ') and l[21] in 'AB' and l[12:16].strip()=='CA':
   key=(l[21],int(l[22:26])+1);assert key not in x
   x[key]=(l[17:20].strip(),np.array([float(l[k:k+8]) for k in (30,38,46)]))
 return x
index=json.loads((D/'index.json').read_text())['replicas']; allmeta={r['key']:json.loads((D/(r['key']+'.json')).read_text()) for r in index}
maps={k:{(a['chain'],a['resn']):i for i,a in enumerate(m['atoms']) if not a['isFad'] and a['name']=='CA'} for k,m in allmeta.items()}
keys=sorted(set.intersection(*(set(a) for a in maps.values()))); assert len(keys)>540
lookup={k:i for i,k in enumerate(keys)}
base=base_ca(TOP/'oxidized_WT_holo.pdb'); assert set(keys)<=set(base)
ref=np.stack([base[k][1] for k in keys]); masks={}
def ix(predicate):return np.array([i for i,(c,n) in enumerate(keys) if predicate(c,n)])
primary=lambda c,n:4<=n<=220 and not(57<=n<=66 or 127<=n<=134 or 180<=n<=195)
masks['strict-dimer']=ix(primary);masks['broad-dimer']=ix(lambda c,n:4<=n<=220)
for c in 'AB':masks['local-'+c]=ix(lambda ch,n:ch==c and primary(ch,n))
ctd=ix(lambda c,n:225<=n<=274)
regions={'CTD':(225,274),'FAD loop':(57,66),'Entrance':(127,134),'Hinge':(184,189),'Tail':(254,274)}
REG={(c,n):ix(lambda ch,r:ch==c and lo<=r<=hi) for c in 'AB' for n,(lo,hi) in regions.items()}
pairs=[('A:238–B:159',('A',238),('B',159)),('A:160–B:238',('A',160),('B',238)),('A:161–B:237',('A',161),('B',237)),('A:263–B:262',('A',263),('B',262)),('A:187–B:187',('A',187),('B',187)),('A:271–B:271',('A',271),('B',271))]
def fit(X,Q,I):
 p=X[I];q=Q[I];U,S,Vh=np.linalg.svd((p-p.mean(0)).T@(q-q.mean(0)));R=U@np.diag([1,1,np.linalg.det(U@Vh)])@Vh
 return X@R+q.mean(0)-p.mean(0)@R
def rms(x,axis=-1):return np.sqrt(np.mean(np.sum(x*x,axis=-1),axis=axis))
def series_rms(X,B,I):return rms(X[:,I]-B[I])
def dcc(A,B):
 a=A-A.mean(0);b=B-B.mean(0);den=np.sqrt((a*a).sum()*(b*b).sum())
 return float((a*b).sum()/den) if den>1e-15 else 0.
def tau_ess(x):
 x=np.asarray(x,dtype=float);x=x-x.mean();var=float(x@x)
 if var<1e-20:return {'tauFrames':None,'tauPs':None,'ess':None,'acf':[],'constant':True}
 ac=np.array([float(x[:len(x)-k]@x[k:]/var) for k in range(len(x))]); tau=1.
 for k in range(1,len(x)-1,2):
  pair=ac[k]+ac[k+1]
  if pair<=0:break
  tau+=2*pair
 return {'tauFrames':float(tau),'tauPs':float(tau*DT),'ess':float(len(x)/tau),'acf':ac[:13].tolist(),'constant':False}
def drawblocks(n,L,nboot=NBOOT):
 # Circular moving-block bootstrap: independent random block starts, same length.
 starts=RNG.integers(0,n,size=(nboot,int(np.ceil(n/L))))
 return ((starts[:,:,None]+np.arange(L)[None,None,:])%n).reshape(nboot,-1)[:,:n]
def ci(a):
 return [float(x) for x in np.quantile(a,[.025,.975])]
def scalar(x):
 x=np.asarray(x);stat=float(np.median(x));cis={str(L):ci(np.median(x[drawblocks(len(x),L)],axis=1)) for L in BLOCKS}
 return {'median':stat,'mean':float(np.mean(x)),'min':float(x.min()),'max':float(x.max()),'block95':cis,'timeSeries':x.tolist(),**tau_ess(x)}
def vec_dcc(A,B):
 point=dcc(A,B);out={}
 for L in BLOCKS:
  ind=drawblocks(len(A),L);a=A[ind];b=B[ind];a-=a.mean(1,keepdims=True);b-=b.mean(1,keepdims=True)
  den=np.sqrt(np.sum(a*a,(1,2))*np.sum(b*b,(1,2)));v=np.divide(np.sum(a*b,(1,2)),den,out=np.zeros(len(den)),where=den>1e-20)
  out[str(L)]=ci(v)
 a=A-A.mean(0); b=B-B.mean(0); cross=np.sum(a*b,axis=1)
 return {'dcc':point,'block95':out,'crossProductESS':tau_ess(cross),'distance':scalar(np.linalg.norm(A-B,axis=1))}
def within_rmsf(Z):
 t=Z-Z.mean(0);v=float(np.sqrt(np.mean(np.sum(t*t,-1))))
 # bootstrap recalculates replica mean and pooled RMSF; finite-sample descriptive.
 out={}
 for L in BLOCKS:
  idx=drawblocks(len(Z),L);rows=[]
  for chunk in np.array_split(idx,12):
   Q=Z[chunk];Q-=Q.mean(1,keepdims=True);rows.extend(np.sqrt(np.mean(np.sum(Q*Q,-1),(1,2))))
  out[str(L)]=ci(rows)
 return {'rmsf':v,'block95':out,'essOfFrameDisplacement':tau_ess(rms(t)),'frameRmsdToMean':rms(t).tolist()}
def compare_scalars(a,b):
 x=np.asarray(a['timeSeries']);y=np.asarray(b['timeSeries']);cis={}
 for L in BLOCKS:cis[str(L)]=ci(np.median(x[drawblocks(len(x),L)],axis=1)-np.median(y[drawblocks(len(y),L)],axis=1))
 return {'difference':float(np.median(x)-np.median(y)),'block95':cis}
records=[];sourceManifest=[]
for k,m in allmeta.items():
 a=m['archive']; tp=TOP/(a['redox']+'_'+a['genotype']+'.pdb')
 assert sha(tp)==m['topologySha256'],k
 t=base_ca(tp);assert set(keys)<=set(t)
 # Validate all shared identities except expected substitutions.
 for x in keys:
  expected={187:'SER'} if a['genotype']!='WT_holo' else {}
  if 'H80R' in a['genotype']:expected[80]='ARG'
  if 'E247Q' in a['genotype']:expected[247]='GLN'
  assert t[x][0]==expected.get(x[1],base[x][0]),(k,x,t[x][0],base[x][0],expected)
  assert m['atoms'][maps[k][x]]['res']==t[x][0]
 p=D/m['coordinates']; raw=np.fromfile(p,dtype='<f4').reshape(m['productionFrames'],m['nAtoms'],3).astype(float)
 X=raw[:,[maps[k][x] for x in keys]];B=np.stack([t[x][1] for x in keys]);assert np.isfinite(X).all() and len(X)==40 and np.allclose([f['time_ps'] for f in m['frames']],np.arange(155,351,5))
 # Already unwrapped by native checkpoint decoder; validate Cα continuity independently.
 adjacent=[(i,j) for i,(c,n) in enumerate(keys) if (c,n+1) in lookup for j in [lookup[(c,n+1)]]]
 adj=np.linalg.norm(X[:,[i for i,j in adjacent]]-X[:,[j for i,j in adjacent]],axis=-1);assert adj.min()>2.5 and adj.max()<4.6
 assert all(f['nativeComparisonMaxError_A']==0 for f in m['frames'])
 # Construct matched reference in both schemes, then measure each replica against its own baseline and single WT origin.
 align={}; transformed={}
 for mode,I in masks.items():
  Y=np.stack([fit(q,ref,I) for q in X]); BA=fit(B,ref,I);transformed[mode]=Y
  # Own-baseline fit measures deformation; common-WT reference includes static template offsets.
  use=ctd if mode.endswith('dimer') else REG[(mode[-1],'CTD')]
  align[mode]={'coreCount':len(I),'ctdCount':len(use),'coreCommonWT':scalar(series_rms(Y,ref,I)),'ctdOwnStart':scalar(series_rms(Y,BA,use)),'ctdCommonWT':scalar(series_rms(Y,ref,use)),
      'ctdStartToCommonWT':float(rms(BA[use]-ref[use])),'ctdWithin':within_rmsf(Y[:,use])}
  for c in 'AB' if mode.endswith('dimer') else mode[-1]:
   ids=REG[(c,'CTD')];align[mode]['CTD_'+c]={'ownStart':scalar(series_rms(Y,BA,ids)),'within':within_rmsf(Y[:,ids])}
 Y=transformed['strict-dimer'];P=transformed['broad-dimer']
 corr={}
 for label,i,j in pairs:
  a1,b1=lookup[i],lookup[j]
  x=vec_dcc(Y[:,a1],Y[:,b1]);x['broadDcc']=dcc(P[:,a1],P[:,b1]);x['contactFraction8A']=float(np.mean(np.linalg.norm(Y[:,a1]-Y[:,b1],axis=1)<8))
  corr[label]=x
 for c in 'AB':
  for name in ['FAD loop','Hinge','Entrance']:
   left=Y[:,REG[(c,name)]].mean(1);right=Y[:,REG[(c,'CTD')]].mean(1)
   v=vec_dcc(left,right);v['broadDcc']=dcc(P[:,REG[(c,name)]].mean(1),P[:,REG[(c,'CTD')]].mean(1))
   L=transformed['local-'+c];v['localDcc']=dcc(L[:,REG[(c,name)]].mean(1),L[:,REG[(c,'CTD')]].mean(1));corr[f'{c} {name}↔CTD']=v
 ai=ix(lambda c,n:c=='A');bi=ix(lambda c,n:c=='B');C=np.array([np.sum(cdist(q[ai],q[bi])<8) for q in Y])
 # Rigid invariance independent numerical check.
 assert np.max(np.abs(np.linalg.norm(Y[:,lookup[('A',187)]]-Y[:,lookup[('B',187)]],axis=1)-np.linalg.norm(X[:,lookup[('A',187)]]-X[:,lookup[('B',187)]],axis=1)))<1e-10
 records.append({'key':k,'redox':a['redox'],'genotype':a['genotype'],'seed':a['seed'],'times':[f['time_ps'] for f in m['frames']], 'align':align,'correlations':corr,'interprotomerContacts8A':scalar(C),'minMaxConsecutiveCA_A':[float(adj.min()),float(adj.max())]})
 sourceManifest.append({'key':k,'archiveSHA256':m['archiveSha256'],'topologySHA256':m['topologySha256'],'cacheCoordinateSHA256':sha(p),'productionFrames':40,'nativeNPZCheckpointErrorMax_A':max(f['nativeComparisonMaxError_A'] for f in m['frames'])})
 print(k,'ownCTD',round(align['strict-dimer']['ctdOwnStart']['median'],3),'commonWT',round(align['strict-dimer']['ctdCommonWT']['median'],3),'within',round(align['strict-dimer']['ctdWithin']['rmsf'],3),'ESS',round(align['strict-dimer']['ctdOwnStart']['ess'],1),flush=True)
comparisons=[]
for r in records:
 if r['genotype']=='WT_holo':continue
 for control in ['WT_holo','P187S_5EA2_holo']:
  if r['genotype']==control:continue
  z=next((x for x in records if x['redox']==r['redox'] and x['seed']==r['seed'] and x['genotype']==control),None)
  if not z:continue
  values={}
  for mode in masks:
   a=r['align'][mode];b=z['align'][mode]
   values[mode]={'ctdOwnStart':compare_scalars(a['ctdOwnStart'],b['ctdOwnStart']),'ctdCommonWT':compare_scalars(a['ctdCommonWT'],b['ctdCommonWT']),'ctdWithinRMSF_difference':a['ctdWithin']['rmsf']-b['ctdWithin']['rmsf']}
  comparisons.append({'key':r['key'],'control':z['key'],'differences':values})
def dump(x):
 (OUT/'audit.json').write_text(json.dumps(x,allow_nan=False,separators=(',',':')))
summary={'schema':1,'methods':{'reference':'Oxidized WT starting topology (hash verified). Same canonical chain+residue Cα IDs across all 17; residue identities verified with explicit mutation exceptions. No chain relabeling; symmetry sensitivity shown per chain. Coordinates recovered and unwrapped previously; independent continuity check, no repeat ZIP decode.','coreMasks':{k:[f'{keys[i][0]}:{keys[i][1]}' for i in I] for k,I in masks.items()},'CTD':[f'{keys[i][0]}:{keys[i][1]}' for i in ctd],'referenceNote':'Common-WT RMSD confounded by different original structural templates. Own-start displacement and within-run fluctuations are separate. Dimer fit vs per-chain local fit differentiates relative protomer motion.','DCC':'Centered Cartesian vector dot correlation of residue or regional centroid displacements (not distance correlation); prior highlighted pairs exploratory; no multiplicity-controlled significance.','uncertainty':'1200 circular moving-block bootstrap draws; block lengths 4,8,12 snapshots (20,40,60 ps); median scalar estimates; recalculated RMSF and DCC in each resample. Same seed-ID comparisons are separate trajectories, independently resampled blocks, not time-paired. ESS via initial-positive-pair ACF estimator on scalar trace (or DCC cross-product proxy), unstable at N=40. Intervals conditional on one short run, not biological replication or converged equilibrium. No inferential p-values.','time':'40 frames at 5 ps spacing, 155–350ps; no additional MD; at most two velocity seeds and one structural start per condition.'},'manifest':sourceManifest,'records':records,'comparisons':comparisons}
dump(summary)
with (OUT/'per-replica.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['replica','redox','genotype','seed','alignment','n_core','n_ctd','ctd_own_start_median_A','block8_lower','block8_upper','ESS','ctd_common_WT_median_A','initial_CTD_to_WT_A','within_CTD_RMSF_A','within_block8_low','within_block8_high'])
 for r in records:
  for mode,v in r['align'].items():
   a=v['ctdOwnStart'];q=v['ctdWithin'];w.writerow([r['key'],r['redox'],r['genotype'],r['seed'],mode,v['coreCount'],v['ctdCount'],a['median'],*a['block95']['8'],a['ess'],v['ctdCommonWT']['median'],v['ctdStartToCommonWT'],q['rmsf'],*q['block95']['8']])
with (OUT/'per-pair.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['replica','pair','strict_DCC','broad_DCC','local_DCC_if_intra','block8_lower','block8_upper','cross_product_ESS','CA_contact_fraction_8A'])
 for r in records:
  for pair,v in r['correlations'].items():w.writerow([r['key'],pair,v['dcc'],v['broadDcc'],v.get('localDcc'),*v['block95']['8'],v['crossProductESS']['ess'],v.get('contactFraction8A')])
print('Verified',len(records),'replicas',len(keys),'common residues',len(masks['strict-dimer']),'core',len(ctd),'CTD',len(comparisons),'independent-seed-ID contrasts',flush=True)
