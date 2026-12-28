"""Rigid pose-transfer sensitivity and seed-level structural proxy audit. No docking, MD or thermodynamic prediction."""
import json, hashlib, numpy as np
from pathlib import Path
from scipy.spatial.distance import cdist
P=Path('dist/data')
def load(n): return json.loads((P/(n+'.json')).read_text())
def q(x): return round(float(x),4)
def fit(x,y):
    a=x.mean(0); b=y.mean(0); u,_,v=np.linalg.svd((x-a).T@(y-b)); r=u@v
    if np.linalg.det(r)<0: u[:,-1]*=-1; r=u@v
    t=b-a@r
    return r,t,q(np.sqrt(np.mean(np.sum((x@r+t-y)**2,axis=1))))
arc=load('structure-archive'); traj=load('trajectory'); pockets=load('pocket-dynamics'); leads=[x for x in load('leads') if x['pose']]
rad={'C':1.7,'N':1.55,'O':1.52,'S':1.8,'P':1.8,'F':1.47,'CL':1.75,'BR':1.85,'I':1.98,'B':1.92,'SI':2.1}
def radii(e): return np.array([rad.get(v.upper(),1.7) for v in e])
ca={f'{a[4]}:{a[5]}':a[:3] for a in arc['atoms'] if a[7]=='CA'}
ca_keys=list(ca); ca_xyz=np.array(list(ca.values()))
arcxyz=np.array([a[:3] for a in arc['atoms']])
arckeys=np.array([f'{a[4]}:{a[5]}' for a in arc['atoms']])
frames=[]; groupmeta=[]
for g,pg in zip(traj['coordinateSets'],pockets['groups']):
    assert g['key']==pg['key']
    x=np.fromfile(P/g['coordinates'],dtype='<f4').reshape(g['nFrames'],g['nAtoms'],3)
    a=g['atoms']; keys=np.array([f"{v['chain']}:{v['resn']}" for v in a]); fad=np.array([v['isFad'] for v in a]); rr=radii([v['element'] for v in a]); idx={keys[i]:i for i in g['caIndices']}
    for i,f in enumerate(pg['frames']):
        c=x[i]@np.array(f['fit']['R'])+np.array(f['fit']['t'])
        frames.append((g['key'],i,c,idx,keys,fad,rr))
    groupmeta.append({'key':g['key'],'label':pg['label'],'times':[f['time_ps'] for f in pg['frames']],'fits':[f['fit'] for f in pg['frames']]})
rows=[]
for l in leads:
    po=l['pose']; xyz=np.array([a[:3] for a in po['atoms']]); lr=radii([a[3] for a in po['atoms']])
    cd=cdist(xyz,ca_xyz).min(0); local=[ca_keys[i] for i in np.argsort(cd) if cd[i]<=8]; local=local if len(local)>=6 else [ca_keys[i] for i in np.argsort(cd)[:6]]
    da=cdist(xyz,arcxyz).min(0); refkeys=sorted(set(arckeys[da<=4.5]),key=lambda x:(x.split(':')[0],int(x.split(':')[1])))
    refdist=[q(da[arckeys==r].min()) for r in refkeys]
    rec={'key':l['key'],'id':l['id'],'site':po['site'],'anchors':local,'referenceContacts':refkeys,'referenceDistance':refdist,'groups':{}}
    for g,i,coords,idx,keys,fad,rr in frames:
        ks=[k for k in local if k in idx]; R,t,err=fit(np.array([ca[k] for k in ks]),coords[[idx[k] for k in ks]])
        assert len(ks)>=3 and np.linalg.det(R)>.999
        localpos=xyz@R+t
        def metrics(pos):
            d=cdist(pos,coords); gap=d-lr[:,None]-rr[None,:]; worst=np.argmin(gap,axis=1); m=gap.min(1)
            ds=d.min(0); cont=[q(ds[(keys==r)&~fad].min()) if ((keys==r)&~fad).any() else None for r in refkeys]
            return {'minGap':q(m.min()),'hard':int((m<=-.6).sum()),'hardIndices':np.where(m<=-.6)[0].tolist(),'worstResidues':[str(keys[worst[j]]) for j in np.where(m<=-.6)[0]],'fadGap':q(gap[:,fad].min()),'contactDistances':cont,'retained':sum(v is not None and v<=4.5 for v in cont)}
        rr0=metrics(xyz); rr1=metrics(localpos)
        rec['groups'].setdefault(g,[]).append({'global':rr0,'local':rr1,'fitRmsd':err,'poseShift':q(np.sqrt(np.mean(np.sum((localpos-xyz)**2,axis=1)))),'R':R.round(8).tolist(),'t':t.round(8).tolist()})
    rows.append(rec)
    print(l['id'],flush=True)
# paired seed contrast, common sampled time window ONLY. Chains averaged to avoid pseudo-replication.
metrics=['core_rmsd_A','ctd_core_A','loop57_rmsd_A','loop127_rmsd_A','ctd_rmsd_A','K271_NZ_sasa_A2','fad_center_loop127_A','N5_loop127_A','core_CTD_contacts_fraction','interprotomer_contacts_fraction','dimer_core_separation_A']
reps={}
for r in traj['replicas']:
    reps[(r['redox'],r['genotype'],r['seed'])]={f['time_ps']:f for f in r['frames']}
contrasts=[]
def value(f,m):
    if m in f:return f[m]
    return (f['A_'+m]+f['B_'+m])/2
for red in ['oxidized','reduced']:
  states=sorted(set(g for r,g,s in reps if r==red))
  for target in states:
    if target=='WT_holo':continue
    base='WT_holo' if target=='P187S_5EA2_holo' else 'P187S_5EA2_holo'
    for seed in [12217,84743]:
      a=reps.get((red,base,seed));b=reps.get((red,target,seed))
      if not a or not b:continue
      times=sorted(a.keys()&b.keys())
      if not times:continue
      contrasts.append({'redox':red,'base':base,'target':target,'seed':seed,'times':times,'metrics':{m:{'base':q(np.median([value(a[t],m) for t in times])),'target':q(np.median([value(b[t],m) for t in times])),'deltaMedian':q(np.median([value(b[t],m)-value(a[t],m) for t in times]))} for m in metrics}})
data={'schema':1,'method':'Archived exact pose transferred into globally core-aligned checkpoint, then separately moved by proper rigid fit from archive Cα atoms within 8 Å of the ligand heavy atoms (minimum nearest six). Local alignment is a sensitivity test, not redocking, relaxation or pose prediction. Hard overlap = van der Waals gap ≤ −0.6 Å, heavy atoms including both FADs. Reference contacts = any archived protein heavy atom distance ≤4.5 Å. Checkpoints are sparse samples of one seed per redox/genotype, not independent trials. Seed contrasts use matched saved times, medians of paired timepoint differences, chain means; not statistically independent intervals or experimental rescue.', 'groups':groupmeta,'leads':rows,'contrasts':contrasts,'metrics':metrics,'hashes':{n:hashlib.sha256((P/n).read_bytes()).hexdigest() for n in ['structure-archive.json','trajectory.json','pocket-dynamics.json','leads.json']+[g['coordinates'] for g in traj['coordinateSets']]}}
(P/'ensemble-audit.json').write_text(json.dumps(data,separators=(',',':')))
print('TOTAL',len(rows),len(frames),len(contrasts))
for id in ['RA608','R501','CAT_DE_014','DE05','RA10_B44']:
 r=next((r for r in rows if r['id']==id),None)
 if r:
  print(id,[(g,sum(v['global']['hard']==0 for v in vv),sum(v['local']['hard']==0 for v in vv),q(np.median([v['local']['retained']/max(1,len(r['referenceContacts'])) for v in vv]))) for g,vv in r['groups'].items()])
