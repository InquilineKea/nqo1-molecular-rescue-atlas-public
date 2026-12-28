"""Exact archived checkpoint coordinates; sample PCA, not a physical mode calculation."""
import numpy as np,json
from pathlib import Path
P=Path('dist/data')
t=json.loads((P/'trajectory.json').read_text())
p=json.loads((P/'pocket-dynamics.json').read_text())
out={'schema':1,'method':'Per-group six recovered heavy-atom frames, existing archive rigid registration. SVD on mean-centered Cartesian coordinates without mass-weighting; at most five nonzero directions. Equal sample weights, not equilibrium probabilities or kinetic modes. Regional displacement is RMS relative to first saved frame; FAD contacts are minimum heavy-atom distance, not binding energy.','groups':[]}
for g in t['coordinateSets']:
  pg=next(x for x in p['groups'] if x['key']==g['key'])
  raw=np.fromfile(P/g['coordinates'],dtype='<f4').reshape(g['nFrames'],g['nAtoms'],3)
  arr=np.stack([f@np.array(m['fit']['R'])+np.array(m['fit']['t']) for f,m in zip(raw,pg['frames'])])
  flat=arr.reshape(len(arr),-1)
  mean=flat.mean(0)
  d=flat-mean
  u,s,vt=np.linalg.svd(d,full_matrices=False)
  basis=vt[:5]; scores=(u*s)[:,:5]; recon=mean+scores@basis
  assert np.max(np.abs(recon-flat))<1e-9
  payload=np.concatenate([mean[None,:],basis]).astype('<f4')
  filename='empirical-'+g['key']+'.f32';payload.tofile(P/filename)
  atoms=g['atoms'];fad=np.array([a['isFad'] for a in atoms]);bb=np.array([a['name'] in ('N','CA','C','O','OXT') for a in atoms]);regions=[]
  for chain in 'AB':
    for name,lo,hi in [('Core excluding named loops',4,220),('Loop 57–66',57,66),('Entrance loop 127–134',127,134),('P187S neighborhood 180–195',180,195),('CTD 221–273',221,273)]:
      mask=np.array([not a['isFad'] and a['chain']==chain and lo<=a['resn']<=hi and (name!='Core excluding named loops' or not (57<=a['resn']<=66 or 127<=a['resn']<=134 or 180<=a['resn']<=195)) for a in atoms])
      def rms(m):
        return np.sqrt(np.mean(np.sum((arr[:,m]-arr[0,m])**2,axis=-1),axis=1)).round(4).tolist() if m.any() else [None]*len(arr)
      regions.append({'name':chain+' · '+name,'chain':chain,'n':int(mask.sum()),'backbone':rms(mask&bb),'sidechain':rms(mask&~bb)})
  cof=[]
  for ch in sorted(set(a['chain'] for a in atoms if a['isFad'])):
    mask=np.array([a['isFad'] and a['chain']==ch for a in atoms])
    for chain in 'AB':
      for n in [80,127,162,187,247,262,271]:
        rmask=np.array([not a['isFad'] and a['chain']==chain and a['resn']==n for a in atoms])
        if not rmask.any():continue
        dd=np.linalg.norm(arr[:,mask,None,:]-arr[:,None,rmask,:],axis=-1).min(axis=(1,2))
        cof.append({'fad':ch,'residue':f'{chain}:{n}','distances_A':dd.round(4).tolist()})
  resid={}
  for j,a in enumerate(atoms):
    if not a['isFad'] and a['name']=='CA':resid[f"{a['chain']}:{a['resn']}"]=np.linalg.norm(arr[:,j]-arr[0,j],axis=-1).round(4).tolist()
  out['groups'].append({'key':g['key'],'name':pg['label'],'nAtoms':g['nAtoms'],'nFrames':g['nFrames'],'times':[f['time_ps'] for f in g['frames']],'sourceHashes':[f['sha256'] for f in g['frames']],'basisFile':filename,'fractions':(s[:5]**2/sum(s**2)).tolist(),'scores':scores.tolist(),'regions':regions,'cofactorDistances':cof,'residueDisplacements':resid})
(P/'empirical-motion.json').write_text(json.dumps(out,separators=(',',':')))
print('Generated',len(out['groups']),'groups and',sum(g['nFrames'] for g in out['groups']),'native frames')
