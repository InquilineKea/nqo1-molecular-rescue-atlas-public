"""Independent sample validation for delivered contacts and directional correlations."""
import json,hashlib
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
P=Path('dist/data'); d=json.loads((P/'dynamic-allostery17.json').read_text()); t=json.loads((P/'trajectory.json').read_text()); p=json.loads((P/'pocket-dynamics.json').read_text()); new=json.loads((P/'native-recovery-coordinate-sets.json').read_text())
sets={g['key']:g for g in t['coordinateSets']+new['coordinateSets']}
assert len(d['groups'])==8 and sum(g['nFrames'] for g in d['groups'])==48
count=0
for g in d['groups']:
 s=sets[g['key']];f=np.fromfile(P/s['coordinates'],dtype='<f4').reshape(s['nFrames'],s['nAtoms'],3)
 assert hashlib.sha256((P/s['coordinates']).read_bytes()).hexdigest()==g['coordinateSHA256']
 pg=next((x for x in p['groups'] if x['key']==s['key']),None)
 if pg:f=np.stack([x@np.asarray(m['fit']['R'])+np.asarray(m['fit']['t']) for x,m in zip(f,pg['frames'])])
 else:f=f.astype(float)
 n=len(g['nodes']);mat=np.fromfile(P/g['dccFile'],dtype='<i2').reshape(n,n)
 assert (mat==mat.T).all() and np.all(mat.diagonal()==10000) and np.abs(mat).max()<=10000
 def ids(z):
  return [i for i,a in enumerate(s['atoms']) if (a['isFad'] and z['fad'] and a['chain']==z['chain']) or (not a['isFad'] and not z['fad'] and a['chain']==z['chain'] and a['resn']==z['resn'])]
 def xyz(z):
  k=ids(z)
  return f[:,k].mean(axis=1) if z['fad'] else f[:,next(i for i in k if s['atoms'][i]['name']=='CA')]
 # Across edges, verify all stored masks and correlation quantization plus 50 exact distance recomputations.
 for i,j,o,dist,r,lo,hi,adj,mask in g['edges']:
  assert abs(o-sum(mask)/len(mask))<.0001 and abs(r*10000-mat[i,j])<1.01 and lo<=hi
 for i,j,o,dist,r,lo,hi,adj,mask in g['edges'][::max(1,len(g['edges'])//50)]:
  u,v=g['nodes'][i],g['nodes'][j]
  ds=[cdist(x[ids(u)],x[ids(v)]).min() for x in f]
  assert np.max(np.abs(np.asarray(ds)-dist))<.00051
  assert [v<=4.5 for v in ds]==mask
  def direction(a,b):
   a=(a-a.mean(0)).reshape(-1);b=(b-b.mean(0)).reshape(-1)
   return (a@b)/(np.linalg.norm(a)*np.linalg.norm(b))
  A,B=xyz(u),xyz(v);rr=direction(A,B)
  assert abs(rr-r)<.000051
  loo=[direction(np.delete(A,k,0),np.delete(B,k,0)) for k in range(len(A))]
  assert abs(min(loo)-lo)<.000051 and abs(max(loo)-hi)<.000051
  count+=1
 assert g['metrics']['contacts']==len(g['edges'])
 assert g['metrics']['persistent']==sum(v[2]==1 for v in g['edges'])
 print(g['key'],'validated',len(g['edges']),'edges')
assert len(d['coordinateReplicas'])==4 and len(d['seedComparisons'])==8 and sum(sum(x['frames']) for x in d['seedComparisons'])==640
for x in d['coordinateReplicas']:
 assert x['seeds']==[12217,84743]
 groups=[next(g for g in d['groups'] if g['key']==k) for k in x['keys']]
 edges=[{tuple(sorted([g['nodes'][e[0]]['key'],g['nodes'][e[1]]['key']])):e for e in g['edges']} for g in groups]
 assert set(tuple(q[:2]) for q in x['edges'])==set(edges[0])|set(edges[1])
 for q in x['edges']:
  for m,v in zip(edges,q[2:]):
   expected=m.get(tuple(q[:2]))
   assert v==([expected[2],expected[4],expected[5],expected[6]] if expected else [0,None,None,None])
print(count,'independent exact coordinate contact and DCC/LOO checks; all four replicate join tables verified')
