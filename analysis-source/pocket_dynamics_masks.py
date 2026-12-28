"""Append exact local fixed-mask membership bits to the compact voxel payload.
Run after pocket_dynamics.py. Supports selecting true local volume in renderer."""
from pathlib import Path
import json,numpy as np
from scipy.spatial import cKDTree
p=Path('dist/data'); q=json.load(open(p/'pocket-dynamics.json')); a=json.load(open(p/'structure-archive.json'));rr=json.load(open(p/'regions.json')); leads=json.load(open(p/'leads.json'))
shape=q['grid']['shape']; origin=q['grid']['origin_A']; pts=np.indices(shape,dtype=np.float32).reshape(3,-1).T+origin
archive_heavy=np.array([x[:3] for x in a['atoms']]); archive_labels=[(x[4],int(x[5])) for x in a['atoms']]
rf={r['id']:r for r in rr['regions']}
masks=[]
for s in q['sites']:
 id=s['id']
 if id.startswith('pose-'):
  x=np.asarray([next(l for l in leads if l['id']==id[5:])['pose']['center']]);radius=7.0
 elif id.startswith('fad-'):
  x=np.asarray([b[:3] for b in a['ligands'][int(id[4:])-1]['atoms']]);radius=5.0
 else:
  k,c=(id.rsplit('-',1) if id.endswith(('-A','-B')) else (id,None));ks={ (z.split(':')[0],int(z.split(':')[1])) for z in rf[k]['keys'] if c is None or z.startswith(c+':')}
  x=archive_heavy[[k in ks for k in archive_labels]];radius=5.
 m=np.isfinite(cKDTree(x).query(pts,workers=3,distance_upper_bound=radius)[0]); assert m.sum()==s['maskVolume_A3'];masks.append(m)
masks=np.asarray(masks);assert len(masks)<=32
def flag(idx):
 vals=np.zeros(len(idx),np.uint32)
 for k,m in enumerate(masks):vals|=(m[idx].astype(np.uint32)<<k)
 return vals.tolist()
for g in q['results']:
 for f in g['frames']:
  for r in f['probes'].values():
   idx=np.asarray(r['candidateVoxels'],dtype=np.int64);r['siteBits']=flag(idx)
   assert all(int(m[idx].sum())==sm['volume_A3'] for m,sm in zip(masks,r['siteMetrics']))
for d in q['recurrence'].values():
 for z in d.values():
  z['pBits']=flag(np.asarray(z['pOnly'],dtype=np.int64));z['wBits']=flag(np.asarray(z['wOnly'],dtype=np.int64))
(p/'pocket-dynamics.json').write_text(json.dumps(q,separators=(',',':'),allow_nan=False))
print('Verified all local volume counts from packed exact masks. Payload:',(p/'pocket-dynamics.json').stat().st_size)
