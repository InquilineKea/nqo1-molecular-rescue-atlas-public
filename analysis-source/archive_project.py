"""For each recovered archive set, project exact aligned displacement from its first frame
onto a fresh Cα elastic network on that same frame. Orthogonal projection (not a trajectory).
"""
import pathlib,json,numpy as np
from scipy.spatial import cKDTree
p=pathlib.Path('dist/data');src=pathlib.Path('vibrational.py').read_text().split('res=[];start=time.time()')[0];exec(src)
sets=json.loads((p/'lowmode-conformers.json').read_text())
for s in sets:
 xyz=np.array(s['frames'][0]['ca']);pairs=cKDTree(xyz).query_pairs(13,output_type='ndarray');ds=np.linalg.norm(xyz[pairs[:,0]]-xyz[pairs[:,1]],axis=1);edges=[(int(i),int(j),min(2.,(7/d)**2)) for (i,j),d in zip(pairs,ds)]
 # Model on first native conformer alone: protein network only, not fitted to observed displacements.
 e,V,err=modes(edge_matrix(xyz,edges));n=len(xyz)
 for f in s['frames']:
  d=(np.array(f['ca'])-xyz).ravel();coef=V.T@d;proj=V@coef;ss=float(d@d);capt=float(proj@proj);rem=d-proj
  f['projection']={'capturedFraction':capt/ss if ss>1e-12 else None,'rms':float(np.sqrt(ss/n)),'residualRms':float(np.linalg.norm(rem)/np.sqrt(n)),'coefficients':np.round(coef,6).tolist(),'ca':np.round(xyz+proj.reshape(-1,3),3).tolist(),'residualPerResidue':np.round(np.linalg.norm(rem.reshape(-1,3),axis=1),4).tolist()}
 s['projectionMethod']={'eigenvalues':e.tolist(),'maxResidual':err,'modeCount':len(e),'method':'same-set first-frame Cα protein-only anisotropic network; exact orthogonal projection of aligned native displacement'}
 print(s['id'],[None if f['projection']['capturedFraction'] is None else round(f['projection']['capturedFraction'],3) for f in s['frames']],flush=True)
(p/'lowmode-conformers.json').write_text(json.dumps(sets,separators=(',',':'),allow_nan=False))
