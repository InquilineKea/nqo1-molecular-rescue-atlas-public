"""Compute exact backbone torsions from archived production coordinates; no empirical classification."""
import numpy as np,json
from pathlib import Path
P=Path(__file__).resolve().parent/'dist/data/full-replicas';idx=json.load(open(P/'index.json'))
def dih(a,b,c,d):
 b0=a-b;b1=c-b;b2=d-c;u=b1/np.linalg.norm(b1,axis=-1,keepdims=True);v=b0-(b0*u).sum(-1,keepdims=True)*u;w=b2-(b2*u).sum(-1,keepdims=True)*u
 return np.degrees(np.arctan2((np.cross(u,v)*w).sum(-1),(v*w).sum(-1)))
def independent(a,b,c,d):
 # independent plane normals and signed rotation
 u=b-a;v=c-b;w=d-c;n1=np.cross(u,v);n2=np.cross(v,w);return np.degrees(np.arctan2(np.einsum('...i,...i->...',np.cross(n1,n2),v/np.linalg.norm(v,axis=-1,keepdims=True)),np.einsum('...i,...i->...',n1,n2)))
rows=[];total=invalid=0;maxerr=0
for rec in idx['replicas']:
 k=rec['key'];m=json.load(open(P/(k+'.json')));X=np.fromfile(P/m['coordinates'],dtype='<f4').reshape(40,m['nAtoms'],3).astype(float)
 by={(a['chain'],a['resn'],a['name']):i for i,a in enumerate(m['atoms']) if not a['isFad']};names={(a['chain'],a['resn']):a['res'] for a in m['atoms'] if not a['isFad']};rlist=[];indices=[]
 for (c,n),name in sorted(names.items()):
  keys=[(c,n-1,'C'),(c,n,'N'),(c,n,'CA'),(c,n,'C'),(c,n+1,'N')]
  if not all(a in by for a in keys):continue
  category='Glycine' if name=='GLY' else 'Proline' if name=='PRO' else 'Pre-proline' if names.get((c,n+1))=='PRO' else 'Other'
  rlist.append({'key':f'{c}:{n}','res':name,'category':category});indices.append([by[a] for a in keys])
 Y=X[:,np.array(indices),:];phi=dih(Y[:,:,0],Y[:,:,1],Y[:,:,2],Y[:,:,3]);psi=dih(Y[:,:,1],Y[:,:,2],Y[:,:,3],Y[:,:,4]);dphi=independent(Y[:,:,0],Y[:,:,1],Y[:,:,2],Y[:,:,3]);dpsi=independent(Y[:,:,1],Y[:,:,2],Y[:,:,3],Y[:,:,4]);
 wrapped=lambda a,b:abs((a-b+180)%360-180)
 err=max(np.max(wrapped(phi,dphi)),np.max(wrapped(psi,dpsi)));maxerr=max(maxerr,err);assert err<1e-8
 prev=np.linalg.norm(Y[:,:,0]-Y[:,:,1],axis=-1);next=np.linalg.norm(Y[:,:,3]-Y[:,:,4],axis=-1);valid=(prev>.9)&(prev<1.8)&(next>.9)&(next<1.8)&np.isfinite(phi)&np.isfinite(psi)
 arr=np.stack([phi,psi],axis=-1);arr=np.round(arr*10).astype('<i2');arr[~valid]=32767;out=k+'_rama.i16';arr.tofile(P/out)
 total+=valid.size;invalid+=int((~valid).sum());rows.append({'key':k,'residues':rlist,'frames':40,'file':out,'invalidPairs':int((~valid).sum()),'nPairs':int(valid.sum()),'minPeptideBond_A':float(min(prev.min(),next.min())),'maxPeptideBond_A':float(max(prev.max(),next.max()))})
 print(k,len(rlist),int((~valid).sum()),'angles sample',np.round(phi[0,8:11],1),np.round(psi[0,8:11],1))
q={'schema':1,'replicas':rows,'totalPairs':total,'invalidPairs':invalid,'quantization':'int16 ×0.1 degrees; 32767 missing/failed peptide-link gate','definition':'Phi C(i−1), N(i), Cα(i), C(i); psi N(i), Cα(i), C(i), N(i+1). Computed from continuous archived whole-protein coordinates, excluding residues without both adjacent peptide links; 0.9–1.8 Å peptide linkage gate.','interpretation':'Raw plotted geometrical diagnostic. Gly, Pro, pre-Pro and other categories separated; no empirical residue-specific favored or outlier contours, and no MolProbity score. Neither a normal-looking plot nor passing file checks certifies the physical simulation.'}
(P/'ramachandran.json').write_text(json.dumps(q,separators=(',',':')));print('PASS',total,'torsion pairs; invalid',invalid,'independent angle max error',maxerr)
