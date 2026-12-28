"""Reproducible two-site/residue mass-weighted geometric ENM. Not force-field MD."""
from pathlib import Path
import hashlib,json,itertools
import numpy as np
from scipy.linalg import eigh
from scipy.spatial import cKDTree
P=Path('dist/data')
IDS='wtprep mutsame h80r e247q double wtcrystal mutcrystal h80crystal archive'.split()
BACK={'N','CA','C','O','OXT'}
MASS={'C':12.011,'N':14.007,'O':15.999,'S':32.06,'P':30.974,'F':18.998,'CL':35.45}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def build(m):
 a=json.loads((P/f'aa-{m}.json').read_text())
 atom=np.array([v[:3] for v in a['atoms']]+[v[:3] for l in a['ligands'] for v in l['atoms']],float)
 el=[v[3] for v in a['atoms']]+[v[3] for l in a['ligands'] for v in l['atoms']]
 am=np.array([MASS.get(x.upper(),12.) for x in el])
 beads=[];groups=[];atom_map=np.full(len(atom),-1,int)
 def bead(key,kind,ii,res=None):
  i=len(beads);ii=np.array(ii,int); xyz=np.average(atom[ii],axis=0,weights=am[ii])
  beads.append({'key':key,'kind':kind,'mass':float(am[ii].sum()),'xyz':xyz.tolist(),'residue':res})
  groups.append(ii);atom_map[ii]=i
 for r in sorted(a['residues'],key=lambda r:(r['chain'],int(r['n']))):
  bb=[i for i in r['atoms'] if a['atoms'][i][7] in BACK]; sc=[i for i in r['atoms'] if a['atoms'][i][7] not in BACK]
  if bb:bead(r['key']+'/BB','backbone',bb,r['key'])
  if sc:bead(r['key']+'/SC','sidechain',sc,r['key'])
 off=len(a['atoms']);lc={}
 # For ligand groups use contiguous source-order groups by element-resolved coordinates; one centroid per ligand. Internal cofactor vibration not represented.
 for l in a['ligands']:
  k=l['name']+'@'+l['chain'];lc[k]=lc.get(k,0)+1
  n=len(l['atoms']);bead(k+'#'+str(lc[k]),'FAD' if l['name'].startswith('FAD') else 'other ligand',range(off,off+n));off+=n
 assert (atom_map>=0).all()
 coords=np.array([b['xyz'] for b in beads]); mass=np.array([b['mass'] for b in beads]);n=len(beads)
 pairs=cKDTree(coords).query_pairs(11.5,output_type='ndarray')
 # graph uses two independent mass-weighted centroids per amino acid. Beads of same residue and adjacent backbone have stiffer springs.
 # ligand contact graph includes edges only if any ligand heavy atom actually within 5.0 A of group.
 edge=[]
 for i,j in pairs:
  bi,bj=beads[i],beads[j]
  d=np.linalg.norm(coords[i]-coords[j])
  if d<1e-6: raise ValueError('overlapping beads')
  ligand=bi['residue'] is None or bj['residue'] is None
  if ligand and np.min(np.linalg.norm(atom[groups[i]][:,None,:]-atom[groups[j]][None,:,:],axis=2))>5.:continue
  same=bi['residue'] is not None and bi['residue']==bj['residue']
  ri,rj=bi['residue'],bj['residue']
  seq=ri and rj and ri.split(':')[0]==rj.split(':')[0] and abs(int(ri.split(':')[1])-int(rj.split(':')[1]))==1 and bi['kind']==bj['kind']=='backbone'
  k=24. if same else 16. if seq else .85*(5./d)**2
  edge.append((int(i),int(j),float(k)))
 # A ligand centroid may have contacts to group centroids beyond 11.5A, especially wide inhibitors: include all exact heavy-contact edges.
 eset={(i,j) for i,j,k in edge}
 for j,b in enumerate(beads):
  if b['residue'] is not None:continue
  for i in range(j):
   if (i,j) in eset:continue
   if np.min(np.linalg.norm(atom[groups[i]][:,None,:]-atom[groups[j]][None,:,:],axis=2))<=5:
    d=np.linalg.norm(coords[i]-coords[j]);edge.append((i,j,float(.85*(5./d)**2)))
 H=np.zeros((3*n,3*n))
 for i,j,k in edge:
  e=coords[i]-coords[j];e/=np.linalg.norm(e);h=k*np.outer(e,e)
  s=slice(i*3,i*3+3);t=slice(j*3,j*3+3)
  H[s,s]+=h/mass[i];H[t,t]+=h/mass[j];H[s,t]-=h/np.sqrt(mass[i]*mass[j]);H[t,s]-=h/np.sqrt(mass[i]*mass[j])
 vals,V=eigh(H,driver='evd',check_finite=False,overwrite_a=False)
 nz=np.where(vals>1e-8)[0];nulls=len(vals)-len(nz);assert nulls>=6, nulls
 # 128 soft; middle forty at median; 32 stiffest. All eigenvalues retained to show spectral sampling.
 idx=np.concatenate([nz[:128],nz[len(nz)//2-20:len(nz)//2+20],nz[-32:]])
 U=V[:,idx];v=vals[idx];Q=U.T.reshape(-1,n,3);p=(Q**2).sum(2)
 err=float(np.max(np.linalg.norm(H@U-U*v,axis=0)));ortho=float(np.max(np.abs(U.T@U-np.eye(len(v)))))
 assert err<1e-7 and ortho<1e-8
 cats={kind:np.array([i for i,b in enumerate(beads) if b['kind']==kind],int) for kind in ('backbone','sidechain','FAD','other ligand')}
 regs={k:[] for k in ['chain A','chain B','FAD loop 127–134','CTD 221–274','P187 vicinity 180–194','H80 vicinity 74–86','E247 vicinity 241–253']}
 for i,b in enumerate(beads):
  if not b['residue']:continue
  c,r=b['residue'].split(':');r=int(r)
  regs['chain '+c].append(i)
  for title,lo,hi in [('FAD loop 127–134',127,134),('CTD 221–274',221,274),('P187 vicinity 180–194',180,194),('H80 vicinity 74–86',74,86),('E247 vicinity 241–253',241,253)]:
   if lo<=r<=hi:regs[title].append(i)
 # displacement vectors in Cartesian length per generalized coordinate. Quantization stores mass-weighted eigenvector, not displacement.
 scaling=np.abs(U.T).max(axis=1)/32767
 quant=np.round(U.T/scaling[:,None]).astype('<i2')
 binname=f'multiscale17-{m}.i16';quant.tofile(P/binname)
 rec=[]
 for i,(eig,rank,prob) in enumerate(zip(v,idx,p)):
  rec.append(dict(index=i+1,rank=int(rank-nulls+1),band='soft' if i<128 else 'middle' if i<168 else 'stiff',eigenvalue=float(eig),effectiveBeads=float(1/(prob**2).sum()),participation=float(1/(prob**2).sum()/n),categories={k:float(prob[ids].sum()) for k,ids in cats.items()},regions={k:float(prob[ids].sum()) for k,ids in regs.items()},strongest=[dict(key=beads[j]['key'],weight=float(prob[j])) for j in np.argsort(prob)[-6:][::-1]],scale=float(scaling[i])))
 desc={k:a[k] for k in ['id','title','genotype','note','source']}
 desc.update(beads=beads,atomMap=atom_map.tolist(),nAtoms=len(atom),edges=len(edge),nulls=nulls,positiveSpectrum=vals[nz].tolist(),maxResidual=err,orthogonality=ortho,modes=rec,binary=binname,sha256=sha(P/binname),sourceSHA256=sha(P/f'aa-{m}.json'),ligands=[l['name'] for l in a['ligands']])
 B={b['residue']:i for i,b in enumerate(beads) if b['kind']=='backbone'}
 # true projection onto common backbone displacements, normalized in an unweighted coordinate metric.
 R=Q[:,[B[k] for k in B],:]/np.sqrt(mass[[B[k] for k in B]])[None,:,None]
 return desc,B,R
models=[]; bases={}
for m in IDS:
 print('running',m,flush=True)
 desc,B,R=build(m); models.append(desc);bases[m]=(B,R)
 print(m,len(desc['beads']),desc['edges'], 'nulls',desc['nulls'],'resid',desc['maxResidual'],'soft/max effective',max(x['effectiveBeads'] for x in desc['modes'][:128]),flush=True)
# compare same canonical residue keys; no comparison across different bead identities. Orthonormal subspaces after projection to observed common BBs.
comp=[]
for a,b in itertools.combinations(IDS,2):
 A,X=bases[a];B,Y=bases[b];keys=sorted(set(A)&set(B))
 ai={x:i for i,x in enumerate(A)};bi={x:i for i,x in enumerate(B)}
 X=X[:,[ai[k] for k in keys],:].reshape(200,-1);Y=Y[:,[bi[k] for k in keys],:].reshape(200,-1)
 bands=[]
 for name,lo,hi in [('soft 1–16',0,16),('soft 17–64',16,64),('soft 65–128',64,128),('middle 40',128,168),('stiff 32',168,200)]:
  x=X[lo:hi];y=Y[lo:hi];qx=np.linalg.qr(x.T,mode='reduced')[0];qy=np.linalg.qr(y.T,mode='reduced')[0]
  s=np.linalg.svd(qx.T@qy,compute_uv=False);s=np.clip(s,0,1)
  bands.append(dict(name=name,rmsip=float(np.sqrt(np.mean(s*s))),principalMin=float(s.min()),principalMax=float(s.max()),anglesDegrees=np.rad2deg(np.arccos(s)).tolist()))
 comp.append(dict(a=a,b=b,commonBackbone=len(keys),bands=bands))
out={'schema':1,'model':'Mass-weighted directional centroid network, two sites per residue (backbone and side chain where present); each resolved FAD or deposited inhibitor is represented by one mass-weighted centroid. Geometry from exact archived AA models. Nonbonded bead contact radius 11.5 Å; ligand edges require observed heavy-atom contact ≤5 Å. Springs k=24 within residue, 16 between adjacent backbone groups, .85(5/d)^2 otherwise. Units arbitrary, no torsion/solvent/electrostatics or chemical parameters. All positive spectral eigenvalues computed; 200 vectors sampled by rank per structure. Side-chain centroid motion is not atomistic vibration. Pair comparisons use QR-orthonormalized displacement projections on shared canonical backbone, RMSIP = sqrt(mean squared singular values). Crystal inhibitors are authentic deposited poses, not matched ligand-only interventions.','models':models,'comparisons':comp}
(P/'multiscale17.json').write_text(json.dumps(out,separators=(',',':')))
print('complete',len(models),len(comp),flush=True)
