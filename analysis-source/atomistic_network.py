"""NQO1 all-heavy-atom directional spring surrogate. Not molecular dynamics or forcefield."""
from pathlib import Path
import numpy as np, json, hashlib, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.sparse.linalg import eigsh
P=Path('dist/data')
aa=json.load(open(P/'aa-archive.json')); ref=json.load(open(P/'structure-archive.json'))
protein=aa['atoms']; ligs=aa['ligands']; xyz=np.array([x[:3] for x in protein]+[x[:3] for l in ligs for x in l['atoms']],dtype=np.float64)
elems=[x[3] for x in protein]+[x[3] for l in ligs for x in l['atoms']]
N=len(xyz); nP=len(protein); massmap={'C':12.011,'N':14.007,'O':15.999,'S':32.06,'P':30.974,'F':18.998,'CL':35.45}
mass=np.array([massmap.get(e.upper(),12.) for e in elems])
atomkeys=[x[4]+':'+str(x[5]) for x in protein]+[f'FAD:{i+1}' for i,l in enumerate(ligs) for _ in l['atoms']]
resnums=np.array([int(a[5]) for a in protein]+[-10000]* (N-nP));chains=np.array([a[4] for a in protein]+[f'FAD{i}' for i,l in enumerate(ligs) for _ in l['atoms']])
bonds=set()
for r in aa['residues']:
 for i,j in r['bonds']:
  assert atomkeys[i]==r['key'] and atomkeys[j]==r['key']
  bonds.add(tuple(sorted((i,j))))
# peptide links, unique canonical identity
lookup={(a[4],int(a[5]),a[7]):i for i,a in enumerate(protein)}
for (ch,r,an),i in lookup.items():
 if an=='C' and (ch,r+1,'N') in lookup:
  j=lookup[(ch,r+1,'N')]
  if np.linalg.norm(xyz[i]-xyz[j])<1.8:bonds.add(tuple(sorted((i,j))))
off=nP
for i,l in enumerate(ligs):
 a=ref['ligands'][i];assert np.array_equal(np.array([v[:3] for v in a['atoms']]),np.array([v[:3] for v in l['atoms']]))
 for u,v,*_ in a['bonds']: bonds.add(tuple(sorted((off+u,off+v))))
 off+=len(l['atoms'])
candidates=cKDTree(xyz).query_pairs(5.4,output_type='ndarray')
# Include all local geometric contacts, covalent bonds ordered first.
bondarr=np.array(sorted(bonds),dtype=np.int32)
mask=np.array([tuple(x) not in bonds for x in candidates],bool)
other=candidates[mask]
edges=np.vstack([bondarr,other]);a,b=edges.T
delta=xyz[b]-xyz[a];r=np.linalg.norm(delta,axis=1);assert r.min()>.35
same_res=np.array([atomkeys[i]==atomkeys[j] for i,j in edges])
neighbor=(chains[a]==chains[b])&(abs(resnums[a]-resnums[b])==1)&(a<nP)&(b<nP)
k=np.where(same_res,6.,np.where(neighbor,3.,.85*(4./r)**2));k[:len(bondarr)]=40.
u=delta/r[:,None];H=k[:,None,None]*u[:,:,None]*u[:,None,:]
q=np.arange(3);ii=(3*a[:,None]+q).repeat(3,axis=1).reshape(-1);ij=np.tile(3*a[:,None]+q,(1,3)).reshape(-1)
ji=(3*b[:,None]+q).repeat(3,axis=1).reshape(-1);jj=np.tile(3*b[:,None]+q,(1,3)).reshape(-1)
flat=H.reshape(-1,9);ma,mb=mass[a,None],mass[b,None]
rows=np.concatenate([ii,ji,ii,ji]);cols=np.concatenate([ij,jj,jj,ij]);vals=np.concatenate([(flat/ma).ravel(),(flat/mb).ravel(),(-flat/np.sqrt(ma*mb)).ravel(),(-flat/np.sqrt(ma*mb)).ravel()])
Hess=sp.coo_matrix((vals,(rows,cols)),shape=(3*N,3*N)).tocsr();Hess.sum_duplicates()
print('atoms',N,'bonds',len(bonds),'edges',len(edges),'Hessian nnz',Hess.nnz,flush=True)
# Shift-invert at negative sigma to avoid singular rigid subspace. 
rng=np.random.default_rng(187); v0=rng.normal(size=3*N)
ev,V=eigsh(Hess,k=38,sigma=-0.002,which='LM',tol=1e-9,v0=v0)
order=np.argsort(ev);ev=ev[order];V=V[:,order];nzero=int(np.sum(ev<1e-7));print('lowest',ev[:10], 'zeros',nzero,flush=True)
sel=np.where(ev>=1e-7)[0][:30];assert len(sel)>=24 and nzero==6
low=ev[sel];lowvec=V[:,sel]; 
# Validate localized stiff end of THIS model spectrum; eight directions.
hi,hv=eigsh(Hess,k=8,which='LA',tol=1e-7,v0=v0);o=np.argsort(hi);hi=hi[o];hv=hv[:,o]
print('highest',hi,flush=True)
mid,mv=eigsh(Hess,k=12,sigma=.08,which='LM',tol=1e-8,v0=v0);o=np.argsort(mid);mid=mid[o];mv=mv[:,o];print('midband',mid,flush=True)
eig=np.concatenate([low,mid,hi]);v=np.column_stack([lowvec,mv,hv]);rres=np.linalg.norm(Hess@v-v*eig,axis=0);ortho=float(np.max(np.abs(v.T@v-np.eye(v.shape[1]))))
print('resid',rres.max(),'ortho',ortho,flush=True);assert rres.max()<1e-4 and ortho<1e-5
mode=(v.T.reshape(-1,N,3)/np.sqrt(mass)[None,:,None]).astype('<f4')
# per-region mode localization (mass weighted squared amplitude)
mode_mass=(v.T.reshape(-1,N,3)**2).sum(2)
reg={'core_A':[i for i,a in enumerate(protein) if a[4]=='A' and 1<=a[5]<=220], 'core_B':[i for i,a in enumerate(protein) if a[4]=='B' and 1<=a[5]<=220], 'CTD_A':[i for i,a in enumerate(protein) if a[4]=='A' and a[5]>220], 'CTD_B':[i for i,a in enumerate(protein) if a[4]=='B' and a[5]>220], 'loop_127_134':[i for i,a in enumerate(protein) if 127<=a[5]<=134], 'FAD':list(range(nP,N)), 'sidechain':[i for i,a in enumerate(protein) if a[7] not in ('N','CA','C','O','OXT')]}
metrics=[dict(index=i+1,eigenvalue=float(eig[i]),frequency_model=float(np.sqrt(eig[i])),band='soft-end' if i<len(low) else 'intermediate band' if i<len(low)+len(mid) else 'stiff-end',residual=float(rres[i]),effective_atoms=float(1/(mode_mass[i]**2).sum()),regions={k:float(mode_mass[i,v].sum()) for k,v in reg.items()}) for i in range(len(eig))]
np.asarray(np.column_stack([a,b,r,k]),dtype='<f4').tofile(P/'atomistic-edges.f32');mode.tofile(P/'atomistic-modes.f32');np.asarray(xyz,dtype='<f4').tofile(P/'atomistic-reference.f32')
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
data={'schema':1,'nAtoms':N,'nProteinAtoms':nP,'nModes':len(eig),'nLow':len(low),'nMid':len(mid),'nEdges':len(edges),'nCovalent':len(bondarr),'nZero':nzero,'mass':mass.tolist(),'modes':metrics,'atomKeys':atomkeys,'radiiModel':'Covalent k=40; within residue k=6; neighbor residue k=3; other contacts k=.85*(4/d)^2. All distances Å; spring constants, time, energy are arbitrary consistent model units, not MD force-field quantities. Mass-weighted heavy-atom directional Hessian, fixed graph.', 'source':'Exact aa-archive P187S dimer heavy atoms and both archived FAD coordinates, residue bonds and exact archived FAD bond graph.', 'method':'H = mass-weighted sum of directional central-spring Hessians. Six null rigid-body eigenvectors excluded. Thirty soft-end, twelve intermediate-band and eight stiff-end eigenvectors (not a complete spectrum); orthogonality and residual verified. Mode vectors are displacements per mass-weighted generalized coordinate. Nonlinear dynamics evaluated using exact spring length in the retained basis, constrained by max displacement and covalent strain guard. No solvent, hydrogens, electrostatics, ligand binding or real vibrational frequencies.', 'modeOrthoError':ortho,'maxEigenResidual':float(rres.max()),'files':{n:sha(P/n) for n in ['atomistic-edges.f32','atomistic-modes.f32','atomistic-reference.f32','aa-archive.json','structure-archive.json']}}
(P/'atomistic-network.json').write_text(json.dumps(data,separators=(',',':')))
print('wrote',len(eig),'modes',flush=True)
