"""Dimer anisotropic normal modes from archived Cα geometries. New
coarse-grained mechanical model, not MD or a validated rescue model.
Protein edges <=13 A, k=min(2,(7/d)^2). Two FAD contact cliques k=.45/m,
and selected virtual ligand clique k=.6/m. Directional springs along
Cα-Cα unit vectors. Rigid-body translation and rotation eigenmodes removed.
"""
import pathlib, json, time, math, itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.optimize import linear_sum_assignment
p=pathlib.Path('dist/data');idx=json.loads((p/'correlation-index.json').read_text())
K=16
def load(id):return json.loads((p/f'aa-{id}.json').read_text())
def coords(a):return np.array([x[:3] for x in a])
def contacts(m,lig):
 a=coords(m['atoms']);b=coords(lig['atoms'])
 d=np.linalg.norm(a[:,None,:]-b[None,:,:],axis=2).min(1)
 return [i for i,r in enumerate(m['residues']) if min(d[r['atoms']])<=4.5]
def edge_matrix(xyz,edges):
 edges=np.array(edges,float)
 n=len(xyz)
 if not len(edges):return coo_matrix((3*n,3*n)).tocsc()
 i,j=edges[:,0].astype(int),edges[:,1].astype(int);v=xyz[i]-xyz[j];d=np.linalg.norm(v,axis=1);u=v/np.maximum(d[:,None],1e-12)
 blk=edges[:,2,None,None]*u[:,:,None]*u[:,None,:]
 ar=np.arange(3);ri=(3*i[:,None]+ar).repeat(3,axis=1);rj=(3*j[:,None]+ar).repeat(3,axis=1);ci=np.tile(3*i[:,None]+ar,(1,3));cj=np.tile(3*j[:,None]+ar,(1,3))
 w=blk.reshape(-1,9)
 return coo_matrix((np.r_[w.ravel(),w.ravel(),-w.ravel(),-w.ravel()],(np.r_[ri.ravel(),rj.ravel(),ri.ravel(),rj.ravel()],np.r_[ci.ravel(),cj.ravel(),cj.ravel(),ci.ravel()])),shape=(3*n,3*n)).tocsc()
def clique(ids,k):
 return [(i,j,k/len(ids)) for i,j in itertools.combinations(ids,2)] if len(ids)>1 else []
def modes(H):
 eig,V=eigsh(H,k=K+6,sigma=-1e-5,which='LM',v0=np.random.default_rng(571).normal(size=H.shape[0]),tol=1e-8)
 order=np.argsort(eig);eig=eig[order];V=V[:,order]
 z=(abs(eig)<1e-7).sum()
 if z!=6 or eig[6]<=1e-7:raise ValueError(f'expected six rigid modes, got {z}, min {eig[0]:g}')
 eig=eig[6:];V=V[:,6:]
 err=np.max(np.linalg.norm(H@V-V*eig,axis=0))
 if err>1e-5:raise ValueError('eigen residual '+str(err))
 return eig,V,float(err)
def write_modes(id,e,V,err,ref=None):
 # Fix signs deterministically; align matched modes to baseline if supplied.
 order=list(range(len(e)));abs_cos=None
 if ref is not None:
  dot=ref.T@V;ii,jj=linear_sum_assignment(-abs(dot));order=[int(jj[np.where(ii==i)[0][0]]) for i in range(len(e))]
  abs_cos=[float(abs(dot[i,j])) for i,j in enumerate(order)]
  V=V[:,order].copy();e=e[order].copy()
  for i,j in enumerate(order):
   if dot[i,j]<0:V[:,i]*=-1
 else:
  V=V.copy()
  for i in range(V.shape[1]):
   if V[np.argmax(abs(V[:,i])),i]<0:V[:,i]*=-1
 # mode-major each normalized vector int16 with per-mode max component scale.
 scales=np.max(abs(V),axis=0)/32767
 out=np.round(V/scales).astype('<i2').T
 file='vibration-'+id+'.bin';out.tofile(p/file)
 return {'file':file,'eigenvalues':np.round(e,9).tolist(),'scales':scales.tolist(),'maxResidual':err,'modeOrder':[i+1 for i in order],'overlap':abs_cos,'nModes':len(e)}
res=[];start=time.time()
# prioritize every exact archived pose first, then other aligned receptors.
order=['archive','mutsame','wtprep','mut4prep','double']
for mid in order:
 m=next(x for x in idx['models'] if x['id']==mid);a=load(mid);rr=a['residues'];n=len(rr);xyz=coords([a['atoms'][r['ca']] for r in rr]);d=np.linalg.norm(xyz[:,None,:]-xyz[None,:,:],axis=2);i,j=np.where(np.triu((d<=13)&(d>0),1));edges=[(int(u),int(v),min(2.,(7/d[u,v])**2)) for u,v in zip(i,j)]
 for l in a['ligands']:
  if l['name'].startswith('FAD'):edges.extend(clique(contacts(a,l),.45))
 H=edge_matrix(xyz,edges);e,V,err=modes(H);base=write_modes(mid+'-base',e,V,err)
 block={'id':mid,'n':n,'name':m['title'],'base':base,'conditions':[],'held':[],'proteinEdges':len(edges)};res.append(block)
 support=sorted(m['support'],key=lambda q:(not q['id'].startswith('query:'),not any(x in q['label'] for x in ['RA608','DE05','CAT_DE_014','Glue_08','RA10_B20','RA10_AM03','RA10_B44','CAT_RA_075'])))
 for q in support:
  if time.time()-start>235 and mid!='archive':break
  try:
   J=H+edge_matrix(xyz,clique(q['indices'],.6));E,W,er=modes(J);r=write_modes(mid+'-'+q['id'].replace(':','-'),E,W,er,V);block['conditions'].append({'id':q['id'],'label':q['label'],'anchors':q['indices'],**r})
  except Exception as ex:block['held'].append({'id':q['id'],'reason':str(ex)})
  if len(block['conditions'])%10==0:print(mid,len(block['conditions']),round(time.time()-start,1),flush=True)
  (p/'vibration-index.json').write_text(json.dumps({'method':'Cα anisotropic network; spatial 13 Å edges with inverse-distance squared stiffness, FAD contact cliques, optional .6 ligand/feature-anchor clique. Six rigid-body modes removed, first 16 non-rigid modes; mode matching by max absolute overlap assignment. Eigenvalues relative units; animation time is illustrative. No solvent or validated force field, no actual ligand motion.','models':res},separators=(',',':')))
 print('done',mid,len(block['conditions']),len(block['held']),round(time.time()-start,1),flush=True)
 if time.time()-start>235:break
print('overall',sum(len(b['conditions']) for b in res),round(time.time()-start,1))
