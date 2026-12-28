"""Exact full-mode Cα ANM compliance from the existing archive receptor models.
Displacement u = H^+ f. Forces are dimensionless model loads; null rigid motion
(translation and rotation) removed. H is not a calibrated molecular Hessian.
Store symmetric H^+ packed upper triangle, int16 quantized at stated scale.
"""
import numpy as np
from scipy import linalg
from scipy.spatial.distance import cdist
from pathlib import Path
import json,itertools,time,hashlib
p=Path('dist/data');cor=json.loads((p/'correlation-index.json').read_text());vib=json.loads((p/'vibration-index.json').read_text())
data={'schema':1,'method':'Full non-rigid Cα anisotropic network compliance, u=H⁺f. Protein springs 13 Å cutoff k=min(2,(7/d)^2), directional along Cα–Cα distance. FAD contact springs k=.45/m for each pair in a mapped ≤4.5 Å heavy-atom contact group. f is a unit arbitrary model load at the chosen node, or equal coherent loads 1/√m at m anchors. H⁺ projects out six rigid-body modes (net force and torque). ΩRMS is sqrt(sum of squared norms of X/Y/Z responses /3), equivalent to isotropic directional expectation. No measured forces, solvent, binding or time kinetics. Dimer-graph paths are geometric shortest-cost chains, not demonstrated causal routes.','models':[]}
for model in cor['models']:
    mid=model['id'];m=json.loads((p/f'aa-{mid}.json').read_text());rs=m['residues'];n=len(rs);xyz=np.array([m['atoms'][r['ca']][:3] for r in rs]);d=cdist(xyz,xyz);H=np.zeros((n*3,n*3));edges={}
    for i,j in zip(*np.where(np.triu((d<=13)&(d>0),1))):edges[(int(i),int(j))]=min(2.,(7/d[i,j])**2)
    fad=[]
    for l in m['ligands']:
        if not l['name'].startswith('FAD'):continue
        pts=np.array([a[:3] for a in l['atoms']]);ad=cdist(np.array([x[:3] for x in m['atoms']]),pts).min(axis=1);ids=[i for i,r in enumerate(rs) if min(ad[r['atoms']])<=4.5]
        fad.append({'name':l['name'],'chain':l.get('chain'),'indices':ids,'center':pts.mean(0).round(4).tolist()})
        for i,j in itertools.combinations(ids,2):edges[(i,j)]=edges.get((i,j),0)+.45/len(ids)
    for (i,j),k in edges.items():
        vec=xyz[i]-xyz[j];u=vec/np.linalg.norm(vec);b=k*np.outer(u,u);I=slice(3*i,3*i+3);J=slice(3*j,3*j+3);H[I,I]+=b;H[J,J]+=b;H[I,J]-=b;H[J,I]-=b
    E,V=linalg.eigh(H,driver='evd',check_finite=False,overwrite_a=True);z=int(np.sum(abs(E)<1e-8))
    if z!=6:raise ValueError((mid,z,E[:9]))
    # Reuse eigenpairs to construct exact Moore-Penrose inverse and projection test without dense multiply.
    W=V[:,6:];e=E[6:];C=(W/e)@W.T;K=3*n;C=(C+C.T)*.5
    # Check low eigenvalues reproduce archived base, separate code implementation.
    old=next(x['base']['eigenvalues'] for x in vib['models'] if x['id']==mid)
    err=max(abs(e[:16]-old));assert err<1e-6,(mid,err)
    # Quantize packed full symmetric upper triangle; order for row i: C[i, i:K].
    tri=np.triu_indices(K);scale=float(np.max(abs(C))/32760);q=np.rint(C[tri]/scale).astype('<i2');bpath=p/f'allostery-{mid}.bin';q.tofile(bpath)
    cq=q.astype(float)*scale;maxq=float(np.max(abs(cq-C[tri])));assert maxq<=scale*.501
    ca=np.array([r['ca'] for r in rs]); 
    # validate Moore-Penrose property on a deterministic random force and projected null force.
    rng=np.random.default_rng(20261228);f=rng.standard_normal(K);cf=C@f;res=np.linalg.norm(W@(e*(W.T@cf))-W@(W.T@f))/np.linalg.norm(f);null=np.linalg.norm(C@V[:,:6]);assert res<1e-7 and null<1e-7
    data['models'].append({'id':mid,'title':m['title'],'genotype':m['genotype'],'n':n,'dof':K,'keys':[x['key'] for x in rs],'coords':xyz.round(4).tolist(),'residues':[{'key':r['key'],'chain':r['chain'],'n':r['n'],'aa':r['aa'],'name':r['name'],'ss':r.get('ss','L')} for r in rs],'fad':fad,'regions':model['regions'],'support':model['support'],'edges':[[i,j,round(k,6)] for (i,j),k in edges.items()],'file':bpath.name,'scale':scale,'sha256':hashlib.sha256(bpath.read_bytes()).hexdigest(),'nonRigidModes':int(K-z),'rigidModesRemoved':z,'minEigenvalue':float(e[0]),'maxEigenvalue':float(e[-1]),'maxQuantizationAbsError':maxq,'responseResidual':float(res),'nullComplianceNorm':float(null),'maxArchivedEigenvalueDelta':float(err)})
    print(mid,n,K,len(edges),z,round(res,12),round(maxq,8),flush=True)
# Canonical site matching by Jaccard identity overlap to the exact archived receptor.
ref=next(m for m in data['models'] if m['id']=='archive')
r=[{ref['keys'][i] for i in f['indices']} for f in ref['fad']]
for m in data['models']:
    for a in m['fad']:
        keys={m['keys'][i] for i in a['indices']}
        score=[len(keys&x)/len(keys|x) for x in r]
        a['site']=int(np.argmax(score))+1;a['archiveContactJaccard']=max(score)
    assert len({a['site'] for a in m['fad']})==2
(p/'allostery-index.json').write_text(json.dumps(data,separators=(',',':')))
