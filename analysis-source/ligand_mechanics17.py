"""Counterfactual matched C-alpha compliance on the same archived receptor coordinates.
Ligand contact springs are optional toy mechanical constraints, minimized over six free
rigid-body ligand motions. No fixed ligand anchors, MD, force-field energies or chemical
stability claims. Geometry fails held explicitly; no electrostatics assumed.
"""
import hashlib,json,os
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from scipy.linalg import eigh, cholesky, solve_triangular
from scipy.sparse import coo_matrix
from itertools import combinations
D=Path('dist/data')
def read(name):return json.loads((D/(name+'.json')).read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def r(x,n=6):return round(float(x),n)
leads=[q for q in read('leads') if q.get('pose')]
arch=read('structure-archive');traj=read('trajectory');audit=read('ensemble-audit')
A={x['key']:x for x in audit['leads']}; assert len(leads)==len(A)==56
radii={'C':1.7,'N':1.55,'O':1.52,'S':1.8,'P':1.8,'F':1.47,'CL':1.75,'BR':1.85,'I':1.98,'B':1.92,'SI':2.1}
def radius(v):return radii.get(v.upper(),1.7)
def frame(x,keys,elements,ca,fads,desc):
    keys=np.asarray(keys);ca=np.asarray(ca); x=np.asarray(x,dtype=float)
    fads=[np.asarray(i) for i in fads]
    prot=np.ones(len(keys),bool)
    for idx in fads:prot[idx]=False
    K=list(keys[ca]);assert len(K)==len(set(K))
    return dict(x=x,keys=keys,prot=prot,ca=ca,cakeys=K,elements=elements,radii=np.array([radius(e) for e in elements]),fads=fads,desc=desc)
x=[v[:3] for v in arch['atoms']];keys=[f'{v[4]}:{v[5]}' for v in arch['atoms']];e=[v[3] for v in arch['atoms']];ca=[i for i,v in enumerate(arch['atoms']) if v[7]=='CA']
fads=[]
for i,f in enumerate(arch['ligands']):
    assert 'FAD' in f['name']; fads.append(np.arange(len(x),len(x)+len(f['atoms'])));x += [a[:3] for a in f['atoms']];keys += [f'FAD-{i+1}']*len(f['atoms']); e += [a[3] for a in f['atoms']]
frames=[frame(x,keys,e,ca,fads,{'key':'archive','label':'Exact archived docked receptor', 'time':None,'group':'archive','frame':None})]
for g,ag in zip(traj['coordinateSets'],audit['groups']):
    assert g['key']==ag['key']; raw=np.fromfile(D/g['coordinates'],dtype='<f4').reshape(g['nFrames'],g['nAtoms'],3)
    atoms=g['atoms']; fads=[np.array([i for i,a in enumerate(atoms) if a['isFad'] and a['chain']==c]) for c in sorted(set(a['chain'] for a in atoms if a['isFad']))]
    keys=[f"{a['chain']}:{a['resn']}" for a in atoms]; elements=[a['element'] for a in atoms]
    for i,fit in enumerate(ag['fits']):
        X=raw[i].astype(float)@np.array(fit['R'])+np.array(fit['t'])
        frames.append(frame(X,keys,elements,g['caIndices'],fads,{'key':g['key']+'-'+str(i),'label':ag['label']+' '+str(ag['times'][i])+' ps','time':ag['times'][i],'group':g['key'],'frame':i,'seed':g['seed']}))
assert len(frames)==25
canonical=[f'{c}:{i}' for c in ['A','B'] for i in range(1,275)]
REG=['FAD loop','Entrance loop','Dimer seam','CTD','Distal tail','P187S hinge']
scales=[.1,.5,2.]
def baseline(f):
    ca=f['x'][f['ca']]; n=len(ca); dist=cdist(ca,ca); H=np.zeros((3*n,3*n))
    edges={(i,j):min(2.,(7/dist[i,j])**2) for i,j in zip(*np.where(np.triu((dist<=13)&(dist>0),1)))}
    amap={key:i for i,key in enumerate(f['cakeys'])}
    for idx in f['fads']:
        near=cdist(f['x'][f['prot']],f['x'][idx]).min(1)<=4.5;k=f['keys'][f['prot']][near]
        ids=sorted({amap[v] for v in k if v in amap})
        for i,j in combinations(ids,2):edges[(i,j)]=edges.get((i,j),0)+.45/len(ids)
    for (i,j),k in edges.items():
        v=(ca[i]-ca[j])/dist[i,j]; b=k*np.outer(v,v); I=slice(3*i,3*i+3);J=slice(3*j,3*j+3)
        H[I,I]+=b;H[J,J]+=b;H[I,J]-=b;H[J,I]-=b
    ev,V=eigh(H,driver='evd',check_finite=False); assert np.sum(abs(ev)<1e-8)==6,(f['desc'],ev[:12])
    W=V[:,6:]; C=(W/ev[6:])@W.T; C=(C+C.T)*.5; tr=np.diag(C).reshape(-1,3).sum(1)
    # opposite-chain real heavy atom interface rather than a fixed arbitrary residue list
    pa=np.flatnonzero(f['prot'] & np.char.startswith(f['keys'],'A:'));pb=np.flatnonzero(f['prot'] & np.char.startswith(f['keys'],'B:'))
    aa,bb=np.where(cdist(f['x'][pa],f['x'][pb])<=4.5); pair_keys=sorted({(f['keys'][pa[i]],f['keys'][pb[j]]) for i,j in zip(aa,bb)})
    pairs=[(amap[a],amap[b]) for a,b in pair_keys if a in amap and b in amap]
    # directional contact opening response: x=unit inter-CA direction dot relative displacement.
    seamnodes=set(i for pair in pairs for i in pair); nrs=np.array([int(k.split(':')[1]) for k in f['cakeys']]);chains=np.array([k[0] for k in f['cakeys']])
    regs=[(nrs>=57)&(nrs<=66),(nrs>=127)&(nrs<=134),np.array([i in seamnodes for i in range(n)]),(nrs>=225),(nrs>=254),(nrs>=184)&(nrs<=192)]
    regidx={c+' '+nm:np.flatnonzero(mask & (chains==c)) for c in ['A','B'] for nm,mask in zip(REG,regs)}
    regidx.update({nm:np.flatnonzero(mask) for nm,mask in zip(REG,regs)})
    edgevec=np.array([(ca[i]-ca[j])/dist[i,j] for i,j in pairs])
    E=np.zeros((len(pairs),3*n))
    for a,((i,j),v) in enumerate(zip(pairs,edgevec)):E[a,3*i:3*i+3]=v;E[a,3*j:3*j+3]=-v
    # E is independent of global rigid motion; no pseudo-inverse projection artifacts here.
    EC=E@C; seamBase=np.sum(EC*E,axis=1)
    assert min(seamBase)>0
    # anchor responses under isotropic loads; per-region RMS of displacement matrix.
    anchors=[amap[k] for k in ['A:187','A:80','A:247','A:271','B:187','B:80','B:247','B:271'] if k in amap]
    dof=np.array([3*i+d for i in anchors for d in range(3)])
    b0=C[:,dof].reshape(n,3,len(anchors),3); brms=np.sqrt(np.sum(b0*b0,axis=(1,3))/3)
    # verify numerical nulls and inverse property
    err=np.linalg.norm(H@C@V[:,6:9]-V[:,6:9]); assert err<1e-7
    return dict(ca=ca,n=n,C=C,H=H,tr=tr,regs=regidx,amap=amap,pairs=pairs,E=E,seamBase=seamBase,anchors=anchors,dof=dof,brms=brms,rigid=V[:,:6],err=err,eigenvalues=ev[6:],edges=len(edges))
def evaluate(f,b,L,X,place):
    n=b['n'];ca=b['ca'];C=b['C']; d=cdist(X,f['x']);gap=d-np.array([radius(a[3]) for a in L['pose']['atoms']])[:,None]-f['radii'][None,:]
    hard=int((gap.min(1)<=-.6).sum())
    metrics={'hardAtoms':hard,'minGap':r(gap.min()),'minFadGap':r(gap[:,~f['prot']].min()), 'contactCutoff':4.5}
    if place!='archive':
        row=A[L['key']]['groups'][f['desc']['group']][f['desc']['frame']][place]
        assert abs(metrics['minGap']-row['minGap'])<.0002,(L['id'],metrics,row)
        assert hard==row['hard']
    # one nearest heavy-atom pair per residue, including true residue identity
    by=[]
    for key,i in b['amap'].items():
        inds=np.flatnonzero(f['prot']&(f['keys']==key));p,j=np.unravel_index(d[:,inds].argmin(),(len(X),len(inds)))
        dm=d[p,inds[j]]
        if dm<=4.5:by.append((i,int(p),float(dm),int(inds[j])))
    metrics['contacts']=[{'residue':f['cakeys'][i],'atom':p+1,'distance':r(dm,3),'proteinElement':f['elements'][j]} for i,p,dm,j in by]
    if hard:return {**metrics,'status':'held_overlap'},None
    if len(by)<7:return {**metrics,'status':'held_sparse','constraintRank':0},None
    # B = ligand rigid translation and infinitesimal rotation. A acts on receptor nodes.
    # Edges point between CA and ligand atom (not atom-to-heavy contact), preserving rotational invariance.
    # weights taper with nearest-heavy distance, physically uncalibrated.
    local=np.array([3*i+t for i,p,dm,j in by for t in range(3)])
    B=np.zeros((len(by),6)); G=np.zeros((len(by),len(local)));center=X.mean(0)
    for ii,(i,p,dm,j) in enumerate(by):
        v=(ca[i]-X[p]);v/=np.linalg.norm(v);v*=min(1.,(3.5/dm)**2)**.5
        G[ii,3*ii:3*ii+3]=v;B[ii,:3]=-v;B[ii,3:]=-np.cross(X[p]-center,v)
    U,s,_=np.linalg.svd(B,full_matrices=True);rank=int((s>1e-9).sum());N=U[:,rank:]
    if rank!=6:return {**metrics,'status':'held_rigid_rank','rigidRank':rank},None
    W=N.T@G; effective=int(np.linalg.matrix_rank(W,tol=1e-8))
    if effective<1:return {**metrics,'status':'held_sparse','constraintRank':effective},None
    # The ligand can move freely; W kills all rigid global modes without pinning.
    free_err=np.linalg.norm(N.T@B); rigid_err=np.linalg.norm(W@b['rigid'][local])
    assert free_err<1e-8 and rigid_err<1e-7,(free_err,rigid_err)
    Y=C[:,local]@W.T; M=(W@Y[local]); M=(M+M.T)*.5
    vals=[]; fields=[];prev=None
    for k in scales:
        chol=cholesky(M+np.eye(len(W))/k,lower=True)
        Z=solve_triangular(chol,Y.T,lower=True).T # C' = C - Z Z^T
        diag=np.sum(Z*Z,axis=1).reshape(n,3).sum(1); reduction=100*diag/b['tr']; assert min(reduction)>=0 and max(reduction)<=100+1e-7
        if prev is not None:assert np.all(reduction>=prev-1e-7)
        prev=reduction
        regs={nm:{'before':r(np.mean(b['tr'][idx])),'after':r(np.mean(b['tr'][idx]-diag[idx])),'pctReduction':r(100*sum(diag[idx])/sum(b['tr'][idx])),'n':len(idx)} for nm,idx in b['regs'].items() if len(idx)}
        EZ=b['E']@Z; seamdelta=np.sum(EZ*EZ,axis=1);seamReduction=r(100*seamdelta.sum()/b['seamBase'].sum())
        # signed changes in RMS displacement response to each isotropic unit-load anchor
        bb=(C[:,b['dof']]-Z@Z[b['dof']].T).reshape(n,3,len(b['anchors']),3)
        rr=np.sum(bb*bb,axis=(1,3))/3;rr0=b['brms']**2
        signed={}
        for j,i in enumerate(b['anchors']):
            signed[f['cakeys'][i]]={nm:r(100*(np.sqrt(rr[idx,j].mean()/rr0[idx,j].mean())-1)) for nm,idx in b['regs'].items() if nm in REG and len(idx)}
        vals.append({'k':k,'regions':regs,'seamPairs':len(b['pairs']),'seamPctReduction':seamReduction, 'globalPctReduction':r(100*diag.sum()/b['tr'].sum()),'loadResponsePctChange':signed})
        fields.append(np.array([reduction[b['amap'][key]] if key in b['amap'] else np.nan for key in canonical],dtype='<f4'))
    # Independent dense inversion identity on first valid pose only, reuses same H plus null projection.
    if f['desc']['group']=='archive' and L['id']=='RA608':
      full=np.zeros((len(W),3*n));full[:,local]=W
      # test exact inverse on one projected, nontrivial load; compare rank update to direct solve.
      rng=np.random.default_rng(1234);force=rng.normal(size=3*n); force-=b['rigid']@(b['rigid'].T@force)
      H2=b['H']+scales[-1]*full.T@full+b['rigid']@b['rigid'].T
      direct=np.linalg.solve(H2,force);approx=C@force-Z@(Z.T@force)
      assert np.linalg.norm(approx-direct)/np.linalg.norm(direct)<1e-8
      metrics['directSolveRelativeError']=r(np.linalg.norm(approx-direct)/np.linalg.norm(direct),12)
    return {**metrics,'status':'modeled','constraintRank':effective,'rigidRank':rank,'rigidResidual':r(rigid_err,12),'values':vals},fields
out={'schema':1,'method':{'baseline':'Direction-aware protein Cα spring network, k=min(2,(7/d)^2), distance ≤13 Å; FAD-contact residue clique contributions 0.45/m. Moore–Penrose inverse with six rigid modes removed. Each frame has its own unbound control: same coordinates, network, redox and cofactor geometry, no ligand contact springs. This is a geometric surrogate, not an independently simulated apo protein.', 'intervention':'One nearest ligand-heavy/protein-heavy contact per residue ≤4.5 Å. Model spring direction is ligand atom to residue Cα. Spring weight min(1,(3.5/d)^2), arbitrary scale k=0.1/0.5/2.0. Allow free ligand translation/rotation; eliminate rigid ligand motion using SVD nullspace. No fixed ligand pins; no molecule-specific physical force constants, FAD oxidation charges, ligand chemistry or solvent. Effective stiffness B^T P B is positive semidefinite: reduction is expected by construction and cannot establish physical stabilization.','geometry':'Hard overlap = any heavy atom van der Waals gap ≤−0.6 Å against protein or two FADs; held without estimates. Need ≥7 independent residue contacts and six ligand rigid-body directions. Exact archived pose and two unrelaxed transfer placements over actual sparse checkpoints; global fixed vs local proper pocket fit.','region':'Percent reduction in baseline compliance trace, sum over region and all 3 axes. Seam opening proxy uses relative Cα displacement projected along each actual opposite-chain pair direction (contact if any heavy atom ≤4.5 Å). Response-change (signed) measures RMS model displacement caused by isotropic unit force at named residues; may increase or decrease despite positive trace reduction. Model units, not measured Å motion or rescue efficacy.','uncertainty':'Spring-weight and global/local transfer sensitivity ranges are scenario spread, not statistical confidence intervals or physical bounds. Six sparse frames per genotype/redox are from one seed (12217), not independent trajectories. Numeric changes may partly reflect arbitrary model and contact cutoff. No new ligand simulations or forcefield validation performed.'},
     'sources':{q:sha(D/q) for q in ['structure-archive.json','trajectory.json','ensemble-audit.json','leads.json']+[g['coordinates'] for g in traj['coordinateSets']]},'regions':REG,'scales':scales,'canonical':canonical,'frames':[],'leads':[{'id':L['id'],'key':L['key'],'site':L['pose']['site'],'source':L['pose']['source'],'parameterStatus':'UNVALIDATED in this analysis; no ligand force-field parameter set admitted','rows':[]} for L in leads]}
binpath=D/'ligand-mechanics17.f32'
with binpath.open('wb') as binfile:
  for f in frames:
    b=baseline(f);out['frames'].append({**f['desc'],'nResidues':b['n'],'edges':b['edges'],'seamPairs':len(b['pairs']),'nonRigidModes':3*b['n']-6,'inverseResidual':b['err'],'baseRegions':{nm:r(np.mean(b['tr'][idx])) for nm,idx in b['regs'].items() if len(idx)}})
    nvalid=0
    for L,rec in zip(leads,out['leads']):
      xy=np.array([v[:3] for v in L['pose']['atoms']])
      placements={'archive':xy} if f['desc']['group']=='archive' else {'global':xy,'local':xy@np.array(A[L['key']]['groups'][f['desc']['group']][f['desc']['frame']]['R'])+np.array(A[L['key']]['groups'][f['desc']['group']][f['desc']['frame']]['t'])}
      for pl,X in placements.items():
        m,fields=evaluate(f,b,L,X,pl)
        m.update(frame=f['desc']['key'],placement=pl)
        if fields is not None:
          m['byteOffset']=binfile.tell()
          np.stack(fields).tofile(binfile);nvalid+=1
        rec['rows'].append(m)
    print(f['desc']['key'],nvalid,flush=True)
out['binary']={'path':binpath.name,'bytes':binpath.stat().st_size,'sha256':sha(binpath),'layout':'modeled row offset + 3 consecutive float32 arrays, each 548 canonical positions, A:1–274 then B:1–274; NaN missing'}
(D/'ligand-mechanics17.json').write_text(json.dumps(out,separators=(',',':')))
print('total modeled',sum(x['status']=='modeled' for q in out['leads'] for x in q['rows']),'all',sum(len(q['rows']) for q in out['leads']),flush=True)
