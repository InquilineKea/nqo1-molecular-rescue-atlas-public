#!/usr/bin/env python3
"""Recompute the derived cofactor coupling atlas ONLY from public released heavy-atom frames."""
import hashlib, json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
D=ROOT/'docs/full/data/full-replicas'
O=ROOT/'docs/full/data/cofactor-coupling'
O.mkdir(exist_ok=True)
ring=set('N1 C2 O2 N3 C4 O4 C4X N5 C5X C6 C7 C7M C8 C8M C9 C9A N10 C10'.split())
left='N1 C2 N3 C4 C4X C10'.split()
right='C5X C6 C7 C8 C9 C9A'.split()
ccd=json.loads((ROOT/'docs/full/data/atomic-fad-connectivity.json').read_text())
assert all(set([group[i],group[(i+1)%len(group)]]) in [set(b) for b in ccd['bonds']] for group in [left,right] for i in range(len(group)))
defs={}
def add(k,label,unit,description):
    defs[k]={'label':label,'unit':unit,'description':description}
for s in 'CD':
    for a,b in [('bend','Fused-ring plane angle'),('extension','FAD N5 ↔ adenine N9A length')]:
        add(s+':'+a,s+' · '+b,'°' if a=='bend' else 'Å','Acute angle between least-squares planes of the two outer six-membered rings, using actual named atoms; not a redox or activity classifier.' if a=='bend' else 'Exact named-atom separation along the cofactor; not a bond or affinity.')
for c in 'AB':
    add(c+':ctd',c+' · CTD/core centroid distance','Å','Cα centroid of available residues 225–274 to own chain core 4–220.')
    add(c+':clamp',c+' · 186–192 to 265–274 minimum heavy-atom distance','Å','Closest heavy-atom distance from mutation-loop segment to distal CTD tail. A geometric clamp proxy; not a rescue-ligand contact.')
    add(c+':relay',c+' · 153–166 to 265–274 minimum heavy-atom distance','Å','Closest heavy-atom distance between reported active-pocket backing helix and CTD tail; no causal route implied.')
    add(c+':tail',c+' · 187 ↔ 271 Cα separation','Å','Fixed Cα landmark distance; no chemical identity inferred from numbering.')
add('seam','A239–263 ↔ B251–268 bridge minimum','Å','Closest heavy-atom distance between explicitly reported shallow-6 cross-dimer segments.')
add('seam-reverse','B239–263 ↔ A251–268 homologous bridge minimum','Å','Chain-swapped homologous segment distance; report separately, not a replicate or independent binding site.')
add('ctd-ctd','CTD A ↔ CTD B centroid separation','Å','Distance between available Cα centroid positions of residues 225–274 in both protomers.')
add('fad-fad','FAD C ↔ FAD D N5 separation','Å','Actual named N5 atom separation, not electron-transfer geometry.')
recs=[]
NR=549
for q in json.loads((D/'index.json').read_text())['replicas']:
    k=q['key'];mp=D/(k+'.json');m=json.loads(mp.read_text());fp=D/m['coordinates']
    xyz=np.fromfile(fp,dtype='<f4').reshape(40,m['nAtoms'],3).astype(float)
    assert xyz.shape==(40,m['nAtoms'],3) and np.isfinite(xyz).all() and [f['time_ps'] for f in m['frames']]==list(range(155,351,5))
    residues=m['residues'];assert len(residues)==NR and len(set(residues))==NR
    prot=[j for j,a in enumerate(m['atoms']) if not a['isFad'] and a['element']!='H']
    # Atom indices sorted by residue index, so minimum.reduceat gives the full residue-wise minima.
    ri={r:i for i,r in enumerate(residues)}
    prot=sorted(prot,key=lambda j:ri[f"{m['atoms'][j]['chain']}:{m['atoms'][j]['resn']}"])
    group=np.array([ri[f"{m['atoms'][j]['chain']}:{m['atoms'][j]['resn']}"] for j in prot])
    starts=np.r_[0,np.flatnonzero(np.diff(group))+1]; assert len(starts)==NR and np.array_equal(group[starts],np.arange(NR))
    P=xyz[:,prot]
    ca={(a['chain'],a['resn']):j for j,a in enumerate(m['atoms']) if not a['isFad'] and a['name']=='CA'}
    fad={s:{a['name']:j for j,a in enumerate(m['atoms']) if a['isFad'] and a['chain']==s} for s in 'CD'}
    assert all(len(v)==53 and ring <= set(v) for v in fad.values())
    d=np.empty((2,2,40,NR),dtype='<f4')
    for si,s in enumerate('CD'):
        for zi,names in enumerate([ring,set(fad[s])-ring]):
            coords=xyz[:,[fad[s][a] for a in sorted(names)]]
            for t in range(40):
                sq=((P[t,:,None,:]-coords[t,None,:,:])**2).sum(axis=-1).min(axis=1)
                d[si,zi,t]=np.sqrt(np.minimum.reduceat(sq,starts))
    vals={}
    for s in 'CD':
        normals=[]
        for names in [left,right]:
            x=xyz[:,[fad[s][a] for a in names]]
            _,_,v=np.linalg.svd(x-x.mean(axis=1,keepdims=True));normals.append(v[:,-1,:])
        vals[s+':bend']=np.degrees(np.arccos(np.clip(np.abs((normals[0]*normals[1]).sum(axis=1)),0,1)))
        vals[s+':extension']=np.linalg.norm(xyz[:,fad[s]['N5']]-xyz[:,fad[s]['N9A']],axis=1)
    def cen(c,lo,hi):
        return xyz[:,[j for (ch,n),j in ca.items() if ch==c and lo<=n<=hi]].mean(axis=1)
    def group(c,lo,hi):
        return [j for j,a in enumerate(m['atoms']) if not a['isFad'] and a['chain']==c and lo<=a['resn']<=hi and a['element']!='H']
    def mind(a,b):
        X=xyz[:,a];Y=xyz[:,b]
        return np.array([np.sqrt(((x[:,None,:]-y[None,:,:])**2).sum(axis=-1).min()) for x,y in zip(X,Y)])
    ctd={c:cen(c,225,274) for c in 'AB'}
    for c in 'AB':
        vals[c+':ctd']=np.linalg.norm(ctd[c]-cen(c,4,220),axis=1)
        vals[c+':clamp']=mind(group(c,186,192),group(c,265,274))
        vals[c+':relay']=mind(group(c,153,166),group(c,265,274))
        vals[c+':tail']=np.linalg.norm(xyz[:,ca[(c,187)]]-xyz[:,ca[(c,271)]],axis=1)
    vals['seam']=mind(group('A',239,263),group('B',251,268))
    vals['seam-reverse']=mind(group('B',239,263),group('A',251,268))
    vals['ctd-ctd']=np.linalg.norm(ctd['A']-ctd['B'],axis=1)
    vals['fad-fad']=np.linalg.norm(xyz[:,fad['C']['N5']]-xyz[:,fad['D']['N5']],axis=1)
    assert set(vals)==set(defs) and np.isfinite(list(vals.values())).all() and np.isfinite(d).all()
    filename=k+'.f32'; d.tofile(O/filename)
    resname={f"{a['chain']}:{a['resn']}":a['res'] for a in m['atoms'] if not a['isFad']}
    recs.append({'key':k,'genotype':m['archive']['genotype'],'redox':m['archive']['redox'],'seed':m['archive']['seed'],'times':[f['time_ps'] for f in m['frames']],'residues':residues,'resnames':[resname[r] for r in residues],'file':filename,'coordinateSha256':hashlib.sha256(fp.read_bytes()).hexdigest(),'metadataSha256':hashlib.sha256(mp.read_bytes()).hexdigest(),'contactSha256':hashlib.sha256((O/filename).read_bytes()).hexdigest(),'values':{j:x.round(6).tolist() for j,x in vals.items()}})
    print(k, 'contact minima',d.shape, 'ring bend median',round(float(np.median(vals['C:bend'])),2),flush=True)
(O/'index.json').write_text(json.dumps({'schema':1,'kind':'Derived from already-public registered heavy-atom coordinate arrays; no new MD, ligand docking, or private data.','shape':[2,2,40,NR],'order':'[site C,D][zone ring,nonring][frame][residue]','dtype':'little-endian float32 Å','ringNames':sorted(ring),'planeAtoms':[left,right],'definitions':defs,'replicas':recs},separators=(',',':'))+'\n')
print('complete',len(recs)*40,'frames')
