"""Build exact-key sequence/structural tracks using local archived data, no external calls.

SASA (heavy atoms, 96-point Fibonacci Shrake–Rupley, 1.4 Å probe) is a
comparative geometric descriptor including modeled ligand occlusion, not
experimental solvent exposure or a prediction of protein turnover.
"""
import json, math, hashlib
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
P=Path('dist/data')
def load(n): return json.loads((P/(n+'.json')).read_text())
def rounded(v,d=3): return round(float(v),d) if np.isfinite(v) else None
aa=load('aa-index'); p=load('proteostasis'); t=load('trajectory'); alo=load('allostery-index')
archive=load('aa-archive'); ref=load('aa-wtprep')
reference={r['n']:r['aa'] for r in ref['residues'] if r['chain']=='A'}
# Residue 274 in deposited mutant structural chain B; ref prep lacks coordinates.
terminal=next(r for r in load('aa-mutcrystal')['residues'] if r['key']=='B:274')
reference[274]=terminal['aa']
u=load('workbench-tracks-uniprot')
assert ''.join(reference.get(i,'X') for i in range(1,275))==u['sequence'], 'Reviewed sequence mismatch'
keys=[f'{c}:{i}' for c in ['A','B'] for i in range(1,275)]
idx={k:i for i,k in enumerate(keys)}
regions=[]
members={k:[] for k in keys}
for r in aa['regions']:
    regions.append({k:v for k,v in r.items() if k in ['id','name','short','color','note','source']})
    for k in r.get('keys',[]):
        if k in members: members[k].append(r['id'])
# Use both holo reference cofactor centers to assign geometrically matched FAD sites in aligned models.
refs=np.array([np.array([a[:3] for a in l['atoms']]).mean(0) for l in archive['ligands']])
rad={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80,'F':1.47,'Cl':1.75,'Br':1.85,'I':1.98,'Se':1.90,'H':1.20}
S=96; kk=np.arange(S)+.5; z=1-2*kk/S; phi=np.pi*(3-np.sqrt(5))*kk
sphere=np.c_[np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z]
def surface(x,els,lig_xyz,lig_els):
    xyz=np.vstack([x,lig_xyz]) if len(lig_xyz) else x; rr=np.array([rad.get(y,1.7)+1.4 for y in els+lig_els])
    tree=cKDTree(xyz); out=np.zeros(len(x))
    for i in range(len(x)):
        n=np.array([j for j in tree.query_ball_point(xyz[i],rr[i]+rr.max()) if j!=i],dtype=int)
        pts=xyz[i]+sphere*rr[i]
        if len(n):
            ds=((pts[:,None,:]-xyz[n])**2).sum(2)
            f=(ds>rr[n]**2).all(1).mean()
        else:f=1
        out[i]=4*np.pi*rr[i]**2*f
    return out
models={}
for m in aa['models']:
    mid=m['id']; v=load('aa-'+mid)
    atoms=v['atoms']; x=np.array([a[:3] for a in atoms],dtype=float)
    karr=np.array([f'{a[4]}:{a[5]}' for a in atoms]); aa_names=[a[3] for a in atoms]
    fads=[l for l in v['ligands'] if l['name'].upper().startswith('FAD')]
    if len(fads)==2:
        centers=np.array([np.array([a[:3] for a in l['atoms']]).mean(0) for l in fads])
        if np.linalg.norm(centers[::-1]-refs)<np.linalg.norm(centers-refs):fads=fads[::-1]
    else: raise ValueError('Expected two FADs '+mid)
    ft=[cKDTree(np.array([a[:3] for a in l['atoms']])) for l in fads]
    fd=np.column_stack([tree.query(x)[0] for tree in ft])
    all_lig=[a for l in v['ligands'] for a in l['atoms']]
    ligxyz=np.array([a[:3] for a in all_lig]); ligels=[a[3] for a in all_lig]
    sasa=surface(x,aa_names,ligxyz,ligels)
    cross={}
    for c in ['A','B']:
        own=np.flatnonzero(np.array([a[4]==c for a in atoms])); other=np.flatnonzero(np.array([a[4]!=c for a in atoms])); tree=cKDTree(x[other]); lists=tree.query_ball_point(x[own],4.5)
        for i,js in zip(own,lists):
            if js: cross.setdefault(karr[i],set()).update(karr[other[np.array(js)]])
    rows={}
    for r in v['residues']:
        key=r['key']; ii=r['atoms']; site=fd[ii].min(0)
        side=[i for i in ii if atoms[i][7] not in ('N','CA','C','O','OXT')]
        nz=[i for i in ii if atoms[i][7]=='NZ' and r['name']=='LYS']
        rows[key]={'aa':r['aa'],'ss':r['ss'],'fad':[rounded(a) for a in site],
                    'ifc':len(cross.get(key,[])),'ifKeys':sorted(cross.get(key,[]),key=lambda k:(k.split(':')[0],int(k.split(':')[1]))),
                    'sasa':rounded(sasa[ii].sum(),2),'sc':rounded(sasa[side].sum(),2) if side else None,
                    'nz':rounded(sasa[nz].sum(),2) if nz else None,'ca':atoms[r['ca']][:3] if r['ca'] is not None and r['ca']>=0 else None}
    # Actual model-specific source SS annotations: absent original HELIX/SHEET not interpreted as observed coil.
    models[mid]={'title':v['title'],'source':v['source'],'ssNote':v['ssNote'],'rows':rows,'cofactors':[l['name'] for l in fads],'nResidues':len(rows),'occluders':sorted(set(l['name'] for l in v['ligands']))}
    print(mid,len(rows),len(cross),flush=True)
md={}
for g in t['coordinateSets']:
    rows={}
    for i,j in enumerate(g['caIndices']):
        a=g['atoms'][j]; key=f"{a['chain']}:{a['resn']}"
        if key in idx: rows[key]=g['rmsf_A'][i]
    md[g['key']]={'redox':g['redox'],'genotype':g['genotype'],'seed':g['seed'],'nFrames':g['nFrames'],'rows':rows}
# Full archived inverse Hessian response, same isotropic formula as allostery.mjs.
loads=[f'{c}:{i}' for c in ['A','B'] for i in [187,80,247,271]]
for m in alo['models']:
    n=m['dof']; scale=m['scale']; raw=np.fromfile(P/m['file'],dtype='<i2')
    if len(raw)!=n*(n+1)//2:raise ValueError(m['id'])
    ix=np.arange(n); responses={}
    for key in loads:
        if key not in m['keys']:continue
        ix0=m['keys'].index(key)*3; cols=[]
        for j in range(ix0,ix0+3):
            lo=np.minimum(ix,j); hi=np.maximum(ix,j)
            cols.append(raw[lo*n-lo*(lo-1)//2+hi-lo].astype(float)*scale)
        mag=np.sqrt((np.array(cols).T.reshape(m['n'],3,3)**2).sum((1,2))/3)
        responses[key]={k:rounded(x,8) for k,x in zip(m['keys'],mag)}
    models[m['id']]['mechanics']={'source':'allostery-index.json · '+m['file'],'nModes':m['nonRigidModes'],'loads':responses}
# Preserve old historical measured/calculated state-specific records, not mix with geometric tracks.
old={}
for r in p['lysineASA']:
    k=f"{r['Chain'].split('_')[-1]}:{r['Canonical_Feature'][1:]}"
    if k in idx:old.setdefault(k,[]).append({'state':r['State'],'asa':float(r['ASA_A2'])})
data={'schema':1,'referenceSequence':''.join(reference.get(i,'X') for i in range(1,275)),
      'uniprot':u,'keys':keys,'models':models,'regions':regions,'membership':members,'md':md,'historicalLysineASA':old,
      'method':{'reference':'Reviewed UniProt P15559 canonical sequence (274 residues) validated against every observed prepared WT coordinate position. B:-2 to B:0 tag residues in archived MD are excluded.',
                'curated':'UniProt P15559 reviewed feature records: FAD/substrate binding, C-terminal stability, variants, mutagenesis and PTM. Experimental evidence listed when UniProt provides a citation; absence of evidence code retained. Separate from calculated FAD proximity.',
                'ss':'HELIX/SHEET records from original saved protein PDB, H=helix, E=sheet, L=not annotated (not necessarily a coil).',
                'fad':'Closest atom–atom distance to each aligned FAD, using all saved heavy atoms. FAD site order matched to archive centroids; near ≤4.5 Å is a geometric contact, not a hydrogen bond.',
                'ifc':'Number of distinct opposite-protomer residues with any heavy atom pair ≤4.5 Å, including whole-residue contacts.',
                'sasa':'Calculated heavy-atom solvent accessible area, Fibonacci 96 points/atom, vdW + probe 1.4 Å. Both protomers and present archived ligand heavy atoms block access. No water or hydrogen addition. Approximation, not a measured accessibility or ubiquitination/degron rate.',
                'md':'Cα RMSF from six archived checkpoints in each condition, seed 12217. Whole-dimer aligned. Different condition short snapshots, not converged dynamics. Not derived from displayed prepared models.',
                'mechanics':'Isotropic RMS displacement under a single normalized unit load applied at selected canonical residue using full archived inverse anisotropic Hessian. Arbitrary model response units; no causal or experimental allostery.'},
      'sources':{'structures':'aa-index.json, aa-*.json','regions':'aa-index.json · original cited region nominations or structural landmarks','trajectory':'trajectory.json · four coordinate sets','mechanics':'allostery-index.json · packed inverse compliance matrices','historical':'proteostasis.json · original lysine ASA control table','uniprot':u['source']}}
(P/'workbench-tracks.json').write_text(json.dumps(data,separators=(',',':')))
print('Wrote', (P/'workbench-tracks.json').stat().st_size,'bytes')
