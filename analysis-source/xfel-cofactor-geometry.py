"""Rebuild experimental coordinate descriptors from the six public PDB files.
Run python3 analysis-source/xfel-cofactor-geometry.py /path/to/pdbs
Input directory: 9EZQ.pdb, 9EZS.pdb, 9EZR.pdb, 9ID0.pdb, 9EZT.pdb, 1DXO.pdb,
NAD.cif and DQN.cif from files.rcsb.org. No private inputs.
"""
import hashlib, json, sys, shlex
from pathlib import Path
from collections import defaultdict
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(sys.argv[1])
OUT = ROOT / 'docs/full/data/xfel-cofactor-geometry.json'
DEPOSITS = [
 ('9EZQ','Unmixed reference · first beamtime','unmixed',2.50),
 ('9EZR','0.3 s · NADH extended refinement','0.3 s',2.51),
 ('9ID0','0.3 s · folded refinement of the same experiment','0.3 s',2.51),
 ('9EZS','Unmixed reference · second beamtime','unmixed',2.50),
 ('9EZT','1.2 s · after NADH mixing','1.2 s',2.50),
 ('1DXO','Duroquinone reference crystal · not part of XFEL experiment','reference',2.50)]
F_RING=['C4X','N5','C5X','C9A','N10','C10']
N_RING=['N1N','C2N','C3N','C4N','C5N','C6N']
Q_RING=['C1','C2','C3','C4','C5','C6']
def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def atoms(path):
    out=[]
    for line in path.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')) and line[76:78].strip() not in ('H','D'):
            out.append(dict(name=line[12:16].strip(),alt=line[16].strip(),res=line[17:20].strip(),chain=line[21],id=line[22:27].strip(),xyz=np.array([float(line[i:i+8]) for i in [30,38,46]]),occ=float(line[54:60]),b=float(line[60:66]),elem=line[76:78].strip(),protein=line.startswith('ATOM  ')))
    return out
def norm(x): return x / np.linalg.norm(x)
def plane_normal(coords):
    points=np.array(coords)
    return np.linalg.svd(points-points.mean(axis=0),full_matrices=False)[2][-1]
def rounded(x): return round(float(x),4)
def choose(group):
    # Preserve deposited ligand altloc per residue; never mix alternate conformations.
    locs={x['alt'] for x in group if x['alt']}
    if len(locs)>1: raise ValueError('Multiple conformers within a single group')
    assert len({x['name'] for x in group})==len(group)
    return {x['name']:x for x in group}
def ccd_bonds(path, component):
    lines=path.read_text().splitlines(); start=next(i for i,x in enumerate(lines) if x.startswith('_chem_comp_bond.comp_id'))
    while lines[start].startswith('_chem_comp_bond.'): start+=1
    names=[]
    while start<len(lines) and lines[start].startswith(component+' '):
        t=shlex.split(lines[start]);names.append(t[1:3]);start+=1
    return dict(source='https://files.rcsb.org/ligands/view/'+component+'.cif',sourceSha256=sha(path),bonds=names)
bondmap={'FAD':json.loads((ROOT/'docs/full/data/atomic-fad-connectivity.json').read_text())}
for comp in ('NAD','DQN'): bondmap[comp]=ccd_bonds(SOURCE/(comp+'.cif'),comp)
result={'description':'Public deposited coordinate geometry. The 0.3 s refinements are not distinct timepoints. No substrate turnover or aminochrome-bound pose is inferred.','sources':[], 'slots':[], 'matrices':[], 'connectivity':bondmap}
for pdb,title,time,res in DEPOSITS:
    path=SOURCE/(pdb+'.pdb')
    allatoms=atoms(path); protein=[x for x in allatoms if x['protein']]
    pxyz=np.array([x['xyz'] for x in protein])
    result['sources'].append(dict(id=pdb,title=title,delay=time,resolution=res,url='https://www.rcsb.org/structure/'+pdb,sha256=sha(path)))
    fads={chain:choose([x for x in allatoms if x['res']=='FAD' and x['chain']==chain]) for chain in 'ABCD'}
    ligands={chain:choose([x for x in allatoms if x['res'] in ('NAD','DQN') and x['chain']==chain]) for chain in 'ABCD'}
    ligands={k:v for k,v in ligands.items() if v}
    def compare(f,l):
        is_nad=next(iter(l.values()))['res']=='NAD'
        targets=['C4N'] if is_nad else Q_RING
        return min((np.linalg.norm(l[x]['xyz']-f['N5']['xyz']),x) for x in targets)
    pairs={key:min(fads,key=lambda fc:compare(fads[fc],l)[0]) for key,l in ligands.items()}
    result['matrices'].append(dict(id=pdb,ligands=[dict(chain=k,name=next(iter(l.values()))['res'],alt=next(iter(l.values()))['alt'],closestFAD=pairs[k],distances={fc:rounded(compare(f,l)[0]) for fc,f in fads.items()}) for k,l in ligands.items()]))
    for chain,f in fads.items():
      candidates=[k for k in ligands if pairs[k]==chain] or [None]
      for ligand_chain in candidates:
        l=ligands.get(ligand_chain,{})
        assert len(f)==53
        origin=f['N5']['xyz']
        u=norm(f['C4X']['xyz']-origin)
        v0=f['C5X']['xyz']-origin
        v=norm(v0-u*np.dot(v0,u)); w=np.cross(u,v)
        basis=np.stack([u,v,w])
        def local(at):
            return [at['name'],*[rounded(x) for x in basis@(at['xyz']-origin)],at['elem'],at['occ'],at['b'],at['alt']]
        row=dict(id=pdb+'-'+chain+'-'+(ligand_chain or 'none'),pdb=pdb,chain=chain,ligandChain=ligand_chain,delay=time,cofactor=[local(x) for x in f.values()],ligand=[local(x) for x in l.values()],ligandName=l[next(iter(l))]['res'] if l else None,n5Occupancy=f['N5']['occ'],pair=None,planeAngle=None,contacts=[],ligandOcc=None,ligandB=None)
        if l:
            is_nad=row['ligandName']=='NAD'
            assert len(l)==(44 if is_nad else 12)
            ring=N_RING if is_nad else Q_RING
            key='C4N' if is_nad else min(ring,key=lambda x: np.linalg.norm(l[x]['xyz']-origin))
            row['pair']={'from':'N5','to':key,'angstrom':rounded(np.linalg.norm(l[key]['xyz']-origin))}
            normal1=plane_normal([f[x]['xyz'] for x in F_RING])
            normal2=plane_normal([l[x]['xyz'] for x in ring])
            row['planeAngle']=rounded(np.degrees(np.arccos(np.clip(abs(np.dot(normal1,normal2)),0,1))))
            row['ligandOcc']=[min(x['occ'] for x in l.values()),max(x['occ'] for x in l.values())]
            row['ligandB']=rounded(np.mean([x['b'] for x in l.values()]))
            # Nearest atom pairs within each protein residue, only ring geometry.
            minimum={}
            for name in ring:
                dist=np.linalg.norm(pxyz-l[name]['xyz'],axis=1)
                for idx in np.where(dist<=4.5)[0]:
                    p=protein[idx]
                    k=p['chain']+':'+p['res']+p['id']
                    if k not in minimum or dist[idx]<minimum[k][0]:
                        minimum[k]=(dist[idx],name,p['name'])
            row['contacts']=[dict(res=k,distance=rounded(v[0]),ligandAtom=v[1],proteinAtom=v[2]) for k,v in sorted(minimum.items(),key=lambda q:q[1][0])]
        result['slots'].append(row)
OUT.write_text(json.dumps(result,separators=(',',':'))+'\n')
print(OUT,OUT.stat().st_size,len(result['slots']))
for r in result['slots']:
    print(r['id'],r['ligandName'],r['pair'],r['planeAngle'],r['ligandOcc'],r['ligandB'])
