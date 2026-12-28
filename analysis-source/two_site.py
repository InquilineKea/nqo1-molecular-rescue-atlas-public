#!/usr/bin/env python3
"""Deterministic rigid overlays of exact archived pose coordinates.
No docking, relaxation, energy, co-occupancy or synergy is inferred.
Rebuild: python two_site.py
"""
import json,hashlib,math
from pathlib import Path
from itertools import combinations
from collections import Counter
import numpy as np
D=Path(__file__).resolve().parent/'dist/data'
def load(f):return json.loads((D/f).read_text())
def sha(f):return hashlib.sha256((D/f).read_bytes()).hexdigest()
L=load('leads.json'); A=load('structure-archive.json'); IF=load('interference.json'); F=load('factorials.json')
keys={x['key'] for x in L if x.get('pose')}
assert keys==set(IF['leads']) and len(keys)==56
R=sorted((x for x in L if x.get('pose')),key=lambda q:({'RA':0,'DE':1,'CS':2}.get(q['pose']['site'],3),q['id']))
VDW={'C':1.70,'N':1.55,'O':1.52,'F':1.47,'P':1.80,'S':1.80,'CL':1.75,'BR':1.85,'I':1.98,'B':1.92,'SI':2.10,'SE':1.90}
def rn(v):return round(float(v),3)
HARD=.60; SOFT=.25
rows=[]
for l in R:
 p=l['pose']
 assert len(p['atoms'])==IF['leads'][l['key']]['atomCount']
 assert all(a[3].upper() in VDW for a in p['atoms'])
 rows.append({'id':l['id'],'key':l['key'],'site':p['site'],'alias':l['aliases'],'source':p['source'],'label':p['label'],'n':len(p['atoms']),'archiveMinFAD':p['min_FAD_A'],'archiveMinProtein':p['min_protein_A'],'residues':[x['residue'] for x in p['contacts']]})
pairs=[]
for i,j in combinations(range(len(R)),2):
 p,q=R[i]['pose'],R[j]['pose']
 P=np.array([a[:3] for a in p['atoms']]); Q=np.array([a[:3] for a in q['atoms']]); d=np.linalg.norm(P[:,None,:]-Q[None,:,:],axis=2)
 rr=np.array([VDW[a[3].upper()] for a in p['atoms']])[:,None]+np.array([VDW[b[3].upper()] for b in q['atoms']])[None,:]
 ov=rr-d
 a,b=np.unravel_index(d.argmin(),d.shape); c,e=np.unravel_index(ov.argmax(),ov.shape)
 h=ov>=HARD-1e-10;s=ov>=SOFT-1e-10
 shared=sorted(set(rows[i]['residues'])&set(rows[j]['residues']))
 stats={'i':i,'j':j,'minDist':rn(d[a,b]),'nearest':[int(a),int(b)],'maxOverlap':rn(ov[c,e]),'worst':[int(c),int(e)],'hardPairs':int(h.sum()),'softPairs':int(s.sum()),'contactPairs':int((d<=4.5).sum()),'hardAtoms':[int(h.any(1).sum()),int(h.any(0).sum())],'sharedResidues':shared}
 # Matched public/loop overlays; zero only where coordinates exist. Each field is
 # a union of individual hard overlaps across the SAME public frame mapping,
 # not observed three-body occupancy.
 xi=IF['leads'][R[i]['key']]['frames'];xj=IF['leads'][R[j]['key']]['frames']
 for field in ['fad','substrate','loop']:
  vals=[]
  for frame in IF['frames']:
   k=frame['id'];u,v=xi[k][field],xj[k][field]
   if u is None or v is None:continue
   vals.append((u['hardOverlapPairs']+v['hardOverlapPairs'],min(u['minDistance'],v['minDistance'])))
  stats[field]={'evaluated':len(vals),'flagged':sum(int(hh>0) for hh,_ in vals),'min':rn(min(z for _,z in vals)) if vals else None}
 pairs.append(stats)
# Exact label lookup is intentionally identity-aware: source Glue_12 unspecified,
# although the START_HERE says six recovered legacy poses correspond to R/DE02.
# No historical aggregate is attached to a selected stereoisomer if uncertain.
compat=[]
for row in F['compatibility']:
 ids=[]
 for n in (row['ligand_1'],row['ligand_2']):
  m=[x['key'] for x in L if n==x['id'] or n in x['aliases']]
  ids.append(m[0] if len(m)==1 else None)
 compat.append({**row,'key1':ids[0],'key2':ids[1],'exactLabelJoin':None not in ids})
factorKeyA=next(x['key'] for x in R if x['id']=='RA608')
factorKeyB=next(x['key'] for x in R if x['id']=='DE05')
for x in F['contrasts']:
 c=[float(x[y]) for y in ('empty','RA','DE','both')]
 assert abs(c[3]-c[1]-c[2]+c[0]-float(x['factorial_difference']))<1e-8
xs={'kind':'factual same-receptor pose overlay','method':{'coordinates':'Exact admitted SDF pose coordinates (the v9 structure-archive P187S/FAD-deletion frame), no fitting/redocking. Independent FAD coordinates are rendered in original positions. Only one retained pose per exact graph. Distances reflect stored 0.001 Å coordinates.','overlap':'Approximate element van der Waals radii and heavy atoms only: hard overlap ≥0.60 Å; soft ≥0.25 Å; proximity ≤4.50 Å. Hard overlap flags geometry, not an energy calculation; no hard overlap is not demonstrated co-occupancy.','frameScreen':'Per public crystal mapping, count frames where either independent archived lead intersects FAD, a deposited NAD+/H/quinone reference or entrance-loop geometry at hard threshold. Missing substrate geometry is excluded. Not ligand occupancy or enzyme turnover.','scope':'All unordered pairs of 56 admitted exact poses, same receptor. RA/DE/CS are pose neighborhood assignments, not proven binding sites; no chain mirroring or synthetic poses.'},'radii':VDW,'hardThreshold':HARD,'softThreshold':SOFT,'leads':rows,'pairs':pairs,'sourceHashes':{f:sha(f) for f in ['leads.json','structure-archive.json','interference.json','factorials.json']},'compatibility':compat,
 'factorial':{'keyA':factorKeyA,'keyB':factorKeyB,'pair':['RA608','DE05'],'source':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','report':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','compatibilitySource':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','experiment':'Astra CooperativeRescue matched full P187S dimer with both FADs. Each ligand was independently docked then paired and locally relaxed; remote-A/distal-B selected geometry. Two velocity seeds; ten frames from 0.75 to 3 ps per arm. Four 3-ps initializations per seed. Different pose-generation context from this atlas single-pose overlay. No equilibrium, binding linkage or enzyme kinetics inferred.','contrasts':F['contrasts'],'identitiesNote':'Archive labels must not be attached to a different exact stereoisomer. Glue_12 has unspecified stereochemistry in the label; six recovered legacy poses correspond to R/DE02 per archive report, but historic aggregate exact-state allocation is not assumed.'}}
(D/'two-site.json').write_text(json.dumps(xs,separators=(',',':'),allow_nan=False))
print('all pairs',len(pairs),'sites',Counter(x['site'] for x in rows))
cross=[p for p in pairs if rows[p['i']]['site']=='RA' and rows[p['j']]['site']=='DE']
print('remote/distal',len(cross),'hard overlap',sum(x['hardPairs']>0 for x in cross),'min distance range',min(x['minDist'] for x in cross),max(x['minDist'] for x in cross))
for i,j in [('RA608','CAT_DE_014'),('RA608','DE05'),('R501','DE05')]:
 p=next(p for p in pairs if {rows[p['i']]['id'],rows[p['j']]['id']}=={i,j});print(i,j,p)
