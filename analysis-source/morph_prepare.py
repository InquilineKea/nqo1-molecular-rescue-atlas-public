#!/usr/bin/env python3
"""Build an exact-identity, aligned dimer geometry atlas from present aa-*.json.
No MD, causal propagation, or actual molecular-pockets computation. Output stores
rigidly aligned endpoints; interpolation and contact paths are display geometry.
Fallback to earlier structure-*.json is intentional for reproducible testing.
"""
import numpy as np, json, math, sys, pathlib, collections, heapq, itertools, re
from scipy.spatial import cKDTree
D=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else 'dist/data')
OUT=pathlib.Path(sys.argv[2] if len(sys.argv)>2 else str(D/'morph-atlas.json'))
R={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80,'SE':1.90,'F':1.47,'CL':1.75,'BR':1.85,'I':1.98}
BB={'N','CA','C','O','OXT'}
COLS=['chain','resnum','resname','atomname','element','x','y','z']

def rd(p):return json.loads(p.read_text())
def serial_pts(a):return np.round(a,3).tolist()
def canonical(d):
    ats=d.get('atoms',[]);chs=sorted(set(str(a[4]) for a in ats if isinstance(a,list) and len(a)>=8));
    if len(chs)!=2:return None
    cmap={c:'AB'[i] for i,c in enumerate(chs)};acc={}
    for a in ats:
        if len(a)<8:continue
        x,y,z,e,c,n,r,nm=a[:8]
        if e.upper() in ['H','D'] or str(c) not in cmap or not (1<=int(n)<=274):continue
        ch=cmap[str(c)]; n=int(n);r=str(r).upper();nm=str(nm).upper();e=str(e).upper()
        k=(ch,n,nm)
        if k in acc:continue
        acc[k]=(ch,n,r,nm,e,float(x),float(y),float(z))
    if sum(k[2]=='CA' for k in acc)<490:return None
    ca={k[:2]:a for k,a in acc.items() if k[2]=='CA'}
    return {'atoms':list(acc.values()),'ca':ca,'ligands':d.get('ligands',[]),'chainmap':cmap}

def fit(a,b):
    common=sorted(k for k in a if k in b and 4<=k[1]<=220 and not (57<=k[1]<=66 or 127<=k[1]<=134 or 180<=k[1]<=195) and a[k][2]==b[k][2]);
    if len(common)<250:raise ValueError('insufficient matched core CA')
    A=np.array([a[k][5:] for k in common]);B=np.array([b[k][5:] for k in common]);
    Ac=A-A.mean(0);Bc=B-B.mean(0);u,s,vt=np.linalg.svd(Bc.T @ Ac); h=np.eye(3);h[-1,-1]=np.linalg.det(u@vt);rot=u@h@vt;shift=A.mean(0)-B.mean(0)@rot
    rms=np.sqrt(np.mean(np.sum((B@rot+shift-A)**2,axis=1)))
    return float(rms),len(common),rot,shift

def flip(k):return ('B' if k[0]=='A' else 'A',*k[1:])
def norm_atoms(d,ref):
    f0=fit(ref['ca'],d['ca']);f1=fit(ref['ca'],{flip(k): (flip(k)[0],*v[1:]) for k,v in d['ca'].items()})
    # Homodimer orientations are equivalent; retain deposited order unless a genuine geometric improvement.
    swap=f1[0]+.01<f0[0];rms,n,rot,shift=f1 if swap else f0; out=[]
    for a in d['atoms']:
        ch='B' if swap and a[0]=='A' else 'A' if swap and a[0]=='B' else a[0];out.append([ch,*a[1:5],*serial_pts(np.array(a[5:])@rot+shift)])
    lig=[]
    for l in d['ligands']:
        try:
            aa=l.get('atoms',[])
            if not aa or not all(isinstance(a,list) and len(a)>=3 for a in aa):continue
            pos=np.array([a[:3] for a in aa],float)@rot+shift
            ls=[]
            for i,p in enumerate(pos):ls.append([*serial_pts(p),str(aa[i][3]) if len(aa[i])>3 else 'C',str(aa[i][4]) if len(aa[i])>4 else ''])
            ch=d['chainmap'].get(str(l.get('chain')),'')
            if swap and ch:ch='A' if ch=='B' else 'B'
            lig.append({'name':str(l.get('name','ligand')),'chain':ch,'atoms':ls,'bonds':l.get('bonds',[])})
        except Exception as e: print('skip ligand',e,file=sys.stderr)
    return out,lig,{'rmsd':round(rms,4),'count':n,'chainSwapped':swap,'rotation':np.round(rot,7).tolist(),'translation':serial_pts(shift)}

def atom_id(a):return (a[0],a[1],a[3],a[4], '' if a[3] in BB else a[2])
def nearest_graph(atoms,lig):
    xyz=np.array([a[5:] for a in atoms]);tree=cKDTree(xyz);edges={};res=[a[0]+':'+str(a[1]) for a in atoms];rn={res[i]:a[2] for i,a in enumerate(atoms)}
    for i,j in tree.query_pairs(4.5,output_type='ndarray'):
        u,v=res[i],res[j]
        if u==v:continue
        # Keep atom labels for evidence inspection
        if u>v:u,v=v,u;i,j=j,i
        key=(u,v);dd=float(np.linalg.norm(xyz[i]-xyz[j])); old=edges.get(key)
        if old is None or dd<old[0]:edges[key]=(dd,atoms[i][3],atoms[j][3])
    for l in lig:
        if 'fad' not in l['name'].lower() or not l.get('site'):continue
        for a in l['atoms']:
            for i in tree.query_ball_point(a[:3],4.5):
                u=res[i];v=l['site'];dd=float(np.linalg.norm(xyz[i]-np.array(a[:3])));k=(u,v);old=edges.get(k)
                if old is None or dd<old[0]:edges[k]=(dd,atoms[i][3],a[4] or a[3])
    adj=collections.defaultdict(list)
    for (u,v),(d,an,bn) in edges.items():
        # Weight contact graph by hop count, distance tie-break; no energy, direction or influence assigned.
        adj[u].append((v,1+d/100,d,an,bn));adj[v].append((u,1+d/100,d,bn,an))
    def path(src,dst):
        if src not in adj or dst not in adj:return None
        heap=[(0,src)];seen={src:0};prev={}
        while heap:
            score,u=heapq.heappop(heap)
            if score>seen[u]+1e-10:continue
            if u==dst:break
            for v,c,dd,an,bn in adj[u]:
                alt=score+c
                if alt<seen.get(v,1e9):seen[v]=alt;prev[v]=(u,dd,an,bn);heapq.heappush(heap,(alt,v))
        if dst not in seen:return None
        p=[dst];ee=[]
        while p[-1]!=src:
            cur=p[-1];u,dd,an,bn=prev[cur];ee.append({'a':u,'b':cur,'distance':round(dd,3),'aAtom':an,'bAtom':bn});p.append(u)
        return {'nodes':list(reversed(p)),'edges':list(reversed(ee)),'hops':len(ee),'chainSteps':sum(e['a'][0]!=e['b'][0] for e in ee if not e['a'].startswith('FAD') and not e['b'].startswith('FAD'))}
    cross=[{'a':u,'b':v,'distance':round(d,3),'aAtom':an,'bAtom':bn} for (u,v),(d,an,bn) in edges.items() if u.startswith('A:') and v.startswith('B:')]
    cross.sort(key=lambda r:(int(r['a'][2:]),int(r['b'][2:])))
    paths={f'{a}|{b}':path(a,b) for a in ['A:187','B:187'] for b in ['FAD 1','FAD 2','A:271','B:271']}
    return cross,paths

def proxy(center,atoms,ids):
    xyz=np.array([a[5:] for a in atoms]);r=np.array([R.get(a[4],1.7) for a in atoms]);
    vec=np.arange(-8,8.001,1.0); P=np.array(np.meshgrid(vec,vec,vec)).reshape(3,-1).T;P=P[np.linalg.norm(P,axis=1)<=8]+center
    keep=np.linalg.norm(xyz-center,axis=1)<12;matches=np.array([atom_id(a) in ids for a in atoms]);matched=keep&matches
    if not np.any(matched):return None
    z=xyz[matched]; rr=r[matched];clear=np.min(np.linalg.norm(P[:,None,:]-z[None,:,:],axis=2)-rr[None,:],axis=1)
    return {'sphereRadius':8,'gridSpacing':1,'gridCells':len(P),'free':int(np.sum(clear>=0)),'probeFree':int(np.sum(clear>=1.4)),'localAtoms':int(keep.sum()),'matchedAtoms':int(matched.sum()),'matchedFraction':round(float(matched.sum()/keep.sum()),4)}

paths=list(sorted(D.glob('aa-*.json'))); paths=[p for p in paths if p.name!='aa-index.json']
if not paths:paths=list(sorted(D.glob('structure-*.json')))
raw=[]
for p in paths:
    d=rd(p);data=canonical(d)
    if data:raw.append((d.get('id',p.stem.split('-',1)[1]),d,data,p.name))
if (D/'lowmode-conformers.json').exists():
    for s in rd(D/'lowmode-conformers.json'):
        f=s['frames'][0];rnames={r['key']:r['name'] for r in s['residues']};acc=[]
        for a,xy in zip(s['atoms'],f['heavy'],strict=True):
            c,n=a['key'].split(':');acc.append([*xy,a['element'],c,int(n),rnames[a['key']],a['atom']])
        id='native-'+s['id'];d={'id':id,'title':s['title']+' · conformer '+str(f['frame']),'atoms':acc,'ligands':f['ligands'],'source':'data/lowmode-conformers.json','note':'Archived discrete LowMode conformer, not MD. Non-FAD ligand identity from archive run label; coordinate endpoints only. Native PDB: '+str(f.get('sourceFile'))+'; SHA-256 '+str(f.get('sha256')),'archiveFrame':f['frame']}
        data=canonical(d)
        if data:raw.append((id,d,data,'lowmode-conformers.json'))
if len(raw)<2:raise SystemExit('need two complete dimer structures')
ref=next((r for r in raw if r[0]=='archive'),raw[0]);refcad=ref[2]['ca'];states=[]
for id,d,ds,p in raw:
    try: atoms,lig,alignment=norm_atoms(ds,ref[2])
    except Exception as e: print('skip',id,e,file=sys.stderr);continue
    identity={a[0]+':'+str(a[1]):a[2] for a in atoms if a[3]=='CA' and a[1] in [80,187,247,271]}
    # Derive labels from explicit geometry, never infer functional rescue.
    mut187=all(identity.get(c+':187')=='SER' for c in 'AB');wt187=all(identity.get(c+':187')=='PRO' for c in 'AB');h80=all(identity.get(c+':80')=='ARG' for c in 'AB');e247=all(identity.get(c+':247')=='GLN' for c in 'AB')
    tag=('P187S' if mut187 else 'WT187' if wt187 else 'other 187')+(' + H80R' if h80 else '')+(' + E247Q' if e247 else '')
    role='Archived ligand/removed-control conformer (not functional rescue)' if id.startswith('native-') else 'Suppressor-variant structural control' if h80 or e247 else 'P187S structural control' if mut187 else 'WT187 reference' if wt187 else 'Unclassified'
    states.append({'id':str(id),'title':str(d.get('title',id)),'genotype':tag,'role':role,'note':str(d.get('note','')),'source':str(d.get('source','')),'file':p,'alignment':alignment,'identity':identity,'atoms':atoms,'ligands':lig})
reference=next(s for s in states if s['id']==ref[0]);ref_fad=[l for l in reference['ligands'] if 'fad' in l['name'].lower()]; ref_cent=[np.mean([a[:3] for a in l['atoms']],axis=0) for l in ref_fad[:2]]
if len(ref_cent)!=2:
    alt=next((s for s in states if sum('fad' in l['name'].lower() for l in s['ligands'])>=2),None)
    if alt:ref_cent=[np.mean([a[:3] for a in l['atoms']],axis=0) for l in alt['ligands'] if 'fad' in l['name'].lower()][:2]
    else:ref_cent=[]
for s in states:
    fl=[l for l in s['ligands'] if 'fad' in l['name'].lower()];
    if ref_cent and fl:
        cen=[np.mean([a[:3] for a in l['atoms']],axis=0) for l in fl]
        options=[]
        for j in itertools.permutations(range(len(ref_cent)),min(len(fl),len(ref_cent))):
            score=sum(np.linalg.norm(cen[i]-ref_cent[k]) for i,k in enumerate(j));options.append((score,j))
        ix=min(options)[1]
        for i,k in enumerate(ix):fl[i]['site']='FAD '+str(k+1)
    s['interchain'],s['paths']=nearest_graph(s['atoms'],s['ligands'])

centers=[]
for i,c in enumerate(ref_cent,1):centers.append({'id':'fad'+str(i),'title':f'FAD {i} reference centroid','center':serial_pts(c),'definition':'Heavy-atom centroid of the matched reference FAD. Fixed sphere, not a catalytic transition-state pocket.'})
for c in 'AB':
    for n,title in [(187,'P187S locus'),(271,'K271 degron neighborhood')]:
        a=next((a for a in reference['atoms'] if a[0]==c and a[1]==n and a[3]=='CA'),None)
        if a:centers.append({'id':c+str(n),'title':c+' '+title,'center':a[5:],'definition':'Fixed sphere centered on canonical CA in reference geometry.'})
try:
    leads=rd(D/'leads.json'); ra=next((l for l in leads if l.get('id')=='RA608' and l.get('pose')),None)
    if ra and reference['id']=='archive':
        cp=np.mean([a[:3] for a in ra['pose']['atoms']],axis=0);centers.append({'id':'ra','title':'RA608 archived pose center','center':serial_pts(cp),'definition':'Fixed sphere centered on exact archived ligand heavy-atom centroid; volume excludes ligand.'})
except Exception as e: print('no RA608 center',e,file=sys.stderr)
ids=set.intersection(*(set(map(atom_id,s['atoms'])) for s in states))
print('states',[(s['id'],s['genotype'],len(s['atoms']),s['alignment']['rmsd']) for s in states], 'common',len(ids))
for s in states:
    s['proxy']={p['id']:proxy(np.array(p['center']),s['atoms'],ids) for p in centers}
    print(s['id'],'cross contacts',len(s['interchain']),'paths',[(k,v['hops'] if v else None) for k,v in s['paths'].items()])
wt=next((s for s in states if s['id']=='wtprep'),next((s for s in states if s['genotype']=='WT187'),states[0]))
mut=next((s for s in states if s['id']=='mutsame'),next((s for s in states if s['genotype']=='P187S'),reference))
control=next((s for s in states if s['id']=='double'),next((s for s in states if s['genotype'].startswith('P187S +')),next((s for s in states if 'H80R' in s['genotype']),mut)))
# Verify actual exact state coordinates use finite numbers and unique keys.
assert len(states)>=2 and len(ids)>2500
for s in states:
    assert len(s['atoms'])==len(set((a[0],a[1],a[3]) for a in s['atoms']))
    assert len(s['identity'])>=6 and np.isfinite(np.array([a[5:] for a in s['atoms']])).all()
    assert all(v is None or v['probeFree']<=v['free']<=v['gridCells'] for v in s['proxy'].values())
    assert all(e['distance']<=4.5 for e in s['interchain'])
out={'schema':1,'reference':reference['id'],'defaults':[wt['id'],mut['id'],control['id']],'atomColumns':COLS,'commonScaffoldAtoms':len(ids),'states':states,'regions':centers,'method':'Rigid Kabsch on exact residue-name matched Cα in each dimer (canonical 4–220), excluding mobile 57–66, 127–134 and 180–195; reflected solutions disallowed, equivalent chain order swapped only if fit RMSD improves >0.01 Å. All displayed motion is linear interpolation of atom-name-matched endpoints, with sidechains permitted only for identical residue identities; not MD, a physical transition or stabilization evidence. Each path is shortest-hop undirected heavy-atom contact network ≤4.5 Å, ties resolved by sum distance, not energetic allostery. Fixed 8 Å spheres on reference geometry, 1 Å grid centers outside matched protein van der Waals radii ±1.4 Å probe; local accessible-space proxies, not cavities, no solvent connectivity or thermodynamic interpretation.'}
OUT.write_text(json.dumps(out,separators=(',',':'),allow_nan=False));print('wrote',OUT)
