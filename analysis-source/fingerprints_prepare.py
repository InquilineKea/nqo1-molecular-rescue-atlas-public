"""Atom-residue nearest heavy-atom geometry across the retained archive + 24 checkpoints.
Both transfer modes reproduce ensemble-audit transforms exactly. No redocking, dynamics,
H-bond classification, affinities, occupancy or energetic inference.
"""
import json, hashlib
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
D=Path('dist/data')
def load(s): return json.loads((D/(s+'.json')).read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
archive=load('structure-archive'); trajectory=load('trajectory'); audit=load('ensemble-audit')
leads=[l for l in load('leads') if l.get('pose')]; assert len(leads)==len(audit['leads'])==56
by_audit={l['key']:l for l in audit['leads']}
def sort_key(s):
    if s.startswith('FAD'): return (2,s)
    c,n=s.split(':'); return (0 if c=='A' else 1,int(n))
# Build descriptors for chain+canonical residue and FAD site.
name_codes=['—']; name_lookup={'—':0}
def code(s):
    if s not in name_lookup:
        name_lookup[s]=len(name_codes); name_codes.append(s); assert len(name_codes)<=256
    return name_lookup[s]
def receptor(x,keys,names,resnames):
    keys=np.asarray(keys); names=np.asarray(names); resnames=np.asarray(resnames)
    groups=sorted(set(keys),key=sort_key)
    choices=[np.flatnonzero(keys==k) for k in groups]
    flat=np.concatenate(choices)
    start=np.cumsum([0]+[len(v) for v in choices])[:-1]
    end=np.cumsum([len(v) for v in choices])
    return dict(x=np.asarray(x)[flat],keys=groups,gmap={k:i for i,k in enumerate(groups)},start=start,end=end,
                names=np.asarray([code(str(n)) for n in names[flat]],dtype=np.uint8),
                res={k:str(resnames[v[0]]) for k,v in zip(groups,choices)})
x=[a[:3] for a in archive['atoms']]; keys=[f'{a[4]}:{a[5]}' for a in archive['atoms']]; names=[a[7] for a in archive['atoms']]; rn=[a[6] for a in archive['atoms']]; fad_centers=[]
for i,f in enumerate(archive['ligands']):
    assert 'FAD' in f['name']
    coord=np.asarray([a[:3] for a in f['atoms']]); fad_centers.append(coord.mean(0))
    x+=coord.tolist(); keys += [f'FAD-{i+1}']*len(coord); names += [f'heavy #{j+1}' for j in range(len(coord))]; rn += ['FAD']*len(coord)
ref=receptor(x,keys,names,rn); fad_centers=np.array(fad_centers)
frames=[]; placements=[{'group':'archive','mode':'archive','label':'Saved archive pose','frame':None,'time':None}]
for tg,ag in zip(trajectory['coordinateSets'],audit['groups']):
    assert tg['key']==ag['key']; raw=np.fromfile(D/tg['coordinates'],dtype='<f4').reshape(tg['nFrames'],tg['nAtoms'],3)
    atoms=tg['atoms']; fadsets=sorted({a['chain'] for a in atoms if a['isFad']}); assert len(fadsets)==2
    fadind=[np.array([k for k,a in enumerate(atoms) if a['isFad'] and a['chain']==c]) for c in fadsets]
    for i,f in enumerate(ag['fits']):
        coords=raw[i].astype(float)@np.asarray(f['R'])+np.asarray(f['t'])
        centers=np.array([coords[ix].mean(0) for ix in fadind]); dist=cdist(centers,fad_centers)
        map_i=(0,1) if dist[0,0]+dist[1,1] < dist[0,1]+dist[1,0] else (1,0)
        assert max(dist[j,map_i[j]] for j in [0,1])<8
        assert all(dist[j,map_i[j]]<dist[j,1-map_i[j]] for j in [0,1])
        fmap={c:f'FAD-{map_i[j]+1}' for j,c in enumerate(fadsets)}
        keys=[fmap[a['chain']] if a['isFad'] else f"{a['chain']}:{a['resn']}" for a in atoms]
        r=receptor(coords,keys,[a['name'] for a in atoms],[a['res'] for a in atoms])
        frames.append((tg['key'],i,r))
        for mode in ['global','local']:
            placements.append({'group':tg['key'],'mode':mode,'label':ag['label'],'frame':i,'time':ag['times'][i]})
assert len(frames)==24 and len(placements)==49
# Distances stored at 0.002 Å resolution (<131 Å), uint16 LE; missing=65535.
# One uint8 nearest heavy atom code per cell alongside distances.
scale=500
all_rows=[]; total_cells=0
with (D/'fingerprints.bin').open('wb') as out:
    for l in leads:
        r=by_audit[l['key']]; ligand=np.asarray([a[:3] for a in l['pose']['atoms']]); n=len(ligand)
        tests=[(ref,ligand)]
        for g,i,rec in frames:
            rt=r['groups'][g][i]
            tests += [(rec,ligand),(rec,ligand@np.asarray(rt['R'])+np.asarray(rt['t']))]
        dd=[]; union={'FAD-1','FAD-2'}; min_by_key={}
        # Near-neighborhood union over ALL placements; no clipping below 8 Å.
        for rec,pos in tests:
            ds=cdist(pos,rec['x']).astype('f4')
            val=np.minimum.reduceat(ds,rec['start'],axis=1)
            mind=val.min(axis=0)
            for j,k in enumerate(rec['keys']):
                min_by_key[k]=min(min_by_key.get(k,999),float(mind[j]))
                if mind[j]<=8: union.add(k)
            dd.append((rec,ds,val))
        cols=sorted(union,key=sort_key); m=len(cols)
        names=[]; names_by_group={}
        for k in cols:
            names.append(ref['res'].get(k,next((rec['res'][k] for rec,_,_ in dd if k in rec['res']),'—')))
        for g in audit['groups']:
            rec=next(rec for k,i,rec in frames if k==g['key'])
            names_by_group[g['key']]=[rec['res'].get(k,'—') for k in cols]
        offset=out.tell(); sumcounts=[]
        for j,(rec,ds,val) in enumerate(dd):
            matrix=np.full((n,m),65535,dtype='<u2'); partner=np.zeros((n,m),dtype='u1')
            for c,k in enumerate(cols):
                if k not in rec['gmap']: continue
                idx=rec['gmap'][k]; mini=val[:,idx]
                assert float(np.max(mini))<131.068
                matrix[:,c]=np.rint(mini*scale).astype('<u2')
                start,end=rec['start'][idx],rec['end'][idx]
                nearest=np.argmin(ds[:,start:end],axis=1)+start
                partner[:,c]=rec['names'][nearest]
            if j>0:
                p=placements[j]; old=r['groups'][p['group']][p['frame']][p['mode']]
                for k,val_old in zip(r['referenceContacts'],old['contactDistances']):
                    if val_old is not None:
                        v=matrix[:,cols.index(k)].min()/scale
                        assert abs(v-val_old)<=.0011, (l['id'],k,v,val_old)
            # Distances and nearest name codes written together at fixed offset.
            out.write(matrix.tobytes()); out.write(partner.tobytes())
            sumcounts.append(int(np.sum(matrix<=4.5*scale)))
        total_cells+=49*n*m
        all_rows.append({'key':l['key'],'id':l['id'],'site':l['pose']['site'],'nAtoms':n,'elements':[a[3] for a in l['pose']['atoms']],
                         'nColumns':m,'columns':cols,'resNames':names,'groupResNames':names_by_group,
                         'offset':offset,'byteLength':49*n*m*3,'referenceContacts':r['referenceContacts'],
                         'nearMin':[round(min_by_key[k],3) for k in cols],'nearPairs45':sumcounts})
        if l['id'] in ['RA608','R501','CAT_DE_014','DE05','RA10_B44']:
            print(l['id'],n,m,'reference atom-residue pairs <=4.5 A',sumcounts[0],'global-local totals',[sum(sumcounts[i::2]) for i in [1,2]])
idx={'schema':1,'scale':scale,'missing':65535,'layout':'row-major ligand atom then residue; per placement uint16LE distances followed by uint8 closest atom name codes',
     'columnsRule':'Include each protein residue coming within 8 Å of any ligand heavy atom in any of 49 placements; always include both archived FAD sites. All cells in that union are evaluated, not truncated at 8 Å. FAD sites matched by nearest centroid under one-to-one assignment.',
     'method':'Distances are Euclidean center-to-center nearest heavy-atom distances; 0.002 Å storage quantization. Archive ligand atom order retained, one-based UI labels. Checkpoints transformed with audited global core alignment; local ligand transferred by audited proper rigid pocket-anchor alignment in that same frame. Unrelaxed geometry; distances do not establish H-bonds, catalysis, docking energies, occupancy, or binding affinity.',
     'sourceHashes':{k:sha(D/k) for k in ['leads.json','structure-archive.json','trajectory.json','ensemble-audit.json']+[g['coordinates'] for g in trajectory['coordinateSets']]},
     'nameCodes':name_codes,'placements':placements,'groups':audit['groups'],'leads':all_rows,'nCells':total_cells,'binary':'fingerprints.bin','sha256':sha(D/'fingerprints.bin')}
(D/'fingerprints-index.json').write_text(json.dumps(idx,separators=(',',':')))
print('TOTAL',len(all_rows),len(placements),total_cells,'bytes',(D/'fingerprints.bin').stat().st_size,'names',len(name_codes))
