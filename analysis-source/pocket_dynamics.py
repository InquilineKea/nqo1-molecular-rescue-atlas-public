"""Geometric pocket cartography from 24 stored Move37 OpenMM checkpoint geometries.
No new simulation. Uses heavy atoms + both FADs, no water/hydrogens. Reproducible
1-A grid, 6-neighbor connectivity, 6 cardinal rays; not SiteMap, free energy or
validated cryptic-pocket/druggability detector. Execute from project root."""
import numpy as np, json, hashlib, time
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.ndimage import label, binary_propagation, generate_binary_structure
p=Path("dist/data"); src=json.load(open(p/"trajectory.json")); arc=json.load(open(p/"structure-archive.json")); regions=json.load(open(p/"regions.json")); leads=json.load(open(p/"leads.json"))
spacing=1.; radii={'C':1.7,'N':1.55,'O':1.52,'S':1.8,'P':1.8,'F':1.47,'Cl':1.75,'Br':1.85,'I':1.98}; probes=(1.4,2.4); raysteps=7; st=generate_binary_structure(3,1); mincomp=5
archive_by={(a[4],int(a[5])):np.asarray(a[:3]) for a in arc['atoms'] if a[7]=='CA'}
archive_heavy=np.asarray([a[:3] for a in arc['atoms']],dtype=float)
archive_labels=[(a[4],int(a[5])) for a in arc['atoms']]
def sha(f): return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def align(x,y):
    m=x.mean(0); n=y.mean(0); u,s,v=np.linalg.svd((x-m).T@(y-n)); R=u@v
    if np.linalg.det(R)<0:u[:,-1]*=-1;R=u@v
    t=n-m@R; return R,t,float(np.sqrt(np.mean(np.sum((x@R+t-y)**2,axis=1))))
groups=[]; aligned=[]
for g in src['coordinateSets']:
    raw=np.fromfile(p/g['coordinates'],dtype='<f4').reshape(g['nFrames'],g['nAtoms'],3)
    d={(a['chain'],a['resn']):i for i,a in enumerate(g['atoms']) if a['name']=='CA' and not a['isFad']}
    fit=[]; atomr=np.array([radii.get(a['element'],1.7) for a in g['atoms']]); elem=np.array([a['element'] for a in g['atoms']])
    for i,xx in enumerate(raw):
        ix=[]; yy=[]
        for k,j in d.items():
            n=k[1]
            if k in archive_by and 4<=n<=220 and not (57<=n<=66 or 127<=n<=134 or 180<=n<=195): ix.append(j); yy.append(archive_by[k])
        R,t,rms=align(xx[ix].astype(float),np.array(yy))
        fit.append(dict(R=R.round(9).tolist(),t=t.round(8).tolist(),rmsd_A=round(rms,4),nCA=len(ix)))
        aligned.append(xx@R+t)
    groups.append({'key':g['key'],'label':('P187S' if 'P187S' in g['genotype'] else 'WT')+' · '+g['redox']+' FAD','coordinateFile':g['coordinates'],'nAtoms':g['nAtoms'],'nFrames':g['nFrames'],'caIndices':g['caIndices'],'caBonds':g['caBonds'],'atomElements':elem.tolist(),'isFad':[a['isFad'] for a in g['atoms']],'atomKeys':[a['chain']+':'+str(a['resn']) for a in g['atoms']],'frames':[{'time_ps':f['time_ps'],'sha256':f['sha256'],'source':f['driveFile'],'fit':fit[i]} for i,f in enumerate(g['frames'])], 'atomRadii':atomr.tolist(),'sourceSHA256':sha(p/g['coordinates'])})
print("Alignments:",[(g['key'],[f['fit']['rmsd_A'] for f in g['frames']]) for g in groups],flush=True)
origin=np.floor(np.min(np.concatenate(aligned),axis=0)-10)
last=np.ceil(np.max(np.concatenate(aligned),axis=0)+10)
shape=(np.rint((last-origin)/spacing).astype(int)+1)
# Flatten order: z fastest, x slowest.
pts=(np.indices(shape,dtype=np.float32).reshape(3,-1).T*spacing+origin).astype(np.float32)
print('Grid',shape,len(pts),'origin',origin.tolist(),flush=True)
# Fixed masks from archived protein heavy atoms within 5 A, FAD-specified or exact saved ligand center sphere.
sites=[]; masks=[]
def add_site(id,name,color,note,coords,kind,source,orig_vol=None,radius=5.0):
    coords=np.asarray(coords,dtype=float)
    if len(coords)==0:return
    distances=cKDTree(coords).query(pts,workers=3,distance_upper_bound=radius)[0]
    mask=np.isfinite(distances)
    sites.append(dict(id=id,name=name,color=color,note=note,method=kind,source=source,center_A=np.mean(coords,axis=0).round(3).tolist(),maskVolume_A3=int(mask.sum()),siteMapReportedVolume_A3=orig_vol))
    masks.append(mask)
for s in regions['regions']:
    keys=[(k.split(':')[0],int(k.split(':')[1])) for k in s['keys']]
    chains=set(k[0] for k in keys)
    split=(len(chains)>1 and s['id'] not in ('std1','sh6','h162e118'))
    for c in sorted(chains) if split else [None]:
        ks=set(k for k in keys if c is None or k[0]==c)
        xx=archive_heavy[[k in ks for k in archive_labels]]
        add_site(s['id']+('-'+c if c else ''),s['short']+(' · chain '+c if c else ''),s['color'],s.get('note',''),xx,'Within 5 Å of listed archive residue heavy atoms; fixed mask across all conditions.',s.get('source'),s.get('volume') if not split else None)
for id,name,c in [('RA608','RA608 saved-pose neighborhood','#48e6dc'),('CAT_DE_014','CAT_DE_014 saved-pose neighborhood','#f99a95'),('DE05','DE05 saved-pose neighborhood','#ffdf84')]:
    l=next((l for l in leads if l['id']==id and l['pose']),None)
    if l:add_site('pose-'+id,name,c,'Fixed 7 Å sphere centered on saved archived ligand pose; candidate geometry only.',[l['pose']['center']],'7 Å fixed center sphere',l['pose']['source'],radius=7.0)
# Exact archive FAD positions, individual sites, cofactor included as obstacle throughout.
for i,l in enumerate(arc['ligands']):
    if 'FAD' in l['name'].upper():
        x=np.asarray([a[:3] for a in l['atoms']]); center=x.mean(0)
        add_site('fad-'+str(i+1),'FAD '+str(i+1)+' shell','#fbd160','Probe pockets around the exact archive FAD heavy atoms; actual frame FAD blocks probe occupancy.',x,'Within 5 Å of archive FAD atoms; cofactor included as obstacle.','structure-archive.json')
masks=np.asarray(masks,dtype=bool)
print('Regions',len(sites),flush=True)
# Six direction directional enclosure: count if blocked within 7 steps ± along each axis.
def directional_pairs(occ):
    pairs=np.zeros(occ.shape,dtype=np.uint8)
    ray_count=np.zeros(occ.shape,dtype=np.uint8)
    for ax in range(3):
        minus=np.zeros_like(occ); plus=np.zeros_like(occ)
        for step in range(1,raysteps+1):
            a=[slice(None)]*3; b=a.copy(); a[ax]=slice(step,None); b[ax]=slice(None,-step)
            minus[tuple(a)] |=occ[tuple(b)]; plus[tuple(b)] |=occ[tuple(a)]
        pairs+=minus&plus; ray_count+=minus.astype(np.uint8)+plus
    return pairs,ray_count
# Boundary free-space flood fill in all probe-center-accessible voxels.
boundary=np.zeros(shape,dtype=bool);boundary[[0,-1],:,:]=True;boundary[:,[0,-1],:]=True;boundary[:,:,[0,-1]]=True
# Lead geometric footprint, per-frame worst/overlap against all actual heavy atoms.
ligs=[]
for l in leads:
    if not l.get('pose'):continue
    xyz=np.asarray([a[:3] for a in l['pose']['atoms']],dtype=np.float32); r=np.array([radii.get(a[3],1.7) for a in l['pose']['atoms']])
    footprint=np.zeros(len(pts),dtype=bool)
    for a,e in zip(xyz,r): footprint |= np.sum((pts-a)**2,axis=1)<=e**2
    ligs.append({'key':l['key'],'id':l['id'],'family':l['pose']['site'],'nHeavy':len(xyz),'volume_A3_approx':int(footprint.sum()),'xyz':xyz,'r':r,'alignedClearance':{}})
results=[]; recurrence={g['key']:{str(probe):np.zeros(len(pts),np.uint8) for probe in probes} for g in groups}; off=0
for g in groups:
    frame_rows=[]
    for fi in range(g['nFrames']):
        x=aligned[off];off+=1
        rs=np.array(g['atomRadii'])
        trees={r:cKDTree(x[rs==r]) for r in np.unique(rs)}
        clearance=np.full(len(pts),20,dtype='f4')
        for rad,tree in trees.items():
            ds=tree.query(pts,workers=4,distance_upper_bound=12)[0]-rad
            clearance=np.minimum(clearance,ds.astype('f4'))
        frame={'time_ps':g['frames'][fi]['time_ps'],'probes':{}}
        for pr in probes:
            free=(clearance.reshape(shape)>=pr); exterior=binary_propagation(boundary&free,structure=st,mask=free)
            sealed=free&~exterior
            pairs,ray_count=directional_pairs(~free)
            # Candidate concavities: probe-center fits, >=2 opposite cardinal axes blocked;
            # local (within probe+3.5 Å), or fully enclosed.
            cand=free&(((pairs>=2)&(clearance.reshape(shape)<=pr+3.5))|sealed)
            labs,n=label(cand,structure=st); count=np.bincount(labs.ravel(),minlength=n+1)
            valid=np.flatnonzero(count>=mincomp);valid=valid[valid!=0]
            keep=np.isin(labs,valid)
            idx=np.flatnonzero(keep.ravel()); recurrence[g['key']][str(pr)][idx]+=1
            ids=labs.ravel()[idx]; inside=sealed.ravel()[idx]
            # Remap kept components descending volume to compact 1-based ids.
            order=sorted(valid.tolist(),key=lambda k:(-count[k],k)); remap=np.zeros(n+1,dtype=int)
            for i,old in enumerate(order):remap[old]=i+1
            newid=remap[ids]; component_info=[]
            for i,old in enumerate(order):
                m=ids==old; pi=idx[m]; pv=pts[pi]; span=np.ptp(pv,axis=0)+spacing
                hit=np.flatnonzero(masks[:,pi].any(1))
                component_info.append({'id':i+1,'volume_A3':int(m.sum()),'sealed_A3':int(inside[m].sum()),'center_A':pv.mean(0).round(3).tolist(),'span_A':span.round(2).tolist(),'sites':hit.tolist()})
            site_rows=[]; con=[]
            for k,mask in enumerate(masks):
                within=mask[idx]; sub=idx[within]; hit=np.unique(newid[within]).tolist(); volume=len(sub)
                # Largest fraction in single connected component within the region mask.
                mc=max((int((newid[within]==j).sum()) for j in hit),default=0)
                span=(np.ptp(pts[sub],axis=0)+spacing).round(1).tolist() if volume else None
                site_rows.append({'volume_A3':volume,'solventConnected_A3':int((within&~inside).sum()),'sealed_A3':int((within&inside).sum()),'largestFragment_A3':mc,'components':hit,'span_A':span})
            for i in range(len(sites)):
                for j in range(i+1,len(sites)):
                    shared=set(site_rows[i]['components']) & set(site_rows[j]['components'])
                    if shared:con.append([i,j,len(shared)])
            frame['probes'][str(pr)]={'candidateVoxels':idx.tolist(),'componentIds':newid.tolist(),'sealedFlags':inside.astype('u1').tolist(),'components':component_info,'siteMetrics':site_rows,'connections':con,
                'totalCandidateVolume_A3':len(idx),'sealedVolume_A3':int(inside.sum())}
        for l in ligs:
            xyz=l['xyz'];lr=l['r']; gap=np.full((len(xyz),),100)
            for ar,tr in trees.items():gap=np.minimum(gap,tr.query(xyz)[0]-ar-lr)
            l['alignedClearance'].setdefault(g['key'],[]).append({'minGap_A':round(float(gap.min()),3),'hardOverlapAtoms':int((gap<=-.6).sum())})
        frame_rows.append(frame)
        print(g['key'],fi,'ps',frame['time_ps'],'candidate volumes',[frame['probes'][str(pr)]['totalCandidateVolume_A3'] for pr in probes],flush=True)
    results.append(dict(key=g['key'],frames=frame_rows))
# Pair matched redox WT vs P187S recurrence cells: >=2 P frames, absent all six WT frames. Counts only, not "cryptic" identity.
comparisons={}
for pkey,wkey in [('oxP','oxWT'),('redP','redWT')]:
    comparisons[pkey]={}
    for pr in probes:
        a=recurrence[pkey][str(pr)];b=recurrence[wkey][str(pr)]
        ia=np.flatnonzero((a>=2)&(b==0));ib=np.flatnonzero((b>=2)&(a==0))
        comparisons[pkey][str(pr)]={'pOnly':ia.tolist(),'pOnlyCount':a[ia].tolist(),'wOnly':ib.tolist(),'wOnlyCount':b[ib].tolist(),'regionPOne':[int(m[ia].sum()) for m in masks],'regionWOne':[int(m[ib].sum()) for m in masks],'pPersistentByRegion':[int(((a==6)&m).sum()) for m in masks],'wPersistentByRegion':[int(((b==6)&m).sum()) for m in masks]}
# descriptive recurrence by site occupancy on native snapshots, nonzero volume threshold 5
summary={}
for g in results:
    summary[g['key']]={}
    for pr in probes:
        arr=np.array([[m['volume_A3'] for m in f['probes'][str(pr)]['siteMetrics']] for f in g['frames']])
        summary[g['key']][str(pr)]=[{'median_A3':float(np.median(arr[:,j])),'min_A3':int(arr[:,j].min()),'max_A3':int(arr[:,j].max()),'presentFrames':int((arr[:,j]>=5).sum())} for j in range(len(sites))]
# Drop per-atom heavy metadata not necessary for renderer except CAlpha/FAD indices and labels.
for g in groups:
    g.pop('atomRadii')
    g['fadIndices']=[i for i,v in enumerate(g.pop('isFad')) if v]
    g['caKeys']=[g['atomKeys'][i] for i in g['caIndices']];g.pop('atomKeys');g.pop('atomElements')
for l in ligs:l.pop('xyz');l.pop('r')
data={'schema':'pocket-dynamics-v1','method':{'spacing_A':1.0,'probes_A':list(probes),'vdwRadii_A':radii,'minComponentVoxels':mincomp,'raySteps':raysteps,'definition':'Probe-center clearance uses nearest heavy-atom surface (radius by element). Candidate = probe fits AND at least two opposite cardinal axis ray pairs hit probe-inflated occupancy within 7 Å AND within 3.5 Å of expanded surface, OR enclosed by all-voxel boundary flood-fill. 6-neighbor connectivity, minimum component 5 grid points. Volume = count × 1 Å³; sparse, orientation- and grid-dependent geometric proxy, not SiteMap pocket volume or energetic/druggability prediction.','obstacles':'Protein heavy atoms and both FAD cofactors; no explicit waters/hydrogens in recovered payload.','alignment':'Each recovered state fitted to common archived ligand-pose reference via same chain/residue core Cα Kabsch proper rotation; stable positions 4–220 excluding loops 57–66,127–134,180–195.','masks':'Fixed archive-defined residue-heavy-atom neighborhoods (within 5 Å), split by chain except reported interfacial masks; named archived pose center spheres 7 Å. Overlapping masks intentionally measure neighboring geometry and cannot be added.','recurrence':'P-only = >=2 of 6 mutant sampled frames and 0 of 6 matched-redox WT; W-only converse. Sampling windows may differ and only one seed has recovered coordinates. Descriptive sample-conditional geometric occurrence, not proven cryptic/druggable or mutant selective.','ligand':'Saved pose retained in common archive frame, approximate voxel van der Waals volume, exact min distance-minus-radii to aligned actual protein/FAD. Fixed placement only; no redocking or free-energy inference.'},'grid':{'origin_A':origin.tolist(),'shape':shape.tolist(),'spacing_A':spacing,'order':'x,y,z; z fastest'},'sites':sites,'groups':groups,'results':results,'recurrence':comparisons,'summary':summary,'ligands':ligs,'sources':{'trajectory':'trajectory.json','regions':'regions.json','archive':'structure-archive.json','leads':'leads.json','trajectorySHA256':sha(p/'trajectory.json'),'regionsSHA256':sha(p/'regions.json'),'archiveSHA256':sha(p/'structure-archive.json'),'leadsSHA256':sha(p/'leads.json')}}
(p/'pocket-dynamics.json').write_text(json.dumps(data,separators=(',',':'),allow_nan=False))
print('Saved', (p/'pocket-dynamics.json').stat().st_size,flush=True)
