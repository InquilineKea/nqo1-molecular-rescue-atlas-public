"""Reproducible shortest axis-grid egress paths. Exact segment-to-heavy-sphere
clearance is computed by compiled local helper; 8 Å numerical clearance cap."""
import numpy as np, json, subprocess, hashlib, pathlib, struct,time
P=pathlib.Path('dist/data');d=json.loads((P/'pocket-dynamics.json').read_text());t=json.loads((P/'trajectory.json').read_text());shape=d['grid']['shape'];origin=np.array(d['grid']['origin_A']);n=np.prod(shape);spacing=d['grid']['spacing_A'];assert spacing==1
rows={}
for g in d['groups']:
 key=g['key'];src=next(s for s in t['coordinateSets'] if s['key']==key);raw=np.fromfile(P/g['coordinateFile'],dtype='<f4').reshape(g['nFrames'],g['nAtoms'],3)
 radii=np.array([d['method']['vdwRadii_A'].get(a['element'],1.7) for a in src['atoms']],dtype='f4');rows[key]=[]
 for fi,frame in enumerate(g['frames']):
  fit=frame['fit'];xyz=(raw[fi]@np.array(fit['R'])+np.array(fit['t'])).astype('f4')
  data=struct.pack('<4i3f',*shape,g['nAtoms'],*origin)+np.column_stack([xyz,radii]).astype('<f4').tobytes()
  out=subprocess.run(['/tmp/nqo1-egress'],input=data,stdout=subprocess.PIPE,check=True).stdout
  cc=np.frombuffer(out,dtype='<f4',count=n*4).reshape(4,n);parents=np.frombuffer(out,dtype='<i4',offset=n*16).reshape(2,n);fr={}
  for pi,probe in enumerate(('1.4','2.4')):
   r=next(x for x in d['results'] if x['key']==key)['frames'][fi]['probes'][probe]
   ids=np.array(r['candidateVoxels'],dtype='i4');bits=np.array(r['siteBits'],dtype='u4');par=parents[pi];accessible=par[ids]>=0;local={}
   for k,site in enumerate(d['sites']):
    mask=(bits>>k)&1;eligible=ids[(mask!=0)&accessible];all_count=int(mask.sum())
    if not len(eligible):local[site['id']]={'status':'no-connected-candidate' if all_count else 'no-candidate','count':all_count,'accessible':0};continue
    pos=np.array(np.unravel_index(eligible,shape)).T+origin;distance=np.sum((pos-np.array(site['center_A']))**2,axis=1)
    start=int(eligible[np.lexsort((eligible,distance))[0]])
    path=[start];clear=[];step=[shape[1]*shape[2],shape[2],1]
    while par[path[-1]]!=path[-1]:
     q=path[-1];v=int(par[q]);a=step.index(abs(v-q));clear.append(float(cc[1+a,min(q,v)]));path.append(v)
    assert all(x+1e-5>=float(probe) for x in clear)
    local[site['id']]={'status':'route','count':all_count,'accessible':len(eligible),'ids':path,'clearance':[round(x,3) for x in clear],'min_A':round(min(clear,default=float(cc[0,start])),3),'length_A':len(clear),'startClearance_A':round(float(cc[0,start]),3),'constrictionIndex':int(np.argmin(clear)) if clear else 0}
   fr[probe]=local
  rows[key].append(fr);print(key,fi,flush=True)
data={'schema':'nqo1-egress-1','grid':d['grid'],'method':'Exact heavy-atom sphere clearance including both FADs, no H or waters. 1 Å 6-neighbor shortest path with continuous edge clearance >= requested spherical probe radius; starts from closest route-accessible candidate voxel to fixed region center (ties index), ends at grid boundary. The path need not remain in concavity mask. Clearance capped at 8 Å; one route, not optimal widest path, not validated substrate transport.','sourcePocketSHA256':hashlib.sha256((P/'pocket-dynamics.json').read_bytes()).hexdigest(),'sourceTrajectorySHA256':hashlib.sha256((P/'trajectory.json').read_bytes()).hexdigest(),'coordinateSHA256':{g['key']:g['sourceSHA256'] for g in d['groups']},'rows':rows}
(P/'workbench-egress.json').write_text(json.dumps(data,separators=(',',':')))
