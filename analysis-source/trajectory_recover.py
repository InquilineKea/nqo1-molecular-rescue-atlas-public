"""Recover archived positions from OpenMM CommonUpdateStateDataKernel v3 checkpoints.
No simulation is run. Format source: ContextImpl.cpp createCheckpoint and
platforms/common/src/CommonKernels.cpp createCheckpoint/getPositions in OpenMM.
OpenCL mixed precision only; validates topology count, atom order, time/step, molecular geometry.
"""
from pathlib import Path
import struct,json,csv,hashlib,itertools,collections
import numpy as np
import scipy.spatial.distance as sd
ROOT=Path(__file__).resolve().parent; D=ROOT/'source-data/trajectory'; OUT=ROOT/'dist/data'; OUT.mkdir(exist_ok=True)
PROV=json.loads((D/'provenance.json').read_text())
KEYS={'oxWT':('oxidized','WT_holo'), 'oxP':('oxidized','P187S_5EA2_holo'),'redWT':('reduced','WT_holo'),'redP':('reduced','P187S_5EA2_holo')}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def parse_checkpoint(f):
 b=f.read_bytes();magic=b'OpenMM Binary Checkpoint\n\0';assert b.startswith(magic);i=len(magic)
 def read(fmt):
  nonlocal i
  v=struct.unpack_from('<'+fmt,b,i);i+=struct.calcsize('<'+fmt);return v[0] if len(v)==1 else v
 def string():
  nonlocal i
  n=read('i');assert n>=0 and n<256;v=b[i:i+n].decode('utf8');i+=n;return v
 platform=string();n=read('i');np_=read('i');assert platform=='OpenCL' and n>0 and 0<np_<100
 parameters={}
 for _ in range(np_):
  k=string();parameters[k]=read('d')
 ver,prec,time,step,reorder=read('iidqi');assert ver==3 and prec in (0,1,2);assert abs(time-step*.001)<.02,(time,step)
 pad=(n+31)//32*32
 def take(dtype,count,shape=None):
  nonlocal i
  t=np.frombuffer(b,dtype=dtype,count=count,offset=i);i+=t.nbytes;return t.reshape(shape) if shape else t
 pos=take('<f8' if prec==2 else '<f4',pad*4,(-1,4))[:n,:3].astype(np.float64)
 if prec==1:pos+=take('<f4',pad*4,(-1,4))[:n,:3]
 vel=take('<f8' if prec in (1,2) else '<f4',pad*4,(-1,4))
 order=take('<i4',pad)[:n]
 cell=take('<i4',pad*4,(-1,4))[:n,:3]
 box=take('<f8',9,(3,3));assert np.array_equal(np.sort(order),np.arange(n)), 'invalid atomIndex permutation';assert np.isfinite(box).all() and 2<abs(np.linalg.det(box))<10000
 assert np.isfinite(pos).all() and np.isfinite(vel).all();assert abs(cell).max()<20
 # Exactly OpenMM getPositions(allowPeriodic=false): undo cell wraps, inverse GPU atom permutation, nm→Å.
 out=np.empty_like(pos);out[order]=(pos-cell@box)*10
 return out,{'time_ps':round(time,5),'step':int(step),'particles':n,'box_nm':np.round(box,6).tolist(),'platform':platform,'version':ver,'precision':['single','mixed','double'][prec],'sha256':sha(f),'source':f.name}
def topology(f):
 atoms=[];xyz=[]
 for l in f.read_text().splitlines():
  if not l.startswith(('ATOM  ','HETATM')):continue
  atoms.append({'chain':l[21],'resn':int(l[22:26]) if l[21] in 'ABCD' else 0,'res':l[17:20].strip(),'name':l[12:16].strip(),'element':l[76:78].strip()});xyz.append([float(l[i:i+8]) for i in (30,38,46)])
 return atoms,np.array(xyz)
def fit(P,Q):
 U,S,Vt=np.linalg.svd((Q-Q.mean(0)).T@(P-P.mean(0)));d=np.linalg.det(U@Vt);R=U@np.diag([1,1,d])@Vt;return R,P.mean(0)-Q.mean(0)@R
# Use the same 4–220 stable core, exclude key dynamic regions explicitly for reference fit.
regions={'FAD loop 57–66':(57,66),'Entrance 127–134':(127,134),'Recognition 150–170':(150,170),'P187 hinge 184–189':(184,189),'CTD 225–274':(225,274),'Cleavage 235–237':(235,237),'Tail 254–274':(254,274)}
def stats(x):
 return {'min':round(float(np.min(x)),4),'median':round(float(np.median(x)),4),'max':round(float(np.max(x)),4),'mean':round(float(np.mean(x)),4)}
# Parse saved source summary rows exactly as-is independent of recovered checkpoints.
def records(name):
 with open(ROOT/'source-data'/name,newline='') as f:
  R=list(csv.DictReader(f))
 def conv(v):
  try:return float(v) if '.' in v or 'e' in v.lower() else int(v)
  except:return v
 return [{k:conv(v) for k,v in r.items()} for r in R]
rows=records('FRAMES.csv');corr=records('REGIONAL_DISPLACEMENT_CORRELATION.csv');dist=records('REPLICA_DISTRIBUTIONS.csv');conv=records('CONVERGENCE_DIAGNOSTICS.csv')
assert len(rows)==640
summ=[]
for key,entries in itertools.groupby(sorted(rows,key=lambda x:(x['redox'],x['genotype'],x['seed'])), lambda x:(x['redox'],x['genotype'],x['seed'])):
 rr=list(entries);rr.sort(key=lambda x:x['time_ps']);summ.append({'redox':key[0],'genotype':key[1],'seed':key[2],'frames':rr,'correlations':[x for x in corr if (x['redox'],x['genotype'],x['seed'])==key],'distributions':[x for x in dist if (x['redox'],x['genotype'],x['seed'])==key],'convergence':[x for x in conv if (x['redox'],x['genotype'])==key[:2]]})
meta={'summarySource':{'frames':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','correlations':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','distributions':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','convergence':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'},'summaryRows':len(rows),'replicas':summ,'coordinateSets':[],'methods':'Archived OpenMM checkpoint format v3: reconstruct mixed precision position (posq + correction), undo periodic cell offsets, inverse GPU atom permutation; no integrator state updated. Å coordinates rigidly fit to exact solvated starting PDB on stable core Cα residues 4–220 excluding 57–66, 127–134, 180–195. Coordinates only at recovered checkpoint timestamps; no interpolated physical dynamics. Directional correlation and contact occupancy are descriptive over sparse saved checkpoints, not kinetic rates or convergence.'}
for key,(redox,genotype) in KEYS.items():
 folder=D/key;top=folder/'solvated.pdb';files=sorted(folder.glob('checkpoint_*.chk'),key=lambda p:int(p.stem[11:]));
 if not top.exists() or len(files)<2:continue
 aa,base=topology(top);prot=[i for i,a in enumerate(aa) if a['chain'] in 'AB' and a['element'] not in ('H','D')];fad=[i for i,a in enumerate(aa) if a['res']=='FAD' and a['element'] not in ('H','D')];print(key,len(aa),len(prot),len(fad),len(files),flush=True);assert len(fad)==106,(key,len(fad));
 # Mature protein source 0-based MET 0; verify P187 identity and sequence endpoints before mapping +1.
 assert all(any(a['chain']==c and a['resn']==0 and a['res']=='MET' for a in aa) for c in 'AB')
 for c in 'AB':
  found=[a for a in aa if a['chain']==c and a['resn']==186 and a['name']=='CA'];assert len(found)==1 and found[0]['res']==('PRO' if 'WT' in key else 'SER'),found
 ca=[i for i in prot if aa[i]['name']=='CA'];core=[i for i in ca if 4<=aa[i]['resn']+1<=220 and not(57<=aa[i]['resn']+1<=66 or 127<=aa[i]['resn']+1<=134 or 180<=aa[i]['resn']+1<=195)];assert len(core)>340
 pidx={i:k for k,i in enumerate(prot+fad)};atoms=[{'name':aa[i]['name'],'element':aa[i]['element'],'chain':aa[i]['chain'],'resn':aa[i]['resn']+1 if i in set(prot) else aa[i]['resn'],'res':aa[i]['res'],'isFad':i in set(fad)} for i in prot+fad]
 coords=[];frame_meta=[]
 caidx=np.array([pidx[i] for i in ca]);CAref=base[ca];rmap={(aa[i]['chain'],aa[i]['resn']+1):j for j,i in enumerate(ca)};cabase=np.array([aa[i]['chain'] for i in ca]);pairs=[(j,j+1) for j,i in enumerate(ca[:-1]) if aa[i]['chain']==aa[ca[j+1]]['chain'] and aa[ca[j+1]]['resn']==aa[i]['resn']+1]
 for file in files:
  x,m=parse_checkpoint(file);assert len(x)==len(aa),(key,len(x),len(aa));R,T=fit(base[core],x[core]);x=x@R+T
  coreRms=np.sqrt(np.mean(np.sum((x[core]-base[core])**2,axis=1)));d=[float(np.linalg.norm(x[ca[i]]-x[ca[j]])) for i,j in pairs];assert coreRms<4 and min(d)>2.5 and max(d)<4.6,(key,coreRms,min(d),max(d));m['driveFile']='https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'+PROV[key][file.name]['id']+'/view';m['coreFitRMSD_A']=round(float(coreRms),4);m['consecutiveCA_A']=[round(min(d),4),round(max(d),4)];coords.append(x[prot+fad]);frame_meta.append(m)
 X=np.stack(coords);C=X[:,caidx,:];delta=C-C.mean(axis=0);rmsf=np.sqrt(np.mean(np.sum(delta**2,axis=2),axis=0));
 # Directional region correlation: dot products of mean-subtracted *regional average vectors* over saved frames. Distinct from source scalar magnitudes.
 reg=[];reglabels=[]
 for c in 'AB':
  for label,(lo,hi) in regions.items():
   ids=[j for j,i in enumerate(ca) if aa[i]['chain']==c and lo<=aa[i]['resn']+1<=hi];assert len(ids)>0;reg.append(delta[:,ids,:].mean(1).ravel());reglabels.append(c+' '+label)
 A=np.array(reg);norm=np.linalg.norm(A,axis=1);DCC=np.divide(A@A.T,norm[:,None]*norm[None,:],out=np.zeros((len(A),len(A))),where=(norm[:,None]*norm[None,:])>1e-14)
 # Exact per-frame interprotomer Cα contacts under 8 Å; occupancy per actual residue pair = observed frame fraction.
 ai=np.where(cabase=='A')[0];bi=np.where(cabase=='B')[0];B=np.stack([sd.cdist(x[ai],x[bi]) for x in C]);occ=(B<8).mean(0);contactPairs=[{'a':aa[ca[ai[i]]]['resn']+1,'b':aa[ca[bi[j]]]['resn']+1,'fraction':round(float(occ[i,j]),4),'meanDistance_A':round(float(B[:,i,j].mean()),3)} for i,j in zip(*np.where(occ>0))];
 # FAD protein contact occupancy: residue any heavy atom <4.5 Å to each FAD cofactor.
 pr=np.array(prot+fad);fads=list(dict.fromkeys(a['chain'] for a in atoms if a['isFad']));groups=collections.defaultdict(list)
 for i,a in enumerate(atoms):
  if not a['isFad']:groups[(a['chain'],a['resn'],a['res'])].append(i)
 fadStats=[]
 for fc in fads:
  fj=np.array([i for i,a in enumerate(atoms) if a['isFad'] and a['chain']==fc]);fad_positions=X[:,fj,:];n5=next(i for i in fj if atoms[i]['name']=='N5');
  # FAD RMSD to same aligned starting cofactor, never claim biochemical residence time.
  cofactorRms=np.sqrt(np.mean(np.sum((X[:,fj,:]-base[np.array([pr[i] for i in fj])][None,:,:])**2,axis=-1),axis=1));contacts=[]
  distM=np.stack([sd.cdist(x[:len(prot)],x[fj]).min(1) for x in X]);
  for (c,n,res),ids in groups.items():
   ds=distM[:,ids].min(1);q=float((ds<4.5).mean());
   if q>0:contacts.append({'chain':c,'resn':n,'res':res,'occupancy':round(q,4),'min_A':round(float(ds.min()),3),'distances_A':np.round(ds,3).tolist()})
  fadStats.append({'cofactor':fc,'rmsd_A':np.round(cofactorRms,3).tolist(),'n5_A':np.round(X[:,n5,:],3).tolist(),'contacts':sorted(contacts,key=lambda x:-x['occupancy'])})
 # Serialize full heavy protein/FAD positions in Float32 little-endian, Å; no water or ions.
 name='trajectory-'+key+'.f32';data=np.asarray(X,dtype='<f4');data.tofile(OUT/name)
 group={'key':key,'redox':redox,'genotype':genotype,'seed':12217,'nAtoms':len(atoms),'nCA':len(ca),'nFrames':len(X),'atoms':atoms,'caIndices':caidx.tolist(),'caBonds':pairs,'topologyDriveFile':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'+PROV[key][top.name]['id']+'/view','sourceTopologySHA256':sha(top),'sourceTopology':'solvated.pdb','frames':frame_meta,'coordinates':name,'rmsf_A':np.round(rmsf,4).tolist(),'directionalRegionLabels':reglabels,'directionalRegionCorrelation':np.round(DCC,5).tolist(),'interprotomerContactPairs':contactPairs,'interprotomerContactsPerFrame':(B<8).sum((1,2)).astype(int).tolist(),'interprotomerMedianContactFraction':float(np.median(occ[occ>0])),'fadStats':fadStats,'sourceGroup':str(folder.relative_to(ROOT)),'sourceRawCoordinates':True}
 meta['coordinateSets'].append(group)
 print(key,'actual recovered',len(X),'core fits',[f['coreFitRMSD_A'] for f in frame_meta],'RMSF',stats(rmsf),'contact pairs',len(contactPairs),flush=True)
(OUT/'trajectory.json').write_text(json.dumps(meta,allow_nan=False,separators=(',',':')))
print('done',len(meta['coordinateSets']),sum(x['nFrames'] for x in meta['coordinateSets']),flush=True)
