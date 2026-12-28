#!/usr/bin/env python3
"""Sequential, checksum-gated streaming analysis of original Move37 replica ZIPs.
One ZIP at a time; no extraction of bulk checkpoint files. NPZ data loaded with allow_pickle=False.
Every production NPZ is cross-checked with its same-step original OpenMM checkpoint.
"""
from pathlib import Path
import argparse,ast,struct,io,json,hashlib,zipfile,re,csv
import numpy as np
ROOT=Path(__file__).resolve().parent
ATLAS=ROOT if (ROOT/'dist/data/native-recovery.json').exists() else ROOT/'atlas-v17/nqo1-atlas'
D=ATLAS/'dist/data/full-replicas';D.mkdir(parents=True,exist_ok=True)
T=ast.parse((ATLAS/'trajectory_recover.py').read_text())
exec(compile(ast.Module(body=[n for n in T.body if isinstance(n,ast.FunctionDef) and n.name in {'parse_checkpoint','topology','fit','sha'}],type_ignores=[]),'validated_decoder','exec'))
class BytesFile:
 def __init__(self,name,b):self.name=name;self.b=b
 def read_bytes(self):return self.b
def hashes(path):
 h=hashlib.sha256();m=hashlib.md5()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b);m.update(b)
 return h.hexdigest(),m.hexdigest()
def rms(x):return float(np.sqrt(np.mean(np.sum(x*x,axis=-1))))
def atomic_json(p,x):
 q=p.with_suffix(p.suffix+'.tmp');q.write_text(json.dumps(x,separators=(',',':'),allow_nan=False));q.replace(p)
def minimum_periodic(A,B,L):
 # One water oxygen per row, 106 FAD heavy atoms per column.
 result=[];nearest=[]
 for i in range(0,len(A),512):
  d=A[i:i+512,None,:]-B[None,:,:];d-=np.round(d/L)*L
  ds=(d*d).sum(-1);j=ds.argmin(axis=1);result.extend(np.sqrt(ds[np.arange(len(j)),j]));nearest.extend(j)
 return np.array(result),np.array(nearest)
def analyze():
 arg=argparse.ArgumentParser();arg.add_argument('--id',required=True);arg.add_argument('--zip',required=True);arg.add_argument('--topology',required=True);a=arg.parse_args()
 m=json.loads((ATLAS/'dist/data/native-recovery.json').read_text());archive=next(x for x in m['archives'] if x['id']==a.id)
 provider=next(x for x in json.loads((ROOT/'archive_checksums.json').read_text()) if x['id']==a.id)
 zpath=Path(a.zip);tp=Path(a.topology)
 assert zpath.stat().st_size==int(provider['size']),'ZIP size mismatch'
 zh,zm=hashes(zpath);assert zh==provider['sha256_checksum'] and zm==provider['md5_checksum'],'ZIP checksum mismatch'
 s=next(x for x in m['systems'] if x['redox']==archive['redox'] and x['genotype']==archive['genotype'])
 topo=next(f for f in s['files'] if f['name']=='solvated.pdb')
 assert hashes(tp)[0]==topo['sha256'],'Topology identity mismatch'
 atoms,base=topology(tp);assert len(atoms)==s['particles']
 prot=np.array([i for i,v in enumerate(atoms) if v['chain'] in 'AB' and v['element'] not in ('H','D')]);fad=np.array([i for i,v in enumerate(atoms) if v['res']=='FAD' and v['element'] not in ('H','D')]);assert len(fad)==106
 ca=np.array([i for i in prot if atoms[i]['name']=='CA']);core=np.array([i for i in ca if 4<=atoms[i]['resn']+1<=220 and not(57<=atoms[i]['resn']+1<=66 or 127<=atoms[i]['resn']+1<=134 or 180<=atoms[i]['resn']+1<=195)])
 assert len(core)>340
 for c in 'AB':
  r=[atoms[i]['res'] for i in ca if atoms[i]['chain']==c and atoms[i]['resn']==186];assert r==(['PRO'] if archive['genotype']=='WT_holo' else ['SER'])
 wat=np.array([i for i,v in enumerate(atoms) if v['res']=='HOH' and v['element']=='O']);assert all(atoms[i+1]['element']==atoms[i+2]['element']=='H' and atoms[i+1]['res']==atoms[i+2]['res']=='HOH' for i in wat)
 ions=np.array([i for i,v in enumerate(atoms) if v['res'] in ('NA','CL')])
 pset=set(prot);fm=set(fad);idx=np.r_[prot,fad];ao=[{**atoms[i],'resn':atoms[i]['resn']+1 if i in pset else atoms[i]['resn'],'isFad':i in fm} for i in idx]
 coords=[];ca_series=[];frames=[];hydration=[];obs=[]
 with zipfile.ZipFile(zpath) as z:
  names=z.namelist();assert len(set(names))==len(names),'Duplicate archive member'
  def member(pattern):return sorted([(int(re.fullmatch(pattern,Path(n).name).group(1)),n) for n in names if re.fullmatch(pattern,Path(n).name)],key=lambda q:q[0])
  npzs=member(r'frame_(\d+)\.npz');checks=dict(member(r'checkpoint_(\d+)\.chk'))
  assert len(npzs)==40 and [p[0] for p in npzs]==list(range(155000,350001,5000)),('unexpected production timeline',len(npzs))
  done=json.loads(z.read(next(n for n in names if Path(n).name=='DONE.json')));assert done['seed']==archive['seed'] and done['steps']==350000
  assert hashlib.sha256(z.read(next(n for n in names if Path(n).name=='portable_final_state.xml'))).hexdigest()==done['final_state_sha256']
  assert all(step in checks for step,_ in npzs)
  obs=list(csv.DictReader(z.read(next(n for n in names if Path(n).name=='observables.csv')).decode().splitlines()))
  for step,name in npzs:
   with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as f:x=np.asarray(f['xyz_nm'])*10;box=np.asarray(f['box_nm'])*10
   assert x.shape==(len(atoms),3) and box.shape==(3,3) and np.isfinite(x).all() and np.max(np.abs(box-np.diag(np.diag(box))))<1e-7
   chk,meta=parse_checkpoint(BytesFile(Path(checks[step]).name,z.read(checks[step])));assert meta['step']==step and len(chk)==len(atoms)
   L=np.diag(box);assert np.max(np.abs(box-10*np.array(meta['box_nm'])))<1e-4
   delta=x-chk;delta-=np.round(delta/L)*L
   error=float(np.max(np.abs(delta)));assert error<.002,('NPZ/checkpoint mismatch',step,error)
   # Use exact unwrapped original checkpoint positions, avoiding discontinuities from periodic wrapping.
   x=chk;rot,tr=fit(base[core],x[core]);y=x@rot+tr
   consecutive=[(i,j) for i,j in zip(ca[:-1],ca[1:]) if atoms[i]['chain']==atoms[j]['chain'] and atoms[j]['resn']==atoms[i]['resn']+1]
   ds=np.array([np.linalg.norm(y[i]-y[j]) for i,j in consecutive]);assert ds.min()>2.5 and ds.max()<4.6
   cr=rms(y[core]-base[core]);assert cr<4
   coords.append(y[idx]);ca_series.append(y[ca])
   dist,nr=minimum_periodic(x[wat],x[fad],L);water=[]
   for j in np.where(dist<=6)[0]:
    i=wat[j];q=x[fad[nr[j]]];d=x[i]-q;O=q+d-np.round(d/L)*L;h=x[i+1:i+3]-x[i];h-=np.round(h/L)*L;wxyz=np.vstack([O,O+h])@rot+tr
    assert np.min(np.linalg.norm(wxyz[1:]-wxyz[0],axis=1))>.8 and np.max(np.linalg.norm(wxyz[1:]-wxyz[0],axis=1))<1.2
    water.append([int(i),round(float(dist[j]),4),wxyz.round(4).tolist()])
   frames.append({'time_ps':step*.001,'step':step,'nativeComparisonMaxError_A':error,'coreRMSD_A':cr,'wholeCA_RMSD_A':rms(y[ca]-base[ca]),'box_nm':(box/10).tolist(),'sha256':meta['sha256'],'hydrationCount':len(water),'volume_nm3':float(np.linalg.det(box)/1000)})
   for reg,lo,hi in [('fadLoop',57,66),('entrance',127,134),('hinge',184,189),('CTD',225,274)]:
    k=[i for i in ca if lo<=atoms[i]['resn']+1<=hi];frames[-1][reg+'_RMSD_A']=rms(y[k]-base[k])
   hydration.append(water)
  extras=[n for n in names if n.lower().endswith(('.dcd','.xtc','.trr'))]
 X=np.array(coords,dtype='<f4');C=np.array(ca_series);F=C-C.mean(0);Q=F.transpose(1,0,2).reshape(len(ca),-1);norm=np.linalg.norm(Q,axis=1);den=norm[:,None]*norm[None,:];dcc=np.divide(Q@Q.T,den,out=np.zeros_like(den),where=den>1e-14)
 rmsf=np.sqrt(np.mean(np.sum(F*F,axis=-1),axis=0))
 key=archive['redox']+'_'+archive['genotype']+'_'+str(archive['seed']);print(key,'40 verified production frames; max NPZ/checkpoint disagreement',max(f['nativeComparisonMaxError_A'] for f in frames),flush=True)
 X.tofile(D/(key+'.f32'));np.round(dcc.clip(-1,1)*10000).astype('<i2').tofile(D/(key+'.i16'))
 summary={'key':key,'status':'complete archive verified','archive':archive,'archiveSha256':zh,'archiveMD5':zm,'topologySha256':topo['sha256'],'topologySource':topo['url'],'protocol':done,'archiveMemberCount':len(names),'checkpointCount':len(checks),'productionFrames':len(frames),'otherTrajectoryMembers':extras,'frames':frames,'atoms':ao,'nAtoms':len(ao),'coordinates':key+'.f32','dccFile':key+'.i16','residues':[f"{atoms[i]['chain']}:{atoms[i]['resn']+1}" for i in ca],'rmsf_A':rmsf.tolist(),'water':hydration,'observables':obs,'waterNote':'Actual oxygen within 6 Å minimum-image distance of either FAD; molecule imaged as a group, not trajectory residence.'}
 atomic_json(D/(key+'.json'),summary)
 idxpath=D/'index.json';q=json.loads(idxpath.read_text()) if idxpath.exists() else {'replicas':[]}
 q['replicas']=[r for r in q['replicas'] if r['key']!=key]+[{k:summary[k] for k in ('key','status','productionFrames','archiveSha256','checkpointCount','archive')}];atomic_json(idxpath,q)
 # CSV plot data for external visualization
 with (D/(key+'_metrics.csv')).open('w',newline='') as f:
  fields=['time_ps','step','coreRMSD_A','wholeCA_RMSD_A','fadLoop_RMSD_A','entrance_RMSD_A','hinge_RMSD_A','CTD_RMSD_A','hydrationCount','volume_nm3','nativeComparisonMaxError_A'];w=csv.DictWriter(f,fields);w.writeheader();w.writerows({k:r[k] for k in fields} for r in frames)
if __name__=='__main__': analyze()
