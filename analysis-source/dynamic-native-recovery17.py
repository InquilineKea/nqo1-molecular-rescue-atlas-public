"""Decode exact second-seed archived OpenMM checkpoints via the previously validated parser."""
from pathlib import Path
import ast,struct,json,hashlib
import numpy as np
R=Path('../..')/'native-recovery17'; P=Path('dist/data')
T=ast.parse(Path('trajectory_recover.py').read_text())
exec(compile(ast.Module(body=[n for n in T.body if isinstance(n,ast.FunctionDef) and n.name in {'parse_checkpoint','topology','fit','sha'}],type_ignores=[]),'trajectory_recover_functions','exec'))
logs={str(Path(r['path']).resolve()):r for l in (R/'download-log.jsonl').read_text().splitlines() if (r:=json.loads(l)).get('status')=='retrieved'}
manifest={'coordinateSets':[]}
for redox,geno,key in [('oxidized','WT_holo','oxWT2'),('oxidized','P187S_5EA2_holo','oxP2'),('reduced','WT_holo','redWT2'),('reduced','P187S_5EA2_holo','redP2')]:
 top=R/'systems'/redox/geno/'solvated.pdb'; rep=R/'replicas'/redox/geno/'84743'; files=sorted(rep.glob('checkpoint_*.chk'),key=lambda p:int(p.stem[11:]))
 assert len(files)==6,(key,len(files))
 aa,base=topology(top)
 prot=[i for i,a in enumerate(aa) if a['chain'] in 'AB' and a['element'] not in ('H','D')]
 fad=[i for i,a in enumerate(aa) if a['res']=='FAD' and a['element'] not in ('H','D')]
 assert len(fad)==106
 assert all(any(a['chain']==c and a['resn']==0 and a['res']=='MET' for a in aa) for c in 'AB')
 for c in 'AB':
  found=[a for a in aa if a['chain']==c and a['resn']==186 and a['name']=='CA'];assert len(found)==1 and found[0]['res']==('PRO' if 'WT' in key else 'SER'),found
 ca=[i for i in prot if aa[i]['name']=='CA'];core=[i for i in ca if 4<=aa[i]['resn']+1<=220 and not(57<=aa[i]['resn']+1<=66 or 127<=aa[i]['resn']+1<=134 or 180<=aa[i]['resn']+1<=195)]
 assert len(core)>340
 protset=set(prot);fadset=set(fad)
 atoms=[{'name':aa[i]['name'],'element':aa[i]['element'],'chain':aa[i]['chain'],'resn':aa[i]['resn']+1 if i in protset else aa[i]['resn'],'res':aa[i]['res'],'isFad':i in fadset} for i in prot+fad]
 coords=[];frames=[]
 pairs=[(i,j) for i,j in zip(ca,ca[1:]) if aa[i]['chain']==aa[j]['chain'] and aa[j]['resn']==aa[i]['resn']+1]
 for f in files:
  x,m=parse_checkpoint(f);assert len(x)==len(aa),(key,len(x),len(aa))
  rec=logs[str(f.resolve())];assert m['sha256']==rec['sha256']
  Rot,Tr=fit(base[core],x[core]);x=x@Rot+Tr
  rms=np.sqrt(np.mean(np.sum((x[core]-base[core])**2,axis=1)))
  d=np.linalg.norm(x[[i for i,j in pairs]]-x[[j for i,j in pairs]],axis=1)
  assert rms<4 and min(d)>2.5 and max(d)<4.6,(key,rms,min(d),max(d))
  m['driveFile']=rec['f']['url'];m['coreFitRMSD_A']=round(float(rms),4);m['consecutiveCA_A']=[float(min(d)),float(max(d))]
  coords.append(x[prot+fad]);frames.append(m)
 X=np.stack(coords);filename='dynamic-native-'+key+'.f32';X.astype('<f4').tofile(P/filename)
 topology_hash=sha(top);assert topology_hash==logs[str(top.resolve())]['sha256']
 manifest['coordinateSets'].append({'key':key,'redox':redox,'genotype':geno,'seed':84743,'name':geno.replace('_5EA2','').replace('_holo','')+' · '+redox,'nAtoms':len(atoms),'nFrames':len(frames),'atoms':atoms,'frames':frames,'coordinates':filename,'sourceTopologySHA256':topology_hash,'topologyDriveFile':logs[str(top.resolve())]['f']['url']})
 print(key,X.shape,[m['time_ps'] for m in frames],topology_hash,[m['coreFitRMSD_A'] for m in frames])
(P/'native-recovery-coordinate-sets.json').write_text(json.dumps(manifest,separators=(',',':')))
