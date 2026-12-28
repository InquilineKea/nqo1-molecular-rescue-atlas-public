"""Exact local hydration shells from the second-seed OpenMM mixed precision checkpoint archive.
The same core fit and topology identity gate used by dynamic-native recovery is reused.
Nearest periodic image around the closest FAD heavy atom, not a water residence time.
"""
from pathlib import Path
import ast,struct,json,hashlib
import numpy as np
from scipy.spatial import cKDTree
R=Path('../..')/'native-recovery17';D=Path('dist/data')
T=ast.parse(Path('trajectory_recover.py').read_text())
exec(compile(ast.Module(body=[n for n in T.body if isinstance(n,ast.FunctionDef) and n.name in {'parse_checkpoint','topology','fit','sha'}],type_ignores=[]),'trajectory_recover_functions','exec'))
M=json.loads((D/'native-recovery-coordinate-sets.json').read_text())
out={'schema':1,'method':'Actual recovered second-seed positions, aligned to the exact original core. Water molecule included when oxygen is within 6 Å minimum-image distance of either FAD heavy atom; all three water atoms retained, imaged together around that oxygen. Protein hydration count uses oxygen within 3.5 Å of protein heavy atoms. Ions within 6 Å of protein or FAD retained. Snapshot membership only, not residence, binding, or solvent dynamics between samples.','groups':[]}
for g in M['coordinateSets']:
 top=R/'systems'/g['redox']/g['genotype']/'solvated.pdb'
 aa,base=topology(top);assert sha(top)==g['sourceTopologySHA256']
 prot=np.array([i for i,a in enumerate(aa) if a['chain'] in 'AB' and a['element'] not in ('H','D')])
 fad=np.array([i for i,a in enumerate(aa) if a['res']=='FAD' and a['element'] not in ('H','D')])
 core=np.array([i for i in prot if aa[i]['name']=='CA' and 4<=aa[i]['resn']+1<=220 and not(57<=aa[i]['resn']+1<=66 or 127<=aa[i]['resn']+1<=134 or 180<=aa[i]['resn']+1<=195)])
 waters=np.array([i for i,a in enumerate(aa) if a['res']=='HOH' and a['element']=='O'])
 assert all(aa[i+1]['res']==aa[i+2]['res']=='HOH' and aa[i+1]['element']==aa[i+2]['element']=='H' for i in waters)
 ions=np.array([i for i,a in enumerate(aa) if a['res'] in ('NA','CL')])
 files=sorted((R/'replicas'/g['redox']/g['genotype']/'84743').glob('checkpoint_*.chk'),key=lambda p:int(p.stem[11:]))
 expected=np.fromfile(D/g['coordinates'],dtype='<f4').reshape(g['nFrames'],g['nAtoms'],3)
 output={'key':g['key'],'seed':84743,'nWater':len(waters),'nIons':len(ions),'frames':[]}
 for t,p in enumerate(files):
  x,m=parse_checkpoint(p);assert len(x)==len(aa) and m['sha256']==g['frames'][t]['sha256']
  box=10*np.array(m['box_nm']);assert np.max(abs(box-np.diag(np.diag(box))))<1e-7
  L=np.diag(box)
  rot,tr=fit(base[core],x[core]);assert np.max(abs((x[np.r_[prot,fad]]@rot+tr)-expected[t]))<1e-4
  tree=cKDTree(np.mod(x[fad],L),boxsize=L);fo,nearest=tree.query(np.mod(x[waters],L))
  protree=cKDTree(np.mod(x[np.r_[prot,fad]],L),boxsize=L);ps,pnear=protree.query(np.mod(x[waters],L))
  def near(p,ref):
   delta=p-ref;return ref+delta-np.round(delta/L)*L
  ids=np.flatnonzero(fo<=6);entries=[]
  for j in ids:
   idx=waters[j];ref=x[fad[nearest[j]]];wO=near(x[idx],ref)
   wH=near(x[idx+1:idx+3],x[idx])+wO-x[idx]
   xyz=np.vstack([wO,wH])@rot+tr
   dist=np.min(np.linalg.norm(xyz[0]-(x[fad]@rot+tr),axis=1))
   assert abs(dist-fo[j])<1e-5 and min(np.linalg.norm(xyz[1:]-xyz[0],axis=1))>.8 and max(np.linalg.norm(xyz[1:]-xyz[0],axis=1))<1.2
   entries.append([int(idx),round(float(fo[j]),3),xyz.round(4).tolist()])
  ionD,ionNear=protree.query(np.mod(x[ions],L));ionEntries=[]
  for j in np.flatnonzero(ionD<=6):
   idx=ions[j];ref=x[np.r_[prot,fad][ionNear[j]]];pos=near(x[idx],ref)@rot+tr;ionEntries.append([int(idx),aa[idx]['res'],round(float(ionD[j]),3),pos.round(4).tolist()])
  output['frames'].append({'time_ps':m['time_ps'],'sha256':m['sha256'],'driveFile':g['frames'][t]['driveFile'],'hydrogenatedWaters':entries,'proteinShellWaterCount':int(np.sum(ps<=3.5)),'ionShell':ionEntries})
 out['groups'].append(output)
 print(g['key'],len(waters),[(len(f['hydrogenatedWaters']),f['proteinShellWaterCount'],len(f['ionShell'])) for f in output['frames']])
(D/'native-solvent17.json').write_text(json.dumps(out,separators=(',',':')))
