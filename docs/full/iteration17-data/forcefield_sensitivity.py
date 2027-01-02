import json,csv,time,math
from pathlib import Path
import numpy as np
from rdkit import Chem,rdBase
from rdkit.Chem import AllChem
root=Path(__file__).resolve().parent
src=json.loads((root/'source.json').read_text(encoding='utf-8-sig'))
j=json.loads((root/'ligand_screen.json').read_text())
ids=['M1_45','M1_4_alkyl_F','M1_4_alkyl_Cl','M1_5_N_glycol_methyl']
p=Chem.MolFromSmiles(next(x['smiles'] for x in j['rows'] if x['id']=='M1_45'))
query=Chem.MolFromSmarts('O=C(COc1cccc(-c2ccccc2C(=O)N)c1)N')
refs=[np.array(x['xyz'])[list(p.GetSubstructMatch(query))] for x in src['poses']]
def rmsd(A,B):
 A=A-A.mean(0);B=B-B.mean(0);U,S,V=np.linalg.svd(A.T@B)
 return float(np.sqrt(np.mean(np.sum((A@U@np.diag([1,1,np.sign(np.linalg.det(U@V))])@V-B)**2,axis=1))))
rows=[];start=time.monotonic()
for id in ids:
 r=next(x for x in j['rows'] if x['id']==id)
 m=Chem.MolFromSmiles(r['smiles']);mH=Chem.AddHs(m);smap=m.GetSubstructMatch(query)
 for seed in [170021,170022,170023,170024]:
  prm=AllChem.ETKDGv3();prm.randomSeed=seed;prm.numThreads=1;prm.pruneRmsThresh=.3;prm.maxIterations=100
  if hasattr(prm,'timeout'):prm.timeout=4
  cids=AllChem.EmbedMultipleConfs(mH,numConfs=12,params=prm)
  for model in ['MMFF94s','MMFF94']:
   cp=Chem.Mol(mH)
   opts=AllChem.MMFFOptimizeMoleculeConfs(cp,numThreads=1,maxIters=500,mmffVariant=model)
   for cid,(status,E) in zip(cids,opts):
    if not math.isfinite(E):continue
    A=cp.GetConformer(cid).GetPositions()[list(smap)]
    rr=[rmsd(A,B) for B in refs]
    rows.append({'id':id,'seed':seed,'cid':int(cid),'model':model,'converged':status==0,'energy_kcal':float(E),'worst_core_rmsd_A':max(rr),'holo_A':rr[0],'apo1_A':rr[1],'apo2_A':rr[2]})
  mH.RemoveAllConformers()
  print(id,seed,len(cids),flush=True)
for id in ids:
 for model in ['MMFF94s','MMFF94']:
  sel=[r for r in rows if r['id']==id and r['model']==model];good=[r for r in sel if r['converged']];emin=min(r['energy_kcal'] for r in good)
  for r in sel:r['relative_kcal']=r['energy_kcal']-emin
out={'scope':'Paired same initial ETKDGv3 conformers under related MMFF94s and MMFF94 variants; four new seed batches, 12 requested each; separate within-model sampled energy minima. Not independent ab initio validation or docking.','rows':rows,'rdkit_version':rdBase.rdkitVersion,'seconds':time.monotonic()-start}
(root/'forcefield_sensitivity.json').write_text(json.dumps(out,indent=2))
with (root/'forcefield_sensitivity.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for id in ids:
 for model in ['MMFF94s','MMFF94']:
  s=[r for r in rows if r['id']==id and r['model']==model and r['converged'] and r['relative_kcal']<=3]
  print(id,model,len(s),round(min(r['worst_core_rmsd_A'] for r in s),3),len(set(r['seed'] for r in s if r['worst_core_rmsd_A']<=1)),len(set(r['seed'] for r in s if r['worst_core_rmsd_A']<=1.25)))

