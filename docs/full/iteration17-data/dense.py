import json,csv,time,hashlib,math
import numpy as np
from pathlib import Path
from rdkit import Chem,rdBase
from rdkit.Chem import AllChem
root=Path(__file__).resolve().parent
src=json.loads((root/'source.json').read_text(encoding='utf-8-sig'))
j=json.loads((root/'ligand_screen.json').read_text())
ids=['M1_45','M1_4_alkyl_F','M1_4_alkyl_Cl','M1_5_ether_F','M1_4_ether_Cl','M1_6_alkyl_F','M1_5_N_glycol_methyl','M1_6_alkyl_H']
p=Chem.MolFromSmiles(next(x['smiles'] for x in j['rows'] if x['id']=='M1_45'))
query=Chem.MolFromSmarts('O=C(COc1cccc(-c2ccccc2C(=O)N)c1)N')
map0=p.GetSubstructMatch(query)
refs=[np.array(x['xyz'])[list(map0)] for x in src['poses']]
def rmsd(A,B):
 A=A-A.mean(0);B=B-B.mean(0);U,S,V=np.linalg.svd(A.T@B)
 return float(np.sqrt(np.mean(np.sum((A@U@np.diag([1,1,np.sign(np.linalg.det(U@V))])@V-B)**2,axis=1))))
rows=[];sdf=Chem.SDWriter(str(root/'dense_optimized_conformers.sdf'))
for id in ids:
 r=next(x for x in j['rows'] if x['id']==id)
 m=Chem.MolFromSmiles(r['smiles']);mH=Chem.AddHs(m);smap=m.GetSubstructMatch(query)
 records=[];copies=[]
 for seed in [170011,170012,170013]:
  prm=AllChem.ETKDGv3();prm.randomSeed=seed;prm.numThreads=1;prm.pruneRmsThresh=0.3;prm.maxIterations=100
  if hasattr(prm,'timeout'):prm.timeout=4
  cids=AllChem.EmbedMultipleConfs(mH,numConfs=12,params=prm)
  opts=AllChem.MMFFOptimizeMoleculeConfs(mH,numThreads=1,maxIters=500,mmffVariant='MMFF94s')
  for cid,(status,E) in zip(cids,opts):
   if not math.isfinite(E):continue
   A=mH.GetConformer(cid).GetPositions()[list(smap)]
   rr=[rmsd(A,B) for B in refs]
   rec={'id':id,'seed':seed,'cid':int(cid),'converged':status==0,'energy_kcal':float(E),'core_rmsd_holo_A':rr[0],'core_rmsd_apo12217_A':rr[1],'core_rmsd_apo84743_A':rr[2],'worst_core_rmsd_A':max(rr)}
   records.append(rec)
   cp=Chem.Mol(mH);cf=Chem.Conformer(mH.GetConformer(cid));cp.RemoveAllConformers();cp.AddConformer(cf,assignId=True);copies.append(cp)
  mH.RemoveAllConformers()
 good=[r for r in records if r['converged']]
 emin=min(r['energy_kcal'] for r in good) if good else float('nan')
 for r,cp in zip(records,copies):
  r['relative_kcal']=r['energy_kcal']-emin
  cp.SetProp('_Name',f'{id}_{r["seed"]}_{r["cid"]}')
  for k,v in r.items():cp.SetProp(k,str(v))
  sdf.write(cp)
 rows.extend(records)
 print(id,len(records),len(good),min((r['worst_core_rmsd_A'] for r in good if r['relative_kcal']<=3),default=None),flush=True)
sdf.close()
out={'scope':'New independent ETKDGv3 batches 3×12 requested; MMFF94s optimizations; each reference individually aligned on identical 20-atom common core. Worst of all 3 is per-conformer, each seed classified against same global sampled converged minimum; not equilibrium or docking. SDF preserves all finite optimized conformers including convergence failures.','ids':ids,'seed_batches':[170011,170012,170013],'rows':rows,'rdkit_version':rdBase.rdkitVersion}
(root/'dense_screen.json').write_text(json.dumps(out,indent=2))
with (root/'dense_screen.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

