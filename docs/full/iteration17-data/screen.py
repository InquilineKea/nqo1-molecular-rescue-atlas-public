import json,csv,itertools,math,time,hashlib,os
from pathlib import Path
import numpy as np
from rdkit import Chem,rdBase,DataStructs
from rdkit.Chem import AllChem,Descriptors,rdMolDescriptors,Crippen,FilterCatalog,rdFingerprintGenerator,rdMolAlign
from rdkit.Chem.Scaffolds import MurckoScaffold
root=Path(__file__).resolve().parent
data=json.loads((root/'source.json').read_text(encoding='utf-8-sig'))
fpgen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
p=FilterCatalog.FilterCatalogParams()
for group in [FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS,FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK]:
 p.AddCatalog(group)
cat=FilterCatalog.FilterCatalog(p)
parent_smi=next(a['smiles'] for a in data['archive'] if a['id']=='M1_45')
parent=Chem.MolFromSmiles(parent_smi)
ref_atoms=data['poses'][0]['el']
assert [a.GetSymbol() for a in parent.GetAtoms()]==ref_atoms
assert {tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in parent.GetBonds()}=={tuple(sorted(b)) for b in data['poses'][0]['bonds']}
query=Chem.MolFromSmarts('O=C(COc1cccc(-c2ccccc2C(=O)N)c1)N')
ref_map=parent.GetSubstructMatch(query)
assert len(ref_map)==query.GetNumAtoms()
refs=[(d['label'],np.array(d['xyz'])[list(ref_map)]) for d in data['poses']]
# common-core-only rigid body alignment; not a restrained minimization or bound strain
def rmsd(A,B):
 A=A-A.mean(0);B=B-B.mean(0)
 U,S,V=np.linalg.svd(A.T@B)
 R=U@np.diag([1,1,np.sign(np.linalg.det(U@V))])@V
 return float(np.sqrt(np.mean(np.sum((A@R-B)**2,axis=1))))
def ringmax(m):
 return max(map(len,m.GetRingInfo().AtomRings()),default=0)
raw=[dict(x,origin='archive') for x in data['archive']]
for n,variant,hal in itertools.product([4,5,6],['alkyl','ether','gemdimethyl'],['H','F','Cl']):
 linker='C'*n
 if variant=='ether':i=n//2;linker=linker[:i]+'O'+linker[i+1:]
 if variant=='gemdimethyl':i=n//2;linker=linker[:i]+'C(C)(C)'+linker[i+1:]
 aryl='c2cc'+({'H':'','F':'(F)','Cl':'(Cl)'}[hal])+'ccc2'
 raw.append({'id':f'M1_{n}_{variant}_{hal}','smiles':f'O=C1COc2cccc(c2)-{aryl}C(=O)N{linker}N1','origin':'new_design','campaign':'17','axis':'linker length / polarity / steric / halogen'})
for n,site in itertools.product([4,5,6],['N_chain','N_glycol']):
 first='N(C)' if site=='N_chain' else 'N'
 second='N1C' if site=='N_glycol' else 'N1'
 raw.append({'id':f'M1_{n}_{site}_methyl','smiles':f'O=C1COc2cccc(c2)-c2cc(F)ccc2C(=O){first}'+('C'*n)+second,'origin':'new_design','campaign':'17','axis':'amide donor removal'})
raw += [{'id':'RA11_M_01_inverted','smiles':'CO[C@H]1CCn2c(cnc2-c2cccnc2)C1','origin':'stereo_control','campaign':'17','axis':'stereochemistry'}]
seen={};rows=[];confs=[];duplicates=[];invalid=[];allmol=[]
for r in raw:
 m=Chem.MolFromSmiles(r['smiles'])
 if m is None:invalid.append(r);continue
 can=Chem.MolToSmiles(m,isomericSmiles=True)
 if can in seen: duplicates.append({'id':r['id'],'matches':seen[can]});continue
 seen[can]=r['id'];allmol.append((r,m,can))
arch=[(r['id'],fpgen.GetFingerprint(m)) for r,m,c in allmol if r['origin']=='archive']
for k,(r,m,can) in enumerate(allmol):
 t=time.monotonic()
 row=dict(r,canonical=can,inchikey=Chem.MolToInchiKey(m),mw=Descriptors.MolWt(m),clogp=Crippen.MolLogP(m),tpsa=rdMolDescriptors.CalcTPSA(m),hba=rdMolDescriptors.CalcNumHBA(m),hbd=rdMolDescriptors.CalcNumHBD(m),charge=Chem.GetFormalCharge(m),max_ring=ringmax(m),scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=m),unknown_stereo=sum(1 for _,x in Chem.FindMolChiralCenters(m,includeUnassigned=True) if x=='?'),filter_alerts=';'.join(x.GetDescription() for x in cat.GetMatches(m)))
 fp=fpgen.GetFingerprint(m)
 candidates=[(DataStructs.TanimotoSimilarity(fp,z),nid) for nid,z in arch if nid!=r['id']]
 row['similarity_archive'],row['nearest_archive']=max(candidates)
 row['descriptor_gate']=bool(150<=row['mw']<=500 and -1<=row['clogp']<=5 and row['tpsa']<=140 and row['hbd']<=5 and row['hba']<=10 and row['charge']==0 and row['unknown_stereo']==0 and not row['filter_alerts'])
 # Evaluate geometry for descriptor-filtered and archival controls; do not exclude alert records from table
 row['mmff_supported']=bool(AllChem.MMFFHasAllMoleculeParams(Chem.AddHs(m)))
 mH=Chem.AddHs(m)
 conformers=[]
 if row['mmff_supported']:
  for seed in [170001,170002]:
   prm=AllChem.ETKDGv3();prm.randomSeed=seed;prm.numThreads=1;prm.pruneRmsThresh=0.3;prm.maxIterations=50
   if hasattr(prm,'timeout'):prm.timeout=3
   ids=list(AllChem.EmbedMultipleConfs(mH,numConfs=4,params=prm))
   opts=AllChem.MMFFOptimizeMoleculeConfs(mH,numThreads=1,maxIters=350,mmffVariant='MMFF94s')
   smap=m.GetSubstructMatch(query)
   for cid,(flag,E) in zip(ids,opts):
    if not math.isfinite(E):continue
    arr=mH.GetConformer(cid).GetPositions()[:m.GetNumAtoms()]
    rec={'id':r['id'],'seed':seed,'conformer':int(cid),'converged':flag==0,'energy_kcal':float(E),'rmsd':{}}
    if smap:
     for label,ref in refs:rec['rmsd'][label]=rmsd(arr[list(smap)],ref)
    conformers.append(rec)
   mH.RemoveAllConformers()
 good=[x for x in conformers if x['converged']]
 row['embedded']=len(conformers);row['converged']=len(good);row['seed_count']=len({x['seed'] for x in good})
 row['energy_spread_kcal']=max(x['energy_kcal'] for x in good)-min(x['energy_kcal'] for x in good) if good else None
 if good:
  emin=min(x['energy_kcal'] for x in good)
  for x in conformers:x['relative_kcal']=x['energy_kcal']-emin
  low=[x for x in good if x['relative_kcal']<=3.0]
  row['low_energy_3kcal']=len(low)
  row['geometry_gate']=bool(row['descriptor_gate'] and row['seed_count']==2 and len(low)>=2)
  if good[0]['rmsd']:
   for name,ref in refs:
    slug=('holo' if 'holo' in name else ('apo12217' if '12217' in name else 'apo84743'))
    best=min(good,key=lambda x:x['rmsd'][name])
    row[slug+'_best_core_rmsd_A']=best['rmsd'][name]
    row[slug+'_best_core_delta_kcal']=best['relative_kcal']
    row[slug+'_lowE_core_rmsd_A']=min(x['rmsd'][name] for x in low)
 else:row['geometry_gate']=False
 row['runtime_s']=time.monotonic()-t
 rows.append(row);confs.extend(conformers)
 print(k+1,len(allmol),r['id'],row['converged'],row['runtime_s'],flush=True)
 (root/'progress.json').write_text(json.dumps({'rows':rows,'confs':confs},indent=1))
fields=list(dict.fromkeys(q for x in rows for q in x))
with (root/'ligand_screen.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
payload={'schema':'Iteration17 single-thread free-ligand screening; no docking','rdkit_version':rdBase.rdkitVersion,'archive_rows':len(data['archive']),'attempted':len(raw),'unique':len(rows),'duplicates':duplicates,'invalid':invalid,'source_sha256':hashlib.sha256((root/'source.json').read_bytes()).hexdigest(),'common_core_atoms':len(ref_map),'scope':'Two ETKDGv3 seed batches each at most 4 embedded conformers, MMFF94s up to 350 iterations, energies relative to same molecule sampled minimum only. Core RMSD after rigid fitting; no protein, strain vs crystal, solvent, macrocyclic population, permeability or rescue claim. Descriptor/PAINS/BRENK gate is triage only. No conformer convergence implies hold. Archived parent coordinates order and edges verified.','rows':rows,'confs':confs}
(root/'ligand_screen.json').write_text(json.dumps(payload,indent=2))
print('DONE',len(rows),'rows',len(confs),'conformers',flush=True)

