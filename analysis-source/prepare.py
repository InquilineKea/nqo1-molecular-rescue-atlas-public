from pathlib import Path
import csv,json,math,collections,hashlib,re
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem,Descriptors,rdMolDescriptors,Draw
src=Path('source-data');out=Path('dist/data');assets=Path('dist/assets'); assets.mkdir(exist_ok=True)
def loadcsv(name):return list(csv.DictReader((src/name).open(encoding='utf-8-sig',newline='')))
def write(name,d): (out/name).write_text(json.dumps(d,separators=(',',':'),allow_nan=False))
def num(s):
 try:
  n=float(s);return n if math.isfinite(n) else None
 except: return None
def molecule(m):
 c=m.GetConformer()
 return {'atoms':[[round(c.GetAtomPosition(i).x,3),round(c.GetAtomPosition(i).y,3),round(c.GetAtomPosition(i).z,3),a.GetSymbol()] for i,a in enumerate(m.GetAtoms())], 'bonds':[[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),b.GetBondTypeAsDouble()] for b in m.GetBonds()]}
def read_pdb(path,chains,offset,het=True):
 atoms=[];hets=collections.defaultdict(list);seen=set()
 for l in path.read_text(errors='replace').splitlines():
  rec=l[:6].strip()
  if rec not in ('ATOM','HETATM') or len(l)<78 or l[21] not in chains or l[16] not in ' A':continue
  el=l[76:78].strip()
  if el=='H' or el=='D':continue
  rn=l[17:20].strip();ch=l[21];n=int(l[22:26])+offset;an=l[12:16].strip()
  xyz=[float(l[a:b]) for a,b in [(30,38),(38,46),(46,54)]]
  if rec=='ATOM':
   k=(ch,n,an,l[26])
   if k in seen:continue
   seen.add(k);atoms.append([*xyz,el,ch,n,rn,an])
  elif het and rn in ('FAD','DTC','CBD'):
   hets[(ch,n,rn)].append([*xyz,el])
 ad=[]
 rad={'C':.76,'N':.71,'O':.66,'P':1.07,'S':1.05,'CL':1.02,'BR':1.2}
 for (ch,n,rn),v in hets.items():
  bonds=[]
  for i,a in enumerate(v):
   for j,b in enumerate(v[:i]):
    d=math.dist(a[:3],b[:3]);r=rad.get(a[3].upper(),.76)+rad.get(b[3].upper(),.76)
    if .65<d<r+.35:bonds.append([i,j,1])
  ad.append({'name':rn,'chain':ch,'atoms':v,'bonds':bonds,'bondNote':'Distance-based connectivity for display; not bond order.'})
 return {'atoms':atoms,'ligands':ad,'chains':chains,'offset':offset}
configs=[
 ('archive','Archive P187S · FAD-deletion coordinates',src/'archive_receptor.pdb',['A','B'],0,'Recovered Iteration 10 P187S dimer from archived NQO1 research data. FAD recovered independently and redisplayed; coordinate-deletion control, not equilibrated apo.'),
 ('4CF6','P187S crystal · Cibacron blue',out/'4CF6.pdb',['A','B'],0,'Experimental X-ray structure 2.7 Å; 4CF6.'),
 ('4CET','P187S crystal · dicoumarol (one ASU chain)',out/'4CET.pdb',['A'],0,'Experimental X-ray 2.2 Å; incomplete CTD in this crystallographic model. One deposited asymmetric-unit chain shown, not biological dimer.'),
 ('2F1O','WT crystal · dicoumarol',out/'2F1O.pdb',['A','C'],1,'Experimental WT structure; selected biological dimer A/C; source numbering +1 mapped to canonical residues.'),
 ('5EA2','WT holo · FAD',out/'5EA2.pdb',['A','C'],1,'Experimental holo WT; selected biological dimer A/C; source numbering +1 mapped to canonical residues.'),
 ('5FUQ','H80R suppressor crystal',out/'5FUQ.pdb',['A','B'],0,'Experimental H80R bound to dicoumarol; not P187S double suppressor.')]
structures={}
for id,title,path,chain,off,note in configs:
 d=read_pdb(path,chain,off);d.update({'id':id,'title':title,'note':note,'source':f'https://www.rcsb.org/structure/{id}' if id!='archive' else 'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'})
 if id=='archive':
  for k in [1,2]:
   mol=next(m for m in Chem.SDMolSupplier(str(src/f'FAD_Site{k}.sdf'),removeHs=True) if m)
   d['ligands'].append({'name':f'FAD site {k}',**molecule(mol),'bondNote':'Exact recovered FAD SDF geometry'})
 d['residueCount']=len({(a[4],a[5]) for a in d['atoms']});structures[id]=d
 write('structure-'+id+'.json',d)
print('frames',[(k,len(d['atoms']),d['residueCount'],len(d['ligands'])) for k,d in structures.items()])
archive=structures['archive']; xyz=np.array([a[:3] for a in archive['atoms']]);fad=np.array([a[:3] for mol in archive['ligands'] for a in mol['atoms']])
lead={};aliases={};id_to_key={};unmatched=[]
def insert(id,smiles,series,origin,source_key=None,rank=None,extra=None):
 m=Chem.MolFromSmiles(smiles or '')
 if m is None or m.GetNumAtoms()==0:return None
 key=Chem.MolToInchiKey(m);canon=Chem.MolToSmiles(m,isomericSmiles=True)
 if not key:return None
 row=lead.get(key)
 if not row:
  row={'id':id,'key':key,'smiles':canon,'families':[],'aliases':[],'sources':[],'mw':round(Descriptors.MolWt(m),2),'logp':round(Descriptors.MolLogP(m),2),'tpsa':round(rdMolDescriptors.CalcTPSA(m),2),'heavy':m.GetNumHeavyAtoms(),'charge':Chem.GetFormalCharge(m),'rank':None,'metrics':{},'pose':None,'conformer':None}
  lead[key]=row
 if series and series not in row['families']:row['families'].append(series)
 if id not in row['aliases']:row['aliases'].append(id)
 if origin not in row['sources']:row['sources'].append(origin)
 if source_key and source_key!=key:row.setdefault('identity_notes',[]).append('Archived parent/source InChIKey differs from current exact state key '+source_key)
 if rank is not None:row.update({'id':id,'rank':rank,'metrics':extra or {}})
 id_to_key[id]=key
 return row
# First exact ranked source. Separate metric lanes, no scoring of unreported leads.
for r in loadcsv('leaderboard.csv'):
 rank=num(r['rank'])
 metrics={k:r[k] for k in ['Rigid_Holo_S','Rigid_4CF6_S','Rigid_dS_vs_Parent','Rigid_xRMSD_A','Rigid_tether015_strain','Rigid_Amber10EHT_strain','Rigid_frozen_strain','Rigid_clearance_A','Rigid_gate_tether015','Rigid_gate_Amber10','Rigid_gate_strictFrozen','Tethered_Holo_S','Tethered_4CF6_S','Tethered_xRMSD_A','Apo_Rigid_minRMSD_vs_Holo','LM_dCTD_Hyd_Shield','LM_dK271_NZ_Shield','LM_dK271_SC_Shield','Static_dLoop127_134_BB','MOE_reactive','wash_pH74_charge']}
 insert(r['id'],r['smiles'],r['branch'],'Iteration 10 CLOSEDLOOP_MASTER_LEADERBOARD',r['inchikey'],rank,metrics)
for f in ['RA10_candidate_panel.csv','CS_DE_candidate_panel.csv','catalog_candidate_panel.csv']:
 for r in loadcsv(f):insert(r['id'],r['smiles'],r['series'],'Iteration 10 '+f,r['inchikey'])
for r in loadcsv('microstates.csv'):
 id=r['compound'];q=num(r['formal_charge'])
 if q and q!=0:id+=f' ({q:+g} state)'
 ser='FAD region' if id.startswith(('BP','AN')) else 'E05 / fragment' if id.startswith(('H5617','H4593','H1798')) else 'RA' if id.startswith(('RA','R501')) else 'DE' if id.startswith(('DE','D4')) else 'CS' if id.startswith('Glue') else 'Other historical'
 insert(id,r['state_smiles'],ser,'CooperativeRescue IDENTITIES_AND_MICROSTATES',r['parent_inchikey'])
# Exact archived unbound structures as independent molecular identity.
for f in ['RA608','RA02','R501','DE05','DE05d01_neutral','DE05d01_cation','D401','D406']:
 m=next(m for m in Chem.SDMolSupplier(str(src/(f+'.sdf')),removeHs=True) if m)
 r=insert(f,Chem.MolToSmiles(m),'RA' if f.startswith(('RA','R501')) else 'DE','Phase II exact SDF')
 if r:r['conformer']=molecule(m);r['conformer_note']='Archived unbound SDF (not a docking pose).'
# Matched-frame archived active pose overlay: admission requires same exact graph and geometry proximity.
posefiles=['iteration10_top10_and_parents.sdf','RA10_top10_holo.sdf','CS_DE_top10_holo.sdf','catalog_RA_poses.sdf','catalog_DE_poses.sdf']
posecounts=collections.Counter();pose_audit=[]
for f in posefiles:
 for m in Chem.SDMolSupplier(str(src/f),removeHs=True):
  if not m:continue
  name=m.GetProp('name') if m.HasProp('name') else m.GetProp('_Name');key=Chem.MolToInchiKey(m);r=lead.get(key)
  if not r or (name in id_to_key and id_to_key[name]!=key):unmatched.append([f,name,key]);continue
  pos=np.array(m.GetConformer().GetPositions());dist=np.linalg.norm(pos[:,None,:]-xyz[None,:,:],axis=2)
  mn=float(dist.min());indices=np.where(dist.min(axis=0)<=4.0)[0]
  contacts=collections.defaultdict(lambda:100.)
  for i in indices:
   a=archive['atoms'][i];k=f'{a[4]}:{a[5]} {a[6]}';contacts[k]=min(contacts[k],float(dist[:,i].min()))
  fad_min=float(np.linalg.norm(pos[:,None,:]-fad[None,:,:],axis=2).min())
  if mn<1.75 or len(contacts)<3:unmatched.append([f,name,'geometry held',mn,len(contacts)]);continue
  posecounts[f]+=1;pose_audit.append([f,name,key,round(mn,2),len(contacts)])
  if r['pose'] is None:
   r['pose']={**molecule(m),'label':name,'source':f,'min_protein_A':round(mn,2),'min_FAD_A':round(fad_min,2),'contacts':[{'residue':k,'distance':round(v,2)} for k,v in sorted(contacts.items(),key=lambda x:x[1])],'center':np.round(pos.mean(0),3).tolist(),'score':num(m.GetProp('S')) if m.HasProp('S') else None}
# 2D depiction all leads; generate only unbound 3D for priority / no source conformer. No docking.
priority=['RA608','RA02','R501','H5617','H4593','BP518_S','BP518_R','BPPSA','Glue_08','DE05','DE05d01','CAT_RA_075','RA10_B44','RA10_B20','RA10_AM03','CAT_DE_014','DE22','CS19']
for k,r in lead.items():
 m=Chem.MolFromSmiles(r['smiles']);Draw.MolToFile(m,str(assets/(k+'.svg')),size=(300,200),kekulize=True)
 r['diagram']='assets/'+k+'.svg'
 if r['conformer'] is None and (r['rank'] is not None or r['pose'] is not None or any(a in priority for a in r['aliases'])):
  q=Chem.AddHs(m);params=AllChem.ETKDGv3();params.randomSeed=1731
  if AllChem.EmbedMolecule(q,params)==0:
   try:AllChem.MMFFOptimizeMolecule(q,maxIters=120)
   except:pass
   q=Chem.RemoveHs(q);r['conformer']=molecule(q);r['conformer_note']='Illustrative generated unbound conformer (ETKDG/MMFF when available); not a binding pose or docking result.'
 for a in r['aliases']:
  if a in priority and r['rank'] is None:r['id']=a;break
leads=sorted(lead.values(),key=lambda r:(r['rank'] is None,r['rank'] if r['rank'] is not None else 999,priority.index(r['id']) if r['id'] in priority else 999,r['id']))
write('leads.json',leads)
# export only derived source records necessary for visualization, no personal sequence.
write('factorials.json',{'contrasts':loadcsv('md_factorial.csv'),'compatibility':loadcsv('compatibility.csv'),'cryptic':loadcsv('cryptic.csv')})
write('manifest.json',{'structures':[{'id':d['id'],'title':d['title'],'note':d['note'],'atoms':len(d['atoms']),'residues':d['residueCount'],'source':d['source']} for d in structures.values()],'counts':{'leads':len(leads),'poseMatched':sum(r['pose'] is not None for r in leads),'conformers':sum(r['conformer'] is not None for r in leads),'identityAliases':sum(len(r['aliases']) for r in leads),'poseRecords':len(pose_audit),'heldPoseRecords':len(unmatched)},'poseAudit':pose_audit,'held':unmatched,'sourceHashes':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in src.iterdir() if p.is_file()}})
print('leads',len(leads),'mapped poses',sum(r['pose'] is not None for r in leads),'pose records',len(pose_audit),'held',len(unmatched),'conformers',sum(r['conformer'] is not None for r in leads))
print('unmatched',unmatched[:12])
