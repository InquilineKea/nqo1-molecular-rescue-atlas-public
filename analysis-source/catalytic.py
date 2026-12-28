import pathlib,json,numpy as np,collections,hashlib
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import Draw
p=pathlib.Path('dist/data');root=pathlib.Path('source-data/v6');out=[]
AA=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
for sid,chains,ligand,label in [('8RFM','CD','NAD','NAD+/H · donor-bound crystal dimer CD'),('8RFM','AB','NAD','NAD+/H · alternative donor pose dimer AB'),('8RFN','AB',None,'FAD-bound holo · open pocket'),('1DXO','AC','DQN','Duroquinone · acceptor-bound crystal')]+[(sid,ch,lig,lab+' · dimer '+ch) for sid,lig,lab in [('9EZQ',None,'XFEL · unmixed'),('9EZR','NAD','XFEL · 0.3 s extended'),('9ID0','NAD','XFEL · 0.3 s folded'),('9EZT','NAD','XFEL · 1.2 s mixed')] for ch in ['AB','CD']]:
 path=(pathlib.Path('source-data/v8') if sid.startswith('9') else root)/(sid+'.pdb');atoms=[];labels=[];ca={};het=collections.defaultdict(list);sec={}
 for l in path.read_text().splitlines():
  if l.startswith('HELIX'):
   for n in range(int(l[21:25]),int(l[33:37])+1):sec[(l[19],n)]='H'
  if l.startswith('SHEET'):
   for n in range(int(l[22:26]),int(l[33:37])+1):sec[(l[21],n)]='E'
  if not l.startswith(('ATOM  ','HETATM')) or len(l)<78 or (l.startswith('ATOM  ') and l[16] not in ' A'):continue
  ch=l[21];n=int(l[22:26]);name=l[17:20].strip();atom=l[12:16].strip();el=l[76:78].strip();xyz=[float(l[i:i+8]) for i in (30,38,46)]
  if ch not in chains or el in ['H','D']:continue
  if l.startswith('ATOM') and name in AA:
   i=len(atoms);atoms.append(xyz);labels.append({'key':f'{ch}:{n}','atom':atom,'element':el,'resname':name})
   if atom=='CA':ca[(ch,n)]=(xyz,name,i)
  elif name in ['FAD',ligand]:het[(ch,name)].append([*xyz,el,atom,l[16].strip() or '.',float(l[54:60])])
 assert all(len({a[4] for a in ats})==len(ats) for ats in het.values()), (sid,chains,'duplicate ligand atoms; preserve alternatives separately')
 res=[{'key':f'{ch}:{n}','chain':ch,'n':n,'name':name,'aa':AA[name],'ss':sec.get((ch,n),'L'),'ca':i,'canonical':n+(1 if sid=='1DXO' else 0)} for (ch,n),(a,name,i) in sorted(ca.items())]
 xyz=np.array(atoms);sites=[]
 for ch in chains:
  fad=het.get((ch,'FAD'),[]);n5=next(a for a in fad if a[4]=='N5');target=None
  # Determine whether the deposited substrate actually occupies THIS FAD's pocket;
  # author-chain label on a ligand can be different from the nearby FAD.
  substrate=[];lig_ch=None;best=100
  for (lc,nm),ats in het.items():
   if nm!=ligand:continue
   candidates=[a for a in ats if a[4]=='C4N'] if nm=='NAD' else [a for a in ats if a[4] in ['C1','C2','C3','C4','C5','C6']]
   if not candidates:continue
   di=min(np.linalg.norm(np.array(a[:3])-n5[:3]) for a in candidates)
   others=[min(np.linalg.norm(np.array(a[:3])-b[:3]) for a in candidates) for (fc,fn),fats in het.items() if fn=='FAD' and fc!=ch for b in fats if b[4]=='N5']
   if di<min(others,default=100) and di<best:substrate=ats;lig_ch=lc;best=di
  if substrate:
   if ligand=='NAD':target=next(a for a in substrate if a[4]=='C4N')
   else:target=min([a for a in substrate if a[4] in ['C1','C2','C3','C4','C5','C6']],key=lambda a:np.linalg.norm(np.array(a[:3])-n5[:3]))
  points=[a[:3] for a in substrate] or [n5[:3]]
  d=cdist(xyz,np.array(points)).min(1);near={}
  for i in np.where(d<=4.5)[0]:
   a=labels[i];k=a['key'];entry={'key':k,'name':a['resname'],'canonical':int(k.split(':')[1])+(1 if sid=='1DXO' else 0),'distance':round(float(d[i]),3),'atom':a['atom']}
   if k not in near or entry['distance']<near[k]['distance']:near[k]=entry
  landmarks=[]
  for r in res:
   if r['canonical'] in [80,106,127,129,151,156,162,179,187,233,234,235,236,237,247,271]:
    inds=[i for i,a in enumerate(labels) if a['key']==r['key']];di=np.linalg.norm(xyz[inds]-n5[:3],axis=1);j=inds[int(np.argmin(di))];landmarks.append({'key':r['key'],'name':r['name'],'canonical':r['canonical'],'atom':labels[j]['atom'],'n5Distance':round(float(di.min()),3)})
  sites.append({'chain':ch,'n5':n5,'target':target,'distance':round(float(np.linalg.norm(np.array(n5[:3])-target[:3])),3) if target else None,'ligand':ligand if substrate else None,'ligandChain':lig_ch,'ligandAltloc':target[5] if target else None,'ligandOccupancy':target[6] if target else None,'contacts':sorted(near.values(),key=lambda x:x['distance']),'landmarks':sorted(landmarks,key=lambda x:x['n5Distance'])})
 out.append({'id':sid+'-'+chains,'pdb':sid,'label':label,'chains':chains,'residues':res,'atoms':atoms,'labels':labels,'ligands':[{'chain':ch,'name':name,'atoms':v} for (ch,name),v in sorted(het.items())],'sites':sites,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
 print(sid,[(s['chain'],s['ligand'],s['target'][4] if s['target'] else None,s['distance'],len(s['contacts'])) for s in sites])
(p/'catalysis.json').write_text(json.dumps(out,separators=(',',':')))
for name,smiles in [('aminochrome','C1CNC2=CC(=O)C(=O)C=C21'),('semiquinone','C1CNC2=CC(=C(C=C21)[O])O'),('leukoaminochrome','Oc1cc2c(cc1O)NCC2')]:
 m=Chem.MolFromSmiles(smiles);assert m is not None
 dr=Draw.MolDraw2DSVG(280,185);dr.drawOptions().clearBackground=False;dr.drawOptions().setBackgroundColour((0.06,.11,.17));dr.drawOptions().setSymbolColour((.83,.9,.96));dr.DrawMolecule(m);dr.FinishDrawing();pathlib.Path(f'dist/assets/cycle-{name}.svg').write_text(dr.GetDrawingText())
