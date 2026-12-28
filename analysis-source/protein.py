"""Coordinate-verified AA atlas and native MOE query transfer. No docking, no causal structural shifts."""
from pathlib import Path
import json, numpy as np, itertools, collections, csv, re, hashlib, math
p=Path('dist/data'); src=Path('source-data/v3')
AA={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def read(f,chains,off):
 atoms=[];sec={};seen=set();het=collections.defaultdict(list)
 for l in f.read_text(errors='replace').splitlines():
  if l.startswith('HELIX'):
   try:
    c=l[19];a=int(l[21:25])+off;b=int(l[33:37])+off
    for n in range(a,b+1):sec[(c,n)]='H'
   except:pass
  elif l.startswith('SHEET'):
   try:
    c=l[21];a=int(l[22:26])+off;b=int(l[33:37])+off
    for n in range(a,b+1):sec[(c,n)]='E'
   except:pass
  if not l.startswith(('ATOM  ','HETATM')) or len(l)<78 or (l[21] not in chains and not (f.parent==src and l.startswith('HETATM') and l[17:20].strip() in ('FAD','01','02'))) or l[16] not in ' A':continue
  name=l[12:16].strip();rn=l[17:20].strip();el=l[76:78].strip().upper();ch=l[21];n=int(l[22:26])+off
  if el in ('H','D') or not el:continue
  v=[float(l[30:38]),float(l[38:46]),float(l[46:54])]
  if l.startswith('ATOM') and rn in AA and 1<=n<=274:
   key=(ch,n,name)
   if key not in seen:atoms.append([*v,el,ch,n,rn,name]);seen.add(key)
  elif l.startswith('HETATM') and rn in ['FAD','DTC','CBD','EAW','EAM','01','02']:
   ligandname='FAD '+rn if rn in ['01','02'] else rn
   het[(ch,n,ligandname)].append([*v,el,name])
 return atoms,sec,[{'name':name,'chain':ch,'atoms':a} for (ch,n,name),a in het.items()]
def coords(a):return np.array([x[:3] for x in a])
def transform(P,Q):
 pp=P-P.mean(0);qq=Q-Q.mean(0);U,S,V=np.linalg.svd(qq.T@pp);fix=np.eye(3);fix[-1,-1]=np.linalg.det(U@V);R=U@fix@V;T=P.mean(0)-Q.mean(0)@R;err=np.sqrt(np.mean(np.sum((P-(Q@R+T))**2,axis=1)));return R,T,float(err)
def ca_map(a):return {(x[4],x[5]):x for x in a if x[7]=='CA'}
def fit(ref,a,order,forced=None):
 ca=ca_map(a);r=ca_map(ref);candidates=[]
 for perm in ([forced] if forced else itertools.permutations(order)):
  mp=dict(zip(perm,['A','B']));rows=[(r[(mp[ch],n)],x) for (ch,n),x in ca.items() if (mp[ch],n) in r and 4<=n<=220 and not(57<=n<=66 or 127<=n<=134 or 180<=n<=195) and r[(mp[ch],n)][6]==x[6]]
  P=coords([q[0] for q in rows]);Q=coords([q[1] for q in rows]);R,T,err=transform(P,Q);candidates.append((err,mp,R,T,len(rows)))
 return sorted(candidates,key=lambda x:x[0])[0]
def rnd(x):return round(float(x),3)
def pos(v):return [rnd(x) for x in v]
def bondlist(a,inds):
 # Distance-inferred covalent display bonds (heavy atoms only). Residue-internal, no invented long bonds.
 rad={'C':.76,'N':.71,'O':.66,'S':1.05,'P':1.07}
 rows=[]
 for i,j in itertools.combinations(inds,2):
  x,y=a[i],a[j];d=np.linalg.norm(np.array(x[:3])-y[:3])
  if .65<d<rad.get(x[3],.75)+rad.get(y[3],.75)+.34:rows.append([i,j])
 return rows
configs=[
 ('archive','P187S · matched archived receptor','P187S',Path('source-data/archive_receptor.pdb'),['A','B'],0,'Exact receptor used for the recovered Iteration 10 poses. FAD SDF displayed separately.'),
 ('wtprep','WT · prepared 5EA2','WT',src/'wt_prepared.pdb',['A','B'],1,'Iteration 2 prepared WT control, original residue numbering +1.'),
 ('mutsame','P187S · modeled on WT 5EA2','P187S',src/'mut_5ea2.pdb',['A','B'],1,'Iteration 2 modeled P187S in same 5EA2-derived preparation as WT; not experimental mutant structure.'),
 ('mutprep','P187S · matched holo template','P187S',src/'mut_prepared.pdb',['A','B'],0,'Iteration 2 FAD-fixed P187S holo template.'),
 ('mut4prep','P187S · prepared 4CF6','P187S',src/'mut_4cf6_prepared.pdb',['A','B'],0,'Iteration 2 prepared 4CF6 inhibited-template lineage; used for degron/orthosteric native queries.'),
 ('h80r','P187S/H80R · modeled suppressor','P187S/H80R',src/'mut_H80R.pdb',['A','B'],1,'Iteration 2 modeled suppressor on the 5EA2-derived template.'),
 ('e247q','P187S/E247Q · modeled suppressor','P187S/E247Q',src/'mut_E247Q.pdb',['A','B'],1,'Iteration 2 modeled suppressor on the 5EA2-derived template.'),
 ('double','P187S/H80R/E247Q · modeled double suppressor','P187S/H80R/E247Q',src/'double_suppressor.pdb',['A','B'],1,'Iteration 2 modeled suppressor; no direct experimental structure of the double suppressor.'),
 ('wtcrystal','WT · 5EA2 crystal','WT',p/'5EA2.pdb',['A','C'],1,'Experimental 5EA2; selected A/C dimer aligned by sequence and Cα geometry.'),
 ('mutcrystal','P187S · 4CF6 crystal','P187S',p/'4CF6.pdb',['A','B'],0,'Experimental 4CF6, Cibacron Blue-bound; crystal ligand/template confound.'),
 ('h80crystal','H80R · 5FUQ crystal','H80R',p/'5FUQ.pdb',['A','B'],0,'Experimental H80R alone; not P187S/H80R.')
]
ref=read(configs[0][3],['A','B'],0)[0];models={};transforms={};native_atoms={};meta=[];wtperm=None
for id,title,gt,file,chains,off,note in configs:
 a,sec,lig=read(file,chains,off);native_atoms[id]=a
 if id=='archive':err,mp,R,T,n=0.,{'A':'A','B':'B'},np.eye(3),np.zeros(3),len(ca_map(a))
 else:
  err,mp,R,T,n=fit(ref,a,chains,wtperm if id in ['mutsame','h80r','e247q','double'] else None)
  if id=='wtprep':wtperm=tuple(next(k for k,v in mp.items() if v==ch) for ch in ['A','B'])
 assert err<3.0,(id,err)
 transforms[id]=(R,T)
 aligned=[[ *pos(np.array(x[:3])@R+T),x[3],mp[x[4]],x[5],x[6],x[7]] for x in a]
 if id=='archive':
  st=json.loads((p/'structure-archive.json').read_text());lig=[{'name':l['name'],'chain':'A' if i==0 else 'B','atoms':l['atoms']} for i,l in enumerate(st['ligands'])]
 for l in lig:
  l['atoms']=[[*pos(np.array(x[:3])@R+T),*x[3:]] for x in l['atoms']]
  l['chain']=mp.get(l['chain'],l['chain'])
 grouped=collections.defaultdict(list)
 for i,x in enumerate(aligned):grouped[(x[4],x[5])].append(i)
 resid=[];bonds=[]
 for (ch,no),inds in sorted(grouped.items()):
  ca=next((i for i in inds if aligned[i][7]=='CA'),None)
  if ca is None:continue
  oldch=next(k for k,v in mp.items() if v==ch);rn=aligned[ca][6];intrabonds=bondlist(aligned,inds)
  resid.append({'key':f'{ch}:{no}','chain':ch,'n':no,'name':rn,'aa':AA[rn],'ss':sec.get((oldch,no),'L'),'ca':ca,'atoms':inds,'bonds':intrabonds})
  bonds.extend(intrabonds)
 for ch in ['A','B']:
  m=next((x for x in resid if x['chain']==ch and x['n']==187),None)
  assert m and m['name']==('SER' if 'P187S' in gt else 'PRO'),(id,m)
  for aa,nm in [(80,'ARG' if 'H80R' in gt else 'HIS'),(247,'GLN' if 'E247Q' in gt else 'GLU')]:
   q=next(x for x in resid if x['chain']==ch and x['n']==aa);assert q['name']==nm,(id,aa,q)
 d={'id':id,'title':title,'genotype':gt,'note':note,'chains':mp,'fitRmsd':rnd(err),'fitN':n,'atoms':aligned,'residues':resid,'ligands':lig,'ssNote':'HELIX/SHEET annotations in the original PDB; L = not annotated helix or sheet.','source':str(file.name)}
 models[id]=d;meta.append({k:d[k] for k in ['id','title','genotype','note','chains','fitRmsd','fitN','source']});(p/f'aa-{id}.json').write_text(json.dumps(d,separators=(',',':')))
 print(id, len(resid),n,rnd(err),mp,flush=True)
# Verify native query definition and exact receptor frame via coordinates of 1.2 Å receptor-exclusion spheres.
qdata=[]
for id,frame in [('remote','mutprep'),('degron','mut4prep'),('orthosteric','mut4prep')]:
 t=(src/(id+'.ph4')).read_text(); nfeat=int(t.split('#feature ')[1].split()[0]);ft=t.split('#feature ')[1].split('\n',1)[1].split('#volumesphere')[0].split();assert len(ft)==nfeat*8
 vs=t.split('#volumesphere ')[1];ns=int(vs.split()[0]);vals=np.array([float(x) for x in vs.split('\n',1)[1].split()[:ns*4]]).reshape(-1,4)
 local=vals[vals[:,3]==1.2,:3];a=coords(native_atoms[frame]);dd=np.linalg.norm(local[:,None,:]-a[None,:,:],axis=2).min(1);assert np.max(dd)<.02,(id,dd)
 R,T=transforms[frame];features=[]
 for i in range(nfeat):
  role,col,x,y,z,rad,eb,gb=ft[i*8:(i+1)*8];v=np.array(list(map(float,[x,y,z])));features.append({'role':role,'pos':pos(v@R+T),'radius':float(rad),'nativePos':pos(v),'required':eb=='1'})
 ex=[{'pos':pos(v[:3]@R+T),'radius':float(v[3]),'kind':'receptor exclusion' if v[3]==1.2 else 'catalytic reference exclusion'} for v in vals]
 qdata.append({'id':id,'name':{'remote':'RA608 · native remote query','degron':'DE05 · native degron query','orthosteric':'BP511_R · native orthosteric query'}[id],'sourceFrame':frame,'features':features,'exclusions':ex,'receptorExclusions':len(local),'maxAnchorError':rnd(dd.max()),'source':id+'.ph4','hash':hashlib.sha256((src/(id+'.ph4')).read_bytes()).hexdigest()})
 print('native query',id,len(features),len(ex),rnd(dd.max()))
# Source-derived ligand features for actual saved poses with per-atom source correspondence.
leads=json.loads((p/'leads.json').read_text());pairs=json.loads((p/'matched-pairs.json').read_text());feat_by={}
for pair in pairs:
 if pair['frame']!='same archived receptor':continue
 for side,k,atoms,xyzkey in [('p',pair['parent'],'p','pPos'),('c',pair['candidate'],'c','cPos')]:
  if k in feat_by:continue
  fs=[]
  for f in pair['features']:
   if f.get(atoms) and f.get(xyzkey) is not None:fs.append({'role':f['family'],'atoms':f[atoms],'pos':f[xyzkey],'radius':.65})
  feat_by[k]=fs
pose=[{'key':x['key'],'id':x['id'],'site':x['pose']['site'],'features':feat_by.get(x['key'],[]),'source':x['pose']['source'],'atoms':x['pose']['atoms'],'bonds':x['pose']['bonds'],'center':x['pose']['center']} for x in leads if x['pose']]
regions=json.loads((p/'regions.json').read_text())['regions']
# Additional E01–E09 exact reported residue signatures, both chains represented as homologous regions; not exact centers.
for r in csv.DictReader((src/'novel_pockets.csv').open()):
 nums=[int(x) for x in r['residues'].split(';')];regions.append({'id':r['pocket'],'name':r['pocket']+' · Phase II ensemble nomination','short':r['pocket'],'color':'#e5b9fa','keys':[f'{c}:{n}' for c in ['A','B'] for n in nums],'note':f"Reported ensemble recurrence {float(r['model_recurrence'])*100:.1f}% ({r['n_models']} models); lineages {r['lineages']}; residue union shown, not a cavity grid or confirmed ligand placement."})
# Precompute region comparisons for display, with identical common keys per pair.
comparisons=[('same','wtprep','mutsame','Matched preparation · WT → P187S 5EA2-derived'),('holo','wtprep','mutprep','WT prepared → archived P187S holo (template differences)'),('crystals','wtcrystal','mutcrystal','Experimental WT 5EA2 → P187S 4CF6 (ligand/template differences)'),('double','mutsame','double','P187S → H80R/E247Q modeled suppressor'),('h80','mutsame','h80r','P187S → H80R modeled suppressor'),('e247','mutsame','e247q','P187S → E247Q modeled suppressor')]
comps=[]
for id,aa,bb,title in comparisons:
 A=models[aa];B=models[bb];am={x['key']:A['atoms'][x['ca']] for x in A['residues']};bm={x['key']:B['atoms'][x['ca']] for x in B['residues']};common=set(am)&set(bm)
 per={k:rnd(np.linalg.norm(np.array(am[k][:3])-bm[k][:3])) for k in common}
 rs=[]
 for r in regions:
  keys=sorted(common&set(r['keys']))
  if not keys:continue
  x=coords([am[k] for k in keys]);y=coords([bm[k] for k in keys]);rs.append({'id':r['id'],'n':len(keys),'centroidShift':rnd(np.linalg.norm(x.mean(0)-y.mean(0))),'rmsd':rnd(np.sqrt(np.mean(np.sum((x-y)**2,axis=1)))),'max':max(per[k] for k in keys),'a':pos(x.mean(0)),'b':pos(y.mean(0))})
 comps.append({'id':id,'a':aa,'b':bb,'title':title,'residueShifts':per,'regions':rs,'commonCA':len(common),'allRmsd':rnd(np.sqrt(np.mean(np.array(list(per.values()))**2)))})
data={'models':meta,'queries':qdata,'poseFeatures':pose,'comparisons':comps,'regions':regions,'nativeControls':list(csv.DictReader((src/'native_controls.csv').open())),'geneticBenchmark':list(csv.DictReader((src/'genetic_benchmark.tsv').open(),delimiter='\t')),'fingerprints':list(csv.DictReader((src/'I7_fingerprints.csv').open())),'evidenceMatrix':list(csv.DictReader((src/'I7_evidence_matrix.csv').open()))}
(p/'aa-index.json').write_text(json.dumps(data,separators=(',',':')))
