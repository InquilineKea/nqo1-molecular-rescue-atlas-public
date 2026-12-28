"""Recover actual LowMode conformer coordinates, preserving discrete native indices.
Each conformer is rigidly aligned to a single group reference on Cα 4–220 except
targeted motion loops. Interpolation is a visual morph, not a measured trajectory.
"""
import pathlib,json,numpy as np,pandas as pd,collections,re,hashlib
p=pathlib.Path('dist/data');s=pathlib.Path('source-data/v5')
raw=pd.read_csv('source-data/v4/ensemble_displacement.csv')
aa=json.loads((p/'aa-index.json').read_text())
AA={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def parse(file):
 ca={};sec={};het=collections.defaultdict(list);atoms={}
 for l in file.read_text(errors='replace').splitlines():
  if l.startswith('HELIX'):
   try:
    for n in range(int(l[21:25]),int(l[33:37])+1):sec[(l[19],n)]='H'
   except:pass
  if l.startswith('SHEET'):
   try:
    for n in range(int(l[22:26]),int(l[33:37])+1):sec[(l[21],n)]='E'
   except:pass
  if not l.startswith(('ATOM  ','HETATM')) or len(l)<78 or l[16] not in ' A':continue
  c=l[21];n=int(l[22:26]);rn=l[17:20].strip();nm=l[12:16].strip();el=l[76:78].strip();xyz=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
  if el in ('H','D'):continue
  if l.startswith('ATOM') and c in 'AB' and 1<=n<=274 and rn in AA:
   atoms[(c,n,nm)]=(xyz,el,rn)
   if nm=='CA':ca[(c,n)]=(xyz,rn)
  elif l.startswith('HETATM') and rn in ['FAD','01','02','LIG']:
   het[(c,n,rn)].append((xyz,el,nm))
 return ca,sec,het,atoms
def fit(P,Q):
 pp=P-P.mean(0);qq=Q-Q.mean(0);U,S,V=np.linalg.svd(qq.T@pp);m=np.eye(3);m[-1,-1]=np.linalg.det(U@V);R=U@m@V;T=P.mean(0)-Q.mean(0)@R;return R,T,float(np.sqrt(np.mean(np.sum((P-(Q@R+T))**2,axis=1))))
def rnd(a):return np.round(a,3).tolist()
groups=[(g,88103,4,s) for g in ['Dicoumarol_5FUQ','Dicoumarol_5FUQ_removed','BPPSA_P187S_6FY4_altB','BP610_S_Nov28']]+[(g,79021,n,pathlib.Path('source-data/v6')) for g,n in [('Dicoumarol_5FUQ',3),('Dicoumarol_5FUQ_removed',2),('BPPSA_P187S_6FY4_altB',3),('BPPSA_P187S_6FY4_altA',4)]];out=[]
for group,seed,nframes,folder in groups:
 files=[folder/(group+'_'+str(seed)+'_frame'+str(i)+'.pdb') for i in range(1,nframes+1)];data=[parse(f) for f in files]
 reference_group='Dicoumarol_5FUQ' if group.startswith('Dicoumarol') else group
 ref=parse(folder/(reference_group+'_'+str(seed)+'_frame1.pdb'));refca=ref[0];common=sorted(set.intersection(set(refca),*(set(x[0]) for x in data)))
 # Source numbering is already verified canonical, preserve original A/B. Individual heavy coordinates of each conformer retained for rendering selected residues.
 keys=[(c,n) for c,n in common];region_names=[ch+' '+r for ch in 'AB' for r in ['apo_loop_57_66','holo_loop_127_134','recognition_150_170','hinge_184_189','variant_187','CTD_225_274','boundary_222_226','cleavage_235_237','suppressor_247','distal_254_273']]
 x=raw[(raw.system==group)&(raw.seed==seed)&(raw.batch=='targeted')].copy();x['key']=x.chain+' '+x.region
 values=x.pivot(index='native_frame',columns='key',values='regional_heavy_RMSD_A').reindex(index=range(1,nframes+1),columns=region_names).values
 # Population standardized contributions z_i z_j average exactly Pearson R across these four conformers.
 sd=values.std(0);z=np.full_like(values,np.nan);ok=sd>1e-10;z[:,ok]=(values[:,ok]-values[:,ok].mean(0))/sd[ok]
 frames=[];atomkeys=sorted(set.intersection(*(set(x[3]) for x in data)));ad=[{'key':f'{c}:{n}','atom':nm,'element':data[0][3][(c,n,nm)][1]} for c,n,nm in atomkeys]
 for ix,(ca,sec,het,atoms) in enumerate(data):
  fitkeys=[(c,n) for c,n in keys if 4<=n<=220 and not(57<=n<=66 or 127<=n<=134 or 180<=n<=195) and refca[(c,n)][1]==ca[(c,n)][1]]
  P=np.array([refca[k][0] for k in fitkeys]);Q=np.array([ca[k][0] for k in fitkeys]);R,T,err=fit(P,Q)
  assert err<2
  co=rnd(np.array([ca[k][0] for k in keys])@R+T);allxyz=rnd(np.array([atoms[k][0] for k in atomkeys])@R+T)
  lig=[{'name':'FAD' if rn in ['01','02','FAD'] else rn,'chain':c,'atoms':[[*rnd(pt@R+T),el,nm] for pt,el,nm in aa]} for (c,n,rn),aa in sorted(het.items())]
  frames.append({'frame':ix+1,'coreFitRmsd':round(err,4),'ca':co,'heavy':allxyz,'ligands':lig,'regionalRMSD':[round(float(v),6) if np.isfinite(v) else None for v in values[ix]],'z':[round(float(v),7) if np.isfinite(v) else None for v in z[ix]], 'energy':float(x[x.native_frame==ix+1].native_energy.iloc[0]),'nativeDE':float(x[x.native_frame==ix+1].native_dE.iloc[0]),'sourceFile':files[ix].name,'sha256':hashlib.sha256(files[ix].read_bytes()).hexdigest()})
 out.append({'id':group if seed==88103 else group+'_'+str(seed),'system':group,'title':{'Dicoumarol_5FUQ':'H80R · dicoumarol present','Dicoumarol_5FUQ_removed':'H80R · dicoumarol removed','BPPSA_P187S_6FY4_altB':'P187S · BPPSA alternate B','BP610_S_Nov28':'P187S · BP610-S','BPPSA_P187S_6FY4_altA':'P187S · BPPSA alternate A'}[group]+' · seed '+str(seed),'seed':seed,'frameCount':len(frames),'residues':[{'key':f'{c}:{n}','chain':c,'n':n,'name':data[0][0][(c,n)][1],'aa':AA[data[0][0][(c,n)][1]],'ss':data[0][1].get((c,n),'L')} for c,n in keys],'atoms':ad,'regionNames':region_names,'frames':frames,'referenceGroup':reference_group,'variableRegions':int(ok.sum())})
 print(group,len(keys),len(atomkeys),int(ok.sum()),[q['coreFitRmsd'] for q in frames])
(p/'lowmode-conformers.json').write_text(json.dumps(out,separators=(',',':'),allow_nan=False))
