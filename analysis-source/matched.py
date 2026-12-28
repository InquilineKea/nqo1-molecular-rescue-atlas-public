"""Archive graph mapping, explicit feature correspondences and exit-vector geometry.
No docking, force-field rescoring or predicted binding affinities."""
import json, math, collections, pathlib, itertools
import numpy as np
from rdkit import Chem, RDConfig
from rdkit.Chem import rdFMCS, ChemicalFeatures, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
p=pathlib.Path('dist/data'); a=pathlib.Path('dist/assets')
rows=json.loads((p/'leads.json').read_text()); by={r['key']:r for r in rows}
src=pathlib.Path('source-data')
mols={}; pose_mols={}
for f in src.glob('*.sdf'):
 for m in Chem.SDMolSupplier(str(f),removeHs=True):
  if not m:continue
  k=Chem.MolToInchiKey(m);r=by.get(k)
  if not r:continue
  if r['pose'] and r['pose']['source']==f.name and len(r['pose']['atoms'])==m.GetNumAtoms() and np.max(np.abs(np.array([a[:3] for a in r['pose']['atoms']])-m.GetConformer().GetPositions()))<.0011:
   pose_mols[k]=m
  elif r['conformer'] and len(r['conformer']['atoms'])==m.GetNumAtoms() and np.max(np.abs(np.array([a[:3] for a in r['conformer']['atoms']])-m.GetConformer().GetPositions()))<.0011:
   mols[k]=m
for k,r in by.items():
 if k in pose_mols:mols[k]=pose_mols[k];continue
 if k in mols:continue
 m=Chem.MolFromSmiles(r['smiles']); c=r['conformer']
 if c and len(c['atoms'])==m.GetNumAtoms() and all(a[3]==m.GetAtomWithIdx(i).GetSymbol() for i,a in enumerate(c['atoms'])) and {tuple(sorted(b[:2])) for b in c['bonds']}=={tuple(sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))) for b in m.GetBonds()}:
  conf=Chem.Conformer(m.GetNumAtoms())
  for i,pt in enumerate(c['atoms']):conf.SetAtomPosition(i,pt[:3])
  m.AddConformer(conf)
 mols[k]=m
assert len(pose_mols)==sum(bool(r['pose']) for r in rows)
factory=ChemicalFeatures.BuildFeatureFactory(str(pathlib.Path(RDConfig.RDDataDir)/'BaseFeatures.fdef'))
def geom(m):return m.GetConformer().GetPositions() if m.GetNumConformers() else None
def rnd(x):return round(float(x),3)
def xyz(v):return [rnd(x) for x in v]
def rms(a,b):return np.sqrt(np.mean(np.sum((a-b)**2,axis=1)))
def fit(P,Q): # candidate Q -> parent P; proper rigid rotation
 q=Q-Q.mean(0);p=P-P.mean(0);U,S,V=np.linalg.svd(q.T@p);fix=np.eye(3);fix[-1,-1]=np.linalg.det(U@V);R=U@fix@V;return R,P.mean(0)-Q.mean(0)@R
def ang(v,w):
 den=np.linalg.norm(v)*np.linalg.norm(w)
 return rnd(np.degrees(np.arccos(np.clip(np.dot(v,w)/den,-1,1)))) if den>1e-9 else None
def feature(m):
 out=[]
 for f in factory.GetFeaturesForMol(m):
  fam=f.GetFamily()
  if fam not in ['Donor','Acceptor','Aromatic','Hydrophobe','LumpedHydrophobe','PosIonizable','NegIonizable','ZnBinder']:continue
  ids=sorted(f.GetAtomIds());out.append({'family':fam,'type':f.GetType(),'atoms':[i+1 for i in ids]})
 return out
features={k:feature(m) for k,m in mols.items()}
def fragments(m,core):
 # Connected noncore components and all directed boundary bonds.
 rest=set(range(m.GetNumAtoms()))-set(core);out=[]
 while rest:
  stack=[rest.pop()];cc=set(stack)
  while stack:
   i=stack.pop()
   for n in m.GetAtomWithIdx(i).GetNeighbors():
    j=n.GetIdx()
    if j in rest:rest.remove(j);cc.add(j);stack.append(j)
  exits=sorted([(n.GetIdx(),i) for i in cc for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in core])
  out.append({'atoms':[i+1 for i in sorted(cc)],'smiles':Chem.MolFragmentToSmiles(m,atomsToUse=sorted(cc),isomericSmiles=True),'exits':[[i+1,j+1] for i,j in exits]})
 return out
def draw(m,ids,path):
 m=Chem.Mol(m);m.RemoveAllConformers();rdDepictor.Compute2DCoords(m)
 colors={i:(.60,.24,.72) for i in range(m.GetNumAtoms())};colors.update({i:(.12,.62,.59) for i in ids})
 d=rdMolDraw2D.MolDraw2DSVG(520,320);o=d.drawOptions();o.clearBackground=False;o.addAtomIndices=False
 for i,a in enumerate(m.GetAtoms()):o.atomLabels[i]=a.GetSymbol()+str(i+1)
 d.DrawMolecule(m,highlightAtoms=list(colors),highlightAtomColors=colors);d.FinishDrawing();path.write_text(d.GetDrawingText())
def pair(k,l,mode):
 m,n=mols[k],mols[l];r,s=by[k],by[l]
 res=rdFMCS.FindMCS([m,n],timeout=2,ringMatchesRingOnly=True,completeRingsOnly=True,matchChiralTag=True,atomCompare=rdFMCS.AtomCompare.CompareElements,bondCompare=rdFMCS.BondCompare.CompareOrderExact)
 if res.canceled or res.numAtoms<3:return None
 q=Chem.MolFromSmarts(res.smartsString)
 ma=m.GetSubstructMatches(q,uniquify=False,useChirality=True,maxMatches=48);mb=n.GetSubstructMatches(q,uniquify=False,useChirality=True,maxMatches=48)
 if not ma or not mb:return None
 P,Q=geom(m),geom(n);native=k in pose_mols and l in pose_mols;has=P is not None and Q is not None
 # Exact element/bond mapping; choose from bounded symmetric matches by actual receptor-frame RMSD,
 # or by best scaffold superposition if no common receptor frame.
 mappings=[];scorebest=float('inf');best=None
 for x,y in itertools.product(ma,mb):
  if any(m.GetAtomWithIdx(i).GetFormalCharge()!=n.GetAtomWithIdx(j).GetFormalCharge() for i,j in zip(x,y)):continue
  if has:
   aa=P[list(x)];bb=Q[list(y)]
   rot,tr=fit(aa,bb);score=rms(aa,bb) if native else rms(aa,bb@rot+tr)
  else:score=0
  mappings.append(score)
  if score<scorebest-1e-8:scorebest=score;best=(x,y)
 if best is None:return None
 x,y=best;mp={i+1:j+1 for i,j in zip(x,y)};inverse={v:k for k,v in mp.items()}
 xf,yf=fragments(m,set(x)),fragments(n,set(y));ex1=[e for c in xf for e in c['exits']];ex2=[e for c in yf for e in c['exits']]
 one=(len(xf)<=1 and len(yf)<=1 and len(ex1)<=1 and len(ex2)<=1 and (ex1 or ex2) and (not ex1 or not ex2 or mp.get(ex1[0][0])==ex2[0][0]) and res.numAtoms>=.66*max(m.GetNumAtoms(),n.GetNumAtoms()))
 pairtype='Single-site matched substitution' if one else 'Multi-site / scaffold comparison'
 rr={'id':r['id']+' → '+s['id'],'parent':k,'candidate':l,'kind':pairtype,'origin':mode,'shared':res.numAtoms,'map':[[i,j] for i,j in mp.items()],'mapCandidates':len(mappings),'enumerationBounded':len(ma)==48 or len(mb)==48,'nearOptimal':sum(abs(t-scorebest)<.01 for t in mappings),'parentN':m.GetNumAtoms(),'candidateN':n.GetNumAtoms(),'parentFragments':xf,'candidateFragments':yf,'frame':'same archived receptor' if native else 'ligand-only superposition' if has else '2D graph only','nativeRmsd':None,'alignedRmsd':None}
 if has:
  aa=P[list(x)];bb=Q[list(y)];R,T=fit(aa,bb);qa=Q@R+T;rr['alignedRmsd']=rnd(rms(aa,qa[list(y)]));rr['nativeRmsd']=rnd(rms(aa,bb)) if native else None
  rr['coords']={'parent':[[*xyz(z),m.GetAtomWithIdx(i).GetSymbol()] for i,z in enumerate(P)],'candidate':[[*xyz(z),n.GetAtomWithIdx(i).GetSymbol()] for i,z in enumerate(Q)],'aligned':[[*xyz(z),n.GetAtomWithIdx(i).GetSymbol()] for i,z in enumerate(qa)],'parentBonds':[[b.GetBeginAtomIdx(),b.GetEndAtomIdx()] for b in m.GetBonds()],'candidateBonds':[[b.GetBeginAtomIdx(),b.GetEndAtomIdx()] for b in n.GetBonds()]}
  rr['atomDisplacements']=[{'p':i,'c':j,'aligned':rnd(np.linalg.norm(P[i-1]-qa[j-1])),'native':rnd(np.linalg.norm(P[i-1]-Q[j-1])) if native else None} for i,j in mp.items()]
 else:qa=None
 ff=features[k];gg=features[l];used=set();feat=[]
 for f in ff:
  mapped=sorted(mp[i] for i in f['atoms'] if i in mp)
  gidx=next((i for i,g in enumerate(gg) if i not in used and g['atoms']==mapped and len(mapped)==len(f['atoms']) and g['family']==f['family']),None)
  g=gg[gidx] if gidx is not None else None
  if g is not None:used.add(gidx)
  pos1=P[np.array(f['atoms'])-1].mean(0) if P is not None else None
  pos2=Q[np.array(g['atoms'])-1].mean(0) if g and Q is not None else None
  pos2a=qa[np.array(g['atoms'])-1].mean(0) if g and qa is not None else None
  feat.append({'family':f['family'],'p':f['atoms'],'c':g['atoms'] if g else [],'status':'retained' if g else 'lost / changed','pPos':xyz(pos1) if pos1 is not None else None,'cPos':xyz(pos2) if pos2 is not None else None,'alignedPos':xyz(pos2a) if pos2a is not None else None,'alignedShift':rnd(np.linalg.norm(pos2a-pos1)) if pos2a is not None else None,'nativeShift':rnd(np.linalg.norm(pos2-pos1)) if native and g else None})
 for j,g in enumerate(gg):
  if j not in used:
   feat.append({'family':g['family'],'p':[],'c':g['atoms'],'status':'gained / changed','cPos':xyz(Q[np.array(g['atoms'])-1].mean(0)) if Q is not None else None,'alignedPos':xyz(qa[np.array(g['atoms'])-1].mean(0)) if qa is not None else None,'pPos':None,'alignedShift':None,'nativeShift':None})
 rr['features']=feat
 exits=[]
 for e in ex1:
  matches=[f for f in ex2 if f[0]==mp[e[0]]]
  for f in matches or [None]:
   angles={}
   if f and has:
    v=P[e[1]-1]-P[e[0]-1];w=Q[f[1]-1]-Q[f[0]-1];wa=qa[f[1]-1]-qa[f[0]-1]
    angles={'alignedAngle':ang(v,wa),'nativeAngle':ang(v,w) if native else None,'alignedTipShift':rnd(np.linalg.norm(P[e[1]-1]-qa[f[1]-1]))}
   exits.append({'p':e,'c':f,**angles})
 for f in ex2:
  if not any(z['c']==f for z in exits):exits.append({'p':None,'c':f})
 rr['exits']=exits
 if native:
  old={x['residue'] for x in r['pose']['contacts']};new={x['residue'] for x in s['pose']['contacts']}
  rr['contacts']={'retained':sorted(old&new),'lost':sorted(old-new),'gained':sorted(new-old),'jaccard':rnd(len(old&new)/len(old|new)) if old|new else None}
 # If different chemical states share the whole graph, don't mislabel as single edit.
 base=k+'-'+l;rr['parentDiagram']='assets/pair-'+base+'-p.svg';rr['candidateDiagram']='assets/pair-'+base+'-c.svg'
 draw(m,set(x),a/('pair-'+base+'-p.svg'));draw(n,set(y),a/('pair-'+base+'-c.svg'))
 return rr
# Prior parent comparisons + genuine single-cut matched series identified by identical attachment-labeled scaffold.
candidates={}
for r in rows:
 c=r.get('comparison')
 if c and c['parentKey']!=r['key']:candidates[(c['parentKey'],r['key'])]='Family parent'
index=collections.defaultdict(set)
for k,m in mols.items():
 for b in m.GetBonds():
  if b.IsInRing() or b.GetBondType()!=Chem.BondType.SINGLE or b.GetBeginAtom().GetAtomicNum()==1 or b.GetEndAtom().GetAtomicNum()==1:continue
  f=Chem.FragmentOnBonds(m,[b.GetIdx()],dummyLabels=[(0,0)])
  for g in Chem.GetMolFrags(f,asMols=True,sanitizeFrags=True):
   if g.GetNumHeavyAtoms()>= max(5,.66*m.GetNumHeavyAtoms()) and g.GetNumHeavyAtoms()<m.GetNumHeavyAtoms():
    index[Chem.MolToSmiles(g,isomericSmiles=True)].add(k)
# Add the actual physical pocket comparator, regardless of ambiguous design-series labels.
for r in rows:
 if not r['pose']:continue
 alias={'RA':'RA608','DE':'DE05','CS':'Glue_08'}.get(r['pose'].get('site'))
 parent=next((x for x in rows if alias in x['aliases']),None)
 if parent and parent['key']!=r['key'] and (parent['key'],r['key']) not in candidates:candidates[(parent['key'],r['key'])]='Physical pocket parent'
# Retain best shared cut core for each unique pair; prioritize pose-pose, then exact scored controls.
near={}
for core,ks in index.items():
 if len(ks)<2:continue
 for k,l in itertools.combinations(sorted(ks),2):
  if k.split('-')[0]==l.split('-')[0]:continue
  if not(set(by[k]['families'])&set(by[l]['families'])):continue
  if (l,k) in candidates or (k,l) in candidates:continue
  near[(k,l)]=max(near.get((k,l),0),Chem.MolFromSmiles(core).GetNumHeavyAtoms())
for (k,l),size in sorted(near.items(),key=lambda t:(-(int(t[0][0] in pose_mols)+int(t[0][1] in pose_mols)),-t[1]))[:100]:
 if by[l]['rank'] is not None and (by[k]['rank'] is None or by[l]['rank']<by[k]['rank']):k,l=l,k
 candidates[(k,l)]='Single-cut shared scaffold search'
pairs=[]
for i,((k,l),mode) in enumerate(candidates.items()):
 result=pair(k,l,mode)
 if result:pairs.append(result)
 if i%40==0:print('progress',i,len(candidates),len(pairs),flush=True)
(p/'matched-pairs.json').write_text(json.dumps(pairs,separators=(',',':'),allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print('pairs',len(pairs),collections.Counter(r['kind'] for r in pairs),collections.Counter(r['frame'] for r in pairs),flush=True)
