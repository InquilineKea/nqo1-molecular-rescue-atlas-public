import json, math, pathlib, collections
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFMCS, rdMolDescriptors, Draw
from rdkit.Chem.Draw import rdMolDraw2D
p=pathlib.Path('dist/data');a=pathlib.Path('dist/assets')
rows=json.loads((p/'leads.json').read_text());arch=json.loads((p/'structure-archive.json').read_text())
protein=np.array([x[:3] for x in arch['atoms']]); patoms=arch['atoms']; prot_r=np.array([{'C':1.7,'N':1.55,'O':1.52,'S':1.8}.get(x[3],1.7) for x in patoms])+1.4
# Deterministic sample of surface points. Geometric approximate SASA, not thermodynamic desolvation.
n=96;i=np.arange(n);z=1-2*(i+.5)/n;theta=math.pi*(3-math.sqrt(5))*i;dirs=np.array([np.sqrt(1-z*z)*np.cos(theta),np.sqrt(1-z*z)*np.sin(theta),z]).T
def find(alias):return next((r for r in rows if alias in r['aliases']),None)
parents={k:find(k) for k in ['RA608','RA02','R501','DE05','Glue_08','BP518_S','H5617']}
def choose(r):
 fam=r['families']
 if 'RA' in fam:return 'RA608'
 if 'DE' in fam:return 'DE05'
 if 'CS' in fam:return 'Glue_08'
 if 'FAD region' in fam:return 'BP518_S'
 if 'E05 / fragment' in fam:return 'H5617'
 return None
def draw(m,match,path):
 Chem.rdDepictor.Compute2DCoords(m)
 new=[a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in match];colors={j:(.65,.23,.72) for j in new}; colors.update({j:(.11,.64,.60) for j in match})
 d=rdMolDraw2D.MolDraw2DSVG(330,220);d.drawOptions().clearBackground=False
 d.DrawMolecule(m,highlightAtoms=list(colors),highlightAtomColors=colors);d.FinishDrawing();path.write_text(d.GetDrawingText())
for r in rows:
 if r['pose']:
  pos=np.array([a[:3] for a in r['pose']['atoms']]);el=[a[3] for a in r['pose']['atoms']];lr=np.array([{'C':1.7,'N':1.55,'O':1.52,'S':1.8,'F':1.47,'P':1.8,'Cl':1.75,'Br':1.85}.get(e,1.7) for e in el])+1.4
  panel=[]
  for j,e in enumerate(el):
   if e not in ('N','O','S','P'):continue
   d=np.linalg.norm(protein-pos[j],axis=1);k=int(d.argmin());near=patoms[k];samples=pos[j]+lr[j]*dirs
   others=np.arange(len(pos))!=j;inside=np.any(np.linalg.norm(samples[:,None,:]-pos[others][None,:,:],axis=2)<lr[others][None,:],axis=1);free=~inside
   local=d<lr[j]+prot_r;bound=free&~np.any(np.linalg.norm(samples[:,None,:]-protein[local][None,:,:],axis=2)<prot_r[local][None,:],axis=1)
   area=4*math.pi*lr[j]**2;polar_idx=np.array([a[3] in ('N','O','S') for a in patoms]);polard=np.where(polar_idx,d,np.inf);kp=int(polard.argmin());pn=patoms[kp]
   panel.append({'atom':j+1,'element':e,'isolated_A2':round(area*free.mean(),1),'complex_A2':round(area*bound.mean(),1),'buried_A2':round(area*(free.mean()-bound.mean()),1),'nearestProtein':f'{near[4]}:{near[5]} {near[6]} {near[7]}','minDistance':round(float(d[k]),2),'nearestPolar':f'{pn[4]}:{pn[5]} {pn[6]} {pn[7]}','minPolarDistance':round(float(polard[kp]),2)})
  r['polarAudit']=panel
 parentid=choose(r);parent=parents.get(parentid)
 if not parent:continue
 pm=Chem.MolFromSmiles(parent['smiles']);m=Chem.MolFromSmiles(r['smiles'])
 # Exact element/bond graph common substructure. No pharmacophore, exit-vector, pose or chemical equivalence claim.
 mcs=rdFMCS.FindMCS([pm,m],timeout=1,ringMatchesRingOnly=True,completeRingsOnly=True,atomCompare=rdFMCS.AtomCompare.CompareElements,bondCompare=rdFMCS.BondCompare.CompareOrderExact)
 if mcs.canceled or mcs.numAtoms<3:continue
 q=Chem.MolFromSmarts(mcs.smartsString);pa=pm.GetSubstructMatch(q);ma=m.GetSubstructMatch(q)
 if not pa or not ma:continue
 base=r['key'];draw(pm,set(pa),a/(base+'-parent.svg'));draw(m,set(ma),a/(base+'-candidate.svg'))
 r['comparison']={'parent':parentid,'parentKey':parent['key'],'nShared':mcs.numAtoms,'candidateHeavy':m.GetNumHeavyAtoms(),'parentHeavy':pm.GetNumHeavyAtoms(),'parentImage':'assets/'+base+'-parent.svg','candidateImage':'assets/'+base+'-candidate.svg','dMW':round(r['mw']-parent['mw'],2),'dTPSA':round(r['tpsa']-parent['tpsa'],2),'dLogP':round(r['logp']-parent['logp'],2),'dHBA':int(rdMolDescriptors.CalcNumHBA(m)-rdMolDescriptors.CalcNumHBA(pm)),'dHBD':int(rdMolDescriptors.CalcNumHBD(m)-rdMolDescriptors.CalcNumHBD(pm))}
(p/'leads.json').write_text(json.dumps(rows,separators=(',',':')))
print('verified exact-scaffold comparisons',sum('comparison' in r for r in rows),'polar geometry records',sum('polarAudit' in r for r in rows))
