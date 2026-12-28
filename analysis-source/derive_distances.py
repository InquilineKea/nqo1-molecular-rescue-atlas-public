#!/usr/bin/env python3
"""Saved-coordinate distance traces and explicitly hypothetical crystal-pose reference transfers."""
from pathlib import Path
import json,numpy as np,csv
P=Path(__file__).resolve().parent/'dist/data';D=P/'full-replicas'
index=json.loads((D/'index.json').read_text())
ref=next(x for x in json.loads((P/'catalysis.json').read_text()) if x['id']=='1DXO-AC')
sites=[x for x in json.loads((P/'catalytic-landscape.json').read_text())['sites'] if x['pdb']=='1DXO' and x['stage']=='quinone']
assert len(sites)==2 and all(x['ligand']=='DQN' and x['target'][4]=='C2' for x in sites)
refca={(r['chain'],r['canonical']):np.asarray(ref['atoms'][r['ca']][:3]) for r in ref['residues'] if isinstance(r.get('canonical'),int) and isinstance(r.get('ca'),int)}
def fit(target,source):
 U,_,V=np.linalg.svd((source-source.mean(0)).T@(target-target.mean(0)));d=np.linalg.det(U@V);R=U@np.diag([1,1,d])@V;t=target.mean(0)-source.mean(0)@R
 return R,t,float(np.sqrt(np.mean(np.sum((source@R+t-target)**2,axis=-1))))
def rms(x):return float(np.sqrt(np.mean(np.sum(x*x,axis=-1))))
meta={};series=[]
def add(key,label,group,kind,description):meta[key]={'label':label,'group':group,'kind':kind,'description':description,'unit':'Å'}
for c in 'AB':
 for a,b in [(80,187),(187,271),(80,247),(187,247),(247,271),(161,237)]:
  add(f'{c}:{a}-{b}',f'{c}: {a} ↔ {b} Cα','Landmark distances','observed','Euclidean separation of Cα positions, not bond or binding energy.')
 for r in (80,187,247,271):
  for f in 'CD':
   add(f'FAD{f}-{c}:{r}',f'FAD {f} N5 ↔ {c}:{r} Cα','Cofactor geometry','observed','Actual FAD/FADR N5 to protein Cα distance. No quinone in MD.')
 add(f'{c}:ctd-core',f'{c}: CTD 225–274 ↔ own core 4–220 centroid','CTD geometry','observed','Cα centroid separation.')
 add(f'{c}:ctd-other',f'{c}: CTD 225–274 ↔ other protomer core centroid','CTD geometry','observed','Cα centroid separation.')
 for f in 'CD':add(f'{c}:ctd-FAD{f}',f'{c}: CTD centroid ↔ FAD {f} N5','CTD geometry','observed','Cα centroid vs actual N5.')
for a,b in [(161,237),(160,238),(238,159),(263,262),(159,238),(187,187),(271,271),(80,80),(247,247)]:add(f'A:{a}-B:{b}',f'A:{a} ↔ B:{b} Cα','Dimer seam','observed','Actual interprotomer Cα separation.')
add('ctd-ctd','CTD A centroid ↔ CTD B centroid','CTD geometry','observed','Cα centroid separation of residues 225–274.')
add('core-core','Core A centroid ↔ core B centroid','Dimer seam','observed','Cα centroid separation of residues 4–220.')
add('fad-fad','FAD C N5 ↔ FAD D N5','Cofactor geometry','observed','Actual FAD/FADR N5 to N5.')
for f in 'CD':
 add(f'quinone-{f}',f'FAD {f} N5 ↔ transferred crystal DQN C2','Quinone reference (not simulated)','reference transfer','Actual FAD/FADR N5 paired with a rigidly transferred experimental 1DXO DQN atom C2. Transform fit to the protein stable core, not to FAD. DQN was absent from the simulation.')
for rec in index['replicas']:
 key=rec['key'];m=json.loads((D/(key+'.json')).read_text());X=np.fromfile(D/m['coordinates'],dtype='<f4').reshape(m['productionFrames'],m['nAtoms'],3).astype(float)
 ca={(a['chain'],a['resn']):j for j,a in enumerate(m['atoms']) if not a['isFad'] and a['name']=='CA'}
 n5={a['chain']:j for j,a in enumerate(m['atoms']) if a['isFad'] and a['name']=='N5'};assert set(n5)=={'C','D'}
 def get(a):return X[:,ca[a]]
 def centroid(c,lo,hi):return X[:,[j for (ch,n),j in ca.items() if ch==c and lo<=n<=hi]].mean(1)
 def dist(a,b):return np.linalg.norm(a-b,axis=1).round(5).tolist()
 v={};ctd={c:centroid(c,225,274) for c in 'AB'};core={c:centroid(c,4,220) for c in 'AB'}
 for c in 'AB':
  for a,b in [(80,187),(187,271),(80,247),(187,247),(247,271),(161,237)]:v[f'{c}:{a}-{b}']=dist(get((c,a)),get((c,b)))
  for r in (80,187,247,271):
   for f in 'CD':v[f'FAD{f}-{c}:{r}']=dist(X[:,n5[f]],get((c,r)))
  v[f'{c}:ctd-core']=dist(ctd[c],core[c]);v[f'{c}:ctd-other']=dist(ctd[c],core['B' if c=='A' else 'A'])
  for f in 'CD':v[f'{c}:ctd-FAD{f}']=dist(ctd[c],X[:,n5[f]])
 for a,b in [(161,237),(160,238),(238,159),(263,262),(159,238),(187,187),(271,271),(80,80),(247,247)]:v[f'A:{a}-B:{b}']=dist(get(('A',a)),get(('B',b)))
 v['ctd-ctd']=dist(ctd['A'],ctd['B']);v['core-core']=dist(core['A'],core['B']);v['fad-fad']=dist(X[:,n5['C']],X[:,n5['D']])
 # Match reference dimer chain permutation based on stable core Cα fit to first saved frame.
 trials=[]
 for mapping in ({'A':'A','C':'B'},{'A':'B','C':'A'}):
  matches=[(rc,cn,mapping[rc]) for rc,cn in refca if 4<=cn<=220 and not(57<=cn<=66 or 127<=cn<=134 or 180<=cn<=195) and (mapping[rc],cn) in ca]
  a=np.array([refca[(rc,n)] for rc,n,c in matches]);b=np.array([ca[(c,n)] for rc,n,c in matches]);R,t,error=fit(X[0,b],a);trials.append((error,mapping,a,b,R,t))
 error,mapping,a,b,R,t=min(trials,key=lambda r:r[0]);assert len(a)>340 and error<3,('crystal mapping failed',key,error)
 # Select fixed bijection of crystal sites to actual two FAD N5 positions.
 ma=np.stack([np.asarray(s['n5'][:3])@R+t for s in sites]);actual=np.stack([X[0,n5[f]] for f in 'CD']);perm=['C','D'] if np.linalg.norm(ma-actual)<=np.linalg.norm(ma-actual[::-1]) else ['D','C'];assert np.max(np.linalg.norm(ma-np.stack([X[0,n5[f]] for f in perm]),axis=1))<6
 refs=[];qcoords={f:[] for f in 'CD'};qdist={f:[] for f in 'CD'};fits=[]
 for i in range(len(X)):
  R,t,err=fit(X[i,b],a);fits.append(err)
  for s,f in zip(sites,perm):
   target=np.asarray(s['target'][:3])@R+t;lig=np.asarray([xx[:3] for xx in s['ligandAtoms']])@R+t
   qdist[f].append(round(float(np.linalg.norm(target-X[i,n5[f]])),5))
   radii={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80,'H':1.20}
   allrad=np.array([radii.get(x['element'],1.70) for x in m['atoms']]);lrad=np.array([radii.get(str(xx[3]),1.70) for xx in s['ligandAtoms']]);dd=np.linalg.norm(lig[:,None,:]-X[i,None,:,:],axis=-1);ov=lrad[:,None]+allrad[None,:]-dd;hard=int(np.sum(ov>.60))
   qcoords[f].append({'target':target.round(4).tolist(),'atoms':[[*p.round(4).tolist(),str(xx[3]),str(xx[4])] for p,xx in zip(lig,s['ligandAtoms'])],'hardOverlapPairs':hard,'nearestHeavyAtomDistance_A':round(float(dd.min()),4),'referenceGate':'held overlap' if hard else 'no hard overlap in rigid reference geometry'})
 for s,f in zip(sites,perm):refs.append({'fadChain':f,'crystalSite':s['id'],'experimentalDistance_A':s['dist'],'targetName':'DQN C2'})
 for f in 'CD':v['quinone-'+f]=qdist[f]
 assert set(v)==set(meta) and all(len(x)==40 and np.isfinite(x).all() for x in v.values())
 series.append({'key':key,'archive':m['archive'],'times':[f['time_ps'] for f in m['frames']],'values':v,'quinoneReference':{'chainMapping':mapping,'fitCoreResidues':len(a),'fitRMSD_A':np.round(fits,5).tolist(),'sites':refs,'placements':qcoords}})
 print(key,'crystal fit',round(min(fits),3),round(max(fits),3),'transferred DQN ranges',[[round(min(qdist[f]),3),round(max(qdist[f]),3)] for f in 'CD'])
out={'schema':1,'metricDefinitions':meta,'replicas':series,'referenceSource':'https://www.rcsb.org/structure/1DXO','warning':'No quinone was included in any of the 17 solvated MD systems. DQN distances are hypothetical rigid crystal reference transfers, not occupancy, kinetics, or observed bound substrate motion.'}
(D/'distances.json').write_text(json.dumps(out,separators=(',',':')))
with (D/'distances.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['replica','time_ps',*meta])
 for r in series:
  for i,t in enumerate(r['times']):w.writerow([r['key'],t,*[r['values'][k][i] for k in meta]])
print(len(meta),'distance estimands across',len(series)*40,'saved frames.')
