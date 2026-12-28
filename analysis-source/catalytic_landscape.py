#!/usr/bin/env python3
"""Derive compact, source-bound geometry comparisons; not a catalytic rate or docking model."""
import json, math
from pathlib import Path
D=Path(__file__).parent/'dist/data'
c=json.loads((D/'catalysis.json').read_text());inter=json.loads((D/'interference.json').read_text())
leads=json.loads((D/'leads.json').read_text())
q=json.loads((D/'quantum-redox.json').read_text())
sub=lambda a,b:[x-y for x,y in zip(a[:3],b[:3])]
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
cross=lambda a,b:[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
norm=lambda a:math.sqrt(dot(a,a))
ang=lambda a,b:math.degrees(math.acos(min(1,max(0,abs(dot(a,b)/(norm(a)*norm(b))))))) if norm(a)*norm(b)>1e-9 else None
ringF={'N1','C2','O2','N3','C4','O4','C4X','N5','C5X','C6','C7','C7M','C8','C8M','C9','C9A','N10','C10'}
ringN={'N1N','C2N','C3N','C4N','C5N','C6N','C7N','O7N','N7N'}
def local_plane(atoms,names):
 a,b,c=[next(x for x in atoms if x[4]==n) for n in names]
 return cross(sub(b,a),sub(c,a))
def select_lig(m,name,chain,alt):
 return next((x['atoms'] for x in m['ligands'] if x['name']==name and x['chain']==chain and (not alt or all(a[5]==alt for a in x['atoms']))),[])
def stage(m):
 if m.startswith('1DXO'):return 'quinone'
 if m.startswith(('8RFM','9EZR','9ID0','9EZT')):return 'donor'
 return 'empty'
def classification(m):
 if m.startswith('9EZQ'):return 'XFEL unmixed'
 if m.startswith('9EZR'):return 'XFEL 0.3 s extended'
 if m.startswith('9ID0'):return 'XFEL 0.3 s folded'
 if m.startswith('9EZT'):return 'XFEL 1.2 s mixed'
 return 'Static crystal'
sites=[]
for m in c:
 for s in m['sites']:
  f=select_lig(m,'FAD',s['chain'],None)
  ligand=select_lig(m,s['ligand'],s['ligandChain'],s['ligandAltloc']) if s['ligand'] else []
  plane=local_plane(f,['N5','C4X','C5X'])
  approach=ringang=None
  if s['target']:
   assert f and ligand
   assert any(a[:5]==s['target'][:5] for a in ligand)
   assert abs(norm(sub(s['n5'],s['target']))-s['distance'])<.002
   approach=90-ang(plane,sub(s['target'],s['n5']))
   ringang=ang(plane,local_plane(ligand,['C3N','C4N','C5N'] if s['ligand']=='NAD' else ['C1','C2','C3']))
  fRMS=[r['loopRMSD'] for r in inter['frames'] if r['id'].startswith(m['id']+'-')]
  sites.append({'id':m['id']+':'+s['chain'],'model':m['id'],'pdb':m['pdb'],'condition':classification(m['id']),'chain':s['chain'],'stage':stage(m['id']),'ligand':s['ligand'],'ligandChain':s['ligandChain'],'alt':s['ligandAltloc'],'occupancy':s['ligandOccupancy'],'dist':s['distance'],'target':s['target'],'n5':s['n5'],'approach':round(approach,3) if approach is not None else None,'planeAngle':round(ringang,3) if ringang is not None else None,'contacts':s['contacts'],'loopRMSD':fRMS,'fadAtoms':[a[:5] for a in f if a[4] in ringF],'ligandAtoms':[a[:5] for a in ligand if s['ligand']=='DQN' or a[4] in ringN]})
metrics={}
for key,lead in inter['leads'].items():
 row=next(x for x in leads if x['key']==key)
 metrics[key]={'name':lead['id'],'site':lead['site'],'frames':{}}
 for fr,a in lead['frames'].items():
  metrics[key]['frames'][fr]={k:{z:v.get(z) for z in ['minDistance','maxOverlap','hardOverlapPairs']} if v else None for k,v in a.items() if k in ['substrate','fad','loop']}
# Same chemical states and pathway IDs only; assert matching source reaction descriptions.
pairs=[]
for deprot in [False,True]:
 prefix='flavin-deprot/' if deprot else 'flavin-'
 d1=next(d for d in q['datasets'] if d['id']==prefix+'GFN1-xTB.water.json')
 d2=next(d for d in q['datasets'] if d['id']==prefix+'GFN2-xTB.water.json')
 assert set(r['id'] for r in d1['rows'])==set(r['id'] for r in d2['rows'])
 for path in sorted(set(r['id'].rsplit('-',1)[0] for r in d1['rows'])):
  records=[]
  for i in range(3):
   a=next(r for r in d1['rows'] if r['id']==path+'-'+str(i)); b=next(r for r in d2['rows'] if r['id']==a['id'])
   assert a['label']==b['label'],(a,b)
   records.append({'label':a['label'],'GFN1':a['values'],'GFN2':b['values']})
  for method in ['GFN1','GFN2']:
   for opt in ['relaxed','frozen']:
    v=[r[method][opt] for r in records]
    if all(isinstance(x,(int,float)) for x in v):assert abs(sum(v[:2])-v[2])<.002
  pairs.append({'key':path,'state':'deprotonated' if deprot else 'neutral','title':records[0]['label'].split(' · ')[0],'records':records,'sources':[d1['source']['url'],d2['source']['url']]})
out={'schema':'quantitative-catalytic-landscape-1','sites':sites,'interference':metrics,'pathways':pairs,'scope':{'sites':len(sites),'occupied':sum(x['ligand'] is not None for x in sites),'poses':len(metrics),'pathways':len(pairs)}}
(D/'catalytic-landscape.json').write_text(json.dumps(out,separators=(',',':'),allow_nan=False))
print(out['scope'])
