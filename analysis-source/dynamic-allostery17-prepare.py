"""Observed short-trajectory contact/correlation atlas. No forcefield or causal inference."""
import json, math, hashlib
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
P=Path('dist/data')
t=json.loads((P/'trajectory.json').read_text())
p=json.loads((P/'pocket-dynamics.json').read_text())
out={'schema':1,'methods':{
'contacts':'Minimum heavy-atom distance between two residues or an entire FAD; direct C-C contacts are not bonds. Cutoff 4.5 Å, stored all union contacts observed in at least one checkpoint, distance for every frame. Sequential protein neighbors are included and labeled.',
'dcc':'DCC = sum_t dr_i dot dr_j / sqrt(sum_t |dr_i|² sum_t |dr_j|²), using Cα for each residue and geometric centroid for each FAD after the archived common-core alignment. One full short-series sample DCC per state. Leave-one-out min/max is a sensitivity diagnostic, not a confidence interval. No lagged/causal inference.',
'paths':'Illustrative undirected contact-network route, Dijkstra cost = -log(max(0.001, occupancy * |DCC|)) + 0.1, or omit correlation weighting. Not a physical communication path. Includes polymer neighbors.',
'seeds':'Eight matched conditions, two shared-start velocity seeds each; archived 40-frame regional displacement-magnitude Pearson correlations and independently recalculated scalar summary-metric Pearson correlations. Distinct from directional DCC. No equilibrium or statistical significance claim. Robust is descriptive: both seed |r| ≥ threshold with same sign. Window split assesses drift, not an independent validation.',
},'source':t['summarySource'],'groups':[],'seedComparisons':[]}
def dcc(x):
 d=x-x.mean(axis=0)
 f=d.transpose(1,0,2).reshape(x.shape[1],-1)
 norm=np.linalg.norm(f,axis=1); den=norm[:,None]*norm[None,:]
 c=np.divide(f@f.T,den,out=np.zeros_like(den),where=den>1e-12)
 return np.clip(c,-1,1)
def dumps(o):return json.dumps(o,separators=(',',':'),allow_nan=False,default=lambda x:x.item())
extra=P/'native-recovery-coordinate-sets.json'
allgroups=t['coordinateSets']+((lambda z:z['coordinateSets'] if isinstance(z,dict) else z)(json.loads(extra.read_text())) if extra.exists() else [])
for g in allgroups:
 pg=next((q for q in p['groups'] if q['key']==g['key']),None)
 raw=np.fromfile(P/g['coordinates'],dtype='<f4').reshape(g['nFrames'],g['nAtoms'],3)
 x=np.stack([f@np.array(m['fit']['R'])+np.array(m['fit']['t']) for f,m in zip(raw,pg['frames'])]) if pg else raw.astype(np.float64)
 atoms=g['atoms']; nodes=[]; masks=[]; idx={}
 for i,a in enumerate(atoms):
  key='FAD '+a['chain'] if a['isFad'] else f"{a['chain']}:{a['resn']}"
  if key not in idx: 
   idx[key]=len(nodes);nodes.append({'key':key,'chain':a['chain'],'resn':a['resn'],'res':a['res'],'fad':a['isFad']});masks.append([])
  masks[idx[key]].append(i)
 atonode=np.asarray([idx['FAD '+a['chain'] if a['isFad'] else f"{a['chain']}:{a['resn']}"] for a in atoms])
 coord=np.stack([x[:,m,:].mean(axis=1) if n['fad'] else x[:,next(i for i in m if atoms[i]['name']=='CA'),:] for n,m in zip(nodes,masks)],axis=1)
 mat=dcc(coord);loo=np.stack([dcc(np.delete(coord,k,axis=0)) for k in range(len(x))]); pairs=set()
 for f in x:
  q=cKDTree(f).query_pairs(4.5, output_type='ndarray')
  z=np.sort(atonode[q],axis=1);pairs.update(map(tuple,z[z[:,0]!=z[:,1]]))
 edges=[]
 for i,j in sorted(pairs):
  a,b=nodes[i],nodes[j]
  d=np.linalg.norm(x[:,masks[i],None,:]-x[:,None,masks[j],:],axis=-1).min(axis=(1,2))
  occ=np.count_nonzero(d<=4.5)/len(d); assert occ>0
  adj=not a['fad'] and not b['fad'] and a['chain']==b['chain'] and abs(a['resn']-b['resn'])==1
  edges.append([int(i),int(j),round(occ,4),d.round(3).tolist(),round(float(mat[i,j]),4),round(float(loo[:,i,j].min()),4),round(float(loo[:,i,j].max()),4),adj,(d<=4.5).tolist()])
 # dense full matrix int16 normalized; separate from contact graph (includes noncontact pairs)
 filename='dynamic-dcc-'+g['key']+'.i16'; np.round(mat*10000).astype('<i2').tofile(P/filename)
 ls=dcc(coord[:len(x)//2]); rs=dcc(coord[len(x)//2:]) # small n: diagnostic only not exported as all-pairs significance
 e=np.array([[v[0],v[1]] for v in edges])
 metrics={'contacts':len(edges),'persistent':sum(v[2]==1 for v in edges),'interchain':sum(nodes[v[0]]['chain']!=nodes[v[1]]['chain'] and not nodes[v[0]]['fad'] and not nodes[v[1]]['fad'] for v in edges),'fad':sum(nodes[v[0]]['fad'] or nodes[v[1]]['fad'] for v in edges),'looStableContactHigh':sum(abs(v[4])>=.5 and (v[5]>.2 or v[6]<-.2) for v in edges),'halfSignAgreement':float(np.mean(np.sign(ls[e[:,0],e[:,1]])==np.sign(rs[e[:,0],e[:,1]])))}
 out['groups'].append({'key':g['key'],'name':pg['label'] if pg else g.get('name',g['genotype']+' · '+g['redox']),'redox':g['redox'],'genotype':g['genotype'],'seed':g['seed'],'nFrames':len(x),'times':[f['time_ps'] for f in g['frames']],'frameLinks':[f['driveFile'] for f in g['frames']],'nodes':nodes,'nodeLocations':coord.round(3).tolist(),'edges':edges,'dccFile':filename,'coordinateFile':g['coordinates'],'atomCount':g['nAtoms'],'coordinateSHA256':hashlib.sha256((P/g['coordinates']).read_bytes()).hexdigest(),'metrics':metrics})
 # verify independent calculation for fixed selected pairs
 for i,j in list(sorted(pairs))[::max(1,len(pairs)//25)]:
  a=(coord[:,i]-coord[:,i].mean(0)).ravel();b=(coord[:,j]-coord[:,j].mean(0)).ravel()
  assert abs(mat[i,j]-(a@b)/np.linalg.norm(a)/np.linalg.norm(b))<1e-8
 print(g['key'],metrics)
for redox,geno in sorted({(r['redox'],r['genotype']) for r in t['replicas']}):
 rr=sorted([r for r in t['replicas'] if r['redox']==redox and r['genotype']==geno],key=lambda q:q['seed']);assert len(rr)==2
 maps=[{tuple(sorted((r['left'],r['right']))):r['correlation'] for r in q['correlations']} for q in rr]; shared=sorted(set(maps[0])&set(maps[1]))
 def caveat(a,b):
  sa,sb=sorted([a.split('_',1)[1],b.split('_',1)[1]])
  if sa==sb=='core':return 'Rigid-core alignment may force anticorrelation; not independent evidence.'
  if a[0]==b[0] and ((sa,sb)==('ctd','distal') or (sa,sb)==('cleavage','ctd')):return 'Nested or adjacent regions; possible shared-coordinate contribution.'
  return ''
 regional=[dict(left=a,right=b,r=[round(m[a,b],5) for m in maps],caveat=caveat(a,b)) for a,b in shared]
 keys=[k for k,v in rr[0]['frames'][0].items() if k not in {'redox','genotype','seed','time_ps'} and isinstance(v,(float,int))]
 arrays=[np.asarray([[f[k] for k in keys] for f in q['frames']]) for q in rr]
 def corr(a):
  return np.corrcoef(a,rowvar=False)
 cm=[corr(a) for a in arrays]; first=[corr(a[:20]) for a in arrays]; second=[corr(a[20:]) for a in arrays]
 def f(v):return round(float(v),5) if np.isfinite(v) else None
 scalar=[dict(left=keys[i],right=keys[j],r=[f(m[i,j]) for m in cm],half1=[f(m[i,j]) for m in first],half2=[f(m[i,j]) for m in second]) for i in range(len(keys)) for j in range(i+1,len(keys))]
 out['seedComparisons'].append({'redox':redox,'genotype':geno,'seeds':[v['seed'] for v in rr],'frames':[len(v['frames']) for v in rr],'regional':regional,'scalar':scalar,'series':[{k:[f[k] for f in v['frames']] for k in ['time_ps',*keys]} for v in rr]})
 print(redox,geno,'archived regional',len(regional),'concordant .5',sum(min(abs(x) for x in v['r'])>=.5 and v['r'][0]*v['r'][1]>0 for v in regional),'scalar',len(scalar))
out['coordinateReplicas']=[]
for redox,geno in sorted({(r['redox'],r['genotype']) for r in out['groups']}):
 gg=sorted([r for r in out['groups'] if r['redox']==redox and r['genotype']==geno],key=lambda z:z['seed'])
 if len(gg)!=2 or gg[0]['seed']==gg[1]['seed']:continue
 maps=[{n['key']:i for i,n in enumerate(g['nodes'])} for g in gg]
 edges=[{tuple(sorted([g['nodes'][v[0]]['key'],g['nodes'][v[1]]['key']])):v for v in g['edges']} for g in gg]
 joined=[]
 for a,b in sorted(set(edges[0])|set(edges[1])):
  if not all(a in m and b in m for m in maps):continue
  row=[a,b]
  for g,M,E in zip(gg,maps,edges):
   v=E.get((a,b))
   row.append([v[2],v[4],v[5],v[6]] if v else [0,None,None,None])
  joined.append(row)
 out['coordinateReplicas'].append({'redox':redox,'genotype':geno,'keys':[g['key'] for g in gg],'seeds':[g['seed'] for g in gg],'frames':[g['nFrames'] for g in gg],'edges':joined})
 print('coordinate replica pair',redox,geno,'union',len(joined),'both contact',sum(x[2][0]>0 and x[3][0]>0 for x in joined),'both strong rho',sum(x[2][0]>=.5 and x[3][0]>=.5 and x[2][1]*x[3][1]>0 and min(abs(x[2][1]),abs(x[3][1]))>=.5 for x in joined))
(P/'dynamic-allostery17.json').write_text(dumps(out))
