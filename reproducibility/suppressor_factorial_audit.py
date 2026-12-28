"""Conditional four-corner interaction on cached trajectory descriptors.
Separate independently resampled trajectories; no paired-time assumptions.
"""
from pathlib import Path
import json,numpy as np,csv,os
D=Path(os.environ.get('NQO1_ATLAS_ROOT',Path(__file__).resolve().parent.parent))/'dist/data/full-replicas/matched-core-audit'
p=json.loads((D/'audit.json').read_text());rs=p['records'];rng=np.random.default_rng(18780247);n=1200
def draw(x,L):
 i=((rng.integers(0,40,size=(n,int(np.ceil(40/L))))[:,:,None]+np.arange(L))%40).reshape(n,-1)[:,:40]
 return np.median(x[i],1)
def ix(s,g):return next(r for r in rs if r['redox']=='oxidized' and r['seed']==s and r['genotype']==g)
corners=['P187S_5EA2_holo','P187S_H80R_holo','P187S_E247Q_holo','P187S_H80R_E247Q_holo'];results=[]
for seed in [12217,84743]:
 rec=[ix(seed,g) for g in corners]
 for mode in ['strict-dimer','broad-dimer','local-A','local-B']:
  for metric in ['ctdOwnStart','ctdCommonWT']:
   x=[np.array(r['align'][mode][metric]['timeSeries']) for r in rec];y=[float(np.median(v)) for v in x];J=y[3]-y[1]-y[2]+y[0]
   bounds={}
   for L in [4,8,12]:
    z=[draw(v,L) for v in x];v=z[3]-z[1]-z[2]+z[0];bounds[str(L)]=np.quantile(v,[.025,.975]).tolist()
   results.append({'seed':seed,'alignment':mode,'metric':metric,'corners':dict(zip(['00','10 H80R','01 E247Q','11 double'],y)),'J_A':J,'block95_A':bounds})
p['factorial']={'note':'Oxidized-only 2×2 suppressor contrast, J=y11−y10−y01+y00 (Å), four conditional medians. For a displacement to minimize, J<0 is extra reduction; J>0 less-than-additive reduction. Each individual trajectory sampled independently in circular blocks. Descriptive construct-level interaction, not energetic epistasis or experimental rescue. Reduced double absent.','rows':results}
(D/'audit.json').write_text(json.dumps(p,separators=(',',':'),allow_nan=False))
with (D/'factorial.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['seed','alignment','metric','P187S','H80R','E247Q','double','J_A','block8_low','block8_high'])
 for r in results:w.writerow([r['seed'],r['alignment'],r['metric'],*r['corners'].values(),r['J_A'],*r['block95_A']['8']])
for r in results:
 if r['metric']=='ctdOwnStart':print(r['seed'],r['alignment'],round(r['J_A'],4),[round(y,4) for y in r['block95_A']['8']])
