"""Cache-only cross-space triage. Reanalyze archived summary features; no simulations,
mutation energies, docking, or measured intervention effects."""
import json, pathlib, collections, itertools, hashlib
import numpy as np,pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
p=pathlib.Path('dist/data');s=pathlib.Path('source-data')
df=pd.read_csv(s/'FRAMES.csv');null=pd.read_csv(s/'null_results.csv')
# Per replica summaries, never treat frames as independent. Time windows 155..350 ps.
metrics={'CTD RMSD Å':['A_ctd_rmsd_A','B_ctd_rmsd_A'],'K271 NZ SASA Å²':['A_K271_NZ_sasa_A2','B_K271_NZ_sasa_A2'],'Entrance loop RMSD Å':['A_loop127_rmsd_A','B_loop127_rmsd_A'],'FAD N5–loop distance Å':['A_N5_loop127_A','B_N5_loop127_A'],'Core–CTD contact fraction':['core_CTD_contacts_fraction'],'Interprotomer contact fraction':['interprotomer_contacts_fraction']}
groups={}
for (rx,g,se),d in df.groupby(['redox','genotype','seed']):
 groups[(rx,g,int(se))]={m:float(d[cols].mean(axis=1).median()) for m,cols in metrics.items()}
summary=[{'redox':rx,'genotype':g,'seed':se,'metrics':v} for (rx,g,se),v in groups.items()]
# Double-suppressor finite difference (P187S is 00). Oxidized only, same reported seed, point-summary contrast.
contrasts=[]
for se in sorted(df.seed.unique()):
 names=['P187S_5EA2_holo','P187S_H80R_holo','P187S_E247Q_holo','P187S_H80R_E247Q_holo']
 vv=[groups.get(('oxidized',g,int(se))) for g in names]
 if any(x is None for x in vv):continue
 for m in metrics:
  y=[x[m] for x in vv]
  contrasts.append({'seed':int(se),'metric':m,'corners':y,'interaction':y[3]-y[1]-y[2]+y[0]})
# Prespecified operator protocol: regional summary features only, training-seed scaling and
# reciprocal whole-seed held-out prediction. 1 frame = 5ps. No fit to an intervention.
ops=[]; cols=list(metrics.keys())
for (rx,g),d in df.groupby(['redox','genotype']):
 seeds=sorted(d.seed.unique())
 if len(seeds)!=2:continue
 vals={int(se):np.stack([d[d.seed==se].sort_values('time_ps')[metrics[m]].mean(axis=1).values for m in cols],axis=1) for se in seeds}
 for lag in [1,2,4]:
  for alpha in [.1,1.,10.]:
   folds=[]
   for train,test in [seeds,seeds[::-1]]:
    u=vals[int(train)];v=vals[int(test)];mu=u.mean(0);sd=np.maximum(u.std(0),1e-8)
    u=(u-mu)/sd;v=(v-mu)/sd;X=u[:-lag];Y=u[lag:];xx=np.column_stack([X,np.ones(len(X))]);pen=np.diag([alpha]*len(cols)+[0]);coef=np.linalg.solve(xx.T@xx+pen,xx.T@Y)
    A=coef[:-1].T
    pred=v[:-lag]@coef[:-1]+coef[-1]
    mse=np.mean((v[lag:]-pred)**2);base=np.mean((v[lag:]-v[:-lag])**2);imp=1-mse/max(base,1e-12)
    # Linearized unit impulses, finite horizon 4 steps, purely model sensitivity.
    W=np.zeros((len(cols),len(cols)));power=np.eye(len(cols));resp=[]
    for i in range(len(cols)):
     power=np.eye(len(cols));W=np.zeros_like(A);b=np.eye(len(cols))[:,i:i+1]
     for t in range(4):
      v0=power@b;W+=v0@v0.T;power=A@power
     # projected sensitivity CTD RMSD and K271, not physical binding forces
     resp.append(float(np.trace(W[:2,:2])))
    folds.append({'train':int(train),'test':int(test),'mse':float(mse),'persistence':float(base),'improvement':float(imp),'spectralRadius':float(max(abs(np.linalg.eigvals(A)))),'gramianCTDdiag':resp})
   ops.append({'redox':rx,'genotype':g,'lag_ps':lag*5,'ridge':alpha,'folds':folds,'bothBeat':all(f['improvement']>0 for f in folds),'worstImprovement':min(f['improvement'] for f in folds)})
# No post-hoc best model called independent validation; report full prespecified grid.
# Region topology: structural contact and distances from three crystal/mock states.
frames={}
for k in ['archive','4CF6','5EA2','5FUQ']:
 x=json.loads((p/f'structure-{k}.json').read_text());ca=[a for a in x['atoms'] if a[7]=='CA'];chain=x['chains'];coords=np.array([a[:3] for a in ca]);dist=np.linalg.norm(coords[:,None,:]-coords[None,:,:],axis=2)
 # Region mapping homologous chains by display chain index (A/B or A/C); observed canonical offsets already applied.
 sites=[('mutation',186,192),('CTD',225,274),('entrance',127,134),('FAD loop',57,66)]
 rec={}
 for cut in [6,8,10]:
  adj=(dist<=cut)&(dist>0);rec[str(cut)]={}
  for (n1,a,b),(n2,c,e) in itertools.combinations(sites,2):
   u=np.array([a<=i[5]<=b for i in ca]);v=np.array([c<=i[5]<=e for i in ca])
   rec[str(cut)][n1+' ↔ '+n2]=int(adj[np.ix_(u,v)].sum())
 frames[k]={'contacts':rec,'nCA':len(ca)}
# Prior actual ligand-chemistry screening using Morgan similarities to archived E05/E05-associated fragment,
# not a new docking or ligand proposal.
rows=json.loads((p/'leads.json').read_text());gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048);fps={r['key']:gen.GetFingerprint(Chem.MolFromSmiles(r['smiles'])) for r in rows}
frag=next(r for r in rows if 'H5617' in r['aliases'])
sim=[]
for r in rows:
 if r['key']==frag['key']:continue
 sim.append({'id':r['id'],'key':r['key'],'similarity':DataStructs.TanimotoSimilarity(fps[frag['key']],fps[r['key']]),'poseSite':r['pose']['site'] if r['pose'] else None,'family':r['families'],'mw':r['mw']})
sim=sorted(sim,key=lambda r:-r['similarity'])[:16]
# Distinct recurring rows dedup by residue signature; actual coverage, not cavity presence from new simulation.
crypt=pd.read_csv(s/'cryptic.csv')
cr=[]
for signature,d in crypt.groupby('residues'):
 t=d.iloc[0];cr.append({'residues':signature,'sourceRecords':len(d),'sourceModels':d.model.tolist(),'WT':float(t.WT),'P187S':float(t.P187S),'independent_P187S':float(t.independent_P187S),'double_suppressor':float(t.double_suppressor),'fad_overlap':float(t.fad_overlap),'substrate_overlap':float(t.substrate_overlap)})
# Flag RA/DE comparisons by actual geometric metrics and archive scores separately.
pairs=json.loads((p/'matched-pairs.json').read_text());leads={r['key']:r for r in rows}
pout=[]
for pair in pairs:
 if pair['frame']!='same archived receptor':continue
 a,b=leads[pair['parent']],leads[pair['candidate']]
 pout.append({'id':pair['id'],'nativeRmsd':pair['nativeRmsd'],'fitRmsd':pair['alignedRmsd'],'jaccard':pair['contacts']['jaccard'],'site':b['pose']['site'],'candidate':b['id'],'parent':a['id'],'score':b['metrics'].get('Rigid_Holo_S'),'shield':b['metrics'].get('LM_dK271_NZ_Shield'),'scShield':b['metrics'].get('LM_dK271_SC_Shield')})
out={'replicas':summary,'frames':len(df),'metricNames':cols,'geneticContrasts':contrasts,'operators':ops,'priorNulls':null.fillna('').to_dict('records'),'structuralContacts':frames,'fragmentNeighbors':sim,'cryptic':cr,'pairTriage':pout,'sourceHashes':{f:hashlib.sha256((s/f).read_bytes()).hexdigest() for f in ['FRAMES.csv','REPLICA_DISTRIBUTIONS.csv','REGIONAL_DISPLACEMENT_CORRELATION.csv','CONVERGENCE_DIAGNOSTICS.csv','null_results.csv','cryptic.csv']}}
(p/'landscape.json').write_text(json.dumps(out,separators=(',',':'),allow_nan=False))
print(len(summary),'replicas',len(df),'frames',len(ops),'configs',sum(o['bothBeat'] for o in ops),'reciprocal positive; best by genotype')
for k,items in itertools.groupby(sorted(ops,key=lambda o:(o['redox'],o['genotype'])),key=lambda o:(o['redox'],o['genotype'])):
 v=list(items);print(k,max(o['worstImprovement'] for o in v),sum(o['bothBeat'] for o in v))
print('genetic',contrasts)
