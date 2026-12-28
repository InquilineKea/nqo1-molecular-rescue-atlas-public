import json,csv,pathlib,collections,numpy as np
p=pathlib.Path('dist/data');s=pathlib.Path('source-data/v4')
def tbl(f,delimiter=','):return list(csv.DictReader((s/f).open(),delimiter=delimiter))
idx=json.loads((p/'aa-index.json').read_text())
interfaces={}
for mod in idx['models']:
 d=json.loads((p/f"aa-{mod['id']}.json").read_text());A=[a for a in d['atoms'] if a[4]=='A'];B=[a for a in d['atoms'] if a[4]=='B']
 x=np.array([a[:3] for a in A]);y=np.array([a[:3] for a in B]);pairs={}
 for i in range(0,len(x),200):
  dist=np.linalg.norm(x[i:i+200,None,:]-y[None,:,:],axis=2)
  for u,v in zip(*np.where(dist<=4)):
   a=A[i+u];b=B[v];k=(a[4]+':'+str(a[5]),b[4]+':'+str(b[5]));n=dist[u,v]
   if k not in pairs or n<pairs[k]['distance']:pairs[k]={'a':k[0],'b':k[1],'aName':a[6]+' '+a[7],'bName':b[6]+' '+b[7],'p':a[:3],'q':b[:3],'distance':round(float(n),3)}
 interfaces[mod['id']]={'count':len(pairs),'contacts':sorted(pairs.values(),key=lambda x:x['distance']),'nA':len(set(a for a,b in pairs)),'nB':len(set(b for a,b in pairs))}
 print(mod['id'],len(pairs))
out={'interfaces':interfaces,'lysineASA':tbl('lysine_ASA.tsv','\t'),'dubtac':tbl('DUBTAC_exit.tsv','\t'),'siteEvidence':tbl('F6_F7_site_evidence.csv'),'ctdSites':tbl('F6_F7_CTD_sites.csv'),'degronDirect':tbl('degron_direct_shielding.csv'),'lowmode':tbl('lowmode_summary.csv')}
(p/'proteostasis.json').write_text(json.dumps(out,separators=(',',':')))
