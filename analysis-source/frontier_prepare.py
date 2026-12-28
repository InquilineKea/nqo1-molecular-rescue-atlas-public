"""Reconcile rescue-vs-inhibition axis data by full exact standard InChIKey.
Every compact axis is derived from existing archived numerical records; no new predictions."""
import json, hashlib, statistics, math
from pathlib import Path
P=Path('dist/data')
def load(n): return json.loads((P/f'{n}.json').read_text())
leads=load('leads'); to=load('toxicology'); it=load('interference'); en=load('ensemble-audit'); pr=load('proteostasis'); wp=load('wordpress-atlas')
profile={x['name']:x['inchikey'] for x in wp['compoundProfiles'] if x.get('inchikey')}
lowmode={profile[x['target']]:x for x in pr['lowmode'] if x['target'] in profile and x['state']=='lig_present'}
torsion={profile[x['compound']]:x for x in wp['torsionProfiles'] if x['compound'] in profile}
emap={x['key']:x for x in en['leads']}
ld={x['key']:x for x in leads}
allkeys=list(dict.fromkeys([*ld,*to['byKey']]))
def num(x):
 try:
  if isinstance(x,bool) or x is None or x=='': return None
  y=float(x)
  return y if math.isfinite(y) else None
 except (ValueError,TypeError):return None
def med(x):return round(statistics.median(x),4)
def rangev(values,fn,note=''):
 if not values:return None
 return {'value':fn(values),'min':min(values),'max':max(values),'n':len(values),'note':note}
def summary(r,kind):
 f=[v[kind] for v in r.get('frames',{}).values() if v.get(kind)]
 if not f:return {}
 n=len(f); passes=sum(x['hardOverlapPairs']==0 for x in f)
 return {kind+'Clear':{'value':100*passes/n,'n':n,'pass':passes,'note':'Hard-overlap-free reference mappings'},kind+'Gap':rangev([x['minVdwGap'] for x in f],min,'Worst surface clearance across mappings'),kind+'Contacts':rangev([x['closeLeadAtoms'] for x in f],statistics.median,'Median number of ligand atoms near '+kind)}
rows=[]
for k in allkeys:
 l=ld.get(k,{}); t=to['byKey'].get(k,{}); i=it['leads'].get(k,{}); e=emap.get(k,{}); m=l.get('metrics',{}); lo=lowmode.get(k); tor=torsion.get(k)
 axes={}
 for kind in ('substrate','fad','loop'):axes.update(summary(i,kind))
 if i.get('archiveFad'):axes['nativeFadDistance']={'value':i['archiveFad']['minDistance'],'n':1,'note':'Archived exact ligand and FAD geometry; no direction of benefit'}
 for g,frames in e.get('groups',{}).items():
  for a in ('global','local'):
   q=[v[a] for v in frames]
   if not q:continue
   passed=sum(v['hard']==0 for v in q)
   axes[g+'_'+a+'Clear']={'value':100*passed/len(q),'pass':passed,'n':len(q),'note':'Hard-overlap-free rigid transfers, not ligand trajectories'}
   axes[g+'_'+a+'Gap']=rangev([v['minGap'] for v in q],min,'Worst surface gap in recovered checkpoints')
   total=len(e.get('referenceContacts',[]))
   if total:axes[g+'_'+a+'Retention']=rangev([100*v['retained']/total for v in q],med,'Median % of reference residue contacts retained')
  axes[g+'_Shift']=rangev([v['poseShift'] for v in frames],med,'Rigid ligand displacement due to local fit, descriptive')
 if lo:
  assert profile[lo['target']]==k
  for ax,field in [('shieldCTD','d_CTD_Hyd_Shield_vs_Base'),('shieldNZ','d_K271_NZ_Shield_vs_Base'),('shieldSC','d_K271_SC_Shield_vs_Base'),('shieldLoop','d_Loop127_134_BB_Shield')]:
   v=num(lo.get(field))
   if v is not None:axes[ax]={'value':v,'n':int(lo['n_conf']),'note':'Archived ligand-removed baseline mean minus LowMode ligand-present conformer mean (positive = shielding); variable conformer count, not lifetime'}
 if tor:axes['torsionRMSE']={'value':tor['rmse'],'n':len(tor['angles']),'note':tor['method']+'; distinct model systems; not comparable safety evidence'}
 # Gate values are archived labels, not validated force fields.
 gate={f:m.get('Rigid_gate_'+f) for f in ('tether015','Amber10','strictFrozen') if m.get('Rigid_gate_'+f) is not None}
 for ax in ('DILI','AMES','hERG','ClinTox','BBB_Martins','PAMPA_NCATS'):
  vals=[num(r.get('values',{}).get(ax)) for r in t.get('publicRecords',[])]
  vals=[v for v in vals if v is not None]
  if vals:axes['tx_'+ax]=rangev(vals,min if ax in ('BBB_Martins','PAMPA_NCATS') else max,'Exact-submission recorded extreme; archived model checkpoint unverified')
 alerts=[]
 for r in t.get('moeRecords',[]):
  for ax in ('reactive','mutagenic'):
   v=num(r.get('values',{}).get(ax))
   if v is not None and v>0:alerts.append(f"{r.get('sourceName',r.get('id','MOE'))}: {ax}={v}")
 row={'key':k,'id':l.get('id',t.get('name',k)),'aliases':list(dict.fromkeys((l.get('aliases') or [])+(t.get('aliases') or []))),'family':(l.get('families') or ['ADMET archive only']), 'site':e.get('site',i.get('site','')),'pose':bool(l.get('pose')),'archiveOnly':k not in ld,'axes':axes,'gate':gate,'alerts':alerts,'toxCounts':{f:len(t.get(f,[])) for f in ('publicRecords','moeRecords','rowanOnly','wordpressRecords')},'toxModel':'Archived ADMET-AI checkpoint not verified','toxAllRepeatStrict':t.get('allRepeatStrict'),'lowMode':lo and {'target':lo['target'],'n':int(lo['n_conf']),'baselineN':8},'torsion':tor and {'name':tor['compound'],'method':tor['method'],'n':len(tor['angles']),'rmse':tor['rmse']},'hasDirectTurnover':False}
 rows.append(row)
assert len(rows)==len(set(x['key'] for x in rows))
assert sum(x['pose'] for x in rows)==56
assert len(lowmode)==9
result={'schema':1,'sources':{f:hashlib.sha256((P/f'{f}.json').read_bytes()).hexdigest() for f in ['leads','toxicology','interference','ensemble-audit','proteostasis','wordpress-atlas']},'groups':[{'key':x['key'],'label':x['label'],'times':x['times']} for x in en['groups']],'rows':rows}
(P/'frontier.json').write_text(json.dumps(result,separators=(',',':')))
print('rows',len(rows),'pose',sum(x['pose'] for x in rows),'low mode',len(lowmode),'torsion',len(torsion))
for k in ['substrateClear','fadClear','loopClear','oxP_localClear','oxP_globalClear','shieldNZ','tx_DILI','torsionRMSE']:
 a=[r['axes'][k] for r in rows if k in r['axes']]
 print(k,len(a),min(x['value'] for x in a),max(x['value'] for x in a))
