"""Offline exact-identity reconciliation of user-supplied ADMET archives. Never predicts new endpoints."""
from pathlib import Path
from collections import defaultdict
from rdkit import Chem
import json,csv,math,hashlib
base=Path('source-data/toxicology'); master=base/'NQO1_MASTER_ADMET'; i6=base/'iter6'
out=Path('dist/data/toxicology.json')
def rows(p,delim=','):
    with open(p,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=delim))
def number(v):
    try:
        n=float(v)
        return n if math.isfinite(n) else None
    except (TypeError,ValueError): return None
def info(s):
    m=Chem.MolFromSmiles(s);assert m is not None,s
    return Chem.MolToInchiKey(m),Chem.MolToSmiles(m,isomericSmiles=True),Chem.GetFormalCharge(m)
leads={r['key']:r for r in json.loads(Path('dist/data/leads.json').read_text())}
for k,l in leads.items():
    assert info(l['smiles'])[0]==k,(k,l['id'])
sources={
 'master':{'title':'NQO1 master ADMET archive (2026-11-27)','url':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','sha256':hashlib.sha256((base/'NQO1_MASTER_ADMET_20261127.tar.gz').read_bytes()).hexdigest(),'model':'Public ADMET-AI / archived checkpoint unverified','note':'101 records in 6 batches. Independent SHA256 transfer backup agrees with archive.'},
 'iter6':{'title':'NQO1 Iteration 6 ADMET handoff (2026-11-28)','url':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','sha256':hashlib.sha256((base/'NQO1_ITER6_ADMET_HANDOFF_20261128.tar.gz').read_bytes()).hexdigest(),'model':'Public ADMET-AI / archived checkpoint unverified','note':'37 initial and 12 repeat records.'},
 'moe':{'title':'Iteration 10 phase2_moe_admet.tsv (2026-12-10 archive)','url':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','model':'MOE descriptors and empirical/structural filters; not ADMET-AI','note':'Same-step identity verified through top10-and-parents SDF and leaderboard.'},
 'moe_identity':{'title':'NQO1 Iteration 10 closed-loop master leaderboard','url':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','note':'Raw input identity and exact microstate.'},
 'moe_sdf':{'title':'Phase 2 top10 and parent SDF','url':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html','note':'Exact structure match, stereochemistry retained.'},
 'rowan':{'title':'Rowan ADME-Tox jobs inventory (14 archived jobs)','url':'https://labs.rowansci.com/folder/214158ff-30a4-4e2f-abe9-ba4c6bed50e6','model':'Rowan ADMET-AI v2 (archive inventory)', 'note':'Exact submitted SMILES and job names only. Numerical results not recovered; must not merge with public predictions.'},
 'method':{'title':'ADMET-AI primary methods paper (2024)','url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC11226862/','note':'Classifications, regression endpoints, DrugBank reference percentiles.'},
 'endpoint_definitions':{'title':'Official ADMET-AI endpoint metadata (current reference; no inference about archived model version)','url':'https://github.com/swansonk14/admet_ai/blob/main/admet_ai/resources/data/admet.csv'},
}
cols=rows(master/'ALL_PUBLIC_PREDICTION_RECORDS.csv')
fields=[k for k in cols[0] if k not in {'record_id','batch','source_id','canonical_isomeric_smiles','inchikey','CIP','source_raw','source_csv_data_row','model','smiles'} and not k.endswith('_drugbank_approved_percentile')]
official={r['id']:r for r in rows(base/'endpoint_metadata.csv')}
toxdir={'DILI':'Higher = greater predicted DILI class signal','AMES':'Higher = greater predicted Ames-positive mutagenicity signal','hERG':'Higher = greater predicted hERG blocker signal','ClinTox':'Higher = greater predicted clinical-toxicity class signal','Carcinogens_Lagunin':'Higher = greater predicted carcinogenicity class signal','Skin_Reaction':'Higher = greater positive skin reaction class signal','LD50_Zhu':'Higher = greater predicted acute toxicity on log(1/(mol/kg)) scale'}
notes={'Pgp_Broccatelli':'P-glycoprotein inhibition classifier, not substrate/efflux classifier. Higher means greater inhibitor-class signal.','BBB_Martins':'Higher = greater predicted BBB penetration class score; not measured CNS exposure.','PAMPA_NCATS':'Higher = greater predicted high-permeability classifier signal; no measured permeability.','HIA_Hou':'Higher = greater predicted intestinal absorption class score.','Bioavailability_Ma':'Higher = greater bioavailability classifier signal; not measured fraction absorbed.','PPBR_AZ':'Percent protein bound; not free plasma concentration.'}
endpoints=[]
for id in fields:
    e=official.get(id,{})
    kind=e.get('task_type','descriptor')
    cat=e.get('category','Physicochemical')
    if cat=='Physicochemical': kind='descriptor'
    direction=toxdir.get(id,'')
    if id.startswith(('NR-','SR-')):direction='Higher = greater predicted assay-positive activity (not clinical risk)'
    elif id.startswith('CYP'):direction='Higher = greater predicted '+('substrate' if 'Substrate' in id else 'inhibitor')+' class signal'
    elif cat=='Absorption' and kind=='classification' and not direction:direction='Higher = greater predicted positive-class score (see endpoint)'
    elif id=='BBB_Martins':direction='Higher = greater predicted BBB-positive classification'
    endpoints.append({'id':id,'label':e.get('name',id),'category':cat,'kind':kind,'unit':e.get('units','—') if kind!='classification' else '0–1 classifier score','direction':direction or 'No universal favorable direction; endpoint-specific interpretation','note':notes.get(id,'Separate model estimate, not an observed assay result.' if cat!='Physicochemical' else 'Calculated physicochemical descriptor.'),'species':e.get('species'),'definitionUrl':e.get('url'),'source':'endpoint_definitions'})
moe_fields=['Weight','SlogP','h_logS','TPSA','h_pKa','h_pKb','b_rotN','lip_druglike','mutagenic','reactive','rsynth','h_charge_7_4','a_acc','a_don','rings']
moe_endpoint_labels={'Weight':'Molecular weight','SlogP':'SlogP','h_logS':'Predicted solubility descriptor','TPSA':'Topological polar surface area','h_pKa':'Acidic pKa descriptor','h_pKb':'Basic pKa descriptor','b_rotN':'Rotatable-bond count','lip_druglike':'Lipinski drug-like flag','mutagenic':'MOE mutagenic filter flag','reactive':'MOE reactive filter flag','rsynth':'Synthetic feasibility descriptor','h_charge_7_4':'Predicted charge at pH 7.4','a_acc':'Acceptor count','a_don':'Donor count','rings':'Ring count'}
moe_ep=[{'id':k,'label':moe_endpoint_labels[k],'category':'MOE structural filters' if k in ['reactive','mutagenic','lip_druglike'] else 'MOE descriptors','kind':'structural_flag' if k in ['reactive','mutagenic','lip_druglike'] else 'descriptor','unit':'Da' if k=='Weight' else 'Å²' if k=='TPSA' else 'binary flag' if k in ['reactive','mutagenic','lip_druglike'] else 'source units','direction':('1 = filter flags this structure; not measured toxicity' if k in ['mutagenic','reactive'] else '1 = matches Lipinski flag; not a safety result' if k=='lip_druglike' else 'No clinical direction inferred'),'note':'Raw MOE output. Flag 0 means that this filter did not flag the input; not proof of safety.' if k in ['mutagenic','reactive'] else 'Source descriptor; not interpreted as a probability.'} for k in moe_fields]
def gate(v,p):
    ids=['BBB_Martins','PAMPA_NCATS','DILI','AMES','hERG','ClinTox']
    strict=all(v.get(k) is not None for k in ids) and v['BBB_Martins']>=.73 and v['PAMPA_NCATS']>=.7 and all(v[k]<=.15 for k in ids[2:])
    broad=all(v.get(k) is not None for k in ['hERG','DILI','Clearance_Hepatocyte_AZ']) and v['hERG']<.25 and (v['DILI']<.45 or (p.get('DILI') is not None and p['DILI']<50)) and v['Clearance_Hepatocyte_AZ']<70
    return {'strictExploratory':strict,'broadStructuralProbe':broad}
by={}
def entry(k,smiles,charge,name):
    if k not in by:
        l=leads.get(k)
        by[k]={'key':k,'name':l['id'] if l else name,'aliases':[],'smiles':l['smiles'] if l else smiles,'charge':charge,'explorerId':l['id'] if l else None,'publicRecords':[],'moeRecords':[],'rowanOnly':[]}
    v=by[k]
    if name not in v['aliases']:v['aliases'].append(name)
    assert v['charge']==charge
    return v
for data_name,source,f,seq in [('master','master',master/'ALL_PUBLIC_PREDICTION_RECORDS.csv',0),('iter6_initial','iter6',i6/'named.csv',1),('iter6_equivalent_SMILES_repeat','iter6',i6/'repeat_named.csv',2)]:
    for i,r in enumerate(rows(f),1):
        k,s,c=info(r['smiles'])
        if 'inchikey' in r:assert r['inchikey']==k and info(r['canonical_isomeric_smiles'])[0]==k
        name=r.get('source_id',r.get('id'))
        x=entry(k,s,c,name)
        v={j:number(r.get(j)) for j in fields};p={j:number(r.get(j+'_drugbank_approved_percentile')) for j in fields}
        assert all(z is not None for z in v.values()),(data_name,i,[j for j,a in v.items() if a is None])
        x['publicRecords'].append({'id':r.get('record_id',data_name+':'+str(i)),'batch':r.get('batch',data_name),'sourceId':source,'sourceName':name,'sourceFile':r.get('source_raw',f.name),'sourceRow':int(r.get('source_csv_data_row',i)),'inputSmiles':r['smiles'],'isCanonicalInput':r['smiles']==s,'values':v,'percentiles':p,'gate':gate(v,p),'sequence':seq*1000+i})
# MOE join names through exact structure-bearing same-step SDF and leaderboard; no name-only joining.
sdf={}
for mol in Chem.SDMolSupplier('source-data/iteration10_top10_and_parents.sdf',removeHs=False):
    assert mol is not None
    name=mol.GetProp('_Name');sdf[name]=Chem.MolToInchiKey(Chem.RemoveHs(mol))
leader={r['id']:r for r in rows('source-data/leaderboard.csv')}
for i,r in enumerate(rows(base/'phase2_moe_admet.tsv','\t'),1):
    name=r['name'];b=leader[name];k,s,c=info(b['smiles'])
    assert k==b['inchikey']==sdf[name] and k in leads
    assert float(b['wash_pH74_charge'])==c
    vals={j:number(r.get(j)) for j in moe_fields}
    # Verify all shared MOE columns agree with corresponding archived raw result.
    for j,val in vals.items():
        if 'MOE_'+j in b: assert abs(float(b['MOE_'+j])-val)<1e-7,(name,j)
    entry(k,s,c,name)['moeRecords'].append({'id':'moe:'+str(i),'sourceId':'moe','sourceName':name,'sourceRow':i,'values':vals,'identityEvidence':['moe_identity','moe_sdf']})
for row in (master/'originals/rowan/NQO1_CNS_candidates.smi').read_text().splitlines():
    if not row.strip():continue
    s,name=row.split();k,s,c=info(s)
    entry(k,s,c,name)['rowanOnly'].append({'name':name,'sourceId':'rowan','status':'Job inventoried; numerical outputs not recovered','inputSmiles':row.split()[0]})
# Additional WordPress matched-pair report identifies exact structures in its companion SMILES table.
# Rounded report rows are neither independent experimental results nor full raw model outputs; keep separate.
wp_path=Path('../nqo1-rescue-v9/.sites-checkout/dist/data/wordpress-atlas.json')
if not wp_path.exists(): wp_path=Path('dist/data/wordpress-atlas.json')
if wp_path.exists():
    wp=json.loads(wp_path.read_text())
    d=next(i for i in wp['documents'] if i['id']==80)
    sources['wp_pair']={'title':d['title'],'url':d['url'],'model':'Public ADMET-AI / rounded WordPress report, checkpoint unverified','note':'Fresh reported 2026-11-29 values for 7 exact SMILES; full raw outputs not recovered. Do not count as new raw records or use as precision beyond 3 reported decimals.'}
    identity={a[0]:a[1] for a in d['tables'][0]['rows']}
    ids=['DILI','AMES','hERG','ClinTox','BBB_Martins','PAMPA_NCATS','CYP1A2_Veith','CYP2C19_Veith','CYP3A4_Veith']
    for i,a in enumerate(d['tables'][1]['rows'],1):
        name=a[0];k,s,c=info(identity[name]);e=entry(k,s,c,name)
        rec={'id':'wp_pair:'+str(i),'sourceId':'wp_pair','sourceName':name,'sourceRow':i,'values':{j:float(v) for j,v in zip(ids,a[1:-1])},'reportedGate':a[-1]}
        e.setdefault('wordpressRecords',[]).append(rec)
    d=next(i for i in wp['documents'] if i['id']==66)
    sources['wp_summary']={'title':d['title'],'url':d['url'],'note':'Reanalysis of the already recovered 150 raw prediction records; its rounded summary is not added as independent records.'}
for e in by.values():e.setdefault('wordpressRecords',[])

# Preferred record per archived policy: prefer most recent verified canonical isomeric input else most recent record; preserve all repeats and spreads.
archived_selected={a['inchikey']:a['selected_record'] for a in rows(master/'MASTER_UNIQUE_MOLECULES.csv')}
for k,x in by.items():
    arr=x['publicRecords']
    if not arr:
        x['preferredRecord']=None;x['repeatRanges']={};x['allRepeatStrict']=None;continue
    seq=max(a['sequence']//1000 for a in arr)
    if seq==0 and k in archived_selected: rec=next(a for a in arr if a['id']==archived_selected[k])
    else: rec=max(arr,key=lambda a:(a['isCanonicalInput'],a['sequence']))
    x['preferredRecord']=rec['id'];x['allRepeatStrict']=all(a['gate']['strictExploratory'] for a in arr)
    x['repeatRanges']={j:{'min':min(a['values'][j] for a in arr),'max':max(a['values'][j] for a in arr),'n':len(arr)} for j in fields if len(arr)>1}
coverage={'explorerKeys':len(leads),'publicRecords':sum(len(a['publicRecords']) for a in by.values()),'publicUnique':sum(bool(a['publicRecords']) for a in by.values()),'matchedPublicKeys':sum(bool(a['publicRecords']) and k in leads for k,a in by.items()),'matchedPublicRecords':sum(len(a['publicRecords']) for k,a in by.items() if k in leads),'matchedMoeKeys':sum(bool(a['moeRecords']) and k in leads for k,a in by.items()),'matchedAnyNumericKeys':sum(bool(a['moeRecords'] or a['publicRecords']) and k in leads for k,a in by.items()),'rowanInventoryJobs':sum(len(a['rowanOnly']) for a in by.values()),'archiveOnlyExactStates':sum(k not in leads for k in by),'wordpressRoundedRecords':sum(len(a['wordpressRecords']) for a in by.values()),'wordpressAdditionalExactStates':sum(bool(a['wordpressRecords']) and not a['publicRecords'] for a in by.values()),'strictAllRepeatKeys':sum(a['allRepeatStrict'] is True for a in by.values())}
missing=[k for k in leads if k not in by or not (by[k]['publicRecords'] or by[k]['moeRecords'])]
res={'schemaVersion':1,'coverage':coverage,'metadata':{'identity':'Full standard InChIKey recomputed by RDKit from archived exact stereochemical SMILES and formal charge checked. Equivalent SMILES records are distinct submissions, not new chemical states. MOE rows independently matched through exact SDF and same-step leaderboard. No scores borrowed across stereoisomers or charge states.','scope':'All 150 actually archived public ADMET-AI predictions from master + Iteration 6, all 18 MOE descriptor rows, full 14-job Rowan inventory (no scores), 7 rounded exact-structure WordPress matched-pair report rows, plus source-only molecules not in original explorer. External archives not found or inaccessible are not inferred.','limits':'Model estimates only; do not use as clinical toxicity probabilities, dose recommendations, safety conclusions, effective CNS exposure or biochemical rescue. DrugBank percentiles are relative to predicted reference values, not assay outcomes; model checkpoint not independently verified. Repeats are equivalent representations, not experimental replicates or uncertainty intervals; no averages or clipping.','strictGate':'Archived exploratory screen only: BBB ≥ 0.73 and PAMPA ≥ 0.70, DILI/AMES/hERG/ClinTox each ≤ 0.15. All repeats marked separately. Not a validated safety gate.','broadGate':'Archived structural-probe gate only: hERG < 0.25, DILI < 0.45 or DILI model percentile < 50, hepatocyte clearance < 70. Not a safety criterion.','moeGate':'MOE structural filters not interchangeable with ADMET-AI classifier values. A zero filter flag is not absence of actual risk.','rowan':'14 listed authenticated jobs, exact submitted SMILES from source inventory; numerical predictions were not present. No new paid jobs.'},'sources':sources,'endpoints':endpoints,'moeEndpoints':moe_ep,'byKey':by,'missingExplorerKeys':missing}
out.write_text(json.dumps(res,separators=(',',':'),allow_nan=False))
print(json.dumps(coverage,indent=2))
for a in by.values():
    if a['allRepeatStrict']:print('strict across available models/submissions:',a['name'],a['key'],len(a['publicRecords']))
