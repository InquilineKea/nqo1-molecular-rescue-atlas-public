"""Build an offline public data snapshot from official HPA and UniProt responses.
Usage: python workbench_context_prepare.py /path/to/raw-dir
Raw dir must contain context13-hpa.json, context13-hpa-tissue.html,
context13-hpa-single+cell.html, context13-hpa-brain.html,
context13-hpa-subcellular.html, context13-uniprot.json.
HTML arrays are directly rendered by official HPA page. No inferred data.
"""
import hashlib,json,pathlib,re,sys
base=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '/tmp')
root=pathlib.Path(__file__).parent
prefix='https://www.proteinatlas.org/ENSG00000181019-NQO1'
def read(name):
    return (base/('context13-'+name)).read_text()
def read_json(name):
    return json.loads(read(name))
def sha(name):
    return hashlib.sha256((base/('context13-'+name)).read_bytes()).hexdigest()
def chart(file,id,unit,label,note):
    s=read(file)
    m=re.search(r'\$\([\'"]#'+re.escape(id)+r'[\'"]\)\.barChart\(',s)
    assert m, (file,id)
    dat,_=json.JSONDecoder().raw_decode(s[m.end():].lstrip())
    vals=[]
    for r in dat:
        val=r.get('value')
        reg=r.get('legend') or (r.get('tooltip','').partition('Organ: ')[2] or '')
        if val is None: val=None
        else: val=float(val)
        vals.append({'label':r['label'],'value':val,'group':reg,'color':r.get('color','#7b98aa'),'url':'https://www.proteinatlas.org'+r['url'] if r.get('url','').startswith('/') else None})
    url=prefix+'/'+{'hpa-tissue.html':'tissue','hpa-single+cell.html':'single+cell','hpa-brain.html':'brain'}[file]
    return {'label':label,'unit':unit,'sourceChart':id,'url':url,'note':note,'rows':vals}
h=read_json('hpa.json');u=read_json('uniprot.json')
assert h['Gene']=='NQO1' and h['Ensembl']=='ENSG00000181019' and 'P15559' in h['Uniprot']
assert u['primaryAccession']=='P15559' and u['sequence']['length']==274
version=re.search(r'"version":"([^"]+)"',read('hpa-tissue.html')).group(1)
datasets={
 'tissue':chart('hpa-tissue.html','RNAChart_52','nTPM','Consensus tissue RNA','HPA + GTEx consensus, 51 tissue categories; population reference, not a personal sample.'),
 'hpa':chart('hpa-tissue.html','RNAChart_150','nTPM','HPA tissue RNA','HPA RNA-seq only; 40 categories reported on the official plot.'),
 'gtex':chart('hpa-tissue.html','RNAChart_151','nTPM','GTEx tissue RNA','GTEx RNA-seq only; 36 categories displayed by HPA.'),
 'cells':chart('hpa-single+cell.html','ctChart_110','nCPM','Single-cell type-group RNA','Official HPA 54-group summary plot; group labels and values copied, not a cell fraction or a per-cell measurement.'),
 'brain':chart('hpa-brain.html','rnaThumb2','nTPM','Brain region RNA','HPA brain-region summary, 11 regions; distinct normalized dataset from the consensus tissue series.'),
 'brainCells':chart('hpa-brain.html','ctChart_103','nCPM','Brain cell-type RNA','HPA brain single-nucleus summary plot; 48 reported categories. Compare only within this assay.'),
 'mann':chart('hpa-tissue.html','proteinChartMS_117','MS intensity','MannLab tissue protein','HPA gene-mapped bulk mass-spectrometry dataset. Intensities are dataset-specific, not absolute concentration. Null values are not plotted as zero.'),
 'ptdb':chart('hpa-tissue.html','proteinChartMS_126','MS intensity','ProteinTalks-DB tissue protein','Official HPA integrated bulk MS dataset (Yue et al. 2026). Its intensity scale is not comparable with MannLab or RNA.'),
}
fields=['RNA tissue specificity','RNA tissue distribution','RNA tissue specific nTPM','RNA single cell type specificity','RNA single cell type distribution','RNA single cell type group specificity','RNA single nuclei brain specificity','RNA single nuclei brain distribution','RNA brain regional specificity','RNA brain regional distribution','RNA tissue cell type enrichment','Protein cell type specificity','Protein cell type specific Intensity','Protein tissue specificity','Protein tissue specific Intensity','Subcellular location','Reliability (IH)','Reliability (IF)','Antibody','Evidence','Subcellular main location']
hsummary={k:h.get(k) for k in fields}
seq=u['sequence']['value']
a=json.loads((root/'dist/data/aa-archive.json').read_text())
mapped={r['n']:r['aa'] for r in a['residues'] if r['chain']=='A'}
mismatch=[(n,aa,seq[n-1]) for n,aa in mapped.items() if aa!=seq[n-1]]
assert mismatch==[(187,'S','P')],mismatch
features=[]
for f in u['features']:
    t=f['type']
    if t in ('Chain','Beta strand','Helix','Turn','Sequence conflict'): continue
    start=f['location']['start'];end=f['location']['end']
    if start['modifier']!='EXACT' or end['modifier']!='EXACT':continue
    s,e=start['value'],end['value']
    ev=f.get('evidences',[])
    alt=f.get('alternativeSequence',{})
    # Short label and paraphrased notes preserve exact feature identity and avoid long copied prose.
    ligand=f.get('ligand',{}).get('name')
    if t=='Binding site':
        label=ligand+' binding'
        note='Canonical binding annotation; residue proximity depends on chosen structure.'
    elif t=='Region':
        label='CTD stability region'
        note='Annotated contribution to apoenzyme conformational stability.'
    elif t=='Natural variant':
        orig=alt.get('originalSequence','?');new='/'.join(alt.get('alternativeSequences',[]))
        label=f'{orig}{s}{new}'
        note='Public sequence variant'
        if s==187:note='Reported loss of function involves impaired cofactor association and faster proteasomal turnover.'
        if f.get('featureCrossReferences'):note+=' ('+', '.join(q['id'] for q in f['featureCrossReferences'])+')'
    elif t=='Mutagenesis':
        label=f"{alt.get('originalSequence','?')}{s}{'/'.join(alt.get('alternativeSequences',[]))} substitution"
        note={105:'Reported altered menadione/NADH and nitrobenzene kinetics; see linked study for context.',129:'Reported interference with TP73 association.',204:'Studied together with substitution at residue 105.'}[s]
    elif t=='Modified residue':
        label='Ser phosphorylation';note='Phosphorylated serine annotation from proteomic evidence.'
    elif t=='Cross-link':
        label='SUMO2 lysine linkage';note='Isopeptide linkage annotation; not an observed occupancy in the archived receptor.'
    elif t=='Alternative sequence':
        label='Alternative sequence · '+ ('isoform 3' if s==102 else 'isoform 2')
        note='Segment annotated as absent from the specified reference isoform.'
    else:
        label=t;note='See UniProt reference.'
    features.append({'type':t,'start':s,'end':e,'label':label,'note':note,'sequence':seq[s-1:e],'canonicalFocus':[f'A:{n}' for n in range(s,e+1) if n in mapped],'evidence':[{'code':q['evidenceCode'],'source':q.get('source'),'id':q.get('id')} for q in ev]})
pdb=[{'id':x['id'],**{p['key'].lower():p['value'] for p in x.get('properties',[])}} for x in u['uniProtKBCrossReferences'] if x['database']=='PDB']
# Public source evidence, not private annotation.
data={'schema':'nqo1-public-context-v1','publicOnly':True,
      'sourceDate':'2026-12-28 UTC','gene':'NQO1','ensembl':h['Ensembl'],
      'hpaRelease':version,'uniprotAccession':'P15559','uniprotEntryVersion':u['entryAudit']['entryVersion'],
      'uniprotLastAnnotation':u['entryAudit']['lastAnnotationUpdateDate'],
      'uniprotLength':u['sequence']['length'],'uniprotMassDa':u['sequence']['molWeight'],
      'uniprotSequence':seq,'hpaSummary':hsummary,'datasets':datasets,'features':features,'pdb':pdb,
      'localization':[{'line':'A-431','expression':419.9,'location':'Cytosol'},{'line':'U-251MG','expression':650.0,'location':'Cytosol'},{'line':'U2OS','expression':160.5,'location':'Cytosol'}],
      'reactionLinks':[{'label':'Quinone + NADH','id':'46160'},{'label':'Quinone + NADPH','id':'46164'},{'label':'Ubiquinone-10 + NADH','id':'61984'},{'label':'Menadione + NADH','id':'69695'}],
      'sources':{'hpa':prefix,'tissue':prefix+'/tissue','singleCell':prefix+'/single+cell','brain':prefix+'/brain','subcellular':prefix+'/subcellular','structure':prefix+'/structure','hpaJSON':'https://www.proteinatlas.org/ENSG00000181019.json','uniprot':'https://www.uniprot.org/uniprotkb/P15559/entry','uniprotJSON':'https://rest.uniprot.org/uniprotkb/P15559?format=json',
                 'hashes':{n:sha(n) for n in ['hpa.json','hpa-tissue.html','hpa-single+cell.html','hpa-brain.html','hpa-subcellular.html','uniprot.json']}},
      'focusMapping':{'alignedArchive':'aa-archive.json','mappedChainA':len(mapped),'mismatch':[list(m) for m in mismatch],'note':'All present chain-A positions match UniProt canonical sequence except the expected P187S edit. Clicking a range selects an actually available position; other frames may omit residues and must not be imputed.'}}
(root/'dist/data/workbench-context.json').write_text(json.dumps(data,ensure_ascii=False,separators=(',',':'))+'\n')
print(version,len(features),len(pdb),{k:len(v['rows']) for k,v in datasets.items()},'NQO1 chain A',len(mapped),'mismatch',mismatch)
