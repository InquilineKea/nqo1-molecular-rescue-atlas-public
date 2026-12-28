"""Audit exact native Move37 system.xml and PDB assets without launching an MD job.

Usage: python native_recovery17_prepare.py /path/to/native-recovery17
Reads downloaded source and provider metadata. Emits compact browser data only.
"""
from pathlib import Path
from collections import Counter
import ast, json, sys, struct, hashlib, xml.etree.ElementTree as ET
import numpy as np
from scipy.spatial import cKDTree
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'dist/data'
RAW=Path(sys.argv[1]).resolve()
def digest(path,algo='sha256'):
    with open(path,'rb') as f:return hashlib.file_digest(f,algo).hexdigest()
catalog=[json.loads(l) for l in (RAW/'catalog.jsonl').read_text().splitlines()]
logs=[json.loads(l) for l in (RAW/'download-log.jsonl').read_text().splitlines()]
metadata={m['id']:m['meta'] for m in json.load(open(RAW/'provider-meta.json'))}
by_path={str(Path(x['path']).relative_to(RAW)):x for x in logs}
sources={}
for rel,entry in by_path.items():
    p=RAW/rel
    m=metadata[entry['f']['id']]
    sha=digest(p); md5=digest(p,'md5')
    assert int(entry['f']['size'])==p.stat().st_size
    assert sha==entry['sha256']
    assert m['sha256_checksum']==sha and m['md5_checksum']==md5, (p,sha,m)
    sources[rel]={'name':p.name,'id':entry['f']['id'],'url':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'+entry['f']['id']+'/view','bytes':p.stat().st_size,'sha256':sha,'md5':md5,'providerHashesMatch':True}
def source(p):return sources[str(p.relative_to(RAW))]
# Extract the previous tested checkpoint parser without running its main code.
ns={'np':np,'struct':struct,'hashlib':hashlib}
mod=ast.parse((ROOT/'trajectory_recover.py').read_text())
for node in mod.body:
    if isinstance(node,ast.FunctionDef) and node.name in ('sha','parse_checkpoint','fit'):
        exec(compile(ast.Module(body=[node],type_ignores=[]),'<trajectory-parser>','exec'),ns)
def parse_atoms(path):
    rows=[]; xyz=[]
    for l in path.read_text().splitlines():
        if l.startswith(('ATOM  ','HETATM')):
            rows.append({'name':l[12:16].strip(),'res':l[17:20].strip(),'chain':l[21],'resid':l[22:27].strip(),'element':l[76:78].strip().upper()})
            xyz.append([float(l[i:i+8]) for i in (30,38,46)])
    return rows,np.asarray(xyz)
def summarize_system(p):
    xml=ET.parse(p/'system.xml').getroot()
    val=json.loads((p/'validation.json').read_text())
    atoms,xyz=parse_atoms(p/'solvated.pdb')
    n=len(atoms); mass=np.array([float(x.get('mass')) for x in xml.find('Particles')])
    nb=next(f for f in xml.find('Forces') if f.get('type')=='NonbondedForce')
    charge=np.array([float(x.get('q')) for x in nb.find('Particles')])
    assert n==len(mass)==len(charge)==val['particles']
    assert abs(charge.sum()-val['charge_e'])<1e-6
    assert len(nb.find('Exceptions'))==val['exceptions']
    box=np.array([[float(v.get(a)) for a in 'xyz'] for v in xml.find('PeriodicBoxVectors')])
    elem=Counter(a['element'] for a in atoms)
    groups={k:np.array([i for i,a in enumerate(atoms) if a['res']==k]) for k in ('FAD','HOH','NA','CL')}
    waters=groups['HOH'];nwater=sum(atoms[i]['element']=='O' for i in waters)
    assert len(waters)==nwater*3 and sum(atoms[i]['element']=='H' for i in waters)==nwater*2
    fad=[]
    for c in ('C','D'):
        ids=[i for i in groups['FAD'] if atoms[i]['chain']==c]
        hc=Counter(atoms[i]['element'] for i in ids)
        fad.append({'chain':c,'atoms':len(ids),'composition':dict(hc),'mass_Da':round(float(mass[ids].sum()),6),'charge_e':round(float(charge[ids].sum()),8),'atomParameters':[{'name':atoms[i]['name'],'element':atoms[i]['element'],'charge_e':float(charge[i]),'mass_Da':float(mass[i])} for i in ids]})
        assert len(ids)==(86 if p.parent.name=='reduced' else 84)
        assert abs(charge[ids].sum()+2)<1e-6
    constraints=len(xml.find('Constraints'))
    forces=[]
    for f in xml.find('Forces'):
        a=dict(f.attrib); a['termCounts']={child.tag:len(child) for child in f}
        if f.get('type')=='CustomNonbondedForce':
            a['tableDimensions']={x.get('name'):[int(x.get('xsize')),int(x.get('ysize'))] for x in f.find('Functions')}
        forces.append(a)
        for node in f.iter():
            for k,v in node.attrib.items():
                if k in ('p1','p2','p3','p4','a1','a2','a3','a4','b1','b2','b3','b4'):
                    assert 0<=int(v)<n
    assert len(forces)==10 and any(f['type']=='CMAPTorsionForce' for f in forces)
    out={'redox':p.parent.name,'genotype':p.name,'openmmVersion':xml.get('openmmVersion'),'particles':n,'proteinAtoms':sum(a['chain'] in 'AB' for a in atoms),'elements':dict(elem),'waterMolecules':nwater,'sodiumIons':len(groups['NA']),'chlorideIons':len(groups['CL']),'netCharge_e':round(float(charge.sum()),8),'totalMass_Da':round(float(mass.sum()),3),'constraints':constraints,'periodicBox_nm':box.tolist(),'volume_nm3':round(float(abs(np.linalg.det(box))),6),'forces':forces,'fad':fad,'parameterValidation':{k:v for k,v in val.items() if k not in ('source','apo_source')},'files':[source(p/a) for a in ('system.xml','solvated.pdb','validation.json','REDOX_IDENTITY.json') if (p/a).exists()]}
    if (p/'REDOX_IDENTITY.json').exists():out['redoxIdentity']=json.loads((p/'REDOX_IDENTITY.json').read_text())
    return out,atoms,xyz,mass,charge
def slice_solvent(p,atoms,base,charge):
    folder=RAW/'replicas'/p.parent.name/p.name/'84743'
    if not folder.exists():return None
    path=folder/'checkpoint_350000.chk';X,m=ns['parse_checkpoint'](path);assert len(X)==len(atoms)
    box=np.array(m['box_nm'])*10; inv=np.linalg.inv(box)
    def nearest_delta(v):return v-np.rint(v@inv)@box
    fid=[i for i,a in enumerate(atoms) if a['res']=='FAD' and a['chain']=='C']
    center=X[fid].mean(0); tree=cKDTree(X[fid])
    # Reimage each atom around selected cofactor; water O gets its H atoms from exact residue record.
    oxy=np.array([i for i,a in enumerate(atoms) if a['res']=='HOH' and a['element']=='O'])
    waters=X[oxy];cont=center+nearest_delta(waters-center); d=tree.query(cont)[0]
    close=oxy[d<=8];closePos=cont[d<=8]
    s=[]; bonds=[]
    for i,new in zip(close,closePos):
        assert all(atoms[j]['res']=='HOH' and atoms[j]['resid']==atoms[i]['resid'] for j in (i,i+1,i+2))
        start=len(s); inds=[i,i+1,i+2]; points=new+nearest_delta(X[inds]-X[i])
        assert .5<np.linalg.norm(points[1]-points[0])<1.3 and .5<np.linalg.norm(points[2]-points[0])<1.3
        for j,pt in zip(inds,points):
            s.append({'element':atoms[j]['element'],'xyz_A':np.round(pt-center,3).tolist(),'q_e':float(charge[j]),'role':'water','name':atoms[j]['name']})
        bonds += [[start,start+1],[start,start+2]]
    # Nearby protein and FAD exactly positioned; FAD C all atoms, protein shell heavy atoms within 5 Å.
    for i in fid:
        s.append({'element':atoms[i]['element'],'xyz_A':np.round(X[i]-center,3).tolist(),'q_e':float(charge[i]),'role':'FAD','name':atoms[i]['name'],'chain':'C','res':'FAD'})
    prot=np.array([i for i,a in enumerate(atoms) if a['chain'] in 'AB' and a['element']!='H']); coords=center+nearest_delta(X[prot]-center); dist=tree.query(coords)[0]
    for i,pt in zip(prot[dist<=5],coords[dist<=5]):
        s.append({'element':atoms[i]['element'],'xyz_A':np.round(pt-center,3).tolist(),'q_e':float(charge[i]),'role':'protein','name':atoms[i]['name'],'chain':atoms[i]['chain'],'res':atoms[i]['res'],'resn':int(atoms[i]['resid'])+1})
    ion=np.array([i for i,a in enumerate(atoms) if a['res'] in ('NA','CL')]); coords=center+nearest_delta(X[ion]-center);dd=tree.query(coords)[0]
    for i,pt in zip(ion[dd<=8],coords[dd<=8]):s.append({'element':atoms[i]['element'],'xyz_A':np.round(pt-center,3).tolist(),'q_e':float(charge[i]),'role':'ion','name':atoms[i]['name']})
    return {'redox':p.parent.name,'genotype':p.name,'seed':84743,'time_ps':m['time_ps'],'waterMolecules':len(close),'waterCutoff_A':8,'proteinCutoff_A':5,'atoms':s,'waterBonds':bonds,'source':source(path),'periodicBox_nm':m['box_nm']}
systems=[]; slices=[]
for p in sorted((RAW/'systems').glob('*/*')):
    if not (p/'system.xml').exists():continue
    s,atoms,base,mass,charge=summarize_system(p); systems.append(s)
    print(s['redox'],s['genotype'],s['particles'],'constraints',s['constraints'],'waters',s['waterMolecules'],'FADs',[(x['charge_e'],x['mass_Da']) for x in s['fad']],flush=True)
    sl=slice_solvent(p,atoms,base,charge)
    if sl:slices.append(sl)
coords=json.loads((OUT/'native-recovery-coordinate-sets.json').read_text())['coordinateSets']
replicas=[]; archives=[]
for f in catalog:
    if f.get('condition'):
        checks=[x for x in f['files'] if x['title'].endswith('.chk')]
        assert not any(x['title'].lower().endswith(('.dcd','.xtc','.trr','.nc')) for x in f['files'])
        recovered=[x for x in sources.values() if x['id'] in {s['id'] for s in checks}]
        replicas.append({'redox':f['redox'],'genotype':f['condition'],'seed':int(f['name']),'folder':'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'+f['folder'],'listedCheckpoints':len(checks),'listedTimeRange_ps':[min(int(x['title'][11:-4])*.001 for x in checks),max(int(x['title'][11:-4])*.001 for x in checks)],'checkpointBytes':sum(x['size'] for x in checks),'recoveredCheckpoints':len(recovered),'recoveredFiles':recovered})
    elif f['files'] and all(x['title'].endswith('.zip') for x in f['files']):
        for x in f['files']:
            archives.append({'redox':'oxidized' if f['parents'][0]=='1Ghr3il1Dyi4jQ416iEfFA9AuRZ4cPNuj' else 'reduced','genotype':f['name'],'seed':int(x['title'][:-4]),'id':x['id'],'url':x['url'],'bytes':x['size'],'downloaded':False})
manifest={'title':'Native Move37 force-field audit','systems':systems,'replicas':replicas,'archives':archives,'sourcesVerified':len(sources),'bytesVerified':sum(x['bytes'] for x in sources.values()),'archiveBytes':sum(x['bytes'] for x in archives),'archiveLimitBytes':268435456,'archiveError':'HTTP 413: File too large to download: 656509332 bytes exceeds the 268435456-byte limit. Representative reduced P187S_H80R_holo seed 84743 ZIP was attempted; no archive contents downloaded.','coordinateSets':[{'key':x['key'],'seed':x['seed'],'redox':x['redox'],'genotype':x['genotype'],'nAtoms':x['nAtoms'],'nFrames':x['nFrames'],'frames':x['frames']} for x in coords],'slices':[{'redox':x['redox'],'genotype':x['genotype'],'seed':x['seed'],'time_ps':x['time_ps'],'waterMolecules':x['waterMolecules'],'atomCount':len(x['atoms']),'source':x['source']} for x in slices],'limits':['Exact serialized particle parameters, forces and bond parameter sets recovered; no new integration or energy evaluation.','CHARMM36 protein + February 2026 CGenFF candidate cofactor XML per archived validation note; initial energies archived, cross-engine validation pending.','Configuration is the original archived system, not a validated ligand-rescue force field.','Checkpoint-derived positions, not continuous trajectories. Full ZIP archives remain inaccessible through current connector.','Legacy PDB labels reduced FADR as FAD; redox identity separately confirmed by archived REDOX_IDENTITY.json and composition. Reduced CIF metadata exists but was not fetched.','Native solvent slice is a distance selection of exact water atoms (oxygen within 8 Å of one FAD cofactor, hydrogens included), with periodic nearest-image correction. It is not an equilibrated solvent density or trajectory.']}
assert len(systems)==10 and len(replicas)==18 and len(archives)==17 and len(slices)==4 and len(sources)==59
(OUT/'native-recovery.json').write_text(json.dumps(manifest,separators=(',',':'),allow_nan=False))
(OUT/'native-solvent-slices.json').write_text(json.dumps(slices,separators=(',',':'),allow_nan=False))
print('verified',len(sources),'sources',manifest['bytesVerified'],'bytes; archives',len(archives),manifest['archiveBytes'],'bytes; listed checkpoints',sum(x['listedCheckpoints'] for x in replicas),'slices',[(x['redox'],x['genotype'],x['waterMolecules'],len(x['atoms'])) for x in slices])
