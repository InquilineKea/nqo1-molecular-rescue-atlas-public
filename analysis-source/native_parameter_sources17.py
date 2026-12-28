"""Attach exact, hash-verified parameter source metadata and archive-reported diagnostics."""
import sys, json, hashlib, tarfile, xml.etree.ElementTree as ET
from pathlib import Path
R=Path(sys.argv[1]).resolve()/'parameter-sources'
O=Path(__file__).resolve().parent/'dist/data/native-recovery.json'
sources=json.loads((R/'sources.json').read_text())
for f in sources:
    p=R/f['name']
    assert f['verified'] and p.stat().st_size==f['bytes']
    for algo in ['md5','sha256']:
        with open(p,'rb') as src:assert hashlib.file_digest(src,algo).hexdigest()==f[algo]
with tarfile.open(R/'toppar_c36_feb26.tgz') as tar:
    members=[m.name for m in tar.getmembers() if m.isfile()]
assert 'toppar/top_all36_prot.rtf' in members
assert any('cgenff' in m.lower() and m.endswith('.prm') for m in members)
xml=ET.parse(R/'FAD_CGENFF_candidate.xml').getroot()
res={r.get('name'):r for r in xml.find('Residues') if r.get('name') in ('FAD','FADR')}
assert set(res)=={'FAD','FADR'}
assert len(res['FAD'].findall('Atom'))==84 and len(res['FADR'].findall('Atom'))==86
d=json.loads(O.read_text())
d['parameterSources']={'files':sources,'totalBytes':sum(f['bytes'] for f in sources),'sourceArchiveMembers':len(members),'sourceArchiveRelevantMembers':[m for m in members if ('cgenff' in m.lower() and m.endswith(('.prm','.rtf'))) or m.endswith('top_all36_prot.rtf') or 'cofactor' in m.lower()],'candidateResidueAtoms':{k:len(r.findall('Atom')) for k,r in res.items()},'graphAudit':json.loads((R/'REDOX_GRAPH_AUDIT.json').read_text()),'conversionTest':json.loads((R/'CGENFF_CONVERSION_TEST.json').read_text()),'exclusionAudit':json.loads((R/'FAD_EXCLUSIONS_AUDIT.json').read_text()),'handoff':{'source':'HANDOFF.md','reportedChecks':['Independent isolated cofactor native CHARMM input versus ParmEd-converted XML energy/force agreement, both using the OpenMM Reference engine.','Archived audit identified 66 COLINEAR lone-pair directives only in other residue templates, not FAD or FADR.','Archived 1,431 FAD-heavy-atom Lennard-Jones cross-type coefficients checked against source mixing formula; all 73 NBFIX pair-specific overrides checked, including eight involving FAD atom types. A combined candidate ligand topology still requires validation.','All five oxidized and five reduced holo conditions were reportedly minimized and finite CPU/OpenCL numerical integration checks passed; reported relative force differences 0.003–0.004%.','No independent full-system CHARMM-compatible engine comparison completed.'],'reportedProtocol':'50 ps constant-volume heating from 100 to 300 K, 100 ps NPT equilibration with release of backbone/FAD restraints, 200 ps NPT at 1 bar and 300 K. Outputs every 5 ps, 2 velocity seeds per condition and a shared starting structure; exploratory, not proof of convergence.'},'checksAreArchivedNotRecomputed':True}
O.write_text(json.dumps(d,separators=(',',':'),allow_nan=False))
print('verified',len(sources),'parameter source entries',d['parameterSources']['totalBytes'],'bytes, archive members',len(members))
