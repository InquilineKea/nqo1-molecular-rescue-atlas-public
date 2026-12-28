import json, pathlib, itertools, collections, numpy as np
p=pathlib.Path('dist/data')
def ids(ch,nums):return [f'{ch}:{i}' for i in nums]
def rr(a,b):return list(range(a,b+1))
defs=[
 {'id':'std1','name':'SiteMap standard 1 · buried core','short':'STD 1 · core','color':'#80d8fc','score':1.120,'dscore':1.075,'volume':183.2,'keys':ids('A',rr(106,109)+[114,168,171,172,176])+ids('B',rr(106,109)+[114,168,171,172,176]),'note':'Reported highly enclosed cavity behind Trp106/Phe107 (enclosure 0.894, exposure 0.200). FAD contact reported false; accessibility during breathing/folding unresolved.'},
 {'id':'std2','name':'SiteMap standard 2 · active pocket / CTD','short':'STD 2 · active/CTD','color':'#f7ce79','score':1.118,'dscore':1.168,'volume':461.0,'keys':ids('A',[233,236,237]),'note':'Only the explicitly reported CTD residues are mapped; full core grid not supplied. FAD contact reported true; ~6.8 Å from FAD B centroid in screenshot. Inhibition-prone comparator. MacroDock MC01–10 and controls targeted this site, not shallow sites 5/6.'},
 {'id':'sh5','name':'SiteMap shallow 5 · mutation-loop / CTD clamp','short':'SH 5 · clamp','color':'#fa8aa9','score':.932,'dscore':1.067,'volume':169.8,'keys':ids('B',rr(153,166)+rr(186,192)+rr(265,274)),'note':'Reported B:153–166 active-site backing helix, B:186–192 P187S loop, B:265–274 distal tail including K271. Reported ~7.5 Å from Ser187 and ~18.3 Å from FAD B; FAD contact false. Proposed loop/CTD clamp, not experimentally validated.'},
 {'id':'sh6','name':'SiteMap shallow 6 · cross-dimer CTD bridge','short':'SH 6 · bridge','color':'#b5a1ff','score':.918,'dscore':1.034,'volume':140.3,'keys':ids('A',rr(239,263))+ids('B',rr(251,268)),'note':'Reported A:239–263 and B:251–268 approximate region span, including E247 and K262. Report described 24 contacted CTD residues but exact subset not supplied. Reported ~32–40 Å from both FAD sites; FAD contact false. Cross-subunit coupling hypothesis.'},
 {'id':'loop57','name':'Loop 57–66 · cofactor region','short':'57–66 · loop','color':'#a1e9a0','keys':ids('A',rr(57,66))+ids('B',rr(57,66)),'note':'Reported mechanistic dynamics monitoring region, not SiteMap pocket.'},
 {'id':'loop127','name':'Loop 127–134 · catalytic entrance','short':'127–134 · entrance','color':'#6ce0cb','keys':ids('A',rr(127,134))+ids('B',rr(127,134)),'note':'Iteration 10 measured backbone ASA shielding proxy, not measured turnover.'},
 {'id':'raRegion','name':'RA reported groove · 134–139 / 178–184 / 220–224','short':'RA · groove','color':'#55cbeb','keys':ids('A',rr(134,139)+rr(178,184)+rr(220,224))+ids('B',rr(134,139)+rr(178,184)+rr(220,224)),'note':'Reported groove residue ranges from Iteration 10. Distinct from the exact saved per-ligand contact shell.'},
 {'id':'h80','name':'His80 · FAD-side suppressor landmark','short':'H80','color':'#e6a5ce','keys':ids('A',[80])+ids('B',[80]),'note':'H80R genetic suppressor improves FAD affinity; not exact E05 ligand position.'},
 {'id':'s187','name':'Ser187 · mutation loop','short':'S187','color':'#ff677c','keys':ids('A',[187])+ids('B',[187]),'note':'P187S substitution; in WT frame residue 187 is proline.'},
 {'id':'e247','name':'Glu247 · CTD suppressor landmark','short':'E247','color':'#bdb5fe','keys':ids('A',[247])+ids('B',[247]),'note':'E247Q genetic suppression precedent; static proximity does not prove dynamic coupling.'},
 {'id':'k262','name':'Lys262 · seam landmark','short':'K262','color':'#f5b27c','keys':ids('A',[262])+ids('B',[262]),'note':'Reported static NZ ASA 0 Å² (buried) in archive template; not established ubiquitination site.'},
 {'id':'k271','name':'Lys271 · distal tail landmark','short':'K271','color':'#ffb16a','keys':ids('A',[271])+ids('B',[271]),'note':'Reported static NZ ASA 118.620 Å² and side-chain 145.182 Å²; CAT_DE_014 LowMode proxy NZ shielding +26.636 Å² and side-chain +27.819 Å², not clearance proof.'},
 {'id':'h162e118','name':'His162 / Glu118 · active-site microstate','short':'H162 / E118','color':'#eac98e','keys':ids('A',[162,118])+ids('B',[162,118]),'note':'Iteration 10 reported H162 HIE and E118 deprotonated before/after CS19 seam binding. Geometry alone cannot verify solution protonation.'}
]
for d in defs: d['source']='https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html' if 'score' in d else 'https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'
def key(a):return f'{a[4]}:{a[5]}'
def mirror(keys):return [k.replace('A:','B:') if k.startswith('A:') else k.replace('B:','A:') for k in keys]
def coords(v):return np.array([x[:3] for x in v])
def mind(a,b):
 if len(a)==0 or len(b)==0:return None
 return round(float(np.linalg.norm(coords(a)[:,None,:]-coords(b)[None,:,:],axis=2).min()),2)
def measures(d):
 atoms=d['atoms']; fads=[m for m in d['ligands'] if m['name'].startswith('FAD')]
 result={}
 for r in defs:
  aa=[a for a in atoms if key(a) in r['keys']]; ca=[a for a in aa if a[7]=='CA']; result[r['id']]={'observed':len(set(key(a) for a in aa)),'requested':len(set(r['keys'])),'center':np.round(coords(ca).mean(0),3).tolist() if ca else None,'fadMin':[mind(aa,f['atoms']) for f in fads]}
 return result
frames={k:json.loads((p/f'structure-{k}.json').read_text()) for k in ['4CF6','archive']}
ms={k:measures(d) for k,d in frames.items()}
# distances between single-chain residues and FAD centroids, independent of Bunsen's site center guess.
land=[('H80','B:80'),('E118','B:118'),('Y127','B:127'),('H162','B:162'),('S187','B:187'),('E247','B:247'),('K262','B:262'),('K271','B:271'),('A:E247','A:247'),('A:K271','A:271')]
matrix={}
for f,d in frames.items():
 names=[x[0] for x in land];pos=[next(a[:3] for a in d['atoms'] if key(a)==k and a[7]=='CA') for _,k in land]
 for lig in d['ligands']:
  if lig['name'].startswith('FAD'):
   names.append(lig['name']+' '+lig.get('chain',''));pos.append(coords(lig['atoms']).mean(0).tolist())
 mat=np.linalg.norm(np.array(pos)[:,None,:]-np.array(pos)[None,:,:],axis=2)
 matrix[f]={'names':names,'positions':pos,'distances':np.round(mat,2).tolist()}
# Actual per-ligand geometric contact coverage, reported chain vs mirrored span separated.
rows=json.loads((p/'leads.json').read_text());coverage={}
for l in rows:
 if not l['pose']:continue
 cc={c['residue'].split(' ')[0] for c in l['pose']['contacts']}; rr={}
 for r in defs:
  s=set(r['keys']); t=set(mirror(r['keys']))
  aa=[a for a in frames['archive']['atoms'] if key(a) in s]
  rr[r['id']]={'reported':sorted(cc&s),'mirrorOnly':sorted(cc&(t-s)),'minA':mind(aa,l['pose']['atoms'])}
 coverage[l['key']]=rr
(p/'regions.json').write_text(json.dumps({'regions':defs,'frames':ms,'matrix':matrix,'contactCoverage':coverage,'sourceNote':'SiteMap data transcribed from Bunsen screenshots; raw cavity grids and exact site centers not recovered. Distances derived from saved coordinates, not reported SiteMap centroids. Region spans are not all verified direct contacts.'},separators=(',',':')))
print('region coverage',len(coverage),[(x['id'],ms['4CF6'][x['id']]['observed']) for x in defs])
