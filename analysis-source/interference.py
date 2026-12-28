#!/usr/bin/env python3
"""Re-register public catalytic reference coordinates into the exact archived
Iteration-10 pose receptor frame. No docking or new binding energies.
Both homodimer chain mappings are evaluated. All distances are heavy-atom distances.
Runs with Python + NumPy (no RDKit required).
"""
import pathlib,json,hashlib,collections,math,numpy as np
P=pathlib.Path('dist/data'); SRC=pathlib.Path('source-data')
ARCH=P/'structure-archive.json'
LEADS=P/'leads.json'
# Canonical numbering: 1DXO excludes the initiating Met; other files use canonical numbering.
FRAME_SPECS=[
 ('1DXO','AC',1,'quinone','Duroquinone-bound crystal dimer AC','DQN'),
 ('8RFM','CD',0,'donor','NAD+/H crystal dimer CD','NAD'),
 ('8RFM','AB',0,'donor','NAD+/H alternative dimer AB','NAD'),
 ('8RFN','AB',0,'empty','FAD-bound holo crystal',''),
 *[(p,ch,0,stage,title+' · '+ch,lig) for p,stage,title,lig in [
    ('9EZQ','empty','XFEL unmixed',''),('9EZR','donor','XFEL 0.3 s extended','NAD'),
    ('9ID0','donor','XFEL 0.3 s folded','NAD'),('9EZT','donor','XFEL 1.2 s mixed','NAD')] for ch in ('AB','CD')]
]
VDW={'C':1.70,'N':1.55,'O':1.52,'F':1.47,'P':1.80,'S':1.80,'CL':1.75,'BR':1.85,'I':1.98,'B':1.92,'SI':2.10,'SE':1.90}
COV={'C':.76,'N':.71,'O':.66,'P':1.07,'S':1.05,'F':.57,'CL':1.02,'BR':1.2,'I':1.39}
LOOP=lambda n: 127<=n<=134 or 231<=n<=238
# Exclude all three loops for fit. Core only, identity-matched and both subunits.
CORE=lambda n: 5<=n<=220 and not any(a<=n<=b for a,b in [(54,70),(124,137),(181,193)])
def r(x):return round(float(x),3)
def round3(a):return np.round(a,3).tolist()
def pdb_path(code):
 for d in (SRC/'v8',SRC/'v6',SRC/'ifx',P):
  q=d/(code+'.pdb')
  if q.exists():return q
 raise FileNotFoundError(code+'.pdb missing (place exact source in source-data/ifx)')
def parse(code,chains,offset):
 f=pdb_path(code); ca={};protein={}; hetero=collections.defaultdict(list)
 for line in f.read_text(errors='replace').splitlines():
  rec=line[:6].strip()
  if rec not in ('ATOM','HETATM') or len(line)<78 or line[21] not in chains:continue
  el=line[76:78].strip().upper()
  if el in ('H','D'):continue
  name=line[12:16].strip();rn=line[17:20].strip();ch=line[21];alt=line[16].strip() or '.'
  n=int(line[22:26]);xyz=[float(line[k:k+8]) for k in (30,38,46)];occ=float(line[54:60])
  if rec=='ATOM':
   if alt not in ('.','A'):continue
   protein.setdefault((ch,n+offset,name),[*xyz,el,ch,n+offset,rn,name])
   if name=='CA':ca.setdefault((ch,n+offset),(*xyz,rn))
  elif rn in ('FAD','NAD','DQN'):
   # Keep all alternate nonprotein conformers distinct, never mix coordinates.
   hetero[(ch,n,rn,alt)].append([*xyz,el,name,alt,occ])
 return ca,list(protein.values()),hetero,hashlib.sha256(f.read_bytes()).hexdigest()
def fit(src,dst):
 p=np.asarray(src);q=np.asarray(dst);c=p.mean(0);d=q.mean(0);u,_,v=np.linalg.svd((p-c).T@(q-d))
 fix=np.eye(3);fix[-1,-1]=np.linalg.det(u@v);R=u@fix@v;T=d-c@R
 return R,T
def matrix_dist(x,y):return np.linalg.norm(x[:,None,:]-y[None,:,:],axis=2)
def cov_bonds(a):
 out=[]
 for i,x in enumerate(a):
  for j,y in enumerate(a[:i]):
   d=math.dist(x[:3],y[:3]);rr=COV.get(x[3],.75)+COV.get(y[3],.75)
   if .65<d<rr+.3:out.append([j,i])
 return out
def measure(pose,target):
 # Per-pose-atom nearest target index, distance and maximum van der Waals overlap.
 # Nearest atom need not have maximum overlap when elements differ: retain both.
 if not target:return None
 x=np.asarray([a[:3] for a in pose]);y=np.asarray([a[:3] for a in target]);d=matrix_dist(x,y)
 radius=np.array([VDW.get(a[3].upper(),1.7) for a in pose])[:,None]+np.array([VDW.get(a[3].upper(),1.7) for a in target])[None,:]
 overlap=radius-d; imin=d.argmin(axis=1); imax=overlap.argmax(axis=1)
 # exact 0-based target indices into frame atom arrays; display 1-based lead atom id.
 near=[[int(j),r(d[i,j]),int(imax[i]),r(overlap[i,imax[i]])] for i,j in enumerate(imin)]
 severe=overlap>=.60;mild=overlap>=.25
 # counts of atomic pairs and distinct lead atoms involved (not duplicated score)
 top=np.argwhere(severe).tolist();top.sort(key=lambda ij: -overlap[ij[0],ij[1]])
 clash=[[i,j,r(d[i,j]),r(overlap[i,j])] for i,j in top]
 return {'minDistance':r(d.min()),'minVdwGap':r(-overlap.max()),'maxOverlap':r(overlap.max()),'heavyContactPairs':int((d<=4.5).sum()),'closeLeadAtoms':int((d.min(1)<=4.5).sum()),'hardOverlapPairs':len(top),'hardOverlapLeadAtoms':int(severe.any(1).sum()),'softOverlapPairs':int(mild.sum()),'nearest':near,'clashes':clash}
def transform(a,R,T):
 return [*round3(np.asarray(a[:3])@R+T),*a[3:]]
def main():
 archive=json.loads(ARCH.read_text());leads=json.loads(LEADS.read_text()); poses=[a for a in leads if a.get('pose')]
 ac={(a[4],a[5]):(*a[:3],a[6]) for a in archive['atoms'] if a[7]=='CA'}
 native_ca=[a for a in archive['atoms'] if a[7]=='CA']
 native_loop=[a for a in archive['atoms'] if LOOP(a[5])]
 n_fad=[a[:4]+[f'{l["name"]} atom {i+1}'] for l in archive['ligands'] if l['name'].startswith('FAD') for i,a in enumerate(l['atoms'])]
 assert len(n_fad)==106 and len(poses)==56
 n_fad_bonds=[];off=0
 for l in archive['ligands']:
  if l['name'].startswith('FAD'):
   n_fad_bonds.extend([[off+b[0],off+b[1]] for b in l['bonds']]);off+=len(l['atoms'])
 out={'method':{'reference':'Archive exact Iteration-10 P187S dimer; poses preserved without movement or redocking. Public structure atom coordinates registered into archive frame using same-chain canonical residue identity-matched Cα superposition; both homodimer mappings evaluated independently. Core includes canonical residues 5–220 excluding 54–70, 124–137 and 181–193; proper rotation, no scaling. Cα deviations and matched count in each frame.','overlap':'Hard overlap = sum of Bondi-like heavy-atom radii minus interatomic distance ≥0.60 Å; 0.25 Å flags soft overlap. Geometry-only rigid coexistence screen, not an experimentally observed clash, verified binding site, inhibition, clearance kinetics, energetics or rescue. Alternate occupancies are not per-molecule probability; no simultaneous occupancy assumption.','poseCoverage':len(poses),'allLeads':len(leads),'loop':'Canonical 127–134 and 231–238. Static core-aligned displacements are not motion trajectories, comparisons mix crystal conditions and sequences. Protein backbone/exact loop heavy atoms omitted outside local detail.','hydrogen':'No hydrogens; radii are approximate; no solvent or flexible accommodation. Missing target is null, not zero or clearance.','archiveSource':archive.get('source')},'native':{'ca':native_ca,'loop':native_loop,'fad':n_fad,'fadBonds':n_fad_bonds},'frames':[],'leads':{}}
 for l in poses:
  pose=l['pose']['atoms'];native_fad=measure(pose,n_fad);nl=measure(pose,native_loop)
  out['leads'][l['key']]={'id':l['id'],'source':l['pose']['source'],'label':l['pose']['label'],'site':l['pose'].get('site'),'atomCount':len(pose),'archiveFad':native_fad,'archiveLoop':nl,'frames':{}}
 for code,ch,offset,stage,label,target in FRAME_SPECS:
  ca,protein,hetero,sha=parse(code,ch,offset)
  for orient in ('direct','swapped'):
   mapped=dict(zip(ch,'AB' if orient=='direct' else 'BA'))
   pairs=[((c,n),(mapped[c],n)) for c,n in ca if CORE(n) and (mapped[c],n) in ac and ca[c,n][3]==ac[mapped[c],n][3]]
   assert len(pairs)>=300,(code,ch,len(pairs))
   src=np.asarray([ca[k][:3] for k,_ in pairs]);dst=np.asarray([ac[k][:3] for _,k in pairs])
   R,T=fit(src,dst);err=np.linalg.norm(src@R+T-dst,axis=1)
   # Keep *all* Cα pairs used in the fit; do not silently trim.
   rms=math.sqrt(np.mean(err**2));assert np.linalg.det(R)>.999999
   frameid=f'{code}-{ch}-{orient}'
   dca=[];loop=[];arrows=[]
   for a in protein:
    a=transform(a,R,T);c,n,name=a[4],a[5],a[7];a[4]=mapped[c]
    if name=='CA':
     dca.append(a)
     if LOOP(n) and (a[4],n) in ac:
      ref=ac[a[4],n];arrows.append({'residue':a[4]+':'+str(n)+' '+a[6],'native':list(ref[:3]),'public':a[:3],'delta':r(math.dist(ref[:3],a[:3]))})
    if LOOP(n):loop.append(a)
   ligands=[]
   for (chain,resn,name,alt),ats in hetero.items():
    atoms=[transform(a,R,T) for a in ats]
    ligands.append({'chain':chain,'mappedChain':mapped[chain],'resn':resn,'name':name,'altloc':alt,'occ':r(min(a[6] for a in atoms)),'atoms':atoms,'bonds':cov_bonds(atoms)})
   fad=[];sub=[];fb=[];sb=[]
   for g in ligands:
    if g['name'] not in ('FAD',target):continue
    arr,b=(fad,fb) if g['name']=='FAD' else (sub,sb)
    off=len(arr)
    arr.extend([a[:4]+[g['name']+' '+g['chain']+'→'+g['mappedChain']+' '+a[4]+(' alt '+a[5] if a[5]!='.' else ''),a[6]] for a in g['atoms']])
    b.extend([[off+x,off+y] for x,y in g['bonds']])
   assert len(fad)==106
   if target:assert len(sub)>0
   # A coordinate transformation leaves all intra-frame distances invariant.
   raw_a=np.asarray(next(v for k,v in hetero.items() if k[2]=='FAD')[0][:3]); raw_b=np.asarray(next(v for k,v in hetero.items() if k[2]=='FAD')[-1][:3])
   assert abs(np.linalg.norm(raw_a-raw_b)-np.linalg.norm(raw_a@R+T-raw_b@R-T))<1e-8
   out['frames'].append({'id':frameid,'pdb':code,'label':label,'stage':stage,'mapping':mapped,'orientation':orient,'source':'https://www.rcsb.org/structure/'+code,'sha256':sha,'fitRMSD':r(rms),'fitCount':len(pairs),'fitMax':r(err.max()),'fitPerChain':{v:r(math.sqrt(np.mean([err[i]**2 for i,x in enumerate(pairs) if x[1][0]==v]))) for v in 'AB'},'fitTransform':{'R':np.round(R,8).tolist(),'T':np.round(T,8).tolist()},'ca':dca,'loop':loop,'loopArrows':arrows,'loopRMSD':r(math.sqrt(np.mean([a['delta']**2 for a in arrows]))) if arrows else None,'fad':fad,'fadBonds':fb,'substrate':sub,'substrateBonds':sb,'target':target,'substrateConformers':[{'name':g['name'],'chain':g['chain'],'mappedChain':g['mappedChain'],'altloc':g['altloc'],'occupancy':g['occ'],'atomCount':len(g['atoms'])} for g in ligands if g['name']==target]})
   for l in poses:
    pose=l['pose']['atoms'];f=measure(pose,fad);s=measure(pose,sub);loopmeas=measure(pose,loop)
    # No occupancy-weighted interactions. Individual alternate substrate geometry retained separately.
    by_conf=[]
    off=0
    for g in ligands:
     if g['name']!=target:continue
     ats=sub[off:off+len(g['atoms'])];m=measure(pose,ats)
     by_conf.append({'chain':g['chain'],'mappedChain':g['mappedChain'],'altloc':g['altloc'],'occupancy':g['occ'],'offset':off,'atomCount':len(ats),'minDistance':m['minDistance'],'hardOverlapPairs':m['hardOverlapPairs'],'hardOverlapLeadAtoms':m['hardOverlapLeadAtoms']})
     off+=len(ats)
    out['leads'][l['key']]['frames'][frameid]={'fad':f,'substrate':s,'loop':loopmeas,'substrateConformers':by_conf}
   print(frameid,'fit',len(pairs),r(rms),'Å; substrate',len(sub),'atoms')
 # separate data, exact pose data remains in leads.json
 file=P/'interference.json';file.write_text(json.dumps(out,separators=(',',':'),allow_nan=False));print('Wrote',file,file.stat().st_size,'bytes',len(out['frames']),'frames',len(out['leads']),'leads')
if __name__=='__main__':main()
