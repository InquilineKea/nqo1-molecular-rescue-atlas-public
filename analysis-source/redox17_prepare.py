"""Source-preserving ORCA population audit / real IRC coordinate geometry. No electronic structure computation."""
import argparse, hashlib, json, re
from pathlib import Path
import numpy as np
P=argparse.ArgumentParser()
P.add_argument('raw',type=Path)
P.add_argument('--out',type=Path,default=Path('dist/data/redox17.json'))
a=P.parse_args()
src=a.raw
manifest=json.loads((src/'manifest.json').read_text())
repo='https://inquilinekea.github.io/nqo1-molecular-rescue-atlas-public/full/source-note.html'
q=json.loads((src/'irc_path.json').read_text())
atoms=q['el']; assert len(atoms)==64
pos=np.asarray([f['x'] for f in q['frames']]).reshape(-1,64,3)
idx=[21,38,51]
def align(A,B):
    aa=A-A.mean(0); bb=B-B.mean(0)
    U,S,V=np.linalg.svd(aa.T@bb)
    D=np.eye(3);D[2,2]=np.linalg.det(U@V)
    return aa@U@D@V+B.mean(0)
def sha(b):
    return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def read_molecule(path):
    raw=path.read_bytes();record=manifest[path.name]; assert sha(raw)==record['sha'],path
    t=raw.decode()
    assert 'ORCA TERMINATED NORMALLY' in t
    xyz=re.split(r'CARTESIAN COORDINATES \(ANGSTROEM\)',t)[-1]
    xyz=re.findall(r'^\s*([A-Z][a-z]?)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$',xyz,re.M)[:64]
    assert [x[0] for x in xyz]==atoms,path
    xyz=np.array([[float(v) for v in x[1:]] for x in xyz])
    pop={}
    for name,label in [('mulliken','MULLIKEN ATOMIC CHARGES AND SPIN POPULATIONS'),('loewdin','LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS'),('hirshfeld','HIRSHFELD ANALYSIS')]:
      if label not in t:continue
      block=t.split(label)[-1]
      rows=re.findall(r'^\s*(\d+)\s+([A-Z][a-z]?)\s*:?\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$',block,re.M)[:64]
      assert [int(x[0]) for x in rows]==list(range(64)),(path,name)
      assert [x[1] for x in rows]==atoms,(path,name)
      ch,sp=np.array([[float(v) for v in x[2:]] for x in rows]).T
      assert abs(ch.sum())<0.005 and abs(sp.sum()-1)<0.005,(name,ch.sum(),sp.sum())
      # Donor/acceptor heavy identities fixed, transferring H counted separately (regardless of state).
      masks=[np.asarray([i for i in range(42) if i!=38]),np.arange(42,64),np.array([38])]
      pop[name]={'charge':ch.tolist(),'spin':sp.tolist(),'groupCharge':[float(ch[m].sum()) for m in masks],'groupSpin':[float(sp[m].sum()) for m in masks]}
    state='TS' if ('_ts.' in path.name or path.name.startswith('ts_')) else 'R' if ('_re.' in path.name or path.name.startswith(('reactant','re_'))) else 'P'
    frame={'R':0,'TS':q['ts'],'P':len(pos)-1}[state]
    mapped=align(xyz,pos[frame])
    rms=float(np.sqrt(np.mean(np.sum((mapped-pos[frame])**2,axis=1))))
    assert rms<0.5,(path,rms)
    energy=float(re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)',t)[-1])
    s2=float(re.findall(r'Expectation value of <S\*\*2>\s*:\s*(\d+\.\d+)',t)[-1])
    return dict(id=path.stem,state=state,energyEh=energy,s2=s2,coordRMSA=rms,frame=frame,coordinates=xyz.round(6).tolist(),aligned=mapped.round(6).tolist(),pop=pop,source=repo+record['path'],blob_sha=record['sha'],label=record['label'],group=record['group'])
runs=[read_molecule(path) for path in sorted(src.glob('*.out'))]
assert sha((src/'irc_path.json').read_bytes())==manifest['irc_path.json']['sha']
groups={}
for r in runs:
    groups.setdefault(r['group'],[]).append(r)
for group,rs in groups.items():
    ref=next((r for r in rs if r['state']=='R'),None)
    if ref:
      for r in rs:r['relativeEnergyKcal']=(r['energyEh']-ref['energyEh'])*627.509474
# compute geometry observables only from archived coordinates. q frames rounded to .01Å; distance fields retain source precision.
frames=[]
for i,(p,f,s) in enumerate(zip(pos,q['frames'],q['s'])):
    D,H,A=p[idx]
    u=D-H;v=A-H
    angle=float(np.degrees(np.arccos(np.clip((u@v)/(np.linalg.norm(u)*np.linalg.norm(v)),-1,1))))
    r=float(np.linalg.norm(A-D))
    frames.append(dict(s=s,e=f['e'],d1=f['d1'],d2=f['d2'],qH=f['d1']-f['d2'],oo=r,angle=angle,
                       rmsR=float(np.sqrt(np.mean(np.sum((align(p,pos[0])-pos[0])**2,axis=1))))))
out={'schema':'redox17-source-audit-v1','archive':{'gridSearchStatus':'No independently retrievable .cube/.cub/.gbw/.molden/.wfn/.wfx found by Drive name search; five observed GBW/UNSO/UNO path checks returned 404. GitHub .gitignore excludes *.gbw and *.densities. Raw ORCA text contains populations and orbital energy levels, not wavefunction coefficients. No spatial electron density or computed orbital grid admitted.','ircSource':repo+manifest['irc_path.json']['path'],'ircHash':manifest['irc_path.json']['sha'],'coordinatePrecision':'IRC xyz coordinates serialized to 0.01 Å; d1/d2 are higher-precision source distances. Electronic calculations contain six-decimal xyz coordinates.','notes':'Solvated isolated CGA + dopamine semiquinone. Not NQO1 enzyme QM/MM. All atom populations are partition-dependent and not real-space density or electron trajectories. IRC native reaction coordinate is not time.'},'atoms':atoms,'fragments':['CQA (excludes H39)','dopamine semiquinone (excludes H39)','transferring H39'],'indices':idx,'frames':frames,'coordinates':pos.tolist(),'tsIndex':q['ts'],'normalMode':q['mode'],'modePart':q['modePart'],'imaginaryFrequencyCm':q['nu'],'runs':runs}
a.out.write_text(json.dumps(out,separators=(',',':'),allow_nan=False))
print('runs',len(runs),'partitions',sum(len(r['pop']) for r in runs),'max RMS',max(r['coordRMSA'] for r in runs))
for r in runs:
 if r['state']=='TS':print(r['id'],r['relativeEnergyKcal'] if 'relativeEnergyKcal' in r else 'n/a',r['pop']['mulliken']['groupSpin'])
