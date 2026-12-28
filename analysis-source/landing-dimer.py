"""Generate a compact, dependency-light, static molecular projection of public 1DXO.
Not a cartoon ribbon renderer; lines are connected observed C-alpha positions.
"""
import hashlib,json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]/'docs'
p=root/'data/structures/1DXO.pdb'
meta=next(q for q in json.loads((root/'data/structures/index.json').read_text()) if q['id']=='1DXO')
assert hashlib.sha256(p.read_bytes()).hexdigest()==meta['sha256']
atoms={}
for line in p.read_text().splitlines():
    if not line.startswith(('ATOM  ','HETATM')) or line[21] not in 'AC': continue
    rec,name,r,ch,idx=line[0:6].strip(),line[12:16].strip(),line[17:20].strip(),line[21],line[22:27].strip()
    if not (rec=='ATOM' and name=='CA' or rec=='HETATM' and r in ('FAD','DQN')): continue
    if line[76:78].strip()=='H': continue
    xyz=np.array([float(line[i:i+8]) for i in [30,38,46]])
    occ=float(line[54:60]);key=(rec,name,r,ch,idx)
    if key not in atoms or occ>atoms[key][1]: atoms[key]=(xyz,occ)
ca=np.array([a[0] for k,a in atoms.items() if k[0]=='ATOM'])
center=ca.mean(axis=0)
a=np.array([v[0] for k,v in atoms.items() if k[0]=='ATOM' and k[3]=='A']).mean(axis=0)
c=np.array([v[0] for k,v in atoms.items() if k[0]=='ATOM' and k[3]=='C']).mean(axis=0)
axis=(c-a)/np.linalg.norm(c-a)
_,_,basis=np.linalg.svd(ca-center,full_matrices=False)
vert=basis[1]-axis*np.dot(axis,basis[1]);vert/=np.linalg.norm(vert)
depth=np.cross(axis,vert);basis=np.array([axis,vert,depth]).T
proj={k:(v[0]-center)@basis for k,v in atoms.items()}
pos=np.array(list(proj.values()))
lo,hi=pos.min(0),pos.max(0);scale=min(635/(hi[0]-lo[0]),285/(hi[1]-lo[1]))
def xy(p):return 350+scale*(p[0]-(lo[0]+hi[0])/2),168-scale*(p[1]-(lo[1]+hi[1])/2)
def pair(p):return ','.join(f'{v:.2f}' for v in xy(p))
colors={'A':(106,224,218),'C':(255,163,114)}
def color(ch,z):
    v=(z-lo[2])/(hi[2]-lo[2]);base=np.array(colors[ch]);dark=np.array([28,52,67])
    return '#'+''.join(f'{int(x):02x}' for x in dark+(base-dark)*(.52+.48*v))
segments=[];points=[]
for ch in 'AC':
    seq=sorted([k for k in atoms if k[0]=='ATOM' and k[3]==ch],key=lambda k:int(k[-1]))
    for x,y in zip(seq,seq[1:]):
        if np.linalg.norm(atoms[x][0]-atoms[y][0])>4.8:continue
        z=(proj[x][2]+proj[y][2])/2
        segments.append((z,ch,proj[x],proj[y]))
for k,pj in proj.items():
    if k[0]=='HETATM':
        x,y=xy(pj);points.append((pj[2],x,y,k[2],k[1],k[3]))
svg=['<svg xmlns="http://www.w3.org/2000/svg" width="700" height="370" viewBox="0 0 700 370" role="img" aria-labelledby="title desc"><title id="title">PDB 1DXO NQO1 dimer, FAD and duroquinone</title><desc id="desc">Projected experimental C-alpha segments of chains A and C and deposited ligand atoms, cyan and coral respectively; FAD gold and quinone violet. No geometry invented.</desc>',
'<defs><radialGradient id="bg"><stop stop-color="#16323c"/><stop offset="1" stop-color="#08151e"/></radialGradient><filter id="glow"><feGaussianBlur stdDeviation="3.4"/></filter></defs><rect width="700" height="370" rx="19" fill="url(#bg)"/><g stroke="#6e9a9e" stroke-opacity=".09" fill="none">']
for r in (55,105,155):svg.append(f'<ellipse cx="350" cy="166" rx="{2*r}" ry="{r}"/>')
svg.append('</g>')
for z,ch,a,b in sorted(segments):
    p,q=pair(a),pair(b);z01=(z-lo[2])/(hi[2]-lo[2])
    svg.append(f'<polyline points="{p} {q}" fill="none" stroke="#04131b" stroke-width="{6+1.4*z01:.2f}" stroke-linecap="round"/>')
    svg.append(f'<polyline points="{p} {q}" fill="none" stroke="{color(ch,z)}" stroke-width="{3.3+2.2*z01:.2f}" stroke-linecap="round"/>')
for _,x,y,lig,name,ch in sorted(points):
    col='#f6d47e' if lig=='FAD' else '#da97ec'
    svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{2.7 if lig=="FAD" else 3.5}" stroke="#0a1825" stroke-width=".65" fill="{col}"/>')
for ch,anchor in [('A',150),('C',550)]:
    k1=next(k for k in atoms if k[2]=='FAD' and k[1]=='N5' and k[3]==ch);k2=next(k for k in atoms if k[2]=='DQN' and k[1]=='C2' and k[3]==ch)
    x,y=xy(proj[k1]);u,v=xy(proj[k2]);d=np.linalg.norm(atoms[k1][0]-atoms[k2][0]);mx,my=(x+u)/2,(y+v)/2
    svg.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{u:.2f}" y2="{v:.2f}" stroke="#fff" stroke-width="1.7" stroke-dasharray="3 2"/><circle cx="{x:.2f}" cy="{y:.2f}" r="4.5" fill="#f6d47e" stroke="#fff" stroke-width=".8"/><circle cx="{u:.2f}" cy="{v:.2f}" r="4.5" fill="#da97ec" stroke="#fff" stroke-width=".8"/><path d="M{mx:.2f} {my:.2f} Q{anchor} {my+35:.2f} {anchor} 319" fill="none" stroke="#eff5e7" stroke-opacity=".6" stroke-dasharray="3 4"/>')
    svg.append(f'<g text-anchor="middle" font-family="system-ui,sans-serif"><rect x="{anchor-90}" y="307" rx="7" width="180" height="50" fill="#0f2430" stroke="#355966"/><text x="{anchor}" y="327" font-size="16" font-weight="700" fill="#efd58e">{d:.3f} Å</text><text x="{anchor}" y="343" font-size="10.5" fill="#b4c8d0">chain {ch} FAD N5 ↔ DQN C2</text></g>')
svg.append('<g font-family="system-ui,sans-serif" font-size="12" font-weight="650"><circle cx="28" cy="25" r="4" fill="#6ae0da"/><text x="40" y="29" fill="#b9d6d9">Chain A</text><circle cx="107" cy="25" r="4" fill="#ffa372"/><text x="119" y="29" fill="#e5c9ba">Chain C</text><circle cx="548" cy="25" r="4" fill="#f6d47e"/><text x="559" y="29" fill="#f6d47e">FAD</text><circle cx="611" cy="25" r="4" fill="#da97ec"/><text x="622" y="29" fill="#da97ec">DQN</text></g></svg>')
path=root/'nqo1-dimer-projection.svg';path.write_text('\n'.join(svg))
print(f'{len(ca)} observed CA atoms; {len(segments)} adjacent CA segments; {len(points)} observed ligand heavy atoms; generated {path.stat().st_size} bytes')
