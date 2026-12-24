from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import subprocess
lines=Path('nvt.gro').read_text().splitlines()
atoms=lines[2:-1]
box=np.fromstring(lines[-1],sep=' ')
assert len(atoms)==int(lines[1])==6925
assert [r[10:15].strip() for r in atoms]==['C']*2904+['OW','HW1','HW2']*1283+['Na']*86+['Cl']*86
xyz=np.array([[float(r[i:i+8]) for i in (20,28,36)] for r in atoms])
c=xyz[:2904]
water=xyz[2904:-172].reshape(-1,3,3)
d=water[:,1:]-water[:,:1]
water[:,1:]-=box*np.rint(d/box)
assert np.allclose(np.linalg.norm(water[:,1:]-water[:,:1],axis=2),.1,atol=.002)
pairs=sorted(cKDTree(c).query_pairs(.16))
assert len(cKDTree(c,boxsize=box).query_pairs(.16))==4356
print(len(pairs),'visible C-C bonds, 1283 waters')
s=['''#version 3.7;
global_settings { assumed_gamma 1 }
background {color rgb 1}
camera {orthographic location <0,0,-15> right 8.83*x up 4.9*y look_at 0}
light_source {<-5,9,-7> color rgb 1.05 shadowless}
light_source {<6,4,-3> color rgb .34 shadowless}
''']
colors=['197678','C91D10','EDEDED','151515','172B9C','098B22']
for i,h in enumerate(colors):
    ambient,diff,spec=[(.32,.68,.045),(.31,.72,.35),(.68,.35,.19),(1,0,0),(.46,.68,.32),(.46,.68,.32)][i]
    s.append(f'#declare T{i}=texture {{ pigment {{color srgb <{",".join(str(v/255) for v in bytes.fromhex(h))}>}} finish {{ambient {ambient} diffuse {diff} specular {spec} roughness .045}} }}')
def v(p): return '<'+','.join(f'{x:.7f}' for x in p)+'>'
def ball(p,r,i): s.append(f'sphere{{{v(p)},{r} texture{{T{i}}}}}')
def stick(a,b,r,i): s.append(f'cylinder{{{v(a)},{v(b)},{r} texture{{T{i}}}}}')
a=np.radians(11)
up=np.array([-np.sin(a),np.cos(a),0])
# Slight azimuth to show both ends
b=np.radians(7)
right=np.array([np.sin(b)*np.cos(a),np.sin(b)*np.sin(a),np.cos(b)])
M=np.array([right,up,np.cross(right,up)])
p=(xyz-box/2)@M.T+[0,.57,0]
for i,j in pairs: stick(p[i],p[j],.010,0)
for point in p[:2904]: ball(point,.010,0)
for o,h,k in p[2904:-172].reshape(-1,3,3):
    ball(o,.082,1)
    for q in (h,k): ball(q,.047,2)
for point in p[-172:-86]: ball(point,.123,4)
for point in p[-86:]: ball(point,.155,5)
def label(t,x,y,size):
    s.append(f'text{{ttf "/usr/share/fonts/truetype/dejavu/DejaVuSans-Oblique.ttf" "{t}" .001,0 scale {size} translate <{x},{y},-2> texture{{T3}}}}')
origin=np.array([-.18,-1.8800000000000003,0])
for t,u in zip('xyz',M.T):
    end=origin+.61*u
    stick(origin,end-.10*u,.009,3)
    s.append(f'cone{{{v(end-.11*u)},.035,{v(end)},0 texture{{T3}}}}')
    x,y,_=origin+.75*u
    label(t,x+.025 if t=="x" else x-.04,y-.10 if t=="x" else y-.045,.19)
for i,t,x in [(4,'Na',1.14),(5,'Cl',1.92),(0,'C',2.61),(1,'O',3.13),(2,'H',3.65)]:
    if i==4: label('+',x+.31,-1.8630000000000002,.115)
    if i==5: label('-',x+.26,-1.8630000000000002,.14)
    for radius,z,color in [(.053,0,3),(.047,-.02,i)]:
        s.append(f'disc{{<{x},-1.8900000000000001,{z}>,z,{radius} pigment{{color srgb <{",".join(str(n/255) for n in bytes.fromhex(colors[color]))}>}} finish{{ambient 1 diffuse 0}}}}')
    label(t,x+.10,-1.9500000000000002,.16)
Path('cnt22_5M.pov').write_text('\n'.join(s))
subprocess.run(['povray','+Icnt22_5M.pov','+Ocnt22_5M.png','+W3532','+H1960','+A0.06','+R3','-D','+WT4'],check=True)
