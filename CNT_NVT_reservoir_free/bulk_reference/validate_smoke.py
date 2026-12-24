from pathlib import Path
import numpy as np
from MDAnalysis.coordinates.TRR import TRRFile
import os,bulk_gk as b
for l in Path('smoke.log').read_text().splitlines():
 tag,p=l.split()
 os.chdir(p)
 s,w,m,fmt=b.parse()
 with open('prod.trr','rb') as fp:
  L=float(np.fromfile(fp,fmt,1)['box'][0,0,0])
  fp.seek(0)
  a=b.read(fp,fmt,0,11,L,w,m)
 with TRRFile('prod.trr') as tr:
  for i in range(11):
   frame=tr.read()
   u=np.average(frame.v[:3*w].reshape(w,3,3),axis=1,weights=[15.999,1.008,1.008])
   assert np.allclose(a[i,:w],u,atol=1e-6) and np.allclose(a[i,w:],frame.v[3*w:])
 print(tag,'OK')
x=np.random.default_rng(42).normal(size=(b.N,19,3))
assert np.isclose(b.corr(x)[700],np.mean(x[:-700]*x[700:]))
print('ACF ok')
