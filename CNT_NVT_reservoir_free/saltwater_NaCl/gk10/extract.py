from pathlib import Path
import numpy as np, json
for d in sorted(Path('.').glob('cnt_10_10_NaCl*8nm'),reverse=True):
 f=d/'NVT_pme09/nvt.trr'
 meta=json.loads((d/'setup.json').read_text())
 l=(f.parent/'nvt.gro').read_text().splitlines()[2:-1]
 n=len(l); m=meta['NaCl_pairs']; w=(n-1320-2*m)//3
 assert [a[10:15].strip() for a in l]==['C']*1320+['OW','HW1','HW2']*w+['Na']*m+['Cl']*m
 dt=np.dtype([('h','>i4',21),('box','>f4',9),('v','>f4',(n,3))])
 assert f.stat().st_size==2500001*dt.itemsize
 tag=d.name.split('_')[4]
 dest=Path('gk10')/(tag+'.npy')
 if tag!=__import__('sys').argv[1]:continue
 print(tag,w,m,flush=True)
 a=np.lib.format.open_memmap(dest.with_suffix('.tmp'),mode='w+',dtype='f4',shape=(2500000,w+2*m))
 with f.open('rb') as fp:
  for i in range(0,2500001,2048):
   r=np.fromfile(fp,dt,min(2048,2500001-i)); h=r['h']
   assert (h[:,0]==1993).all() and (h[:,14]==12*n).all() and (h[:,16]==n).all() and (h[:,17]==2*np.arange(i,i+len(r))).all()
   if i+len(r)>2500000:r=r[:-1]
   z=r['v'][:,1320:,2]
   a[i:i+len(z),:w]=(z[:,:3*w].reshape(len(z),w,3)*[15.999,1.008,1.008]).sum(2)/18.015
   a[i:i+len(z),w:]=z[:,3*w:]
 del a
 dest.with_suffix('.tmp').rename(dest)
 print('done',tag,flush=True)
