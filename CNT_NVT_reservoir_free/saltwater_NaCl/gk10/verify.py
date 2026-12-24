from pathlib import Path
import numpy as np
from MDAnalysis.coordinates.TRR import TRRFile
for d in sorted(Path('.').glob('cnt_10_10_NaCl*8nm')):
 t=d.name.split('_')[4]
 f=d/'NVT_pme09/nvt.trr'
 n=int((f.parent/'nvt.gro').open().readlines()[1])
 with TRRFile(str(f)) as tr, f.open('rb') as raw:
    for j in range(5):
        a=tr.read()
        buf=raw.read(120+n*12)
        v=np.frombuffer(buf,dtype='>f4',offset=120).reshape(n,3)
        assert np.allclose(v,a.v) and abs(a.time-.004*j)<1e-6
    raw.seek(-(120+n*12),2)
    assert np.frombuffer(raw.read(84),dtype='>f4')[19]==10000
 print(t,'verified')
