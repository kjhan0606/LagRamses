"""Prepare nested GRAFIC test maps with identical parent gas fields."""
from pathlib import Path
import shutil
import struct
import sys
import numpy as np

src=Path(sys.argv[1])
for top in (8,):
    root=Path(f'l{top}')
    (root/'ssp').mkdir()
    for path in (src/'ssp').iterdir():
        shutil.copyfile(path,root/'ssp'/path.name)
    for level in range(3,top+1):
        dest=root/f'ic{level}'
        dest.mkdir()
        n=2**level
        for path in (src/f'ic{min(level,5)}').glob('ic_*'):
            raw=path.read_bytes()
            if path.name!='ic_refmap' and level<=5:
                (dest/path.name).write_bytes(raw)
                continue
            head=list(struct.unpack('<4i9fi',raw[:56]))
            m=min(n,32)
            assert head[:4]==[48,m,m,m] and head[-1]==48 and head[4]==16/m
            assert head[8]==np.float32(.02) and head[9]==head[12]==np.float32(.0493017)
            head[1:5]=[n,n,n,16/n]
            if path.name=='ic_refmap':
                z=np.zeros((n,n,n),dtype='<f4')
                if level<top:
                    low,high={3:(1,7),4:(4,12),5:(12,22),6:(28,40),7:(63,73)}[level]
                    z[low:high,low:high,low:high]=1
            else:
                planes=np.frombuffer(raw,offset=56,dtype='<i4').reshape(m,m*m+2)
                assert np.all(planes[:,[0,-1]]==4*m*m)
                original=planes[:,1:-1].view('<f4').reshape(m,m,m)
                ratio=n//m
                z=original.repeat(ratio,0).repeat(ratio,1).repeat(ratio,2)
                np.testing.assert_array_equal(z.reshape(m,ratio,m,ratio,m,ratio).mean((1,3,5),dtype=float),original)
            assert np.isfinite(z).all()
            tag=struct.pack('<i',4*n*n)
            (dest/path.name).write_bytes(struct.pack('<4i9fi',*head)+
                                        b''.join(tag+p.tobytes()+tag for p in z))
