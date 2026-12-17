"""Make tiny, uniform metallicity perturbations in copied GRAFIC fields."""
from pathlib import Path
import json
import struct

I=struct.Struct('<i')
H=struct.Struct('<3i9f')

def edit(path,value):
    data=path.read_bytes()
    if len(data)<H.size+8 or I.unpack_from(data,0)[0]!=H.size or I.unpack_from(data,H.size+4)[0]!=H.size:
        raise ValueError(f'{path}: invalid header records')
    nx,ny,nz,*_=H.unpack_from(data,4)
    if (nx,ny,nz) not in ((8,8,8),(16,16,16)): raise ValueError(f'{path}: unexpected dimensions')
    out=bytearray(data[:H.size+8]); pos=H.size+8
    for _ in range(nz):
        n=I.unpack_from(data,pos)[0]
        if n!=nx*ny*4 or I.unpack_from(data,pos+4+n)[0]!=n: raise ValueError(f'{path}: invalid plane')
        payload=struct.pack('<f',value)*(nx*ny)
        out.extend(I.pack(n));out.extend(payload);out.extend(I.pack(n));pos+=n+8
    if pos!=len(data): raise ValueError(f'{path}: trailing bytes')
    path.write_bytes(out)

result={}
floor_float=struct.unpack('<f',struct.pack('<f',1e-11))[0]
floor_bits=struct.unpack('<I',struct.pack('<f',floor_float))[0]
edge=struct.unpack('<f',struct.pack('<I',floor_bits+(floor_float<1e-11)))[0]
for case,z in [('zero',0.),('subgrid_off',2.**-40),('subgrid_on',2.**-40),('edge',edge),('low',2.**-26)]:
    for level in (3,4):
        for field,value in [('00001',z),('00003',.25-z),('00006',z)]:
            edit(Path(case)/f'ic{level}'/f'ic_pvar_{field}',value)
    result[case]={'target_metallicity':z,'float32_metallicity':struct.unpack('<f',struct.pack('<f',z))[0],
                  'helium_float32':struct.unpack('<f',struct.pack('<f',.25-z))[0]}
print(json.dumps(result,indent=2,allow_nan=False))
