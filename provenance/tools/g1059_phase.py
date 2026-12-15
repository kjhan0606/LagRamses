"""Check the realized Group 1059 noise samples against both periodic parents."""
from itertools import product
from pathlib import Path
import re
import sys
import numpy as np
from ngc2403_external_halo import write_table


def read(path,n):
    assert np.all(np.fromfile(path,dtype='<u4',count=3)==n)
    assert path.stat().st_size==12+8*n**3
    return np.memmap(path,mode='r',dtype='<f8',offset=12,shape=(n,n,n))


def stats(case,level,a,b):
    diff = a-b
    return dict(case=case,level=level,n=len(a),rms_ref=np.sqrt(np.mean(b*b)),
                relative_rms=np.linalg.norm(diff)/np.linalg.norm(b),
                correlation=np.corrcoef(a,b)[0,1],max_abs=np.max(abs(diff)))


base,out = map(Path,sys.argv[1:])
parent8 = read(base/'qumond_lcdm_grafic_z49_n256_1260246/work_lcdm/wnoise_0008.bin',256)
parent9 = read(base/'dmo_parent_z49_n512_1754998/work/wnoise_0009.bin',512)
cells = np.floor(256*np.loadtxt('points.txt')).astype(int)
assert cells.shape==(810,3)
fine = (2*cells[:,None,:]+np.array(list(product((0,1),repeat=3)))).reshape(-1,3)
rows = []
samples = []
for name in ('lcdm_g1059_ic_1756774','lcdm_g1059_l11_1756821'):
    root = base/name/'g1059'
    log = Path(name+'.txt').read_text()
    shift, = re.findall(r'Domain shifted by\s*\(([^)]+)\)',log)
    shift = np.fromstring(shift,sep=',',dtype=int)
    def level(i):
        pair, = re.findall(r'Level\s+'+str(i)+r' :\s+offset = \(([^)]+)\).*?size = \(([^)]+)\)',log,re.S)
        return [np.fromstring(t,sep=',',dtype=int) for t in pair]
    origin,size = level(9)
    assert np.all(size==size[0])
    side = int(2*size[0])
    start = 2*origin-2*shift-side//4
    idx = (fine-start)%512
    assert np.all(idx<side)
    coarse = read(root/'wnoise_0008.bin',256)
    zoom = read(root/'wnoise_0009.bin',side)
    # Periodic parent at L8, stored convolution subvolume at L9.
    registered = np.roll(coarse,-shift,axis=(0,1,2))
    rows.append(stats(name,8,registered.ravel(),parent8.ravel()))
    assert rows[-1]['max_abs']<3e-15
    values = zoom[tuple(idx.T)]
    ref = parent9[tuple(fine.T)]
    rows.append(stats(name,9,values,ref))
    rows.append(stats(name+'_x_shift_control',9,values,parent9[tuple(((fine+[1,0,0])%512).T)]))
    samples.append(values)
    off,extent = level(11 if 'l11' in name else 12)
    print(name,'shift',shift,'start',start,'finest noise GiB',np.prod(2*extent)*8/2**30)
rows.append(stats('zoom_pair',9,samples[1],samples[0]))
write_table(out/'summary.csv',rows)
