"""Compare the initial RAMSES hierarchy for box and buffered Lagrangian masks."""
import json
from pathlib import Path

import numpy as np
from lcdm_g434_trace_density import grid
from peak_r2_capacity import smooth


def restrict_mask(mask,offset,parent_dims):
    nx,ny,nz=mask.shape
    reduced=mask.reshape(nx//2,2,ny//2,2,nz//2,2).any(axis=(1,3,5))
    parent=np.zeros(parent_dims,dtype=bool)
    parent[tuple(slice(o,o+n) for o,n in zip(offset,reduced.shape))]=reduced
    return parent


def buffered_mask(cells,shape,padding):
    mask=np.zeros(shape,dtype=bool)
    for cell in cells:
        left,right=cell-padding//2,cell+8+padding//2
        assert np.all(left>=0) and np.all(right<=shape)
        mask[tuple(slice(l,h) for l,h in zip(left,right))]=True
    return mask


def hierarchy(finest_parents, geometry):
    # All arrays in this calculation use xyz axis order. Level 11 cells each
    # carry one decision to refine eight level 12 children.
    raw = finest_parents
    child = None
    counts = {8:128**3}
    marked = {12:8*int(raw.sum())}
    for level in range(11,7,-1):
        dims = tuple(geometry[level][1])
        assert raw.shape == dims
        marked[level] = int(raw.sum())
        if child is None:
            active = smooth(raw.copy())
        else:
            active = smooth(smooth(child) | raw)
        assert not any(active.take([0,-1],axis=i).any() for i in range(3))
        counts[level+1] = int(active.sum())
        if level > 8:
            offset = geometry[level][0]
            parent_dims = geometry[level-1][1]
            raw,child = (restrict_mask(mask,offset,parent_dims) for mask in (raw,active))
    cdm = {i:8*n-counts.get(i+1,0) for i,n in counts.items()}
    octs = (8**8-1)//7 + sum(n for i,n in counts.items() if i>8)
    assert 1+7*octs == sum(cdm.values()) and sum(n*8**(12-i) for i,n in cdm.items())==8**12
    return dict(octs=octs,cdm=sum(cdm.values()),grids=counts,cdm_by_level=cdm,
                marked=marked,within_current_totals=octs<40_000_000 and sum(cdm.values())<256_000_000)


def main():
    selected=json.loads(Path('regions.json').read_text())
    result={}
    for target in ('g451','g1059','g487','g503'):
        geom={level:(np.array(offset),np.array(dims)) for level,offset,dims in selected[target]['poisson']}
        origin=np.zeros(3,dtype=int)
        for level in range(9,12):
            origin=2*(origin+geom[level][0])
        if target=='g451':
            # Test the restriction and smoothing against a realized ellipsoidal
            # hierarchy, including the actual reader count of CDM particles.
            seed=Path('g451_seed')
            field,off=grid(seed/'l/ics/level_011/ic_refmap',99,11)
            np.testing.assert_array_equal(off,origin)
            control=hierarchy(field.T>.5,geom)
            saved=json.loads(Path('control.json').read_text())['initial_lcdm_hierarchy']
            for key in ('cdm','octs','grids','cdm_by_level'):
                assert json.loads(json.dumps(control[key]))==saved[key]
            assert control['cdm']==json.loads(Path('first.json').read_text())['initial_cdm']
            for row in json.loads((seed/'l.json').read_text()):
                assert control['marked'][row['level']] == row['marked']
            result[target]={'measured_mask':control}
            continue
        offset,fine=geom[12]
        assert np.all(fine%2==0)
        # The grafic2 box query uses the realized finest AABB, shrunk on
        # each face by padding+1=9 finest cells. MUSIC samples the first
        # child centre (2i+0.5) and flags all eight siblings.
        from configparser import ConfigParser
        config=ConfigParser()
        config.read(f'{target}.conf')
        assert config['setup']['region']=='box' and config.getint('setup','padding')==8
        assert config['output']['format']=='grafic2'
        axes=[np.flatnonzero((2*np.arange(n//2)+.5>=9)&(2*np.arange(n//2)+.5<=n-9)) for n in fine]
        lo=offset+np.array([a[0] for a in axes])
        hi=offset+1+np.array([a[-1] for a in axes])
        native=np.zeros(geom[11][1],dtype=bool)
        native[tuple(slice(l,h) for l,h in zip(lo,hi))]=True
        result[target]={'box':hierarchy(native,geom)}
        points=np.loadtxt(f'{target}.txt')
        cells=((np.floor(points*256).astype(int)+selected[target]['shift'])%256)*8-origin
        assert len(np.unique(cells,axis=0))==len(cells)
        for padding in (4,8):
            mask=buffered_mask(cells,native.shape,padding)
            assert all(mask[tuple(slice(l,l+8) for l in cell)].all() for cell in cells)
            res=hierarchy(mask,geom)
            res['outside_native_fine_cells']=8*int(np.count_nonzero(mask & ~native))
            res['trace_fine_cells']=len(cells)*4096
            result[target][f'trace_pad_{padding}']=res
    Path('capacity.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()
