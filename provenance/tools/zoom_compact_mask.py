"""Write and re-read matched GRAFIC refinement masks for a four-cell trace buffer."""
from contextlib import ExitStack
import json
from pathlib import Path
import struct

import numpy as np
from lcdm_g434_trace_density import grid
from zoom_trace_mask_capacity import buffered_mask, restrict_mask


def compact_masks(seed,target):
    region=json.loads((seed/'regions.json').read_text())[target]
    geometry={level:(np.array(off),np.array(dims)) for level,off,dims in region['poisson']}
    native={}
    origins={}
    for model,omega in (('l',.315),('q',.0493017)):
        origin=np.zeros(3,dtype=int)
        for level in range(8,13):
            off,dims=geometry[level]
            origin=2*(origin+off)
            source=seed/model/'ics'/f'level_{level:03}'/'ic_refmap'
            data,measured=grid(source,99,level,box_mpc_h=25,omega_m=omega)
            np.testing.assert_array_equal(origin,measured)
            np.testing.assert_array_equal(data.shape[::-1],dims)
            native[model,level]=source
            origins[level]=origin
    points=np.loadtxt(seed/'points.txt')
    cells=(np.floor(points*256).astype(int)+region['shift'])%256
    assert len(cells)==len(np.unique(cells,axis=0))
    parent_cells=cells*8-origins[11]
    parents=buffered_mask(parent_cells,geometry[11][1],4)
    original,_=grid(native['l',11],99,11)
    clipped=int(np.count_nonzero(parents & (original.T==0)))
    if target in ('g487','g503') and clipped:
        raise ValueError('Four-cell buffer extends outside the calculated finest region')
    parents &= original.T.astype(bool)
    for cell in parent_cells:
        assert parents[tuple(slice(v,v+8) for v in cell)].all()
    raw=parents
    counts={}
    for level in range(12,7,-1):
        off,dims=geometry[level]
        nx,ny,nz=dims
        if level==12:
            block=raw[tuple(slice(o,o+n//2) for o,n in zip(off,dims))]
            assert block.sum()==raw.sum()
            def plane(z):
                return np.repeat(np.repeat(block[:,:,z//2].T,2,axis=0),2,axis=1)
        else:
            def plane(z):
                return raw[:,:,z].T
        counts[level]=0
        with ExitStack() as stack:
            writers=[]
            for model in ('l','q'):
                folder=Path('compact',model)
                folder.mkdir(parents=True,exist_ok=True)
                dest=folder/f'mask_{level:03}'
                out=stack.enter_context(dest.open('xb'))
                with native[model,level].open('rb') as handle:
                    out.write(handle.read(56))
                writers.append(out)
            size=4*int(nx)*int(ny)
            marker=struct.pack('<i',size)
            for z in range(nz):
                flags=plane(z)
                count=np.count_nonzero(flags)
                counts[level]+=int(count)
                payload=flags.astype('<f4').tobytes() if count else None
                for out in writers:
                    out.write(marker)
                    if payload is None:
                        out.seek(size,1)
                    else:
                        out.write(payload)
                    out.write(marker)
        # Independent reader checks both cosmologies' record lengths, headers,
        # plane orientation and containment inside each original finest region.
        for model,omega in (('l',.315),('q',.0493017)):
            arr,origin=grid(Path('compact',model,f'mask_{level:03}'),99,level,omega_m=omega)
            original,_=grid(native[model,level],99,level,omega_m=omega)
            np.testing.assert_array_equal(origin,origins[level])
            for z in range(nz):
                flags=plane(z)
                np.testing.assert_array_equal(arr[z],flags)
                assert np.all(original[z][flags]==1)
            if level==12:
                for cell in cells*16-origin:
                    assert arr[tuple(slice(v,v+16) for v in cell[::-1])].all()
        if 8<level<12:
            raw=restrict_mask(raw,off,geometry[level-1][1])
    assert counts[12]==int(parents.sum())*8
    return counts,dict(padding_fine_cells=4,padding_clipped_fine_cells=8*clipped,
                       trace_parent_cells=len(points),trace_fine_cells=4096*len(points))
