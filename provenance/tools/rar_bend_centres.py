"""Fixed halo and baryonic fields, with the same displaced apertures in both models."""
from pathlib import Path
import sys
import numpy as np
from rar_apertures import centroid, measure, bend
from rar_relative_angle import (sources, volume, write_table, discrete_reference,
                                A0_CGS, KPC_CM, UNITS_TIME_S, M_PER_KPC)
from ddo133_field import halo_parameters


src,light,out = map(Path,sys.argv[1:])
out.mkdir()
details,summary = [],[]
for cells in (256,512):
    for gal,name,r,stars,gas,ref in sources(src,light,cells):
        print(cells,gal,name,flush=True)
        keep = r>=1
        r = r[keep]
        halo = halo_parameters(stars.sum(),0.,0.)
        centres = dict(origin=(0,0),stars=centroid(stars),gas=centroid(gas),
                       total=centroid(stars+gas),px=(.125,0),mx=(-.125,0),py=(0,.125),my=(0,-.125))
        g,q = discrete_reference(volume(stars,gas,32,cells),1/cells,A0_CGS*UNITS_TIME_S**2/(32*KPC_CM))
        for rays in (64,256,512):
            for centre,(x,y) in centres.items():
                a = measure(g,q,halo,r,x,y,rays)
                b = bend(r,np.log10(a))
                gap = b[1]-b[2]
                np.testing.assert_allclose(gap,bend(r,np.log10(a[1]/a[2])),atol=1e-14,rtol=0)
                if centre=='origin':
                    if rays==64:
                        np.testing.assert_allclose(a,ref[:,keep],rtol=2e-10,atol=1e-24)
                    original = gap.copy()
                key = dict(galaxy=gal,gas=name,cells=cells,rays=rays,centre=centre,x=x,y=y)
                summary.append(dict(**key,peak=max(abs(gap)),change=max(abs(gap-original)),
                                    flips=sum(gap*original<0),first=gap[0]))
                for j,rad in enumerate(r):
                    k = j-1
                    interior = 0<j<len(r)-1
                    details.append(dict(**key,r=rad,bar=a[0,j],qumond=a[1,j],nfw=a[2,j],
                                        q_bend=b[1,k] if interior else '',h_bend=b[2,k] if interior else '',
                                        gap=gap[k] if interior else ''))
        del g,q
assert len(summary)==192
write_table(out/'summary.csv',summary)
write_table(out/'rings.csv',details)
