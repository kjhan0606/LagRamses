"""Pointwise midplane vector control at the same rays as the QUMOND solution."""
from pathlib import Path
import sys
import numpy as np
from rar_relative_angle import sources, volume, KPC_CM, sample, A0_CGS, write_table
from analyze_qumond_spherical_reference import periodic_poisson, fourth_order_force, simple_nu_excess_factor

src,light,out = map(Path,sys.argv[1:])
out.mkdir()
rows = []
for galaxy,name,r,stars,gas,ref in sources(src,light,256):
    values = []
    for k in (0,1):
        density = volume(stars,np.rot90(gas,k),32,256)
        force = fourth_order_force(periodic_poisson(density,1/256),1/256)
        v,_ = sample(force,r,dict(unit_length_cm=32*KPC_CM))
        radial,tangential = v
        np.testing.assert_allclose(radial.mean(axis=1),ref[0],rtol=2e-10,atol=1e-24)
        # The vertical component cancels by reflection in the midplane.
        norm = np.hypot(radial,tangential)
        local = (1+simple_nu_excess_factor(norm,A0_CGS/100))*radial
        values.append(local.mean(axis=1))
        del force,density
    for i in np.flatnonzero(r>=1):
        a,b = (v[i] for v in values)
        assert a>0 and b>0
        rows.append(dict(galaxy=galaxy,gas=name,r=r[i],local0=a,local90=b,
                         local_dex=np.log10(b/a)))
write_table(out/'local.csv',rows)
