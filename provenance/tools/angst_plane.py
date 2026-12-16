"""Retain midplane vector fields for fixed sky and beam tests."""
from pathlib import Path
from itertools import product
import sys
import numpy as np
from angst_field import measure,read_csv,write_csv,phi,radii
from vla_angst_light import ISOPHOTES

meta,images,maps = map(Path,sys.argv[1:4])
mode = sys.argv[4]
ref = Path('provenance/results')/('angst_field_1763985' if mode=='base' else 'angst_field_1763987')
records,arrays,planes = [],{},{}
from scipy.ndimage import map_coordinates
from angst_field import points,rays
assert __debug__ and mode in ('base','fine')
for iso,thickness in product(ISOPHOTES,('0.2','0.0')):
    print(iso,thickness,flush=True)
    rows,bank = measure(meta,images,maps,mode,iso,thickness,export=False,planes=planes)
    if (iso,thickness)==('1_25p5','0.2'):
        with np.load(ref/'rays.npz') as old:
            for key,values in bank.items():
                np.testing.assert_allclose(values,old[key],rtol=1e-9,atol=1e-12)
    records.extend(dict(iso=iso,thickness=thickness,**row) for row in rows)
    for key,values in bank.items():
        tag = f'{iso}_{thickness}_{key}'
        arrays[tag] = values
        dx = 8 if mode=='base' else 4
        uv = (points+320)/dx-.5
        for layer,ref_radial in zip(planes[tag],values[:2],strict=True):
            xy = np.stack([map_coordinates(f,uv,order=1) for f in layer])
            np.testing.assert_allclose(-(xy*rays[:,None,:]).sum(axis=0),ref_radial,atol=1e-12)
assert len(records)==96 and len(arrays)==32
write_csv(Path('fields.csv'),records)
assert arrays.keys()==planes.keys()
np.savez('planes.npz',dx=dx,**planes)
np.savez('rays.npz',phi=phi,radii=radii,**arrays)
