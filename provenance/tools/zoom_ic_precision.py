"""Compare the signed GRAFIC fields on identical two-level zoom hierarchies."""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path

import numpy as np
from lcdm_g434_music_replay import FIELDS, FieldDifference, open_field, read_plane


def compare(model, level):
    roots = [Path(precision, model, "ics", f"level_{level:03}") for precision in ("double", "single")]
    fields = {"ic_refmap", *FIELDS}
    if model == "q":
        fields.difference_update(name for name in FIELDS if name.startswith(("ic_posc", "ic_velc")))
    for root in roots:
        if {p.name for p in root.iterdir()} != fields:
            raise ValueError(f"Unexpected GRAFIC files in {root}")
    results = {}
    for field in sorted(fields):
        with ExitStack() as stack:
            masks = [open_field(stack, root/"ic_refmap") for root in roots]
            streams = [open_field(stack, root/field) for root in roots]
            _, hdr, (nx, ny, nz) = masks[0]
            if any(header != hdr for _,header,_ in masks+streams):
                raise ValueError(f"GRAFIC geometry or cosmology differs at {level}/{field}")
            all_cells, marked = FieldDifference(), FieldDifference()
            for _ in range(nz):
                m, other_mask = [read_plane(s,nx*ny,field) for s,_,_ in masks]
                np.testing.assert_array_equal(m,other_mask)
                assert np.all((m==1)|(m==0))
                x, y = [read_plane(s,nx*ny,field) for s,_,_ in streams]
                if field in ("ic_refmap","ic_pvar_00001"):
                    np.testing.assert_array_equal(x,m)
                    np.testing.assert_array_equal(y,m)
                density = field=="ic_deltab"
                if density and min(x.min(),y.min())<=-1:
                    raise ValueError(f"Nonpositive gas density in {level}/{field}")
                all_cells.add(x,y,density)
                valid = m.astype(bool)
                marked.add(x[valid],y[valid],density)
            assert marked.cells>0 and all_cells.cells==nx*ny*nz
            results[field] = dict(all_cells=all_cells.report(density), marked_cells=marked.report(density))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="Compare the production levels 8 through 12")
    levels = range(8,13) if parser.parse_args().full else (8,9)
    result = {m:{level:compare(m,level) for level in levels} for m in ("l","q")}
    with Path("comparison.json").open("x") as output:
        json.dump(result,output,indent=2,allow_nan=False)
