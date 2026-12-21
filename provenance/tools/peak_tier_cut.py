"""Create a matched L11 control without drawing new phases or recomputing transfer fields."""
from pathlib import Path
import json
import struct
import numpy as np
from lcdm_g434_trace_density import grid
from peak_r2_capacity import hierarchy
from peak_tier_compare import collapse
from peak_r2_gas import addresses, centred, rms, A_INITIAL, TARGET, data


def write_mask(path,template,values):
    with template.open("rb") as src, path.open("xb") as output:
        output.write(src.read(56))
        size = struct.pack("<i",values.shape[2]*values.shape[1]*4)
        for plane in values:
            output.write(size)
            output.write(plane.astype("<f4").tobytes())
            output.write(size)


def stage(b):
    om = .315 if b=="l" else .0493017
    tag = "ic_pvar_00013" if b=="l" else "ic_pvar_00014"
    src = Path("tier",b)
    out = Path(b)
    out.mkdir()
    for i in range(8,12):
        name = f"ic{i}"
        if i<11:
            (out/name).symlink_to((src/name).resolve(strict=True))
        else:
            (out/name).mkdir()
            for item in (src/name).glob("ic_*"):
                if item.name not in ("ic_refmap",tag):
                    (out/name/item.name).symlink_to(item.resolve(strict=True))
        mask,off = grid(src/name/"ic_refmap",99,i,box_mpc_h=100.,omega_m=om)
        if i==10:
            parent,origin = mask,off
    start = off-2*origin
    stop = start+mask.shape[::-1]
    assert (start%2==0).all() and (stop%2==0).all()
    assert (start>=0).all() and (stop<=2*np.array(parent.shape[::-1])).all()
    sub = parent[tuple(slice(a//2,z//2) for a,z in zip(start[::-1],stop[::-1]))]
    expanded = sub.repeat(2,0).repeat(2,1).repeat(2,2)
    assert expanded.shape==mask.shape and (expanded>=mask).all()
    assert 8*np.count_nonzero(parent)==int(expanded.sum(dtype=float))==6226176
    write_mask(out/name/"ic_refmap",src/name/"ic_refmap",expanded)
    (out/name/tag).symlink_to("ic_refmap")
    actual,o = grid(out/name/tag,99,11,box_mpc_h=100.,omega_m=om)
    np.testing.assert_array_equal(actual,expanded)
    np.testing.assert_array_equal(off,o)
    for i in range(8,12):
        for item in (src/f"ic{i}").glob("ic_*"):
            if i!=11 or item.name not in ("ic_refmap",tag):
                assert item.samefile(out/f"ic{i}"/item.name)
    reg = data(src/"registration.json")
    marked = {str(i):reg["levels"][str(i)] for i in range(8,12)}
    marked["11"]["marked_cells"] = int(expanded.sum(dtype=float))
    octs = (256**3-1)//7+sum(marked[str(i)]["marked_cells"] for i in range(8,11))
    registration = dict(levels=marked,physical_oct_estimate=octs,finest_ic=11)
    (out/"registration.json").write_text(json.dumps(registration,indent=2)+"\n")
    if b=="l":
        matched = dict(marked,box_mpc_h=100.,finest_ic=11)
        (out/"matched.json").write_text(json.dumps(matched,indent=2)+"\n")
    return actual,off


def main():
    pos,lo,r2 = addresses()
    xyz = np.column_stack(np.nonzero(pos>=0))+lo
    result = {}
    previous = data(Path("difference.json"))
    old = data(Path("response.json"))
    diff = {}
    for b in "ql":
        mask,origin = stage(b)
        assert (mask.T[tuple((xyz-origin).T)]==1).all()
        if b=="q":
            shape,o = mask,origin
        else:
            np.testing.assert_array_equal(mask,shape)
            np.testing.assert_array_equal(origin,o)
        x,y,v = collapse(b,xyz)
        diff[b] = y-x
        for r in (1,2,4,12):
            keep = r2<=r*r
            err = diff[b][:,keep]
            raw = x[:,keep]
            row = result.setdefault(r,{})
            row[b] = dict(relative_delta=rms(err[:1])/rms(centred(raw[:1])),
                          relative_speed=rms(err[1:])/rms(centred(raw[1:])),
                          volume_rms_kms=rms(err[1:]),mass_rms_kms=rms(v[:,keep]-raw[1:]))
            np.testing.assert_allclose(row[b]["volume_rms_kms"],
                previous[str(r)][b]["rms_velocity_restriction_kms"],rtol=1.e-10,atol=0)
    for r,row in result.items():
        keep = r2<=r*r
        for key,sl,factor in (("velocity_kms",slice(1,4),A_INITIAL/TARGET),("density",slice(0,1),1.)):
            value = factor*rms(centred(diff["q"][sl,keep]-diff["l"][sl,keep]))
            row[key] = dict(reference_shift=value)
            if r>1:
                signal = old["apertures"][str(r)]["full"][key]
                row[key].update(over_gravity=value/signal["q_minus_n"],
                                over_residual=value/signal["q_minus_l_after_reference"])
    cap = hierarchy(Path("."))
    print(json.dumps(dict(apertures=result,forecast=cap),indent=2,allow_nan=False))


if __name__=="__main__":
    main()
