"""Two-mode subhorizon GRAFIC reader diagnostic, never a production realization."""

import argparse
import json
from pathlib import Path

import numpy as np

from check_grafic_zoom_reader import HEADER, record, read_header

SIZE = 32


def prepare(run, source):
    with np.load(source, allow_pickle=False) as archive:
        data = {key: archive[key] for key in archive.files}
    if data.pop("schema").item() != "rar_signed_v1":
        raise ValueError("Expected dimensionless signed modes")
    k = data.pop("k_Mpc_inv")
    if k.ndim != 1 or k.size < 2 or not np.isfinite(k).all() or k[0] <= 0 or np.any(np.diff(k) <= 0):
        raise ValueError("Invalid wave numbers")
    z, H, h0, wb, wf, mass = (float(data.pop(key).item()) for key in
                              ("z", "H_km_s_Mpc", "H0", "ombh2", "fdmh2", "mass_eV"))
    if z not in (19, 49, 99) or not np.isfinite(H) or H <= 0 or (h0, wb, wf, mass) != (67, .022, .12, 1e-22):
        raise ValueError("Unexpected reader cosmology")
    a, h = 1 / (1 + z), h0 / 100
    om, ob = (wb + wf) / h**2, wb / h**2
    length = 25 / h
    target = 2 * np.pi * np.array([1, 8]) / length
    if target[0] < k[0] or target[-1] > k[-1] or target[0] < 10 * a * H / 299792.458:
        raise ValueError("Require resolved, subhorizon modes within transfer range")

    def sample(name):
        values = data[name]
        if values.shape != k.shape or not np.isfinite(values).all():
            raise ValueError(name)
        return np.interp(np.log(target), np.log(k), values)

    modes = {}
    for label, species in (("b", "baryon"), ("c", "fdm")):
        modes["delta" + label] = sample("delta_" + species)
        # Re[i exp(i theta)] = -sin(theta), V = -div(v)/(aH).
        modes["vel" + label] = -a * H / target * sample("v_newtonian_" + species)
    peak = max(np.abs(modes[key]).max() for key in ("velb", "velc"))
    if not np.isfinite(peak) or peak == 0:
        raise ValueError("No velocity signal")
    scale = .001 / peak
    zz, _, xx = np.indices((SIZE,) * 3)
    angle = (2*np.pi*xx/SIZE + .3, 16*np.pi*zz/SIZE - .7)
    fields = {"posc" + axis: np.zeros_like(xx) for axis in "xyz"}
    for label in ("b", "c"):
        d, v = scale * modes["delta" + label], scale * modes["vel" + label]
        if not np.isfinite([d, v]).all() or np.abs(d).sum() >= .1:
            raise ValueError("Invalid linear amplitudes")
        fields["delta" + label] = d[0]*np.cos(angle[0]) + d[1]*np.cos(angle[1])
        fields["vel" + label + "x"] = v[0]*np.sin(angle[0])
        fields["vel" + label + "y"] = np.zeros_like(xx)
        fields["vel" + label + "z"] = v[1]*np.sin(angle[1])
    fields["delta"] = (wb*fields["deltab"] + wf*fields["deltac"]) / (wb + wf)
    header = HEADER.pack(SIZE, SIZE, SIZE, length/SIZE, 0., 0., 0., a, om, 1-om, h0, ob)
    ic = run / "ic"
    ic.mkdir()
    for name, values in fields.items():
        with (ic / ("ic_" + name)).open("xb") as stream:
            stream.write(record(header))
            for plane in values.astype("<f4"):
                stream.write(record(plane.tobytes()))
    report = dict(z=z, H_km_s_Mpc=H, k_Mpc_inv=target.tolist(), curvature_amplitude=scale,
                  amplitudes={key: (scale*value).tolist() for key, value in modes.items()})
    with (run / "signed_modes.json").open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)


def configure(run, template, z):
    """Request exactly the unevolved state using the stored single-precision epoch."""
    with (run/"ic/ic_deltac").open("rb") as stream:
        header = read_header(stream)
    a, om, ol, h0, ob = header[7:]
    if z not in (19,49,99) or a != float(np.float32(1/(1+z))) or h0 != 67.:
        raise ValueError("Wrong transfer epoch or H0")
    lines = template.read_text().splitlines()
    for key,value in dict(omega_b=ob,omega_m=om,omega_l=ol,h0=h0,aout=a).items():
        index, = [i for i,line in enumerate(lines) if line.startswith(" "+key+"=")]
        lines[index] = f" {key}={value}"
    with (run/"signed.nml").open("x") as stream:
        stream.write("\n".join(lines)+"\n")
    return a


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("--redshift",type=int,choices=(19,49,99))
    args = parser.parse_args()
    prepare(args.run, args.source)
    if args.redshift is not None:
        print(configure(args.run, Path(__file__).with_name("fdm_grafic_phase.nml"),args.redshift))
