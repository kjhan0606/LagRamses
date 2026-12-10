#!/usr/bin/env python3
"""Export the intrinsic UV continuum implied by a matched native PARSEC reference.

Each column is a time-integrated luminosity density in erg/Angstrom per source
node, on exactly the compressed age intervals of the native Q/E table.
This reproduces its existing Q-constrained Planck and late-track priors.
Population weighting, sightline transfer, and observer projection are separate.
"""
from __future__ import annotations

import argparse
import io
import json
import os
from pathlib import Path
import re
import tempfile
from zipfile import ZipFile

import h5py
import numpy as np

from build_parsec_mixed_lowmass import load_upper_sed, lower_radiation_intervals
from build_parsec_native_sed import (
    HC_EV_ANGSTROM, Q_EDGES, Spectrum, digest, source_name, upper_radiation_intervals,
)
from build_parsec_pair_feedback import Z_GRIDS


def _sed_binding(path: Path, nodes_path: Path, nodes_digest: str, group_id: str) -> float:
    text = "\n".join(line.split("!")[0] for line in path.read_text().splitlines())
    for name, expected in (
        ("source_sha256", nodes_digest), ("group_set_id", group_id),
        ("population_binding", "common_imf_mixed_evolution"),
    ):
        values = re.findall(rf"\b{name}\s*=\s*'([^']*)'", text, re.I)
        if values != [expected]:
            raise ValueError(f"{path}: mismatched {name}")
    paths = re.findall(r"\bnode_history_file\s*=\s*'([^']*)'", text, re.I)
    if len(paths) != 1 or (path.parent / paths[0]).resolve() != nodes_path.resolve():
        raise ValueError(f"{path}: mismatched native history path")
    captures = re.findall(r"\bescape_fraction\s*=\s*([^,\s/]+)", text, re.I)
    if len(captures) != 1:
        raise ValueError(f"{path}: expected one escape_fraction")
    escape = float(captures[0].lower().replace("d", "e"))
    if not 0.0 <= escape <= 1.0:
        raise ValueError(f"{path}: invalid escape_fraction")
    return escape


def _reconstruct_node(record, source_mass, data, track, edges, wave, escape, spectrum):
    published = record[2]
    if source_mass is not None:
        mass, model_mass, terminal_yr = source_mass
        age, release, _, _ = lower_radiation_intervals(
            data, track, terminal_yr, edges, mass/model_mass*escape, spectrum, wave,
        )
        factor = 1.0  # Lower masses are scaled before compacting their intervals.
    else:
        data = data[np.r_[np.diff(data[:,0]) > 0, True]]
        age, release, *_ = upper_radiation_intervals(data, track, record[0], edges, spectrum, wave)
        factor = escape

    indices = np.searchsorted(age, published[:, 0])
    if np.any(indices >= age.size) or not np.array_equal(age[indices], published[:, 0]):
        raise ValueError("reconstructed age knots differ from the bound native history")
    ncolumn = published.shape[1]-1
    compact = np.vstack((
        np.zeros(release.shape[1]),
        [release[a+1:b+1].sum(axis=0) for a, b in zip(indices[:-1], indices[1:])],
    )) * factor
    expected = published[:,1:]
    delta = np.abs(compact[:,:ncolumn]-expected)
    tolerance = 1e-10*np.maximum(np.finfo(float).tiny, np.abs(expected))
    if np.any(delta > tolerance):
        raise ValueError("reconstructed Q/E/bolometric integrals differ from the bound native history")
    return compact[:,ncolumn:]


def export(bundle: Path, sed_path: Path, source_dir: Path, output: Path, wave: np.ndarray) -> dict:
    """Bind every UV release interval to the same mass, metallicity and ages as Q/E."""
    wave = np.asarray(wave, dtype=np.float64)
    if (wave.ndim != 1 or len(wave) < 2 or not np.isfinite(wave).all()
            or np.any(wave <= HC_EV_ANGSTROM/Q_EDGES[0]) or np.any(np.diff(wave) <= 0)):
        raise ValueError("ordered UV wavelengths must lie at photon energies below 11.2 eV")
    manifest = json.loads((bundle/"manifest.json").read_text())
    nodes_path = bundle/"nodes.dat"
    nodes_digest = digest(nodes_path)
    if manifest["output_sha256"]["nodes.dat"] != nodes_digest:
        raise ValueError("native nodes.dat checksum mismatch")
    group_id = manifest["group_set_id"]
    escape = _sed_binding(sed_path, nodes_path, nodes_digest, group_id)
    edges = np.asarray(manifest["group_edges_ev"])
    model, native = load_upper_sed(
        nodes_path, group_set_id=group_id, group_edges_sha256=manifest["group_edges_sha256"],
        group_edges_ev=edges, mixed=True,
    )
    by_node = {(n["z"], n["mass"]): n for n in manifest["nodes"]}
    if model != manifest["model"] or native.keys() != by_node.keys() or len(by_node) != len(manifest["nodes"]):
        raise ValueError("native source node manifest differs from the bound history")
    coords = {float(z): (z, y) for z, y in Z_GRIDS["precision_eleven"]}
    keys = sorted(native)
    source_checksums = manifest["parsec_inputs_sha256"]
    temp = tempfile.NamedTemporaryFile(dir=output.parent, prefix=f".{output.name}.", delete=False)
    temp.close()
    spectrum = Spectrum(64)
    archive_digests = {}
    try:
        with h5py.File(temp.name, "w") as h5:
            h5.attrs.update(
                schema="lagramses_parsec_uv_interval_v1",
                model=model,
                spectral_shape="native PARSEC Q-constrained Planck and full-track Planck tail",
                status="reference_control",
                source_nodes_sha256=nodes_digest,
                native_manifest_sha256=digest(bundle/"manifest.json"),
                sed_namelist_sha256=digest(sed_path),
                source_escape_fraction=escape,
                delta_units="erg Angstrom^-1 per source node per interval",
                source_weighting="apply native stellar IMF weights explicitly",
            )
            h5["wavelength_angstrom"] = wave
            h5["metallicity"], h5["mass_msun"] = np.array(keys).T
            counts = np.array([len(native[key][2]) for key in keys])
            offsets = np.r_[0, np.cumsum(counts)]
            h5["interval_offsets"] = offsets
            ages = h5.create_dataset("age_myr", (int(offsets[-1]),), dtype="f8")
            continuum = h5.create_dataset(
                "delta_l_lambda_erg_per_angstrom", (int(offsets[-1]), len(wave)), dtype="f8",
                chunks=(min(512, int(offsets[-1])), len(wave)), compression="gzip", compression_opts=1,
                shuffle=True, fletcher32=True,
            )
            for z in sorted({z for z,_ in keys}):
                zref = manifest["primordial_endpoint"]["physical_track_z_excluding_primordial_lithium"] if z == 0 else z
                zs, ys = coords[zref]
                archives = [source_dir/source_name(zs, ys, name) for name in ("photons", "tracks")]
                for archive in archives:
                    if archive.name not in archive_digests:
                        archive_digests[archive.name] = digest(archive)
                    if archive_digests[archive.name] != source_checksums[archive.name]:
                        raise ValueError(f"PARSEC archive checksum mismatch: {archive.name}")
                with ZipFile(archives[0]) as photons, ZipFile(archives[1]) as tracks:
                    for i, key in enumerate(keys):
                        if key[0] != z:
                            continue
                        node = by_node[key]
                        src_mass = node.get("radiation_source_mass", key[1])
                        data = np.loadtxt(io.BytesIO(photons.read(source_name(zs, ys, "photons", src_mass))), skiprows=3)
                        track = np.loadtxt(io.BytesIO(tracks.read(source_name(zs, ys, "tracks", src_mass))), skiprows=3)
                        model_mass = ((key[1], src_mass, node["age_yr"])
                                      if "radiation_source_mass" in node else None)
                        try:
                            values = _reconstruct_node(
                                native[key], model_mass, data, track, edges, wave, escape, spectrum,
                            )
                        except ValueError as exc:
                            raise ValueError(f"Z={z:g} mass={key[1]:g}: {exc}") from exc
                        if not np.isfinite(values).all() or np.any(values < 0):
                            raise ValueError("invalid continuum interval luminosity")
                        where = slice(offsets[i],offsets[i+1])
                        ages[where] = native[key][2][:,0]
                        continuum[where] = values
                print(f"Reconstructed Z={z:g}", flush=True)
            h5.attrs["parsec_archives_sha256"] = json.dumps(archive_digests, sort_keys=True)
        os.link(temp.name, output)
    finally:
        Path(temp.name).unlink(missing_ok=True)
    return {"status":"reference_control", "source_nodes_sha256":nodes_digest,
            "node_count":len(keys), "interval_count":int(offsets[-1]), "wavelength_count":len(wave)}


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--bundle", type=Path, required=True)
    args.add_argument("--native-sed-namelist", type=Path, required=True)
    args.add_argument("--source-dir", type=Path, required=True)
    args.add_argument("--output", type=Path, required=True)
    args.add_argument("--wavelength-angstrom", type=float, nargs="+", default=list(range(1250,2601,25)))
    cfg = args.parse_args()
    if cfg.output.exists():
        args.error(f"output already exists: {cfg.output}")
    print(json.dumps(export(cfg.bundle,cfg.native_sed_namelist,cfg.source_dir,
                            cfg.output,np.array(cfg.wavelength_angstrom)),sort_keys=True))


if __name__ == "__main__":
    main()
