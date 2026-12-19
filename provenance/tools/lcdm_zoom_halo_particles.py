"""Count CDM mass classes within a catalogued halo in one lagRamses HDF5 snapshot."""

import argparse
import json
import re
from pathlib import Path

import h5py
import numpy as np

from ramses_snapshot_units import physical_units

CHUNK_SIZE = 500_000
PTYPE_STAR = 1
PTYPE_DM = 0  # Native cuRamses/lagRamses ptypep, not the RAMSES FAM_DM field.
CDM_TARGET = 1_000_000


def initial_classes(reader):
    """Hydro GRAFIC unit box, one conserved CDM particle per initial leaf.

    The legacy reader records initial leaves directly. The calibrated L14
    ledger records initial particles by their GRAFIC level and may allow an
    additional AMR level. In both cases the caller must verify provenance.
    """
    nml = (reader/"effective.nml").read_text()
    def number(key):
        values = re.findall(r"^\s*"+key+r"\s*=\s*([0-9.+EeDd-]+)\s*$",nml,re.M|re.I)
        if len(values)!=1:
            raise ValueError("Missing or ambiguous reader setting "+key)
        return float(values[0].lower().replace("d","e"))
    om, ob = number("omega_m"), number("omega_b")
    if not 0 < ob < om < np.inf or number("boxlen")!=1 or not re.search(
            r"^\s*hydro\s*=\s*\.true\.\s*$",nml,re.M|re.I):
        raise ValueError("Require a cosmological hydro unit box")
    if (reader/"reader_density_check.json").is_file():
        rows = json.loads((reader/"reader_density_check.json").read_text())["levels"]
        levels = [r["level"] for r in rows]
        counts = [r["leaves"] for r in rows]
        if levels and levels[-1] != number("levelmax"):
            raise ValueError("Legacy reader must cover its declared finest level")
    else:
        marker = (reader/"COMPLETE").read_text().strip()
        if marker != "REFERENCE_LEDGER_VERIFIED l":
            raise ValueError("Require the calibrated LCDM initial-ledger marker")
        summary = json.loads((reader/"summary.json").read_text())
        reported = summary["particles_by_initial_level"]
        levels = sorted(int(key) for key in reported)
        if set(reported) != {str(level) for level in levels}:
            raise ValueError("Noncanonical initial-level labels")
        counts = [reported[str(level)] for level in levels]
        if type(summary["total_cdm"]) is not int or sum(counts) != summary["total_cdm"]:
            raise ValueError("Initial mass-class count disagrees with total CDM")
        if levels and levels[-1] > number("levelmax"):
            raise ValueError("Initial finest level exceeds the AMR cap")
    if (not levels or any(type(i)!=int or not 1<=i<=22 for i in levels)
            or levels!=list(range(levels[0],levels[-1]+1))
            or levels[0]!=number("levelmin")
            or any(type(n)!=int or n<0 for n in counts) or not counts[-1]
            or sum(n*8**(levels[-1]-l) for n,l in zip(counts,levels))!=8**levels[-1]):
        raise ValueError("Initial leaf levels must tile the unit box")
    return om, np.array(levels), np.array(counts), (1-ob/om)*8.**(-np.array(levels))


def inventory(snapshot, center_box, r200c_kpc, expected_a, fine_mass_code, *, science_radii_kpc=(),
              annulus_edges_kpc=None, disc_normal=None, half_height_kpc=None, ic_reader=None, birth_log=None, dark_layers=False):
    center_box = np.asarray(center_box, dtype=np.float64)
    if center_box.shape != (3,) or not np.all((0 <= center_box) & (center_box < 1)):
        raise ValueError("Expected three halo-centre coordinates in [0, 1) in the snapshot frame")
    inputs = np.array([r200c_kpc, expected_a, fine_mass_code])
    if not np.all(np.isfinite(inputs) & (inputs > 0)):
        raise ValueError("Radius, scale factor and finest CDM mass must be finite and positive")

    science_radii = np.asarray(science_radii_kpc, dtype=np.float64)
    if (science_radii.ndim != 1 or not np.all(np.isfinite(science_radii) & (science_radii > 0))
            or len(np.unique(science_radii)) != len(science_radii)):
        raise ValueError("Science aperture radii must be finite, positive and unique")

    annuli = any(v is not None for v in (annulus_edges_kpc, disc_normal, half_height_kpc))
    if dark_layers and not annuli:
        raise ValueError("Dark layers require a disc frame")
    if birth_log is not None and (not annuli or ic_reader is None):
        raise ValueError("Birth marker requires disc annuli and a verified IC reader")
    if annuli:
        edges = np.asarray(annulus_edges_kpc, dtype=float)
        normal = np.asarray(disc_normal, dtype=float)
        if (edges.ndim != 1 or edges.size < 2 or not np.isfinite(edges).all()
                or edges[0] < 0 or not np.all(np.diff(edges) > 0)
                or normal.shape != (3,) or not 0 < np.linalg.norm(normal) < np.inf
                or half_height_kpc is None or not 0 < half_height_kpc < np.inf):
            raise ValueError("Specify ordered annulus edges, disc normal and positive half height")
        normal = normal / np.linalg.norm(normal)
        # Match the right-handed frame in rar_zoom_ring_forces.
        e1 = np.cross(np.eye(3)[np.argmin(abs(normal))], normal)
        e1 /= np.linalg.norm(e1)
        frame = np.stack((e1, np.cross(normal, e1), normal))
        bins = len(edges) - 1
        ring_counts = np.zeros((bins, 3), dtype=np.int64)
        ring_masses = np.zeros((bins, 3))
        stellar_moments = np.zeros((bins, 3))

    with h5py.File(snapshot, "r") as handle:
        attrs = handle["header"].attrs
        epoch, code_box, width_mpc_h, h0, omega_m = [float(np.asarray(attrs[key]).item())
                                                    for key in ("aexp", "boxlen", "boxlen_ini", "h0", "omega_m")]
        if not np.all(np.isfinite([epoch, code_box, width_mpc_h, h0, omega_m])):
            raise ValueError("Snapshot has nonfinite cosmological units")
        if (abs(epoch - expected_a) > 1e-6 or abs(code_box - 1) > 1e-12
                or min(epoch, width_mpc_h, h0, omega_m) <= 0):
            raise ValueError("Expected the given epoch and a periodic cosmological unit-box snapshot")
        units = physical_units(snapshot, epoch, width_mpc_h, h0, omega_m)
        radius_kpc = np.arange(1, 4) * r200c_kpc
        all_radii_box = np.r_[radius_kpc, science_radii] / units.box_kpc
        if all_radii_box.max() >= 0.5:
            raise ValueError("All apertures must fit within half the physical box width")
        if annuli and (np.hypot(edges[-1], half_height_kpc) >= units.box_kpc / 2
                       or int(np.asarray(attrs["nboundary"]).item()) != 0):
            raise ValueError("Annuli require a periodic box and unambiguous minimum images")
        if ic_reader is not None:
            om, levels, expected, classes = initial_classes(ic_reader)
            omega_b = float(np.asarray(attrs["omega_b"]).item())
            reader_nml = (ic_reader/"effective.nml").read_text()
            baryons = re.findall(r"^\s*omega_b\s*=\s*([0-9.+EeDd-]+)\s*$", reader_nml, re.M|re.I)
            if len(baryons) != 1 or not np.isclose(omega_b, float(baryons[0].lower().replace("d", "e")),
                                                   atol=0, rtol=1e-6):
                raise ValueError("Snapshot baryon density disagrees with IC reader")
            if (not np.isclose(omega_m,om,atol=0,rtol=1e-6)
                    or not np.isclose(fine_mass_code,classes[-1],rtol=1e-5,atol=0)):
                raise ValueError("Snapshot or finest mass disagrees with IC reader")
            fine_mass_code = float(classes[-1])
            census = np.zeros((1+len(all_radii_box),len(levels)),dtype=np.int64)
        if dark_layers:
            if units.box_kpc<=32:
                raise ValueError("Dark layers require a box wider than 32 physical kpc")
            shells = ((2,8),(8,16),(2,16))
            layers = np.zeros((3,2,3))  # shell, height band, mass/second moment/coarse count
        mass_unit = units.mass_msun

        particles = handle["particles"]
        particle_count = len(particles["mass"])
        fields = [particles[name] for name in ("mass", "ptypep", "x_1", "x_2", "x_3")]
        if any(field.shape != (particle_count,) for field in fields) or particles["ptypep"].dtype.kind not in "iu":
            raise ValueError("Unexpected native particle datasets")
        counts = np.zeros((len(all_radii_box), 3), dtype=np.int64)
        masses = np.zeros((len(all_radii_box), 3))
        star_mass_squared = np.zeros(len(all_radii_box))
        cdm_count = 0
        nearest_coarse_box = np.inf
        for start in range(0, particle_count, CHUNK_SIZE):
            block = slice(start, min(start + CHUNK_SIZE, particle_count))
            species = particles["ptypep"][block]
            track = species == PTYPE_DM
            if science_radii.size or annuli:
                track |= species == PTYPE_STAR
            if not track.any():
                continue
            cdm = species[track] == PTYPE_DM
            star = ~cdm
            cdm_count += np.count_nonzero(cdm)
            mass = np.asarray(particles["mass"][block][track], dtype=np.float64)
            fine = cdm & np.isclose(mass, fine_mass_code, rtol=1e-5, atol=0)
            coarse = cdm & ~fine
            xyz = np.column_stack([particles[f"x_{axis}"][block][track] for axis in (1, 2, 3)])
            if (not np.all(np.isfinite(mass) & (mass > 0)) or np.any(mass[coarse] <= fine_mass_code)
                    or not np.all((0 <= xyz) & (xyz <= 1))):
                raise ValueError("Invalid particle mass class or periodic position")
            delta = (xyz - center_box + 0.5) % 1 - 0.5
            distance = np.linalg.norm(delta, axis=1)
            if ic_reader is not None:
                # Initial mass class is independent of the current AMR level.
                ids = np.searchsorted(-classes[:-1]*.5,-mass[cdm])
                if not np.allclose(mass[cdm],classes[ids],rtol=1e-5,atol=0):
                    raise ValueError("CDM mass outside the initial spectrum")
                census[0] += np.bincount(ids,minlength=len(levels))
                dm_distance = distance[cdm]
                for row,limit in zip(census[1:],all_radii_box):
                    row += np.bincount(ids[dm_distance<=limit],minlength=len(levels))
            if dark_layers:
                # Use spherical radii, independent of the cylindrical stellar aperture.
                local = cdm & (distance < 16/units.box_kpc)
                s = distance[local]*units.box_kpc
                height = abs(delta[local]@normal)*units.box_kpc
                m = mass[local]*mass_unit
                for j,(lo,hi) in enumerate(shells):
                    for k in range(2):
                        use = (s>=lo)&(s<hi)&(height>=k*.5)&(height<(k+1)*.5)
                        layers[j,k] += (m[use].sum(),m[use]@m[use],coarse[local][use].sum())
            nearest_coarse_box = min(nearest_coarse_box, distance[coarse].min(initial=np.inf))
            if annuli:
                # Reject distant particles before projecting into disc coordinates.
                near = distance <= np.hypot(edges[-1], half_height_kpc) / units.box_kpc
                x, y, z = (delta[near] @ frame.T * units.box_kpc).T
                r = np.hypot(x, y)
                index = np.searchsorted(edges, r, side="right") - 1
                inside = (index >= 0) & (index < bins) & (abs(z) <= half_height_kpc)
                for j, family in enumerate((fine, coarse, star)):
                    use = inside & family[near]
                    ids, m = index[use], mass[near][use]
                    ring_counts[:, j] += np.bincount(ids, minlength=bins)
                    ring_masses[:, j] += np.bincount(ids, weights=m, minlength=bins)
                    if j == 2:
                        # A star exactly on the axis has no defined azimuth.
                        if np.any(r[use] == 0):
                            raise ValueError("Use a positive inner edge to exclude axial stars")
                        for k, term in enumerate((m*m, m*x[use]/r[use], m*y[use]/r[use])):
                            stellar_moments[:, k] += np.bincount(ids, weights=term, minlength=bins)
            for index, limit in enumerate(all_radii_box):
                inside = distance <= limit
                for mass_class, mask in enumerate((inside & fine, inside & coarse, inside & star)):
                    counts[index, mass_class] += np.count_nonzero(mask)
                    masses[index, mass_class] += mass[mask].sum()
                star_mass_squared[index] += np.square(mass[inside & star]).sum()

        if birth_log is not None:
            from rar_zoom_birth_annuli import census as marker_census
            settings,gas_rows = marker_census(handle,birth_log,center_box,frame,edges,half_height_kpc,units)
    if counts[0, :2].sum() == 0:
        raise ValueError("The supplied R200c sphere contains no CDM particles")
    apertures = []
    for multiple, (radius, (fine_count, coarse_count), (fine_mass, coarse_mass)) in enumerate(
        zip(radius_kpc, counts[:3, :2], masses[:3, :2]), start=1
    ):
        apertures.append({
            "r200c_multiple": multiple, "radius_physical_kpc": float(radius),
            "finest_cdm_count": int(fine_count), "coarser_cdm_count": int(coarse_count),
            "finest_cdm_mass_msun": float(fine_mass * mass_unit),
            "coarser_cdm_mass_msun": float(coarse_mass * mass_unit),
            "coarser_fraction_of_cdm_mass": float(coarse_mass / (fine_mass + coarse_mass)),
        })
    result = {
        "snapshot": str(snapshot.resolve()), "scale_factor": epoch, "center_box": center_box.tolist(),
        "unit_source": units.source, "physical_box_kpc": units.box_kpc, "mass_unit_msun": mass_unit,
        "r200c_physical_kpc": r200c_kpc, "finest_cdm_particle_mass_code": fine_mass_code,
        "finest_cdm_particle_mass_msun": fine_mass_code * mass_unit, "particle_rows": particle_count,
        "domain_cdm_count": int(cdm_count), "apertures": apertures,
        "nearest_coarser_cdm_distance_physical_kpc": (
            float(nearest_coarse_box * units.box_kpc) if np.isfinite(nearest_coarse_box) else None
        ),
        "finest_cdm_target_inside_r200c": CDM_TARGET,
        "finest_cdm_mass_class_checked_against_reader": ic_reader is not None,
        "finest_cdm_target_met_inside_r200c": (
            apertures[0]["finest_cdm_count"] >= CDM_TARGET if ic_reader is not None else None
        ),
    }

    if ic_reader is not None:
        if not np.array_equal(census[0],expected):
            raise ValueError(f"CDM count by IC level changed: {census[0]} vs {expected}")
        result["cdm_initial_classes"] = dict(
            reader=str(ic_reader.resolve()), levels=levels.tolist(), mass_code=classes.tolist(),
            domain_counts=census[0].tolist(), sphere_radii_kpc=np.r_[radius_kpc,science_radii].tolist(),
            sphere_counts=census[1:].tolist())
    if dark_layers:
        result["dark_layers"] = dict(normal=normal.tolist(),abs_z_edges_kpc=[0.,.5,1.],
            shells=[dict(spherical_edges_kpc=[lo,hi],mass_msun=row[:,0].tolist(),
                         difference_msun=float(row[0,0]-row[1,0]),
                         poisson_scale_msun=float(np.sqrt(row[:,1].sum())),
                         coarser_counts=row[:,2].astype(int).tolist())
                    for (lo,hi),row in zip(shells,layers,strict=True)])
    if science_radii.size:
        science = []
        for index, radius in enumerate(science_radii, start=3):
            n_fine, n_coarse, n_star = counts[index]
            m_fine, m_coarse, m_star = masses[index]
            cdm_mass = m_fine + m_coarse
            science.append({
                "radius_physical_kpc": float(radius),
                "finest_cdm_count": int(n_fine),
                "coarser_cdm_count": int(n_coarse),
                "coarser_fraction_of_cdm_mass": float(m_coarse / cdm_mass) if cdm_mass else None,
                "stellar_particle_count": int(n_star),
                "stellar_mass_msun": float(m_star * mass_unit),
                "stellar_mass_weighted_effective_count": (
                    float(m_star**2 / star_mass_squared[index]) if n_star else None
                ),
            })
        result["science_sphere_apertures"] = science
    if annuli:
        rings = []
        for i, (fine_n, coarse_n, star_n) in enumerate(ring_counts):
            dm, low, stars = ring_masses[i]
            sum2, real, imag = stellar_moments[i]
            rings.append(dict(
                inner_kpc=float(edges[i]), outer_kpc=float(edges[i+1]),
                finest_cdm_count=int(fine_n), coarser_cdm_count=int(coarse_n),
                coarser_fraction_of_cdm_mass=float(low/(dm+low)) if dm+low else None,
                stellar_particle_count=int(star_n), stellar_mass_msun=float(stars*mass_unit),
                stellar_effective_count=float(stars**2/sum2) if star_n else None,
                stellar_m1_amplitude=float(np.hypot(real,imag)/stars) if star_n else None,
                stellar_m1_uniform_angle_rms=float(np.sqrt(sum2)/stars) if star_n else None,
            ))
        result["disc_annuli"] = dict(normal=normal.tolist(), half_height_kpc=half_height_kpc,
                                     rings=rings)
        if birth_log is not None:
            result["disc_annuli"]["birth_mask"] = settings
            for ring,gas in zip(rings,gas_rows,strict=True):
                ring["gas_marker"] = gas
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--center-box", type=float, nargs=3, required=True, help="Halo centre in the snapshot frame")
    parser.add_argument("--r200c-kpc", type=float, required=True, help="Physical R200c from the halo catalogue")
    parser.add_argument("--aexp", type=float, required=True, help="Catalogue expansion factor")
    parser.add_argument("--finest-mass-code", type=float, required=True, help="Finest CDM particle mass from the ICs")
    parser.add_argument("--ic-reader",type=Path,help="Check conserved hydro CDM classes against a provenance-verified reader directory; required to qualify the target")
    parser.add_argument("--science-radius-kpc", type=float, nargs="+", default=[],
                        help="Also count fine/coarse CDM and stars in spheres at these physical radii")
    parser.add_argument("--annulus-edges-kpc", type=float, nargs="+", help="Physical edges, [inner, outer)")
    parser.add_argument("--disc-normal", type=float, nargs=3)
    parser.add_argument("--half-height-kpc", type=float)
    parser.add_argument("--birth-log",type=Path,help="Matching run.log for slot-18 gas marker census")
    parser.add_argument("--dark-layers",action="store_true",
                        help="Count CDM in the NGC 2403 equal-volume spherical bands")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    result = inventory(
        args.snapshot, args.center_box, args.r200c_kpc, args.aexp, args.finest_mass_code,
        science_radii_kpc=args.science_radius_kpc, annulus_edges_kpc=args.annulus_edges_kpc,
        disc_normal=args.disc_normal, half_height_kpc=args.half_height_kpc, ic_reader=args.ic_reader, birth_log=args.birth_log, dark_layers=args.dark_layers,
    )
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
