"""Build and check a band-limited control for the G451 QUMOND initial conditions."""

import argparse
import difflib
import filecmp
import json
import math
from pathlib import Path
import struct
import subprocess

import numpy as np

from g451_grafic_cutoff import GAS, fields
from zoom_target_grids import config, relink


BOX = 25.0
MODE_RADIUS = 8
KMAX = 2.0 * math.pi * MODE_RADIUS / BOX
LEVEL = 8
FIELDS = GAS[:4]
ARMS = ("archived", "full", "long")


def replace_once(text, anchor, replacement):
    if text.count(anchor) != 1:
        raise ValueError(f"Expected the archived CAMB plugin to contain exactly one {anchor!r}")
    return text.replace(anchor, replacement, 1)


def change_transfer(source):
    """Apply the same sharp cutoff to all density and velocity transfers."""
    include = '#include "transfer_function.hh"\n'
    source = replace_once(source, include, include + "\n#include <cmath>\n#include <limits>\n#include <sstream>\n")
    member = "  unsigned m_nlines;\n"
    source = replace_once(source, member, member + """
  double m_transfer_cutoff = 0.0;

  static double read_positive(config_file &cf, const char *key) {
    std::istringstream input(cf.getValue<std::string>("setup", key));
    double value;
    char suffix;
    if (!(input >> value) || (input >> suffix) || !std::isfinite(value) || value <= 0.0)
      throw std::runtime_error(std::string("setup.") + key + " must be finite and positive");
    return value;
  }
""")
    constructor = "    read_table();\n"
    source = replace_once(source, constructor, """
    if (cf.containsKey("setup", "transfer_kmax_hmpc")) {
      const double cutoff = read_positive(cf, "transfer_kmax_hmpc");
      if (!cf.containsKey("setup", "force_pnorm"))
        throw std::runtime_error("setup.transfer_kmax_hmpc requires fixed setup.force_pnorm");
      read_positive(cf, "force_pnorm");
      if (!cf.getValueSafe<bool>("setup", "kspace_TF", true) ||
          !cf.getValueSafe<bool>("setup", "periodic_TF", true) ||
          cf.getValueSafe<bool>("setup", "use_2LPT", false) ||
          cf.getValueSafe<bool>("setup", "use_LLA", false))
        throw std::runtime_error("setup.transfer_kmax_hmpc requires periodic Fourier 1LPT without LLA");
      // Keep a mode at the cutoff when equivalent evaluations round differently.
      m_transfer_cutoff = cutoff * (1.0 + 8.0 * std::numeric_limits<real_t>::epsilon());
      LOGUSER("G451_LONG_WAVE_CUTOFF kmax_hmpc=%.17g", cutoff);
    }

""" + constructor)
    evaluate = "  inline double compute(double k, tf_type type) {\n"
    return replace_once(source, evaluate, evaluate + """
    if (m_transfer_cutoff > 0.0 && k > m_transfer_cutoff)
      return 0.0;

""")


def change_grafic(source):
    """Record the axial plane sums before the GRAFIC writer rounds to float32."""
    anchor = "\n\tvoid write_gas_velocity( int coord, const grid_hierarchy& gh )"
    source = replace_once(source, anchor, """
  void audit_axis_modes(const char *path, unsigned level, const grid_hierarchy &gh, float factor) {
    if (!cf_.getValueSafe<bool>("output", "audit_g451_axis_modes", false))
      return;
    const auto *grid = gh.get_grid(level);
    const auto n = grid->size(0);
    if (gh.levelmin() != gh.levelmax() || n != 256 || grid->size(1) != n || grid->size(2) != n)
      throw std::runtime_error("G451 axial-mode audit requires one periodic 256-cubed grid");
    std::vector<long double> sx(n, 0.0L), sy(n, 0.0L), sz(n, 0.0L);
    for (unsigned z = 0; z < n; ++z)
      for (unsigned y = 0; y < n; ++y)
        for (unsigned x = 0; x < n; ++x) {
          const long double value = static_cast<long double>((*grid)(x, y, z) * factor);
          sx[x] += value;
          sy[y] += value;
          sz[z] += value;
        }
    const std::string filename(path);
    std::ofstream audit(filename.substr(filename.find_last_of('/') + 1) + "_axis.tsv");
    audit << std::scientific << std::setprecision(21);
    for (unsigned i = 0; i < n; ++i)
      audit << i << '\\t' << sx[i] << '\\t' << sy[i] << '\\t' << sz[i] << '\\n';
    audit.close();
    if (!audit)
      throw std::runtime_error("Could not write G451 axial plane sums");
  }
""" + anchor)
    velocity_start = source.index(anchor)
    density_start = source.index("\n\tvoid write_gas_density(", velocity_start)
    density_end = source.index("\n\tvoid write_dm_density(", density_start)
    velocity = source[velocity_start:density_start]
    density = source[density_start:density_end]
    for block, factor, statement in ((velocity, "boxlength", "write_sliced_array( ofs, ilevel, gh, boxlength );"),
                                     (density, "1.0f", "write_sliced_array( ofs, ilevel, gh );")):
        audited = replace_once(block, statement, statement + f"\n\t\t\taudit_axis_modes(ff, ilevel, gh, {factor});")
        source = replace_once(source, block, audited)
    return source


def build(parent, serial):
    poisson = serial / "poisson.o"
    reference = Path("MUSIC_archive")
    relink(parent, reference, {"poisson": poisson})
    subprocess.run(["cmp", str(serial / "MUSIC_serial_poisson"), str(reference)], check=True)
    reference.unlink()

    objects = {"poisson": poisson}
    for plugin, edit, diff_name in (("transfer_camb", change_transfer, "transfer_cutoff.diff"),
                                    ("output_grafic2", change_grafic, "grafic_axis_modes.diff")):
        path = f"src/plugins/{plugin}.cc"
        original = (parent / "source" / path).read_text()
        modified = edit(original)
        trial = Path(f"{plugin}.cc")
        trial.write_text(modified)
        diff = difflib.unified_diff(original.splitlines(True), modified.splitlines(True),
                                    f"a/{path}", f"b/{path}")
        Path(diff_name).write_text("".join(diff))
        objects[f"plugins/{plugin}"] = trial
    relink(parent, Path("MUSIC_longwaves"), objects)


def prepare(native_config, output):
    template = config(native_config)
    setup = template["setup"]
    cosmology = template["cosmology"]
    if (float(setup["boxlength"]) != BOX or int(setup["zstart"]) != 99 or
            int(setup["levelmin"]) != LEVEL or int(setup["levelmin_TF"]) != LEVEL or
            int(setup["levelmax"]) != 13 or setup.getboolean("baryons") or
            setup.getboolean("use_2LPT") or setup.getboolean("use_LLA") or
            not setup.getboolean("periodic_TF") or not setup.getboolean("kspace_TF") or
            not setup.getboolean("require_transfer_k_coverage") or
            not template["output"].getboolean("grafic_gas_only") or
            cosmology["transfer"] != "camb_file" or cosmology["Omega_m"] != cosmology["Omega_b"] or
            not template["random"].getboolean("restart") or
            "transfer_kmax_hmpc" in setup):
        raise ValueError("Unexpected unfiltered G451 production input")
    for option in ("force_pnorm", "vfact_scale"):
        value = float(setup[option])
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError(f"Invalid production {option}")

    for arm in (*ARMS, "invalid"):
        directory = output / arm
        directory.mkdir()
        cfg = config(native_config)
        cfg["setup"]["levelmax"] = str(LEVEL)
        cfg["setup"]["region"] = "box"
        cfg["output"]["audit_g451_axis_modes"] = "yes"
        if arm in ("long", "invalid"):
            cfg["setup"]["transfer_kmax_hmpc"] = format(KMAX, ".17g") if arm == "long" else "0"
        with (directory / "music.conf").open("x") as stream:
            cfg.write(stream)
    if (output / "archived/music.conf").read_bytes() != (output / "full/music.conf").read_bytes():
        raise ValueError("The two unfiltered cases do not have identical configurations")


def spectral_error(reference, trial, radius, native_axes=None):
    """Compare complex Fourier coefficients in integer box modes."""
    if reference.shape != trial.shape or reference.ndim != 3 or len(set(reference.shape)) != 1:
        raise ValueError("Expected equal cubic grids")
    n = reference.shape[0]
    if n % 2 or not 0 < radius < n // 2:
        raise ValueError("Expected an even grid with a resolved cutoff")
    if not np.isfinite(reference).all() or not np.isfinite(trial).all():
        raise ValueError("Non-finite field")

    full = np.fft.rfftn(np.asarray(reference, dtype=np.float64), axes=(0, 1, 2))
    long = np.fft.rfftn(np.asarray(trial, dtype=np.float64), axes=(0, 1, 2))
    indices = np.arange(n, dtype=np.int32)
    squares = np.minimum(indices, n - indices)**2
    j2 = squares[:, None, None] + squares[None, :, None] + squares[None, None, :n // 2 + 1]
    weights = np.full(n // 2 + 1, 2.0)
    weights[[0, -1]] = 1.0

    above = j2 > radius**2
    below = (j2 > 0) & ~above
    boundary = j2 == radius**2
    above_weights = weights[np.nonzero(above)[-1]]
    below_weights = weights[np.nonzero(below)[-1]]
    boundary_weights = weights[np.nonzero(boundary)[-1]]

    def power(coefficients, multiplicity):
        return float(np.dot(np.abs(coefficients)**2, multiplicity))

    reference_below = full[below]
    long_below = long[below]
    keep_power = power(reference_below, below_weights)
    remove_power = power(full[above], above_weights)
    boundary_power = power(full[boundary], boundary_weights)
    if min(keep_power, remove_power, boundary_power) <= 0.0:
        raise ValueError("The reference must exercise the passband, cutoff and stopband")
    leakage = power(long[above], above_weights)
    phase_selection = np.abs(reference_below) > np.max(np.abs(reference_below)) * 1.e-5
    phase = np.angle(long_below[phase_selection] * reference_below[phase_selection].conj())
    result = {
        "passband_relative_complex_l2": math.sqrt(power(long_below - reference_below, below_weights) / keep_power),
        "cutoff_relative_complex_l2": math.sqrt(power(long[boundary] - full[boundary], boundary_weights) / boundary_power),
        "passband_max_phase_error_radians": float(np.max(np.abs(phase))),
        "dc_shift_relative_to_in_band_amplitude": float(abs(long[0, 0, 0] - full[0, 0, 0]) / math.sqrt(keep_power)),
        "stopband_power_over_reference_in_band_power": leakage / keep_power,
        "stopband_power_over_reference_stopband_power": leakage / remove_power,
        "reference_stopband_power_over_in_band_power": remove_power / keep_power,
    }
    if native_axes is not None:
        if boundary_weights.sum() != 6 or radius != MODE_RADIUS:
            raise ValueError("The native audit measures the six axial modes at |j| = 8")
        native_full, native_long = native_axes
        native_size = np.linalg.norm(native_full)
        if not np.isfinite(native_size) or native_size <= 0.0:
            raise ValueError("Native cutoff modes have zero or invalid reference amplitude")
        stored_full = np.array([full[0, 0, radius], full[0, radius, 0], full[radius, 0, 0]])
        stored_long = np.array([long[0, 0, radius], long[0, radius, 0], long[radius, 0, 0]])
        rounding_full = stored_full - native_full
        rounding_long = stored_long - native_long
        result.update({
            "native_cutoff_relative_complex_l2": float(np.linalg.norm(native_long - native_full) / native_size),
            "cutoff_rounding_difference_relative_complex_l2": float(np.linalg.norm(rounding_long - rounding_full) / native_size),
        })
    return result


def axis_modes(path, n):
    planes = np.loadtxt(path)
    if (planes.shape != (n, 4) or not np.array_equal(planes[:, 0], np.arange(n)) or
            not np.isfinite(planes).all()):
        raise ValueError(f"Invalid native axial plane sums in {path}")
    return np.fft.rfft(planes[:, 1:], axis=0)[MODE_RADIUS]


LIMITS = {
    "passband_relative_complex_l2": 2.e-6,
    "native_cutoff_relative_complex_l2": 2.e-6,
    "dc_shift_relative_to_in_band_amplitude": 2.e-6,
    "stopband_power_over_reference_in_band_power": 1.e-12,
    "stopband_power_over_reference_stopband_power": 1.e-3,
}


def compare(directory):
    archive, full, long = (directory / arm / "ics" / f"level_{LEVEL:03d}" for arm in ARMS)
    for root in (archive, full, long):
        if not root.is_dir() or {path.name for path in root.iterdir()} != set(FIELDS):
            raise ValueError(f"Unexpected gas-only GRAFIC outputs in {root}")
    for name in FIELDS:
        if not filecmp.cmp(archive / name, full / name, shallow=False):
            raise ValueError(f"Disabled cutoff changes the archived GRAFIC field {name}")
    header, full_data = fields(full, FIELDS)
    trial_header, long_data = fields(long, FIELDS)
    dimensions = struct.unpack("<3i", header[:12])
    if trial_header != header or dimensions != (2**LEVEL,) * 3:
        raise ValueError("The full and filtered GRAFIC headers must describe the same box")
    measurements = {}
    passed = True
    for name in FIELDS:
        native = [axis_modes(directory / arm / f"{name}_axis.tsv", dimensions[0]) for arm in ("full", "long")]
        report = spectral_error(full_data[name], long_data[name], MODE_RADIUS, native_axes=native)
        report["passed"] = all(report[statistic] <= limit for statistic, limit in LIMITS.items())
        measurements[name] = report
        passed &= report["passed"]
    minimum_density = {arm: 1.0 + float(data["ic_deltab"].min())
                       for arm, data in (("full", full_data), ("long", long_data))}
    passed &= min(minimum_density.values()) > 0.0
    return {
        "passed": passed,
        "box_comoving_mpc_over_h": BOX,
        "dimensions": list(dimensions),
        "zstart": 99,
        "cutoff_in_box_modes": MODE_RADIUS,
        "cutoff_h_per_mpc": KMAX,
        "shortest_wavelength_comoving_mpc_over_h": BOX / MODE_RADIUS,
        "unfiltered_byte_identical_fields": list(FIELDS),
        "minimum_gas_density_over_background": minimum_density,
        "limits": LIMITS,
        "fields": measurements,
        "scope": "One periodic G451 base grid; no nested refinement or time evolution.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    builders = sub.add_parser("build")
    builders.add_argument("parent", type=Path)
    builders.add_argument("serial", type=Path)
    decks = sub.add_parser("prepare")
    decks.add_argument("native_config", type=Path)
    decks.add_argument("output", type=Path)
    measurement = sub.add_parser("compare")
    measurement.add_argument("directory", type=Path)
    args = parser.parse_args()
    if args.command == "build":
        build(args.parent, args.serial)
    elif args.command == "prepare":
        prepare(args.native_config, args.output)
    else:
        result = compare(args.directory)
        print(json.dumps(result, indent=2, allow_nan=False))
        if not result["passed"]:
            raise SystemExit("The G451 spectral comparison exceeded its frozen tolerances")


if __name__ == "__main__":
    main()
