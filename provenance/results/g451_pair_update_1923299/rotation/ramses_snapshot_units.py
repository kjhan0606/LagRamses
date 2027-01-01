"""Shared cosmological unit conversion for RAMSES snapshot analyses."""

from __future__ import annotations

from dataclasses import dataclass
from math import hypot, isclose, isfinite, sqrt
import re


M_PER_KPC = 3.0856775814913673e19
MSUN_G = 1.98847e33
CRITICAL_DENSITY_H1 = 2.77536627e11  # Msun / Mpc^3 at H0 = 100 km/s/Mpc.


@dataclass(frozen=True)
class SnapshotUnits:
    box_kpc: float
    time_seconds: float
    mass_msun: float | None
    source: str


def expansion_kinematics(aexp, h0, omega_m, omega_l, omega_k):
    """Return H in km/s/kpc and the signed inward background term per proper kpc."""
    if (not all(map(isfinite, (aexp, h0, omega_m, omega_l, omega_k)))
            or min(aexp, h0) <= 0 or not isclose(omega_m + omega_l + omega_k, 1., abs_tol=1e-6)):
        raise ValueError("Invalid snapshot expansion parameters")
    matter = omega_m / aexp**3
    e2 = matter + omega_k / aexp**2 + omega_l
    if not isfinite(e2) or e2 <= 0:
        raise ValueError("Nonpositive snapshot expansion rate")
    # H0 has the same numerical value in km/s/Mpc and m/s/kpc.
    inward_m_s2_per_kpc = h0**2 * (0.5 * matter - omega_l) / M_PER_KPC
    return h0 * sqrt(e2) / 1000., inward_m_s2_per_kpc


def expansion_rate_kms_per_kpc(aexp, h0, omega_m, omega_l, omega_k):
    """Evaluate the snapshot's matter–curvature–Lambda expansion rate."""
    return expansion_kinematics(aexp, h0, omega_m, omega_l, omega_k)[0]


def proper_radial_moments(peculiar_mean, peculiar_rms, expansion_speed):
    """Shift the mean of a ring's radial velocities while preserving their variance."""
    magnitude = abs(peculiar_mean)
    if (not all(map(isfinite, (peculiar_mean, peculiar_rms, expansion_speed))) or peculiar_rms < 0
            or (magnitude > peculiar_rms and not isclose(magnitude, peculiar_rms, rel_tol=1e-12))):
        raise ValueError("Inconsistent peculiar radial velocity moments")
    variance = max(0., (peculiar_rms - magnitude) * (peculiar_rms + magnitude))
    proper_mean = peculiar_mean + expansion_speed
    return proper_mean, hypot(proper_mean, sqrt(variance))


def physical_units(snapshot, epoch, box_mpc_h, h0, omega_m=None):
    """Prefer the conversion recorded by the executable at this snapshot."""
    match = re.fullmatch(r"data_(\d+)\.h5", snapshot.name)
    info = snapshot.with_name(f"info_{match[1]}.txt") if match else None
    if info is None or not info.is_file():
        h = h0/100
        mass = None if omega_m is None else CRITICAL_DENSITY_H1 * h**2 * omega_m * (box_mpc_h/h)**3
        return SnapshotUnits(epoch * 1000 * box_mpc_h/h, epoch**2 * M_PER_KPC/h0,
                             mass, "HDF5 cosmology and standard Mpc")
    fields = {}
    keys = {"aexp", "H0", "unit_l", "unit_t"}
    if omega_m is not None:
        keys.update(("omega_m", "unit_d"))
    for line in info.read_text().splitlines():
        key, separator, value = line.partition("=")
        key = key.strip()
        if separator and key in keys:
            if key in fields:
                raise ValueError(f"Duplicate snapshot quantity {key} in {info}")
            fields[key] = float(value.replace("D", "E"))
    if fields.keys() != keys or any(not isfinite(v) or v <= 0 for v in fields.values()):
        raise ValueError(f"Incomplete or invalid snapshot units in {info}")
    expected = {"aexp": epoch, "H0": h0}
    if omega_m is not None:
        expected["omega_m"] = omega_m
    if any(not isclose(fields[key], value, rel_tol=1e-12) for key, value in expected.items()):
        raise ValueError(f"Snapshot cosmology disagrees with {info}")
    velocity_unit_cm_s = 1e7 * box_mpc_h / epoch
    if not isclose(fields["unit_l"] / fields["unit_t"], velocity_unit_cm_s, rel_tol=1e-12):
        raise ValueError(f"Recorded units disagree with the cosmological box in {info}")
    mass = None if omega_m is None else fields["unit_d"] * fields["unit_l"]**3 / MSUN_G
    return SnapshotUnits(fields["unit_l"] / (100 * M_PER_KPC), fields["unit_t"], mass, str(info.resolve()))
