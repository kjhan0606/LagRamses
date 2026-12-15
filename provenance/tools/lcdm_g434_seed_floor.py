"""Conditional Jeans floor and fresh sink eligibility in the CPU zoom solver."""
import math


def floor_limit(*, a, omega_m, h0, boxlen_ini, level, levelmax, jeans_ncells,
                hydrogen=.76, dr_proper=0., boxlen=1., nx_loc=1):
    """Minimum d_Jeans/d at the floor, ignoring thermal excess and smallc.

    Length inputs are Mpc/h for boxlen_ini and proper kpc for dr_proper.
    Only for the Jeans branch with gas density above smallr. No cut on
    temperature history, quenching, stellar density or seed proximity here.
    """
    numbers = (a, omega_m, h0, boxlen_ini, jeans_ncells, hydrogen, dr_proper, boxlen)
    if (not all(map(math.isfinite, numbers)) or min(numbers[:6]) <= 0 or hydrogen > 1
            or dr_proper < 0 or boxlen <= 0 or type(nx_loc) is not int or nx_loc < 1
            or type(level) is not int or type(levelmax) is not int or not 1 <= level <= levelmax <= 60):
        raise ValueError("Invalid cosmological zoom or inactive Jeans floor")
    # patch/cuRamses/units.f90 and cooling_module.f90
    rho_unit = omega_m * 1.88e-29 * (h0/100)**2 / a**3
    time_unit = a**2 / (h0*1e5/3.08e24)
    length_unit = a * boxlen_ini * 3.08e24 / (h0/100)
    nh_unit = hydrogen * rho_unit / 1.66e-24
    # cooling_fine.kjhan.f90 uses nH in physical units for the polytrope.
    floor_length = max(boxlen * 2.**(-levelmax) * length_unit / a, dr_proper*3.085678e21)
    jeans_coeff = (jeans_ncells*floor_length)**2 / math.pi * 6.67e-8 * rho_unit * (time_unit/length_unit)**2
    # sink_particle.kjhan.f90 tests d >= d_Jeans with primitive e.
    dx = boxlen / nx_loc * 2.**(-level)
    fact_g = 3 / (8*math.pi) * omega_m * a
    ratio = nh_unit * jeans_coeff * math.pi / (4*dx)**2 / fact_g
    if not math.isfinite(ratio) or ratio <= 0:
        raise ValueError("Invalid Jeans ratio")
    return dict(minimum_jeans_to_gas=ratio, critical_jeans_ncells=jeans_ncells/math.sqrt(ratio),
                floor_length_over_cell=floor_length/(length_unit*dx),
                scale_nh=nh_unit, excluded_at_floor=ratio > 1.)
