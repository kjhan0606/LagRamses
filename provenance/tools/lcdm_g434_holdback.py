"""Earliest ordinary cooling refinement allowed by the Group 434 solver."""
import math


def release_scale_factor(child, levelmax, *, ic_max=12, collapse=0, cooling=True,
                         holdback=True):
    """Return zero for an ungated parent. No claim about flags or actual occupancy."""
    if any(type(v) is not int for v in (child, levelmax, ic_max, collapse)):
        raise TypeError("Integer mesh levels required")
    if not 1 <= ic_max < child <= levelmax or collapse < 0:
        raise ValueError("Expected a child above the IC mesh within the level cap")
    parent = child - 1
    if not (cooling and holdback) or parent <= ic_max + collapse:
        return 0.
    return math.ldexp(4.**(1./3.), parent-levelmax)


def ordinary_ceiling(a, levelmax, *, ic_max=12, **options):
    """Finest permitted child along a nested path starting from the IC level."""
    if not math.isfinite(a) or a <= 0 or levelmax < ic_max:
        raise ValueError("Invalid scale factor or mesh cap")
    for child in range(ic_max+1, levelmax+1):
        if a < release_scale_factor(child, levelmax, ic_max=ic_max, **options):
            return child-1
    return levelmax


if __name__ == "__main__":
    for cap in (17,18):
        for child in range(13,cap+1):
            a = release_scale_factor(child, cap)
            print(f"L{cap} -> child {child}: " + (f"a >= {a:.8f}" if a else "ungated"))
