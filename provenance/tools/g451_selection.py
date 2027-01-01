"""How far can the tracer threshold move before a G451 stellar centre changes?"""
import math

CUT = .5


def fraction(row):
    return row["g451_gas_aperture"]["mass_fraction"]


def centre_limits(profile, box_kpc):
    """Repeat the native mass and ID ordering, holding stars and gas fields fixed."""
    entries = profile["stellar_centres"]
    identities = set()
    if not math.isfinite(box_kpc) or box_kpc <= 2:
        raise ValueError("Invalid periodic box for the stellar aperture")
    for row in entries:
        key = row["first_star_id"]
        mass = row["stellar_mass_msun"]
        position = row["centre_box"]
        if (type(key) is not int or key <= 0 or key in identities or not math.isfinite(mass) or mass <= 0
                or len(position) != 3 or not all(0 <= x <= 1 for x in position)
                or row["g451_gas_aperture"]["half_width_proper_kpc"] != 1.
                or not 0 <= fraction(row) <= 1):
            raise ValueError("Inconsistent G451 candidate or aperture")
        identities.add(key)

    ordered = sorted(entries, key=lambda row: (-row["stellar_mass_msun"], row["first_star_id"]))
    index = next((i for i, row in enumerate(ordered) if fraction(row) > CUT), len(ordered))
    chosen = ordered[index] if index < len(ordered) else None
    if profile.get("selected") != chosen:
        raise ValueError("Saved stellar selection differs from the aperture catalogue")

    def describe(row):
        if row is None:
            return None
        change = None
        if chosen is not None:
            delta = [math.remainder(a-b, 1.) for a, b in zip(row["centre_box"], chosen["centre_box"])]
            change = box_kpc * math.hypot(*delta)
        return dict(first_star_id=row["first_star_id"], stellar_mass_msun=row["stellar_mass_msun"],
                    aperture_fraction=fraction(row), displacement_proper_kpc=change)

    # Equality at the lower endpoint still excludes every higher-ranked
    # association. Equality at the upper endpoint excludes the selection.
    rival = max(ordered[:index], key=fraction, default=None)
    lo = fraction(rival) if rival is not None else 0.
    hi = fraction(chosen) if chosen is not None else 1.
    alternate = next((r for r in ordered[index+1:] if fraction(r) > hi), None)
    return dict(candidates=len(ordered), passing=sum(fraction(r) > CUT for r in ordered),
                selected=describe(chosen), threshold_interval=[lo, hi],
                just_below_lower=describe(rival) if lo > 0 else None,
                at_upper=describe(alternate), first_competitor_if_relabelled=describe(rival),
                # Reclassify x of the currently untagged gas at fixed total mass.
                # The tie at x = (CUT - f)/(1 - f) still fails the strict cut.
                untagged_fraction_to_tie=None if rival is None else (CUT-lo)/(1.-lo))


def selection_limits(profiles, models):
    catalogues = {k: {m: centre_limits(profiles[k]["models"][m], models[m][k]["box_kpc"])
                      for m in "lq"} for k in ("l12", "l13")}
    rows = [(k, m, row) for k, frame in catalogues.items() for m, row in frame.items()]
    lo = max(r["threshold_interval"][0] for _, _, r in rows)
    hi = min(r["threshold_interval"][1] for _, _, r in rows)
    ties = [r["untagged_fraction_to_tie"] for _, _, r in rows if r["untagged_fraction_to_tie"] is not None]
    return dict(cut=CUT, frames=catalogues, all_four_selected=all(r["selected"] is not None for _, _, r in rows),
                common_threshold_interval=[lo, hi],
                lower_changes_below=[[k,m] for k,m,r in rows if lo > 0 and r["threshold_interval"][0] == lo],
                upper_changes_at=[[k,m] for k,m,r in rows if r["selected"] and r["threshold_interval"][1] == hi],
                minimum_untagged_fraction_to_tie=min(ties, default=None),
                scope="Intervals include the lower endpoint and exclude the upper endpoint on [0,1). "
                      "An empty selection can remain empty. Retagging must exceed the tie fraction "
                      "of untagged aperture gas to admit a higher-ranked candidate at fixed gas mass. "
                      "These are catalogue tests. They do not identify common descendants, measure "
                      "stellar recycling or model changes to star formation or gas dynamics.")
