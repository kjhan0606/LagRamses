"""Identify changes of stellar association between two outputs of the same zoom."""
from dataclasses import dataclass
import hashlib
import math

import h5py
import numpy as np

from g451_population import identities, require
from zoom_stellar_groups import measure


@dataclass
class Epoch:
    a: float
    model: str
    stars: np.ndarray
    groups: dict
    target: int | None


DTYPE = np.dtype([("id", "<i8"), ("label", "<i8"), ("initial", "<f8"),
                  ("formed", "<f8"), ("proper", "<f8"), ("mass", "<f8")])


def particles(path, model):
    """Read invariant stellar data and current mass independently of the group catalogue."""
    blocks = []
    with h5py.File(path) as f:
        head = f["header"].attrs
        require(model in ("l", "q") and int(np.asarray(head.get("qumond_force_enabled", 0)).item())
                == int(model == "q"), "unexpected gravity branch")
        table = f["particles"]
        n = table["ptypep"].size
        for start in range(0, n, 262144):
            sl = slice(start, min(n, start+262144))
            star = table["ptypep"][sl] == 1
            if not star.any():
                continue
            mass = table["mass"][sl]
            require(np.all(np.isfinite(mass[star]) & (mass[star] >= 0)), "invalid stellar mass")
            live = star
            chunk = np.empty(live.sum(), dtype=DTYPE)
            chunk["id"] = identities(table["identity"], start, len(star))[live]
            chunk["label"] = np.where(mass[live] > 0, chunk["id"], 0)  # zero denotes an exhausted star
            chunk["mass"] = mass[live]
            for key, field in (("formed", "birth_epoch"), ("proper", "tpp"), ("initial", "mp0")):
                chunk[key] = table[field][sl][live]
            blocks.append(chunk)
    rows = np.concatenate(blocks) if blocks else np.empty(0, dtype=DTYPE)
    rows.sort(order="id")
    require(np.all(rows["id"] > 0) and np.all(np.diff(rows["id"]) > 0), "duplicate or invalid star ID")
    require(all(np.all(np.isfinite(rows[k])) for k in ("formed", "proper", "initial"))
            and np.all(rows["initial"] > 0) and np.all(rows["mass"] <= rows["initial"]*(1.+1.e-12)), "invalid birth data")
    return rows


def catalogue(path, model, profile, *, active=None):
    """Recreate the recorded RAR selection. A control has no G451 gas selection."""
    stars = particles(path, model)
    used = np.zeros(len(stars), dtype=bool)

    def record(group, ids, pos, mass, vel):
        ix = np.searchsorted(stars["id"], ids)
        require(np.all(ix < len(stars)) and np.array_equal(stars["id"][ix], ids)
                and not used[ix].any(), "inconsistent group identity")
        stars["label"][ix] = group["first_star_id"]
        used[ix] = True

    cat = measure(path, 1., 2, kinematics=True, visit=record)
    positive = int(np.count_nonzero(stars["mass"] > 0))
    require(cat["positive_mass_stars"] == positive and cat["zero_mass_stars"] + positive == len(stars)
            and (active is None or active == len(stars)), "incomplete stellar census")
    groups = {g["first_star_id"]: g for g in cat["groups"]}
    framed = [g for g in groups.values() if g["kinematics"] and g["kinematics"]["spin_axis"] is not None]
    if profile is None:
        target = framed[0]["first_star_id"] if framed else None
    else:
        require(profile["stars"] == positive and profile["associations"] == len(groups)
                and profile["snapshot"] == str(path), "different source catalogue")
        entries = profile["stellar_centres"]
        require([r["first_star_id"] for r in entries] == [r["first_star_id"] for r in framed],
                "different candidate list")
        for row, g in zip(entries, framed, strict=True):
            require(0. <= row["g451_gas_aperture"]["mass_fraction"] <= 1., "invalid tracer fraction")
            require(all(row[k] == g[k] for k in ("centre_box", "stellar_mass_msun", "stars")),
                    "changed stellar group")
        accepted = next((r for r in entries if r["g451_gas_aperture"]["mass_fraction"] > .5), None)
        target = accepted["first_star_id"] if accepted else None
        require(profile.get("selected") == accepted and profile.get("group") == groups.get(target)
                and (profile["status"] == "stellar_frame") == (target is not None), "changed RAR selection")
    return Epoch(cat["scale_factor"], model, stars, groups, target)


def shares(labels, weight, chosen):
    """Rank destinations or sources by shared birth mass, preserving ties."""
    if not len(labels):
        return dict(groups=0, leaders=[], tied_leaders=0, selected_fraction=None, largest_fraction=None)
    keys, inverse, sizes = np.unique(labels, return_inverse=True, return_counts=True)
    order = np.argsort(inverse)
    starts = sizes.cumsum() - sizes
    values = weight[order]
    totals = values[starts].copy()
    for i in np.flatnonzero(sizes > 1):
        totals[i] = math.fsum(values[starts[i]:starts[i]+sizes[i]])
    total = math.fsum(weight)
    leaders = keys[totals == totals.max()]
    return dict(groups=len(keys), leaders=leaders[:8].tolist(), tied_leaders=len(leaders),
                largest_fraction=float(totals.max()/total),
                selected_fraction=None if chosen is None else math.fsum(weight[labels == chosen])/total)


def digest(epoch):
    return dict(aexp=epoch.a, stars=len(epoch.stars), groups=len(epoch.groups),
                selected=epoch.target, membership_sha256=hashlib.sha256(
                    np.column_stack([epoch.stars["id"], epoch.stars["label"]]).tobytes()).hexdigest())


def track(first, last):
    """Compare within one trajectory only. The caller verifies the restart chain."""
    require(first.model == last.model and 0 < first.a < last.a, "different model or invalid time order")
    x, y = first.stars, last.stars
    order = np.searchsorted(y["id"], x["id"])
    require(np.all(order < len(y)) and np.array_equal(y["id"][order], x["id"]), "lost stellar identity")
    old = y[order]
    for field in ("initial", "formed", "proper"):
        require(np.array_equal(old[field], x[field]), "changed stellar birth data")
    require(np.all(old["mass"] <= x["mass"]*(1.+1.e-12)), "stellar mass grew")
    a, b = first.target, last.target
    src = x["label"] == a if a is not None else np.zeros(len(x), bool)
    dst = old["label"] == b if b is not None else np.zeros(len(x), bool)
    live = src & (old["mass"] > 0)
    to = shares(old["label"][live], x["initial"][live], b)
    back = shares(x["label"][dst], x["initial"][dst], a)
    common = src & dst
    result = dict(first=digest(first), last=digest(last), new_stars=len(y)-len(x),
                  exhausted_in_first_selection=int((src & ~live).sum()),
                  shared_stars=int(common.sum()), destinations=to, origins_of_inherited_stars=back)
    if a is not None:
        result["shared_birth_mass_fraction_first"] = math.fsum(x["initial"][common])/math.fsum(x["initial"][src])
    if b is not None:
        end = y["label"] == b
        new = end.copy()
        new[order] = False
        total = math.fsum(y["initial"][end])
        result.update(new_in_selection=int(new.sum()), new_birth_mass_fraction=math.fsum(y["initial"][new])/total,
                      shared_birth_mass_fraction_last=math.fsum(x["initial"][common])/total)
    if a is None or b is None:
        status = "missing_frame"
    elif not live.any():
        status = "exhausted"
    elif not dst.any():
        status = "only_new_stars"
    elif not common.any():
        status = "disjoint"
    elif len(to["leaders"]) != 1 or len(back["leaders"]) != 1:
        status = "tied"
    elif to["leaders"] == [b] and back["leaders"] == [a]:
        status = "reciprocal"
    else:
        status = "different_primary"
    result["status"] = status
    return result
