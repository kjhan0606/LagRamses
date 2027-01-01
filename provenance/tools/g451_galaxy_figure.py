"""Face-on mass maps and rotation curves from the verified G451 galaxy pair."""
import json
from pathlib import Path
import sys

import numpy as np

from rar_zoom_matched_rar import streaming_radii_by_model


def surface_mass(offset, mass, plane, edges):
    """Bin mass in the stellar plane, with image rows along the second axis."""
    x, y = (offset @ plane.T).T
    return np.histogram2d(y, x, bins=(edges, edges), weights=mass)[0]


def stellar_mass(particles, centre, box_kpc, aperture, mass_unit, plane, edges):
    """Project positive-mass stars inside the same spherical aperture as the gas."""
    n = particles.attrs["npart_total"].item()
    names = ("ptypep", "mass", "x_1", "x_2", "x_3")
    if any(particles[name].shape != (n,) for name in names):
        raise ValueError("Inconsistent stellar snapshot fields")
    image = np.zeros((len(edges) - 1, len(edges) - 1))
    for start in range(0, n, 262144):
        span = slice(start, start + 262144)
        stars = particles["ptypep"][span] == 1
        if not stars.any():
            continue
        mass = particles["mass"][span][stars]
        xyz = np.column_stack([particles[name][span][stars] for name in names[2:]])
        if (not np.all(np.isfinite(mass) & (mass >= 0))
                or not np.all(np.isfinite(xyz) & (xyz >= 0) & (xyz <= 1))):
            raise ValueError("Invalid stellar mass or position")
        offset = ((xyz - centre + .5) % 1. - .5) * box_kpc
        use = (np.linalg.norm(offset, axis=1) <= aperture) & (mass > 0)
        image += surface_mass(offset[use], mass[use] * mass_unit, plane, edges)
    return image


def surface_archive(path, projected):
    """Save mass pixels separately from the kinematic JSON."""
    edges = np.asarray(projected["map_edges_proper_kpc"])
    maps = {}
    for model, result in projected["models"].items():
        for name, image in result.pop("mass_maps").items():
            if image.shape != (len(edges) - 1, len(edges) - 1) or not np.all(np.isfinite(image) & (image >= 0)):
                raise ValueError("Invalid surface mass map")
            if name == "stars" and image.sum() <= 0:
                raise ValueError(f"No stellar mass in the selected {model} map")
            maps[f"{model}_{name}_msun"] = image
    np.savez_compressed(path, edges_proper_kpc=edges, **maps)


def rotation_curves(native, projected, model, *, speed_key="vc_kms"):
    """Show the accepted radii in this galaxy and their projected speed range."""
    rows = {ring["radius_kpc"]: ring for ring in projected.get("streaming_rings", projected["common_streaming_rings"])}
    accepted = streaming_radii_by_model(native)[model] if "native_streaming_radii_kpc" in native else set(rows)
    rings = native["models"][model]["rings"]
    radii = np.asarray(native["proper_radii_kpc"])
    if not np.array_equal(radii, [ring["radius_kpc"] for ring in rings]):
        raise ValueError("Native rotation curve does not use the shared radii")
    gravity, streaming, fit = [], [], []
    for ring in rings:
        radius = ring["radius_kpc"]
        if radius not in accepted:
            gravity.append(np.nan)
            streaming.append(np.nan)
            fit.append((np.nan, np.nan, np.nan))
            continue
        speed = ring[speed_key]
        gravity.append(speed if speed is not None else np.nan)
        streaming.append(abs(ring["vphi_kms"]))
        incl, = (view for view in rows[radius]["inclinations"] if view["inclination_deg"] == 60)
        speed = incl["projected_speed_kms"].get(model)
        fit.append((speed["min"], speed["median"], speed["max"]) if speed else (np.nan,) * 3)
    return radii, np.array(gravity), np.array(streaming), np.array(fit).T


def render(native, projected, maps, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    if native["stage"] != projected["stage"] or projected["status"] != "evaluated":
        raise ValueError("Expected the same pair of stellar rotation curves")
    edges = maps["edges_proper_kpc"]
    if not np.array_equal(edges, projected["map_edges_proper_kpc"]):
        raise ValueError("Surface maps and projection use different pixel grids")
    pixel_area_pc2 = ((edges[1] - edges[0]) * 1000.)**2
    radius = edges[-1]
    extent = [-radius, radius, -radius, radius]
    models = (("l", r"$\Lambda$CDM"), ("q", "QUMOND"))
    tracers = (("stars", "Stellar mass", "cividis"), ("cool_hydrogen", "Cool hydrogen", "magma"))
    with plt.rc_context({"font.size": 9, "pdf.fonttype": 42}):
        fw, fh = 7.2, 4.4
        fig = plt.figure(figsize=(fw, fh))

        def axes_at(x, y, width, height, **kwargs):
            return fig.add_axes([x / fw, y / fh, width / fw, height / fh], **kwargs)

        # Use square adjoining images and reserve space for both colour bars.
        tile, left, bottom = 1.68, .15, .76
        images = [[axes_at(left + col * tile, bottom + (1 - row) * tile, tile, tile)
                   for col in range(2)] for row in range(2)]
        bars = [axes_at(left + col * tile + .13, .54, tile - .26, .10) for col in range(2)]
        upper = axes_at(3.83, bottom + tile, 2.65, tile)
        lower = axes_at(3.83, bottom, 2.65, tile, sharex=upper, sharey=upper)
        velocities = (upper, lower)
        # A single surface-density scale per tracer permits direct visual comparison.
        for col, (key, label, cmap) in enumerate(tracers):
            density = [maps[f"{m}_{key}_msun"] / pixel_area_pc2 for m, _ in models]
            positive = np.concatenate([row[row > 0] for row in density])
            norm = None
            if positive.size:
                high = positive.max()
                norm = LogNorm(max(positive.min(), high * 1e-4) / 1.01, high)
            for row, (_, model_label) in enumerate(models):
                ax = images[row][col]
                ax.set_facecolor("#101216")
                ax.set(xticks=[], yticks=[], xlim=extent[:2], ylim=extent[2:])
                for spine in ax.spines.values():
                    spine.set_color("#dddddd")
                    spine.set_linewidth(.35)
                if norm is not None:
                    im = ax.imshow(np.ma.masked_less_equal(density[row], 0), extent=extent,
                                   origin="lower", interpolation="nearest", cmap=cmap, norm=norm)
                ax.text(.06, .94, model_label if col == 0 else label, transform=ax.transAxes,
                        ha="left", va="top", color="white",
                        bbox=dict(facecolor="#101216", alpha=.72, edgecolor="none", pad=2))
                if not np.any(density[row] > 0):
                    ax.text(.5, .5, "No cool hydrogen", transform=ax.transAxes,
                            ha="center", va="center", color="white")
                x0, y0, bar = -.83 * radius, -.79 * radius, .5 * radius
                ax.plot([x0, x0 + bar], [y0, y0], color="white", lw=1.3, solid_capstyle="butt")
                ax.text(x0 + bar / 2, y0 + .06 * radius, f"{bar:g} kpc",
                        va="bottom", ha="center", color="white")
            if norm is not None:
                cb = fig.colorbar(im, cax=bars[col], orientation="horizontal")
                cb.set_label(label + r" ($M_\odot\,\mathrm{pc}^{-2}$)")
                cb.ax.minorticks_off()
            else:
                bars[col].set_axis_off()

        relative = all("background_inward_m_s2_per_kpc" in native["models"][m] for m, _ in models)
        speed_key = "vc_relative_kms" if relative else "vc_kms"
        gravity_label = r"$\sqrt{R\,g_{\rm rel}}$" if relative else r"$\sqrt{R\,g_{\rm pec}}$"
        speed_limit = 0.
        for ax, (m, _) in zip(velocities, models, strict=True):
            r, vc, gas, (lo, fit, hi) = rotation_curves(native, projected, m, speed_key=speed_key)
            speed_limit = max(speed_limit, np.nanmax(np.r_[vc, gas, hi]))
            ax.set_xscale("log")
            ax.plot(r, vc, ".-", color="#1d2733", label=gravity_label)
            ax.plot(r, gas, "o-", ms=3.2, color="#087b73", label=r"$|\overline{v_\phi}|$")
            ok = np.isfinite(fit)
            if ok.any():
                ax.errorbar(r[ok], fit[ok], yerr=[fit[ok] - lo[ok], hi[ok] - fit[ok]],
                            fmt="s", ms=3, capsize=2, color="#ab5528", label=r"LOS fit at $60^\circ$")
            ticks = r if len(r) <= 6 else np.r_[r[:-3], r[-1]]
            ax.set_xticks(ticks, [f"{x:.3g}" for x in ticks])
            ax.yaxis.tick_right()
            ax.yaxis.set_label_position("right")
            ax.set_ylabel(r"$V$ (km s$^{-1}$)")
            ax.tick_params(direction="in")
        velocities[0].set_ylim(0, 1.45 * speed_limit)
        velocities[0].tick_params(labelbottom=False)
        velocities[0].legend(loc="upper left", frameon=False, handlelength=1.25, borderaxespad=.4)
        velocities[1].set_xlabel(r"$R$ (proper kpc)")
        velocities[1].text(.04, .96, f"G451   $z={1 / native['aexp'] - 1:.2f}$",
                           transform=velocities[1].transAxes, ha="left", va="top")
        fig.savefig(output, metadata={"CreationDate": None})
        plt.close(fig)


def main(native, projected, archive, output):
    ref = json.loads(Path(native).read_text())
    kinematics = json.loads(Path(projected).read_text())
    with np.load(archive, allow_pickle=False) as maps:
        render(ref, kinematics, maps, output)


if __name__ == "__main__":
    main(*sys.argv[1:])
