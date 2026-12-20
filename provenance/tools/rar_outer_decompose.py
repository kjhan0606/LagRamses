"""Audit the ring pairs and separate averaging, the field solve and stencil choice."""
from csv import DictReader, DictWriter
from itertools import product
import numpy as np
import matplotlib.pyplot as plt


def read(name):
    with open(name) as f:
        return list(DictReader(f))


def key(t):
    return t["galaxy"], float(t["hg"]), float(t["ml"]), int(t["n"]), t["method"], t["law"]


def change(t):
    return float(t["delta"])*1e12


pairs = {}
curves = {}
for j in range(4):
    for t in read(f"pairs{j}.csv"):
        assert key(t) not in pairs
        pairs[key(t)] = t
    for t in read(f"curves{j}.csv"):
        curves.setdefault(key(t), []).append(t)
assert set(pairs) == set(curves) and len(pairs) == 174
for k, line in curves.items():
    item = pairs[k]
    np.testing.assert_array_equal([float(t["arc"]) for t in line], np.arange(8,101))
    for x in ("inner", "outer"):
        row = line[int(item[x])-8]
        np.testing.assert_allclose(float(row["extra"]), float(item["g_in" if x=="inner" else "g_out"]),
                                   rtol=1e-12, atol=0)
    np.testing.assert_allclose(float(item["g_out"])-float(item["g_in"]), float(item["delta"]),
                               rtol=1e-12, atol=0)
galaxies = ("NGC5105", "NGC4897")
rows = []
for case in product(galaxies, (.2,.65), (.5,.3), (256,384,512)):
    def get(m, law="simple"):
        return pairs[case+(m,law)]
    raw = get("original")
    local, vec, full, face, alt = map(change, (get("ring"), get("vector"), raw, get("face"), get("face","exp")))
    delta = vec-local, full-vec, face-full, alt-face
    np.testing.assert_allclose(local + sum(delta), alt, rtol=0, atol=1e-12)
    rows.append(dict(galaxy=case[0], hg=case[1], ml=case[2], gas=raw["gas"], n=case[3],
                     ring=local, vector=vec, original=full, face=face, exponential=alt,
                     averaging=delta[0], field=delta[1], stencil=delta[2], law=delta[3],
                     simple_pct=raw["percent"], face_pct=get("face")["percent"],
                     exp_pct=get("face","exp")["percent"], simple_gap=raw["outer_gap"],
                     exp_gap=get("face","exp")["outer_gap"]))
with open("changes.csv","x",newline="") as f:
    w = DictWriter(f,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
plt.rcParams.update({"font.size":10.5, "font.family":"DejaVu Sans", "pdf.fonttype":42})
fig, ax = plt.subplots(2, 2, figsize=(8.2,6.4), sharey=True, sharex="col")
values = []
styles = [
    ("ring", "simple", "#6b737a", ":", "Ring mean"),
    ("vector", "simple", "#d1780b", "--", "Local vector"),
    ("original", "simple", "#0d5880", "-", "QUMOND"),
    ("face", "exp", "#9f357b", "-.", "QUMOND (exp)"),
    ("NFW", "halo", "#138463", "-", "NFW")]
for col, gal in enumerate(galaxies):
    for i, ml in enumerate((.5,.3)):
        panel = ax[i,col]
        panel.axhline(0, color=".75", lw=.8)
        for method, law, color, style, label in styles:
            if method == "NFW" and i == 1:
                continue
            k = (gal,.2,ml,512,method,law)
            item = pairs[k]
            radii = np.arange(int(item["inner"]),int(item["outer"])+1)
            extra = np.array([float(curves[k][j-8]["extra"]) for j in radii])
            y = (extra-extra[0])*1e12
            np.testing.assert_allclose(y[-1], change(item), rtol=0, atol=1e-12)
            values.extend(y)
            panel.plot(radii, y, style, lw=1.65, color=color, label=label)
        title = gal.replace("NGC","NGC ") + ("   nominal" if i == 0 else "   low M/L, high gas")
        panel.text(.04,.95,title,ha="left",va="top",transform=panel.transAxes)
        panel.tick_params(direction="in",top=True,right=True)
        panel.set_xticks(radii[::8])
        panel.set_xlim(radii[0]-2,radii[-1]+2)
        if i == 1:
            panel.set_xlabel("Radius (arcsec)")
        if col == 0:
            panel.set_ylabel(r"$\Delta g_{\rm extra}$ ($10^{-12}$ m s$^{-2}$)")
ymin, ymax = min(values), max(values)
span = ymax-ymin
ax[0,0].set_ylim(ymin-.08*span,ymax+.67*span)
for col in range(2):
    handles, labels = ax[0,col].get_legend_handles_labels()
    group = slice(0,2) if col == 0 else slice(2,5)
    ax[0,col].legend(handles[group], labels[group], loc="upper left",
                     bbox_to_anchor=(.02,.89), frameon=False, labelspacing=.25)
fig.subplots_adjust(left=.097,right=.986,bottom=.085,top=.985,hspace=0,wspace=0)
for ext in ("png","pdf"):
    fig.savefig("extra."+ext,dpi=155)
print("NONLOCAL_SUMMARY_VERIFIED")
