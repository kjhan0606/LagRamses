"""Check both imaging-selected DR2 optical positions against prior target lists."""
import csv
from pathlib import Path

from rar_paper2_wallaby_frame import PRIOR, RESULTS, coords
from wallaby_dr1_alias_audit import catalogues, normalize, read, separation


def write(name, rows):
    with open(name, "x", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def prior_samples():
    samples = {key: [(name, {normalize(name)}, ra, dec) for name, ra, dec in rows]
               for key, rows in catalogues().items()}
    dr2 = samples.pop("WALLABY DR2 high resolution")
    old = {r["name"] for r in read(RESULTS / "wallaby_dr2_mom0_inputs/files.csv")}
    assert len(old) == 22
    samples["DR2 previously imaged"] = [r for r in dr2 if r[0] in old]
    assert len(samples["DR2 previously imaged"]) == len(old)
    for path, key, ra, dec, unit in PRIOR:
        if path.startswith(("rar_feature_sample", "wallaby_dr2_morphology")):
            continue
        rows = read(RESULTS / path)
        positions = coords(rows, ra, dec, unit)
        label = path.split("/")[0]
        cat = samples.setdefault(label, [])
        for row, pos in zip(rows, positions):
            names = {normalize(row[key])}
            if key == "AName1":
                names.update(normalize(row[k]) for k in ("AName2", "AWES") if row[k].strip())
            cat.append((row[key], names, pos.ra.deg, pos.dec.deg))
    samples["DR1 detections"] = [(r["name"], {normalize(r["name"])}, float(r["ra"]), float(r["dec"]))
                                 for r in read(RESULTS / "wallaby_dr1_paper2_frame/morphology.csv")]
    dr1 = read(RESULTS / "wallaby_dr1_aliases/aliases.csv")
    samples["DR1 optical pilot"] = [
        (r["name"], {normalize(a["alias"]) for a in dr1 if a["wallaby"] == r["name"]} | {normalize(r["name"])},
         float(r["optical_ra"]), float(r["optical_dec"]))
        for r in read(RESULTS / "wallaby_dr1_paper2_identity/centers.csv")]
    return samples


def main():
    sample = prior_samples()
    prefix = RESULTS / "wallaby_dr2h_aliases"
    aliases = read(prefix / "aliases.csv")
    targets = read(RESULTS / "rar_p2_dr2h_select_1773332/candidates.csv")
    groups = {r["name"]: r for r in read(RESULTS / "rar_p2_dr2h_groups_1773311/associations.csv")}
    records, ident = [], []
    for target in targets:
        name = target["name"]
        group = groups[name]
        ra, dec = map(float, (group["centre_ra"], group["centre_dec"]))
        rows = [r for r in aliases if r["pgc"] == group["pgc"]]
        location, = {(float(r["ra_deg"]), float(r["dec_deg"])) for r in rows}
        oid, = {r["oid"] for r in rows}
        names = {normalize(r["alias"]) for r in rows}
        explicit = normalize(name) in names
        names.add(normalize(name))
        xsc_file = {"44681":"xsc0.tsv", "963477":"xsc1.tsv"}[group["pgc"]]
        xsc = [s.split() for s in (prefix / xsc_file).read_text().splitlines()
               if s and s[0].isdigit()]
        assert len(xsc) <= 1
        if xsc:
            assert normalize("2MASX J" + xsc[0][0]) in names
        beam = float(target["beam_major_arcsec"])
        offset = separation(ra, dec, *location)
        ident.append(dict(target=name, pgc=group["pgc"], simbad_oid=oid, simbad_names=len(rows),
                          simbad_lists_wallaby=explicit, optical_simbad_arcsec=offset,
                          offset_over_beam=offset/beam, optical_HI_arcsec=separation(
                              ra, dec, float(target["ra"]), float(target["dec"])),
                          xsc_30arcsec=len(xsc), xsc_optical_arcsec=(
                              separation(ra, dec, float(xsc[0][1]), float(xsc[0][2])) if xsc else None)))
        for label, entries in sample.items():
            matches = sorted({n for n, ids, _, _ in entries if names & ids})
            dist = sorted((separation(ra, dec, a, b), n) for n, _, a, b in entries)
            close = sorted({n for d, n in dist if d <= 120})
            records.append(dict(target=name, sample=label, positions=len(entries),
                                alias_matches="|".join(matches), within_120arcsec="|".join(close),
                                nearest=dist[0][1], nearest_arcsec=dist[0][0]))
    assert len(targets) == len({r["simbad_oid"] for r in ident}) == 2
    write("identifications.csv", ident)
    write("overlap.csv", records)


if __name__ == "__main__":
    main()
