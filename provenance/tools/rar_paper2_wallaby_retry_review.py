"""Render the 13 newly recovered optical previews on their HI maps."""
import argparse
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from rar_paper2_wallaby_counterparts import read, sheet_panel


def main(audit, matches_file, optical_manifest, hi_manifest, optical_dir, hi_dir):
    optical = [r for r in read(optical_manifest) if r["status"] == "downloaded"]
    if len(optical) != 13:
        raise ValueError("Expected all thirteen recovered optical previews")
    candidates = {r["name"]:r for r in read(audit)}
    hi = {r["name"]:r for r in read(hi_manifest)}
    matches = defaultdict(list)
    for row in read(matches_file):
        row["separation_arcsec"] = float(row["separation_arcsec"])
        matches[row["name"]].append(row)
    with PdfPages("retry_optical_hi_review.pdf") as pdf:
        for start in range(0, len(optical), 9):
            fig = plt.figure(figsize=(11.1, 11.3))
            fig.subplots_adjust(left=.01, right=.99, bottom=.01, top=.955, wspace=.015, hspace=.015)
            fig.suptitle("Recovered optical previews | H I contours 0.5, 1, 2 M☉ pc⁻² (projected) | + H I centre | ○ XSC", fontsize=11)
            for position, row in enumerate(optical[start:start + 9], 1):
                name = row["name"]
                sheet_panel(fig, position, candidates[name], matches[name], row, hi[name], optical_dir, hi_dir)
            page = start // 9 + 1
            pdf.savefig(fig, dpi=125)
            fig.savefig(f"retry_sheet_{page:02d}.png", dpi=110)
            plt.close(fig)
    print(f"{len(optical)} recovered optical/HI panels rendered")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("audit", "matches_file", "optical_manifest", "hi_manifest", "optical_dir", "hi_dir"):
        parser.add_argument(arg, type=Path)
    main(**vars(parser.parse_args()))
