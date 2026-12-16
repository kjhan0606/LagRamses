#!/usr/bin/env python3
"""Rebuild the pinned AGB lifetime input from the two arXiv Table 1 figures."""

import argparse
import csv
import hashlib
from html.parser import HTMLParser
import io
from pathlib import Path
import re

from read_karakas_lugaro2016 import LIFETIME_SHA256


class LifetimeTable(HTMLParser):
    """Read the cells in one LaTeXML table, preserving superscript text."""

    def __init__(self, table_id):
        super().__init__()
        self.table_id = table_id
        self.active = False
        self.rows = []
        self.cell = None

    def handle_starttag(self, tag, attrs):
        if tag == "table" and dict(attrs).get("id") == self.table_id:
            self.active = True
        if not self.active:
            return
        if tag == "tr":
            self.rows.append([])
        if tag in ("td", "th"):
            self.cell = []
            self.rows[-1].append(self.cell)

    def handle_endtag(self, tag):
        if tag in ("td", "th"):
            self.cell = None
        if tag == "table":
            self.active = False

    def handle_data(self, text):
        if self.cell is not None:
            self.cell.append(text)


# Core labels selected by the existing source adapter for these endpoints.
CORE_KIND = {
    ("K14", "0.007", "7.0"): "CO_Ne",
    ("K14", "0.014", "8.0"): "CO_Ne",
    ("K14", "0.03", "8.0"): "CO_Ne",
    ("KL16", "0.007", "7.5"): "ONe",
}
# KL16 Table 1 footnotes specify N_ov for the marked TDU entries.
KL16_OVERSHOOT = {"a": "1", "b": "3", "c": "2", "d": "2.5"}


def table_rows(path, source, table_id, duration_index):
    table = LifetimeTable(table_id)
    table.feed(path.read_text(encoding="utf-8"))
    table.close()

    composition = None
    for row in table.rows:
        cells = ["".join(cell).strip() for cell in row]
        if not cells:
            continue
        group = re.search(r"Z\s*=\s*(0\.\d+).*?Y\s*=\s*(0\.\d+)", cells[0], re.DOTALL)
        if group:
            composition = tuple(str(float(value)) for value in group.groups())
            continue
        if not re.fullmatch(r"\d+\.\d+", cells[0]):
            continue
        if composition is None or duration_index >= len(cells):
            raise ValueError(f"Incomplete {source} lifetime row for mass {cells[0]}")
        mass = str(float(cells[0]))
        metallicity, helium = composition
        overshoot = "0"
        if source == "KL16":
            tdu = re.fullmatch(r"(?:No|Yes)([a-d]?)", cells[3])
            if not tdu:
                raise ValueError(f"Unrecognized KL16 overshoot annotation for mass {mass}")
            overshoot = KL16_OVERSHOOT.get(tdu[1], "0")
        core = CORE_KIND.get((source, metallicity, mass), "CO")
        yield source, mass, metallicity, helium, overshoot, cells[duration_index], core


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--karakas2014-html", type=Path, required=True)
    parser.add_argument("--karakas-lugaro2016-html", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(
        ("source", "initial_mass_msun", "metallicity", "initial_helium",
         "overshoot", "stellar_duration_myr", "core_kind")
    )
    writer.writerows(table_rows(args.karakas2014_html, "K14", "S3.T1.1", 11))
    writer.writerows(table_rows(args.karakas_lugaro2016_html, "KL16", "S2.T1.2", 9))
    contents = output.getvalue().encode("utf-8")
    digest = hashlib.sha256(contents).hexdigest()
    if digest != LIFETIME_SHA256:
        parser.error(f"Regenerated lifetime CSV does not match the pinned SHA-256 ({digest})")
    try:
        with args.output.open("xb") as stream:
            stream.write(contents)
    except FileExistsError:
        parser.error(f"Output already exists: {args.output}")
    print(f"{digest}  {args.output}")


if __name__ == "__main__":
    main()
