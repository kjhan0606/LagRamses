"""Read only the P1 and P2 FITS headers for the NGC 1744 registration record."""
import json
from pathlib import Path
import re

from astropy.io import fits

FILES = ("NGC1744.phot.1.fits", "NGC1744.1.final_mask.fits")


def drizzle_record(header):
    """Summarize one shared drizzle history, not independent mask exposures."""
    if (header["CTYPE1"], header["CTYPE2"], header["RADESYS"]) != ("RA---TAN", "DEC--TAN", "ICRS"):
        raise ValueError("Reassess stellar projection before applying the NGC 1744 convention")
    fields = ("VER", "GEOM", "DATA", "COEF", "OUDA", "INXC", "INYC", "PIXF")
    rows = {}
    for key in header:
        match = re.fullmatch(r"D([0-9]{3})("+"|".join(fields)+")", key)
        if match:
            number, field = match.groups()
            row = rows.setdefault(number, {})
            if field in row:
                raise ValueError("Duplicate drizzle metadata")
            value = header[key]
            row[field] = Path(value).name if field == "COEF" else value
    if not rows or sorted(rows) != [f"{i:03d}" for i in range(1, len(rows)+1)]:
        raise ValueError("Missing or discontinuous drizzle records")
    inputs = []
    for key in sorted(rows):
        if rows[key].keys() != set(fields):
            raise ValueError("Incomplete drizzle history")
        inputs.append(rows[key].pop("DATA"))
    common = rows["001"]
    if (len(set(inputs)) != len(inputs) or any(row != common for row in rows.values())
            or not common["VER"].startswith("WDRIZZLE ") or common["GEOM"] != "Header WCS"
            or common["COEF"] != "ch1_new2_coeffs.txt" or common["OUDA"] != "NGC1744.1_dr.fits"):
        raise ValueError("Unexpected drizzle geometry or input history")
    return dict(input_count=len(inputs), inputs=inputs, common=common,
                ctype=[header["CTYPE1"],header["CTYPE2"]],
                sip_orders={k:header[k] for k in ("A_ORDER","B_ORDER","AP_ORDER","BP_ORDER")})


def verify(image, mask):
    record = drizzle_record(image)
    if record != drizzle_record(mask):
        raise ValueError("Different image and mask drizzle histories")
    return dict(files=list(FILES), shared_history=record,
                placement="TAN without additional detector SIP. SIP used for sensitivity only.")


if __name__ == "__main__":
    import sys
    directory = Path(sys.argv[1])
    print(json.dumps(verify(*(fits.getheader(directory/name) for name in FILES)),indent=2,allow_nan=False))
