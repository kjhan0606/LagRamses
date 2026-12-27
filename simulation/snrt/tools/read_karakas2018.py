"""Read the as-published K18 SMC gross/net columns and select Table 1 models."""
from __future__ import annotations

import hashlib
import math
from pathlib import Path
import re

from adapt_g2_candidate_sources import SourceAdapterError
from read_karakas_lugaro2016 import (
    normalize_selected_ejecta,
    raiteri96_padova_lifetime_yr,
)

K18_Z = .0028
K18_SHA256 = '6beb9444de728c1849073a846f26f7e7223b28c1310631a5aaa02eb9b3cdca98'
K18_ARTICLE = 'https://doi.org/10.1093/mnras/sty625'
K18_SOURCE = (
    'https://raw.githubusercontent.com/giganano/VICE/82d4f83cb91bb00b54fc0e9ddf0e4c397894878a/'
    'vice/yields/agb/karakas16/raw/yields_z0028.dat'
)
HEADER = re.compile(
    r'# Initial mass = ([\d.]+), Z =\s*([\d.]+), Y =\s*([\d.]+), M_mix = ([\d.E+-]+)'
    r'(?:, (VW93|B95))?'
)
FINAL = re.compile(r'# Final mass = ([\d.]+), Mass expelled =\s*([\d.]+)')
# Standard pockets in K18 Table 1. At 5 and 7 Msun both winds carry the
# ST label; take the paper's reference B95 intermediate-mass sequence.
STANDARD_MIX = {
    1.: 0., 1.15: .002, 1.25: .002, 1.5: .002, 1.75: .002, 2.: .002,
    2.25: .002, 2.5: .002, 2.75: .002, 3.: .001, 3.25: .001, 3.5: .001,
    3.75: .001, 4.: .0001, 4.5: 0., 5.: 0., 5.5: 0., 6.: 0., 6.5: 0., 7.: 0.,
}


def read_karakas2018(path: Path) -> tuple[list[dict], dict]:
    """Select one model per mass, retaining source ratios and printed total return."""
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != K18_SHA256:
        raise SourceAdapterError('K18 elemental table fingerprint mismatch')
    lines = data.decode('ascii').splitlines()
    starts = [i for i, line in enumerate(lines) if line.startswith('# Initial mass')]
    if len(starts) != 35:
        raise SourceAdapterError('unexpected K18 model count')
    selected = {}
    for start, stop in zip(starts, starts[1:] + [len(lines)]):
        h, endpoint = HEADER.fullmatch(lines[start]), FINAL.fullmatch(lines[start+1])
        if h is None or endpoint is None or not lines[start+2].startswith('# El '):
            raise SourceAdapterError(f'malformed K18 model header at line {start+1}')
        mass, z, helium, mix = map(float, h.groups()[:4])
        remnant, returned = map(float, endpoint.groups())
        if mass not in STANDARD_MIX or z != K18_Z or helium != .25:
            raise SourceAdapterError(f'unexpected K18 coordinates at line {start+1}')
        wind = h[5] or ('VW93' if mass < 4 else 'B95')
        elements = {}
        for line in lines[start+3:stop]:
            if line.startswith('#  [Rb/Zr]'):
                break
            label, atomic_number, _, _, _, fraction, net, gross = line.split()
            number = int(atomic_number)
            x, n, g = map(float, (fraction, net, gross))
            if number in elements or not all(map(math.isfinite, (x, n, g))) or min(x, g) < 0:
                raise SourceAdapterError(f'invalid K18 elemental row for {mass} Msun')
            elements[number] = dict(element=label, gross_mass_msun=g, published_net_mass_msun=n)
        if (len(elements) != 78 or
                not {1, 2, 6, 7, 8, 10, 12, 14, 16, 20, 26, 38, 56, 82} <= elements.keys()):
            raise SourceAdapterError(f'incomplete K18 elemental payload for {mass} Msun')
        if abs(remnant + returned - mass) > 1e-10 or min(remnant, returned) <= 0:
            raise SourceAdapterError(f'K18 printed mass budget does not close for {mass} Msun')
        if mix != STANDARD_MIX[mass] or wind != ('VW93' if mass < 4 else 'B95'):
            continue
        if mass in selected:
            raise SourceAdapterError(f'ambiguous K18 standard model at {mass} Msun')
        record = dict(
            coordinate=dict(initial_mass_msun=mass, metallicity_mass_fraction=z,
                            initial_helium_label=helium, mixing_mass_msun=mix),
            source_line=start+1, source='Karakas2018', wind_model=wind,
            source_selection_policy='K18_Table1_ST; B95 reference at 5 and 7 Msun',
            commented_out=False, elements_by_atomic_number=elements,
            selected_final_mass_msun=remnant, selected_mass_expelled_msun=returned,
            selected_mass_source='K18_printed_expulsion_and_final_mass',
            evolution=dict(stellar_lifetime_yr=raiteri96_padova_lifetime_yr(mass, z),
                           lifetime_source='Raiteri96_Padova_fit_not_K18_evolution',
                           core_kind='ONe' if mass == 7 else 'CO'),
        )
        record['selected_ejecta'] = normalize_selected_ejecta(record)
        selected[mass] = record
    if selected.keys() != STANDARD_MIX.keys():
        raise SourceAdapterError('K18 standard model sequence has missing masses')
    provenance = dict(
        article=K18_ARTICLE, source_url=K18_SOURCE, source_sha256=K18_SHA256,
        use='internal_comparison; raw_table_and_generated_payload_excluded_from_redistribution',
        source_models=len(starts), selected_models=len(selected),
        selection='Table1_ST; B95 reference for 5 and 7 Msun; 7 Msun ONe',
        gross_policy='scale_all_78_elements_to_printed_expelled_mass',
        published_net_policy='review_only; no re-normalized net yields emitted',
        lifetime_policy='Raiteri96_Padova_fit (Valiante09 equations 3–6); instantaneous end release',
    )
    return list(selected.values()), provenance
