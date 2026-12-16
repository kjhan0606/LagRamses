"""Compare identical sky wedges across the eight disc orientations."""
import math
from pathlib import Path
import sys

from angst_opposite import check, main, read_csv, write_csv


def audit(meta,images):
    main(meta,images)
    for name in ('opposite.csv','summary.csv'):
        assert Path(name).read_bytes()==(Path('control')/name).read_bytes()
    cat = {r['object']:r for r in read_csv(meta/'s4g_geometry.csv')}
    selected = [r for r in read_csv(meta/'screen.csv') if int(r['metadata_candidate'])]
    profiles,beams = [read_csv(Path(k+'.csv')) for k in ('profiles','beams')]
    details,totals = [],[]
    for obj in selected:
        name = obj['name']
        sets = {}
        for r in check(obj,cat[obj['s4g_name']],images,profiles,beams,sky_angles=True):
            key = (r['sectors'],r['offset_bins'],r['pair'])
            sets.setdefault(key,[]).append(r)
        assert len(sets)==36
        for (bins,phase,j), rows in sorted(sets.items()):
            assert len(rows)==len({(r['isophote'],r['thickness']) for r in rows})==8
            angle = (j+.5-phase)*360/bins
            cov = min(r['min_coverage'] for r in rows)
            good = all(r['above_sky_scatter_outer_both'] for r in rows)
            # Dimensionless |v_los/v_circ| of circular motion at wedge centre.
            projection = []
            for g in beams:
                if g['name']!=name or g['weighting']!='natural':
                    continue
                q = float(g['axis'])
                theta = math.radians(angle-float(g['pa_deg']))
                c = math.cos(theta)
                projection.append(abs(c)*math.sqrt(1-q*q)/math.hypot(c,math.sin(theta)/q))
            assert len(projection)==8 and min(projection)>=0 and max(projection)<=1
            contrasts = [r['contrast'] for r in rows]
            finite = all(map(math.isfinite,contrasts))
            details.append(dict(name=name,sectors=bins,phase=phase,pa_deg=angle,
                                minimum_coverage=cov,both_above_all=int(good),
                                min_projection=min(projection),max_projection=max(projection),
                                contrast_min=min(contrasts) if finite else '',
                                contrast_max=max(contrasts) if finite else ''))
        for bins in (12,24):
            for phase in (0.,.5):
                group = [r for r in details if (r['name'],r['sectors'],r['phase'])==(name,bins,phase)]
                assert len(group)==bins//2
                for cut in (.5,.75):
                    kept = [r for r in group if r['minimum_coverage']>=cut]
                    lit = [r for r in kept if r['both_above_all']]
                    totals.append(dict(name=name,sectors=bins,phase=phase,cut=cut,
                                       available=len(kept),above=len(lit),
                                       position_angles=' '.join(str(r['pa_deg']) for r in lit)))
    write_csv(Path('directions.csv'),details)
    write_csv(Path('coverage.csv'),totals)


if __name__=='__main__':
    assert __debug__
    audit(*map(Path,sys.argv[1:]))
