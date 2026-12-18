"""Count imaging-supported radii and audit the signed force tables before any velocity test."""
import csv
from pathlib import Path
import math

def read(path):
    with open(Path("provenance/results")/path) as f:
        return list(csv.DictReader(f))

rows=[]
pending=[]
for batch,hi,opt,model in [
    ('DR1','wallaby_hi_radial_1769068','wallaby_optgeom_1769032','wallaby_force_1769157'),
    ('DR1extra','wallaby_hi_radial_1769213','wallaby_optgeom_additional_20261217',None),
    ('DR2H','dr2h_hi_1773203','dr2h_profiles_1773173','dr2h_predict_1773349')]:
    stars=read('rar_p2_'+opt+'/stellar_profiles.csv')
    fits=read('rar_p2_'+hi+'/hi_fits.csv')
    forces=read('rar_p2_'+model+'/accelerations.csv') if model else []
    for r in read('rar_p2_'+hi+'/hi_summary.csv'):
        if r["status"] in ("hi_profile_pending","measurement_pending"):
            assert not r["optical_provisional_pass"] and not r["all_variants_supported_six_beams"]
            pending.append((r["name"],r["status"]))
            continue
        assert r["status"]=="hi_profile_measured"
        if not all(int(r[k]) for k in ['optical_provisional_pass','all_variants_supported_six_beams']):
            continue
        name=r['name']
        f=[a for a in fits if a['name']==name]
        assert len(set(a['variant'] for a in f))==len(f)==7
        assert all(int(a['supported_crossing']) for a in f)
        radius=min(float(a['diameter_arcsec'])/2 for a in f)
        profiles=sorted((a for a in stars if a['name']==name),key=lambda a:float(a['inner_arcsec']))
        beam=float(profiles[0]['outer_arcsec'])
        n=math.floor(radius/beam)
        assert len(profiles)>=n and n==math.floor(float(r['minimum_supported_diameter_beams'])/2)
        coverage=min(float(a['coverage']) for a in profiles[:n])
        assert coverage>=.8
        nonpositive=[]
        for i,a in enumerate(profiles[:n]):
            assert math.isclose(float(a['inner_arcsec']),i*beam,abs_tol=1.e-6)
            assert math.isclose(float(a['outer_arcsec']),(i+1)*beam,abs_tol=1.e-6)
            if any(float(a[b+'_mean_nmgy_arcsec2'])<=0 for b in 'grz'):
                nonpositive.append(i+1)
        bad=[]
        if model:
            for i in range(n):
                x=[a for a in forces if a['name']==name and float(a['radius_beams'])==i+.5]
                assert len(x)==8 and len(set(a['prior'] for a in x))==2
                assert all(math.isfinite(float(a['g_qumond_m_s2'])) for a in x)
                if min(float(a['g_qumond_m_s2']) for a in x)<=0:
                    bad.append(i+1)
        rows.append(dict(name=name,batch=batch,qflag=int(float(r['qflag'])),beam_arcsec=beam,
                         radius_min_arcsec=radius,rings=n,third_differences=n-3,min_coverage=coverage,
                         nonpositive_mean_bands_at=' '.join(map(str,nonpositive)) or 'none',
                         noninward_qumond_at=(' '.join(map(str,bad)) or 'none') if model else 'unavailable'))
assert len(set(r['name'] for r in rows))==len(rows)==10
with open('rings.csv','x') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys())
    w.writeheader()
    w.writerows(rows)
with open('pending.csv','x') as f:
    w=csv.writer(f)
    w.writerow(['name','status'])
    w.writerows(pending)
