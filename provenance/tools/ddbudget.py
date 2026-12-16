"""Conditional energy requirements at fixed DDO 154 halo endpoints."""
import csv
import json
from math import isclose

with open('source_contract.json') as f:
    contract = json.load(f)
with open('summary.csv') as f:
    rows = list(csv.DictReader(f))
assert len({(x['height'],x['anchor'],x['limit']) for x in rows})==len(rows)==8
d = contract['distance_mpc']
m0 = contract['stellar_mass_msun']
assert d==4.04 and isclose(m0,2.65e7,rel_tol=1e-14)
# Hunt et al., KINGFISH Table B.2, DDO 154. Distance in Mpc.
# https://www.aanda.org/articles/aa/pdf/2019/01/aa34212-18.pdf#page=43
scale = (d/4.30)**2
fuv,ha = [10**x*scale for x in (-2.097,-2.562)]
masses = {'SPARC':m0, 'KINGFISH':10**7.156*scale, 'Zhang_rounded':9.96e6}
sn = 1.e49
with open('budget.csv','w') as f:
    w = csv.writer(f,lineterminator='\n')
    w.writerow('height anchor limit rc_kpc stars present_msun return_fraction work_erg required_fraction fuv_msun_yr ha_msun_yr fuv_Myr_at_full_transfer ha_Myr_at_full_transfer minimum_present_msun_at_5pct'.split())
    for row in rows:
        fixed = float(row['self_erg'])+float(row['gas_erg'])
        per_mass = float(row['stellar_erg'])/m0
        for tag,mass in masses.items():
            work = fixed+per_mass*mass
            for ret in [0.,.4]:
                fraction = work*(1-ret)/(mass*sn)
                if tag=='SPARC':
                    assert isclose(work,float(row['total_erg']),rel_tol=1e-13)
                    assert isclose(fraction,float(row['ratio_return40' if ret else 'ratio']),rel_tol=1e-13)
                threshold = fixed/(.05*sn/(1-ret)-per_mass)
                assert threshold>0 and isclose((fixed+threshold*per_mass)*(1-ret)/threshold/sn,.05)
                assert (mass>=threshold)==(fraction<=.05)
                w.writerow([row[k] for k in ['height','anchor','limit','core_kpc']]+
                           [tag,mass,ret,work,fraction,fuv,ha,work/sn/fuv/1e6,work/sn/ha/1e6,threshold])
