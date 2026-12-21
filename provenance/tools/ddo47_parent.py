"""Photometric selection only. Never use fitted halo parameters for zoom ranking."""
from itertools import product
from pathlib import Path
import argparse
import math
from rar_zoom_mass_selection import (read_rows, read_json, halo_parameters, write_table,
                                     convert_200c_profile, sha256)
from rar_dwarf_rank import write

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("base", type=Path)
parser.add_argument("out", type=Path)
parser.add_argument("--distance-mpc", type=float, default=5.2)
args = parser.parse_args()
if not math.isfinite(args.distance_mpc) or args.distance_mpc <= 0:
    parser.error("distance must be finite and positive")
base, out = args.base, args.out
out.mkdir()
so = base/'dwarf_so_1755149/products'
assert sha256(so/'candidate_m200c.csv')=='b96d91a956aa0bce2669d72cce5ccc3787924e202df8200a027955e97943fa61'
assert sha256(so/'summary.json')=='424f0665b07f5cd13141b9dc75d8ca8197bd40bbb470788b3e606bd64dc767ee'
meta = read_json(so/'summary.json')
mp = meta['particle_mass_msun']
assert meta['particle_count']==256**3 and abs(meta['aexp']-1)<1e-8
cat = [r for r in read_rows(so/'candidate_m200c.csv') if r['status']=='measured_but_provisional']
mass = {int(r['group_id']):float(r['m200c_msun']) for r in cat}
counts = {int(r['group_id']):min(int(r['hop_particles']),float(r['n200c_equiv'])) for r in cat}
assert len(mass)==len(cat)==4191 and sum(n>=500 for n in counts.values())==830
phot = read_rows(base/'ddo47_outer_1756508_0/products/summary.csv')
scenarios, summary, short, previous = [], [], [], []
ranges = []
for ml in (.5,1.,2.):
    stars, = {float(r['stars']) for r in phot if float(r['ml'])==ml}
    stars *= (args.distance_mpc / 5.2)**2
    trials = []
    for ds,dc in product((-.15,0.,.15),(-.11,0.,.11)):
        m,r,c = halo_parameters(stars,ds,dc)
        target,radius = convert_200c_profile(m,r,c,meta['parent_h0_km_s_mpc'])
        assert math.isclose(target,4*math.pi/3*200*meta['rho_crit_msun_mpc3']*(radius/1000)**3,rel_tol=1e-4)
        n = target/mp
        trials.append(target)
        if ds==dc==0:
            mid = target
        scenarios.append(dict(ml=ml,stars=stars,ds=ds,dc=dc,m200c=target,r200c_kpc=radius,
                              n256=n,n512=8*n,n12=n*8**4,n13=n*8**5))
    lo,hi = min(trials),max(trials)
    ranges.append((lo,mid,hi))
    pool = [g for g,m in mass.items() if lo<=m<=hi]
    eligible = [g for g in pool if counts[g]>=500]
    summary.append(dict(ml=ml,low=lo,mid=mid,high=hi,n100=sum(counts[g]>=100 for g in pool),
                        n500=len(eligible),min_n512=8*lo/mp,min_n12=lo/mp*8**4,min_n13=lo/mp*8**5))
    order = sorted(eligible,key=lambda g:(abs(math.log10(mass[g]/mid)),g))
    previous.append(dict(distance_mpc=args.distance_mpc,ml=ml,group_id=1059,
                         group_mass_msun=mass[1059],target_mass_msun=mid,
                         group_log_offset_dex=math.log10(mass[1059]/mid),
                         mass_in_range=1059 in pool,eligible=1059 in eligible,
                         rank=order.index(1059)+1 if 1059 in order else "",
                         shortlist=1059 in order[:12] and len(order)>=3))
    if len(eligible)>=3:
        for rank,g in enumerate(order[:12],1):
            short.append(dict(galaxy=f'DDO47_ml{ml}',rank=rank,group_id=g,parent_m200c_msun=mass[g],
                              min_nominal_target_msun=mid,max_nominal_target_msun=mid))
assert max(a for a,b,c in ranges)>min(c for a,b,c in ranges)
write_table(out/'summary.csv',summary)
write_table(out/'scenarios.csv',scenarios)
write(out/'shortlist.csv',short,['galaxy','rank','group_id','parent_m200c_msun',
                                'min_nominal_target_msun','max_nominal_target_msun'])

write_table(out/'group1059.csv',previous)
