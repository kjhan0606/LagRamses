"""Absolute variance contributions at common epochs of three Group 480 replays."""
import math
from pathlib import Path
import sys

from g480_bins import check, read
from g480_temp import table

assert __debug__ and len(sys.argv)==4
history, attribution, tails = [],[],[]
seen = {}
for width,folder in zip((1,4,8),sys.argv[1:]):
    root = Path(folder)/'zoom'
    regions = read(root/'region.csv')
    levels = read(root/'levels.csv')
    bounds = read(root/'tails.csv')
    assert len(regions)==12*width
    for epoch in range(1,5):
        step = epoch*width-1
        for label in ('marked','outside'):
            row, = [v for v in regions if v['region']==label and int(v['step'])==step]
            a,mu,sd = map(float,(row['a'],row['T2_K'],row['std_T2_K']))
            key = (epoch,label)
            if key in seen:
                check(a,seen[key][0],2e-5)
            group = [v for v in levels if int(v['step'])==step and v['zone']==label]
            check(sum(float(v['mass_fraction']) for v in group),1.)
            check(sum(float(v['variance_fraction']) for v in group),1.,1.e-5)
            between = sum(float(v['between']) for v in group)
            history.append([epoch,width,label,a,mu,sd,sd**2,between,1-between])
            terms = {(int(v['level']),kind):float(v[kind])*sd**2 for v in group for kind in ('within','between')}
            if key in seen:
                _,previous,old = seen[key]
                loss = previous**2-sd**2
                delta = []
                for lev,kind in sorted(set(old)|set(terms)):
                    before = old.get((lev,kind),0.)
                    after = terms.get((lev,kind),0.)
                    delta.append(before-after)
                    attribution.append([epoch,width,label,lev,kind,before,after,before-after,loss])
                assert abs(sum(delta)-loss)<1.e-5*(previous**2+sd**2)
            seen[key] = a,sd,terms
            subset = [v for v in bounds if int(v['step'])==step and v['zone']==label]
            assert len(subset)==4
            for v in subset:
                low,high = [float(v[k]) for k in ('variance_low','variance_high')]
                assert -1.e-6<=low<=high+1.e-6<=1.00002
                tails.append([epoch,width,label,v['ratio'],v['cut_K'],v['mass_low'],v['mass_high'],
                              low,high,low*sd**2,high*sd**2])
table('history.csv','epoch divisor zone a mean_K sd_K variance_K2 between_share within_share',history)
table('attribution.csv','epoch divisor zone level term previous_K2 current_K2 difference_K2 total_difference_K2',attribution)
table('bounds.csv','epoch divisor zone ratio cut_K mass_low mass_high share_low share_high low_K2 high_K2',tails)
