"""Check transfer with a fresh constrained core fit in each disc geometry."""
import csv
from pathlib import Path
import sys
from ddflarenoise import read,run,write,CAPS,TAGS


def audit(folder):
    rows = run(folder,read('speeds'))
    with open('control.csv') as f:
        old = list(csv.reader(f))
    assert len(old)==2161 and old[1:]==[list(map(str,r)) for r in rows if r[2]!='refit']
    new = [r[:2]+r[3:] for r in rows if r[2]=='refit']
    write('cases','window block cap anchor image train test train_geometry test_geometry Q_correct Q_wrong H_correct H_wrong pass',new)
    totals = []
    for cap in CAPS:
        for label in ('natural','robust'):
            sub = [r for r in new if r[2]==cap and r[4]==label]
            def outcomes(a,b):
                return {tuple(r[:7]):r[-1] for r in sub if r[7:9]==[a,b]}
            fixed,flare,cross = outcomes('fixed','fixed'),outcomes('flare','flare'),outcomes('fixed','flare')
            assert fixed.keys()==flare.keys()==cross.keys() and len(fixed)==36
            totals.append([cap,label,sum(fixed.values()),sum(flare.values()),sum(cross.values()),
                           sum(fixed[k] and not flare[k] for k in fixed),
                           sum(flare[k] and not fixed[k] for k in fixed),
                           *[sum(v for k,v in flare.items() if k[3]==t) for t in TAGS]])
    write('summary','cap image fixed flare fixed_on_flare lost gained flare_sparc flare_kingfish flare_zhang',totals)


if __name__=='__main__':
    audit(Path(sys.argv[1]))
