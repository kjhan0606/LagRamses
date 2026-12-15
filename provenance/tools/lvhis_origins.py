"""Retain only wide triples supported about each of four trial origins."""
from lvhis_outer import main,read,save,Path,sys

base = Path('provenance/results')
folder = Path(sys.argv[1])
main(folder)
for name in ('rings.csv','screen.csv'):
    assert Path(name).read_bytes()==(base/'lvhis_outer_1760979'/name).read_bytes()
rows = read(base/'lvhis_w1_1761130/symmetry.csv')
def mids(row):
    return set(map(int,row['mids'].split()))
records = read('screen.csv')
all_ok = {r['id']:mids(r) for r in records}
for lo in (12,44,80):
    offsets = {int(r['id']):(int(r['east']),int(r['north'])) for r in rows if int(r['lo'])==lo}
    assert len(offsets)==4
    main(folder,offsets=offsets,prefix=f'{lo}_')
    for row in read(f'{lo}_screen.csv'):
        all_ok[row['id']] &= mids(row)
save('common.csv',[dict(id=r['id'],name=r['name'],original=r['complete'],
                        common=len(all_ok[r['id']]),mids=' '.join(map(str,sorted(all_ok[r['id']]))))
                   for r in records])
