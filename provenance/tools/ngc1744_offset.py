"""Independent grids of halo orientation and contrast for NGC 1744 mock tests."""
from pathlib import Path
from multiprocessing import get_context
import sys
from ngc1744_inertial import worker, ANGLES, CASES, CONTRASTS, W, GRIDS, check_grid, save


def simulate(job):
    args,params = job
    return worker(args,samples=params)


def main(base,beam,out):
    out.mkdir()
    grid = base/'ngc1744_centre_grids_1751504/products/fine'
    check_grid(grid,GRIDS[1],check_grid(base/'ngc1744_centres_1751479/products',GRIDS[0]))
    mid = [(a,W/2) for a in CONTRASTS]
    test = [(a,w) for a in (.15,.25) for w in (0.,W/2,W)]
    jobs = [((base,beam,c,angle+offset,96),params) for c in CASES for angle in ANGLES
            for offset,params in ((0.,mid),(11.25,test))]
    with get_context('spawn').Pool(8) as pool:
        output = pool.map(simulate,jobs,chunksize=1)
    for ix,label in enumerate(('rings','checks')):
        rows = [row for batch in output for row in batch[ix]]
        keys = {(v['case'],v['angle'],v['contrast'],v['omega']) for v in rows}
        assert len(keys)==288 and len(rows)==288*6
        assert sum(k[2] in (.15,.25) for k in keys)==192
        save(out/(label+'.csv'),rows)
    print('96 intermediate pattern references and 192 omitted halo configurations')


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
