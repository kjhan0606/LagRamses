"""Replay the first 64 DMO steps, extend to 80, then check terminal mass mixing."""
import json
import sys
from pathlib import Path
import numpy as np
from g480_deep import config, prepare, run
from g480_buffer import main as proximity
from g480_growth import regression


def terminal(bins):
    return np.array([bins[str(l)] for l in range(8,18)])


if __name__=='__main__':
    mode,folder,other = sys.argv[1:]
    root = Path(folder)
    if mode=='prepare':
        regression()
        assert (Path(other)/'effective.nml').read_text()==config(64)
        Path('effective.nml').write_text(config(80))
        prepare(root,True,80,last=11,mesh=17)
        assert Path('target.xyz').read_bytes()==(Path(other)/'target.xyz').read_bytes()
    elif mode=='test':
        bins = json.loads((root/'report.json').read_text())['bins']
        proximity(root,Path(other),np.array(bins))
        assert Path('buffer.csv').read_bytes()==Path('provenance/results/g480_buffer_1761414/buffer.csv').read_bytes()
    else:
        assert mode=='analyze'
        run(80)
        ctrl = json.loads((root/'evolution.json').read_text())
        state = json.loads(Path('evolution.json').read_text())
        for key in ('initial_counts','traced_sites','particle_signature','after_exchange'):
            assert state[key]==ctrl[key],key
        assert len(ctrl['history'])==64
        for i in range(1,65):
            assert state['history'][str(i)]==ctrl['history'][str(i)],i
        assert sum(Path(f'G480_POSITION_{r:03}.bin').stat().st_size for r in range(1,9))==30465513*40
        proximity(Path('.'),Path(other),terminal(state['history']['80']['bins']))
