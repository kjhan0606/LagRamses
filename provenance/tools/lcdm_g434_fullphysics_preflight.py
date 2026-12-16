"""Build a no-output standard-gravity Group 434 first-step physics deck."""
from pathlib import Path
import re
import sys


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f'Expected one occurrence of {old!r}')
    return text.replace(old, new)


def make_deck(lcdm, qumond):
    changes={
        '  sink=.false.':'  sink=.true.',
        '  nstepmax=12':'  nstepmax=1',
        '  nsubcycle=1,2,2,2,2,2,2,2,2,2,2,2':'  nsubcycle=12*1',
        '  courant_factor=0.8':'  courant_factor=0.4',
        '  pressure_fix=.true.':'  pressure_fix=.false.',
    }
    for before,after in changes.items():
        lcdm=replace_once(lcdm,before,after)
    # Copy the actual QUMOND black-hole controls, not default values.
    controls=['sink_AGN','agn','smbh','bondi','spin_bh','mad_jet','drag','agn_coarse_dump','Mseed']
    sink_lines=[]
    for key in controls:
        hit=re.findall(r'^\s*'+re.escape(key)+r'\s*=\s*[^\n]+$',qumond,flags=re.M|re.I)
        if len(hit)!=1 or re.search(r'^\s*'+re.escape(key)+r'\s*=',lcdm,flags=re.M|re.I):
            raise ValueError('Missing or duplicate black-hole control '+key)
        sink_lines.append('  '+hit[0].strip())
    lcdm=replace_once(lcdm,'&PHYSICS_PARAMS\n','&PHYSICS_PARAMS\n'+'\n'.join(sink_lines)+'\n')
    block=re.findall(r'(?ims)^&SINK_PARAMS\s*\n.*?^/\s*$',qumond)
    if len(block)!=1 or re.search(r'^&SINK_PARAMS',lcdm,flags=re.M|re.I):
        raise ValueError('Missing or duplicate sink block')
    lcdm += '\n'+block[0].strip()+'\n'
    lcdm=replace_once(lcdm,'&REFINE_PARAMS\n','&REFINE_PARAMS\n  sink_refine=.false.\n')
    required=['cosmo=.true.','hydro=.true.','pic=.true.','poisson=.true.',
              'use_mond=.false.','use_fftw=.true.','sink=.true.',
              'nstepmax=1','noutput=1','aout=1.1','tout=1.0d100',
              'foutput=1000000000','fbackup=1000000000',"outformat='hdf5'",
              'levelmin=8','levelmax=13','abort_on_mg_nonconvergence=.true.',
              "riemann='hllc'",'courant_factor=0.4','pressure_fix=.false.',
              'cooling=.true.','metal=.true.','eps_star=0.01','n_star=1.0',
              'sink_AGN=.true.','agn=.true.','smbh=.true.','bondi=.true.',
              'create_sinks=.true.',"accretion_scheme='bondi'",'sink_refine=.false.',
              'rt=.false.',"radiation_transport='none'",'dust_mass_enabled=.false.']
    normalized={line.strip() for line in lcdm.splitlines()}
    missing=[item for item in required if item not in normalized]
    if missing:
        raise ValueError('Missing required namelist values '+repr(missing))
    return lcdm


if __name__=='__main__':
    if len(sys.argv) not in (4, 5) or (len(sys.argv) == 5 and sys.argv[4] != '--serial'):
        raise SystemExit('Expected LCDM.nml QUMOND.nml OUTPUT.nml [--serial]')
    base,q,out=map(Path,sys.argv[1:4])
    deck=make_deck(base.read_text(),q.read_text())
    if len(sys.argv)==5:
        # One rank owns the 75,559,226-particle population. Keep capacity
        # for stars and sinks while avoiding the eight-rank aggregate values.
        for old,new in [('  ngridmax=5000000','  ngridmax=18000000'),
                        ('  ngridtot=40000000','  ngridtot=18000000'),
                        ('  npartmax=32000000','  npartmax=100000000'),
                        ('  nparttot=256000000','  nparttot=100000000')]:
            deck=replace_once(deck,old,new)
    with out.open('x') as f:
        f.write(deck)
