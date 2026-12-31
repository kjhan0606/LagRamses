"""G451 time evolution under a constant physical external Newtonian field."""
import json
from pathlib import Path
import re
import shutil
import sys

import h5py
import numpy as np

from g451_fixed_gas import read, write, sample
from g451_first_audit import audit, check_reader_deck
from zoom_gravity_control import publications

ROOT = Path('/gpfs/kjhan/RAR_QUMOND')
Q = ROOT/'runs/g451_epoch_q_1801899'
N = ROOT/'runs/g451_fixed_n_1891724'
FIRST = ROOT/'runs/g451_newton_q_1802101'
LABELS = ('p1', 'p2', 'm1', 'm2')
A0 = 1.2e-8  # cm s^-2


def fields():
    expected = read(Path('response.json'))
    a = expected['full']['orientation']
    b = np.array(a['b_in_a0'])
    basis = np.array([a['e1'], a['e2']])
    np.testing.assert_allclose(basis@basis.T, np.eye(2), atol=1.e-14, rtol=0.)
    np.testing.assert_allclose(basis@b, 0., atol=1.e-17)
    np.testing.assert_allclose(np.linalg.norm(b), a['applied_in_a0'], atol=0., rtol=1.e-13)
    u = np.vstack([basis, -basis])*a['applied_in_a0']
    np.testing.assert_allclose(np.linalg.norm(u+b, axis=1), np.sqrt(2.)*np.linalg.norm(b),
                               atol=0., rtol=1.e-13)
    np.testing.assert_allclose(expected['constants']['a0_m_s2']*100, A0, rtol=1.e-14, atol=0.)
    return dict(zip(LABELS, u*A0, strict=True))


def deck(label, pilot=False):
    src = (Q/'effective.nml').read_text()
    assert src.replace('use_mond=.true.', 'use_mond=.false.') == (N/'effective.nml').read_text()
    keys = [s.strip() for s in src.splitlines()]
    for token in ('nrestart=0', 'cosmo=.true.', 'hydro=.true.', 'poisson=.true.',
                  'use_mond=.true.', 'use_fftw=.true.', 'abort_on_mg_nonconvergence=.true.',
                  'mond_type=1', 'mond_mu_type=1', 'a0_mond=1.2d-8', 'g_ext_mond=0.,0.,0.',
                  'levelmin=8', 'levelmax=20', 'ngridtot=40000000', 'rar_composite_birth=.true.',
                  'rar_early_gas_refine=.true.', 'rar_birth_level=20', 'nsubcycle=13*1',
                  'omega_b=0.0493017', 'omega_m=0.0493017', 'omega_l=0.9506983',
                  'nstepmax=161', 'noutput=1', 'aout=1.1', 'tout=1.0d100', 'foutput=160',
                  'fbackup=1000000000', "outformat='hdf5'"):
        assert keys.count(token)==1, token
    values = ','.join(f'{v:.17e}' for v in fields()[label])
    text = src.replace('g_ext_mond=0.,0.,0.', 'g_ext_mond='+values)
    if pilot:
        text = text.replace(' nstepmax=161\n',' nstepmax=1\n').replace(
            ' foutput=160\n',' foutput=1000000000\n')
    return text


def prepare(mode):
    pilot = mode=='pilot'
    label = 'p1' if pilot else mode
    if pilot:
        for name in LABELS:
            Path(name+'.nml').write_text(deck(name))
    nml = Path('effective.nml')
    with nml.open('x') as f:
        f.write(deck(label, pilot))
    if pilot:
        check_reader_deck(nml)
    else:
        assert nml.read_bytes()==Path('checked.nml').read_bytes()
    ref = read(Q/'summary.json')
    free = shutil.disk_usage('.').free
    assert free > 64*1024**3 and ref['step']==160
    assert ref['checkpoint_bytes']==10839950448 and ref['model']=='q'
    policy = dict(namelist=str(nml.resolve()), mode=mode, start_z=99, target_a=ref['aexp'],
                  target_z=ref['redshift'], g_ext_cm_s2=fields()[label].tolist(), noutput=1,
                  aout=1.1, tout=1.e100, foutput=10**9 if pilot else 160, fbackup=10**9,
                  nstepmax=1 if pilot else 161, expected_backups=0, expected_dumps=int(not pilot),
                  output_step=None if pilot else 160, free_bytes=free,
                  total_estimated_bytes=0 if pilot else ref['checkpoint_bytes'])
    write(Path('policy.json'), policy)
    print(json.dumps(policy), flush=True)


def measure(run, force, external):
    with h5py.File(run/'output_00001/data_00001.h5','r') as f:
        header = f['header'].attrs
        np.testing.assert_allclose(np.ravel(header['qumond_accelerations']), [A0,*external],
                                   rtol=1.e-13, atol=0.)
        normal = header['omega_m'].item()/header['omega_b'].item()
    row, delta, pubs = sample(run, force, FIRST)
    xyz = np.genfromtxt('parent_cells.csv.gz', delimiter=',', names=True)
    pos = np.stack([xyz['i'+c] for c in 'xyz'], axis=1).astype(int)
    assert pos.shape==(2015,3) and len(np.unique(pos,axis=0))==2015
    assert np.all((pos>=0)&(pos<256))
    cells = (1.+delta.reshape((256,)*3)[tuple(pos.T)])*row['gas_mass_code']*normal
    if run==Q:
        np.testing.assert_allclose(cells, xyz['q_epoch'], atol=0., rtol=1.e-11)
    row.update(f=cells.mean()/xyz['q_initial'].mean()-1., field_cm_s2=list(external),
               force_calls=len(pubs), first_rms=pubs[0,9])
    assert len(pubs)==321
    return row, pubs


def match(actual, reference):
    assert len(actual)==len(reference)
    np.testing.assert_array_equal(actual[:,0], reference[:,0])
    np.testing.assert_allclose(actual[:,1], reference[:,1], rtol=0., atol=1.e-11)
    assert actual[0,2]==reference[0,2]


def controls():
    q, qp = measure(Q, True, np.zeros(3))
    n, npub = measure(N, False, np.zeros(3))
    match(qp, npub)
    ref = read(Path('response.json'))
    np.testing.assert_allclose(q['f']-n['f'], ref['target']['measured'], rtol=0., atol=2.e-14)
    return q, n, qp


def finish(mode):
    ref = read(Path('response.json'))
    vec = np.array(read(Path('policy.json'))['g_ext_cm_s2'])
    log = Path('rank_0.log').read_text()
    hit = re.search(r'g_ext\s*=\s*\(([^)]+)\)\s*cm/s\^2', log)
    assert hit, 'Missing physical external acceleration'
    np.testing.assert_allclose(np.array(hit[1].split(), float), vec, rtol=5.1e-5, atol=0.)
    first = audit('q')
    np.testing.assert_allclose(first['initial_gas_mass_box'],read(FIRST/'summary.json')[
        'initial_gas_mass_box'],rtol=1.e-10,atol=0.)
    if mode=='pilot':
        q, n, qp = controls()
        pub = publications(Path('.'), 'T')
        match(pub[:2], qp[:2])
        assert abs(pub[0,9]/qp[0,9]-1.)>1.e-6
        write(Path('reference.json'), dict(q=q, n=n, pilot=first))
        print('Checked both saved controls, the G451 volume and the pilot', flush=True)
        return
    measured, pubs = measure(Path.cwd(), True, vec)
    expected = read(Path('reference.json'))
    match(pubs, publications(Q,'T')[:len(pubs)])
    assert abs(measured['first_rms']/expected['q']['first_rms']-1.)>1.e-6
    if mode=='p1':
        np.testing.assert_allclose(measured['first_rms'],expected['pilot']['force_rms_code'][0],
                                   rtol=1.e-7,atol=0.)
    measured.update(label=mode, y=measured['f']-expected['n']['f'],
                    predicted=ref['full'][('plus_e' if mode[0]=='p' else 'minus_e')+mode[1]])
    write(Path('measurement.json'), measured)
    print('Measured', mode, measured['y'], flush=True)


def difference(v):
    positive, reverse = v['p1']-v['p2'], v['m1']-v['m2']
    return dict(positive=positive, reverse=reverse, even=(positive+reverse)/2,
                odd=(positive-reverse)/2)


def combine():
    rows = {key:read(Path(key+'.json')) for key in LABELS}
    for name,r in rows.items():
        assert name==r['label'] and r['step']==160
        np.testing.assert_allclose(r['field_cm_s2'], fields()[name], rtol=1.e-13, atol=0.)
        np.testing.assert_allclose(r['aexp'], rows['p1']['aexp'], rtol=1.e-12, atol=0.)
    actual = difference({k:v['y'] for k,v in rows.items()})
    prediction = difference({k:v['predicted'] for k,v in rows.items()})
    truth = read(Path('response.json'))['full']
    np.testing.assert_allclose([prediction['even'],prediction['odd']], [truth['even'],truth['odd']],
                               rtol=1.e-12, atol=0.)
    error = actual['even']-prediction['even']
    write(Path('contrast.json'),dict(measured=actual, static_prediction=prediction,
        even_error=error, even_ratio=actual['even']/prediction['even'],
        common_newtonian_control=1891724, independent_volume=False, convergence_test=False,
        same_steps=True, measurements=rows))
    print('Sign-averaged contrasts',actual['even'],prediction['even'],flush=True)


if __name__=='__main__':
    assert __debug__
    action, label = sys.argv[1:]
    if (action,label)==('validate','check'):
        q, n, pub = controls()
        for key, vec in fields().items():
            rec = Path(key+'.nml').read_text()
            assert rec==deck(key)
            values = re.findall(r'g_ext_mond=(.+)',rec)
            assert len(values)==1
            np.testing.assert_array_equal(vec, np.fromstring(values[0], sep=','))
        ref = read(Path('response.json'))['full']
        trial = difference({k:ref[('plus_e' if k[0]=='p' else 'minus_e')+k[1]] for k in LABELS})
        np.testing.assert_allclose(trial['even'], ref['even'], rtol=1.e-13, atol=0.)
        write(Path('controls.json'),dict(q=q,n=n,matched=len(pub),static=trial))
        print('Verified zero-field controls', q['f'],n['f'],trial,flush=True)
        sys.exit(0)
    assert label in ('pilot',*LABELS)
    if action=='prepare':
        prepare(label)
        for l in LABELS:
            assert difference({k:float(k==l) for k in LABELS})['even']==(.5 if l[1]=='1' else -.5)
    elif action=='finish':
        finish(label)
    else:
        assert action=='combine' and label=='m2'
        combine()
