"""Compile the actual opt-in guards with synthetic RAMSES state, without a solver."""
from pathlib import Path
import os
import subprocess
import tempfile
import unittest

PATCH = Path(__file__).resolve().parents[1] / 'patch/lagRamses'


class EmptyPIC(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name) / 'guard'
        source = (PATCH / 'poisson_commons.f90').read_text()
        guards = source[source.index('  subroutine qumond_prepare_empty_pic()'):
                        source.index('  subroutine qumond_record_kick(')]
        particles = (PATCH / 'qumond_composite_particles.f90').read_text()
        roster = particles[particles.index('  subroutine validate_roster()'):
                           particles.index('  logical function native_particles_cached')]
        program = """program test
 use, intrinsic :: ieee_arithmetic
 implicit none
 integer,parameter::sp=4,dp=8,levelmin=3,nlevelmax=4
 logical::qh_enabled,qh_publish,qh_evolve,qh_regrid,qh_sink_sources,qh_stellar_sources
 logical::qh_checked=.false.,qh_empty_pic=.false.,initialized=.true.
 logical::cosmo=.true.,hydro=.true.,pic=.true.,poisson=.true.,static=.false.
 logical::star=.false.,sink=.false.,tracer=.false.,sidm=.false.,use_fdm=.false.
 logical::use_bimond=.false.,use_neutrino=.false.,ic_refmap_fixed=.true.,ngridmax_auto=.false.
 integer::ncpu=1,nrestart=0,npart=0,ndm=0,np=0,live_count=0
 integer::slots(0),idp(4),ptypep(4),identities(0),species(0)
 integer::headp(4)=0,numbp(4)=0,tailp(4)=0
 type level
    integer::ngrid=1,igrid(1)=[1]
 end type
 type(level)::active(4)
 real(dp)::omega_b=0.0493017d0,f_w=0d0,mp(4),masses(0),xp(4,3),vp(4,3)
 real(sp)::b,m
 character(32)::filetype='grafic',source_role='baryon',mode
 call get_command_argument(1,mode)
 select case(mode)
 case('star');star=.true.
 case('sink');sink=.true.
 case('fdm');use_fdm=.true.
 case('restart');nrestart=1
 case('off');pic=.false.
 case('mpi');ncpu=2
 case('ascii');filetype='ascii'
 end select
 call qumond_prepare_empty_pic()
 b=real(omega_b,sp);m=b
 call qumond_check_pic_header(b,m)
 select case(mode)
 case('legacy');b=-1
 case('ulp');m=nearest(m,1._sp)
 case('both');b=nearest(b,1._sp);m=b
 case('nan');m=ieee_value(m,ieee_quiet_nan)
 case('inf');m=ieee_value(m,ieee_positive_inf)
 case('dm');ndm=1
 case('list');active(4)%igrid=2;headp(2)=1
 case('free');ptypep=1;headp(4)=2
 end select
 call qumond_check_pic_header(b,m)
 call validate_roster()
 print *,qh_empty_pic
contains
 subroutine clean_stop()
 error stop 17
 end subroutine
 subroutine fail(reason)
 character(*)::reason
 print *,reason
 error stop 17
 end subroutine
""" + guards + roster + "end program test\n"
        subprocess.run(['gfortran', '-cpp', '-fcheck=all', '-x', 'f95', '-',
                        '-o', str(cls.exe)], input=program, text=True, check=True)

    def check(self, mode, expected, **settings):
        env = {k: v for k, v in os.environ.items() if not k.startswith('RAR_')}
        for key in ('EMPTY_PIC', 'STAGE_HISTORY', 'COMPOSITE_PUBLISH', 'COMPOSITE_EVOLVE'):
            env['RAR_QUMOND_' + key] = '1'
        for key, value in settings.items():
            if value is None:
                env.pop(key)
            else:
                env[key] = value
        run = subprocess.run([self.exe, mode], env=env, capture_output=True, text=True)
        self.assertEqual(run.returncode, 17 if expected is None else 0,
                         (mode, settings, run.stdout, run.stderr))
        if expected is not None:
            self.assertEqual(run.stdout.strip(), expected)

    def test_defaults_and_unused_slots(self):
        self.check('legacy', 'F', RAR_QUMOND_EMPTY_PIC=None)
        self.check('ulp', 'F', RAR_QUMOND_EMPTY_PIC='0')
        self.check('free', 'T')
        self.check('valid', 'T', RAR_NATIVE_PARTICLE_ROLE='baryon')

    def test_header_and_live_roster(self):
        for mode in ('legacy', 'ulp', 'both', 'nan', 'inf', 'dm', 'list'):
            self.check(mode, None)

    def test_bad_settings(self):
        for mode in ('star', 'sink', 'fdm', 'restart', 'off', 'mpi', 'ascii'):
            self.check(mode, None)
        for role in ('cdm', 'diagnostic', 'baryon'.ljust(32) + 'x'):
            self.check('valid', None, RAR_NATIVE_PARTICLE_ROLE=role)
        self.check('valid', None, RAR_QUMOND_COMPOSITE_EVOLVE='0')
        self.check('valid', None, RAR_QUMOND_EMPTY_PIC='11')
        self.check('valid', None, RAR_QUMOND_COMPOSITE_REGRID='1')


class EmptyPICRecords(unittest.TestCase):
    def test_synthetic_records(self):
        from check_qumond_cosmo_step import check_empty_exports
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            log = path / 'run.log'
            rows = ['RAR_EMPTY_PIC_GRAFIC_V1']
            for step in range(3):
                rows.append(f'RAR_NATIVE_PARTICLE_SOURCE_V1 {step} 0 0 0 0 0 0')
                (path / f'particles_epoch_{step:05}.tsv').write_text('# cloud_width 0.125 baryon\n')
                if step:
                    rows.append(f'RAR_NATIVE_PARTICLE_END_V1 {step} 0 0 0')
                    (path / f'particle_step_{step:05}.tsv').write_text('# slot id\n')
            log.write_text('\n'.join(rows))
            check_empty_exports(path, 2)
            log.write_text('\n'.join(rows[:-1]))
            with self.assertRaises(ValueError):
                check_empty_exports(path, 2)
            log.write_text('\n'.join(rows).replace(' 0 0 0 0 0 0', ' 0 0 1 0 0 0'))
            with self.assertRaises(ValueError):
                check_empty_exports(path, 2)
            log.write_text('\n'.join(rows))
            (path / 'particle_step_00001.tsv').write_text('# slot id\n1 1\n')
            with self.assertRaises(ValueError):
                check_empty_exports(path, 2)
