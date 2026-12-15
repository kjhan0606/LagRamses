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
        guards = source[source.index('  logical function qumond_pic_switch('):
                        source.index('  subroutine qumond_record_kick(')]
        particles = (PATCH / 'qumond_composite_particles.f90').read_text()
        roster = particles[particles.index('  subroutine check_stellar_age('):
                           particles.index('  logical function native_particles_cached')]
        program = """program test
 use dust_mass_physics, only: dust_mass_enabled
 use stellar_enrichment_config, only: stellar_feedback_mode,stellar_fate_policy,high_mass_history_file, &
    enable_snia,enable_wind,enable_snii,enable_agb,population_model_id,population_effective_ssp, &
    configured_binary_fraction,configured_radioactive_model
 use, intrinsic :: ieee_arithmetic
 implicit none
 integer,parameter::sp=4,dp=8,levelmin=3,nlevelmax=4
 logical::qh_stellar_pic=.false.,metal=.true.,cooling=.true.,rt=.false.,sf_birth_properties=.false.
 character(16)::cooling_method='original',radiation_transport='none'
 real(dp)::m_star=1.d0,n_star=0.1d0,eps_star=0.01d0
 integer,parameter::PTYPE_STAR=2
 logical::qh_enabled,qh_publish,qh_evolve,qh_regrid,qh_sink_sources,qh_stellar_sources
 logical::qh_checked=.false.,qh_empty_pic=.false.,initialized=.true.
 logical::qh_fresh_sink=.false.,rar_adaptive_birth=.false.,sink_refine=.false.
 integer::ivar_refine=0,rar_birth_level=0
 real(dp)::m_refine(4)=4.d0
 logical::cosmo=.true.,hydro=.true.,pic=.true.,poisson=.true.,static=.false.
 logical::star=.false.,sink=.false.,tracer=.false.,sidm=.false.,use_fdm=.false.
 logical::use_bimond=.false.,use_neutrino=.false.,ic_refmap_fixed=.true.,ngridmax_auto=.false.
 integer::ncpu=1,nrestart=0,npart=0,ndm=0,np=0,live_count=0
 integer::idp(4)=1,ptypep(4)=2
 integer,allocatable::slots(:),identities(:),species(:)
 integer::headp(4)=0,numbp(4)=0,tailp(4)=0
 type level
    integer::ngrid=1,igrid(1)=[1]
 end type
 type(level)::active(4)
 real(dp)::omega_b=0.0493017d0,f_w=0d0,mp(4)=1.d0,xp(4,3)=0.d0,vp(4,3)=0.d0
 real(dp),allocatable::masses(:)
 real(sp)::b,m
 character(32)::filetype='grafic',source_role='baryon',mode
 call get_command_argument(1,mode)
 stellar_fate_policy='user_selected_model_v1'
 high_mass_history_file='history.nml'
 enable_snia=.true.;enable_agb=.true.;enable_wind=.true.;enable_snii=.true.
 population_model_id=population_effective_ssp;configured_binary_fraction=0.d0
 if(index(mode,'ssp')==1)star=.true.
 select case(mode)
 case('ssp_legacy');stellar_feedback_mode='legacy'
 case('ssp_decay');configured_radioactive_model='decay'
 case('ssp_metal');metal=.false.
 case('ssp_sink');sink=.true.
 case('ssp_dust');dust_mass_enabled=.true.
 case('ssp_rt');radiation_transport='sn'
 case('ssp_cold');cooling=.false.
 case('ssp_wind');f_w=1.d0
 case('ssp_mass');m_star=0.d0
 case('ssp_files');sf_birth_properties=.true.
 end select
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
 case('free');ptypep(4)=1;headp(4)=2
 end select
 call qumond_check_pic_header(b,m)
 if(qh_stellar_pic)then
    np=1;npart=1;live_count=1
 endif
 allocate(slots(np),identities(np),species(np),masses(np))
 slots=1;identities=1;species=2;masses=1.d0
 if(qh_stellar_pic)then
    if(mode=='ssp_dm')ndm=1
    if(mode=='ssp_species')then
       species=1;ptypep=1
    endif
 endif
 call validate_roster()
 if(qh_stellar_pic)then
    call check_stellar_age(-0.8d0,-0.9d0,-0.8d0-(-0.9d0))
    if(mode=='ssp_old')call check_stellar_age(-0.8d0,-0.9d0,0.d0)
    if(mode=='ssp_wrong')call check_stellar_age(-0.8d0,-0.9d0,5.d0)
    if(mode=='ssp_future')call check_stellar_age(-0.8d0,-0.7d0,0.d0)
    if(mode=='ssp_nan')call check_stellar_age(-0.8d0,-0.9d0,ieee_value(0.d0,ieee_quiet_nan))
 endif
 print *,qh_empty_pic.or.qh_stellar_pic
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
        subprocess.run(['gfortran', '-cpp', '-fcheck=all', '-ffree-line-length-none',
                        '-DPHASE0_STELLAR_ENRICHMENT', str(PATCH/'dust_mass_physics.f90'),
                        str(PATCH/'stellar_enrichment_config.f90'), '-x', 'f95', '-',
                        '-o', str(cls.exe)], input=program, text=True, check=True, cwd=tmp.name)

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

    def test_cosmological_stellar_mode(self):
        env = dict(RAR_QUMOND_EMPTY_PIC=None, RAR_QUMOND_STELLAR_PIC='1',
                   RAR_QUMOND_STELLAR_SOURCES='1')
        self.check('ssp', 'T', **env)
        self.check('ssp', None, **env, RAR_QUMOND_FRESH_SINK='1')
        self.check('ssp_sink', 'T', **env, RAR_QUMOND_FRESH_SINK='1', RAR_QUMOND_SINK_SOURCES='1')
        self.check('ssp_sink', None, **env, RAR_QUMOND_FRESH_SINK='1')
        self.check('ssp_sink', None, **env, RAR_QUMOND_FRESH_SINK='11', RAR_QUMOND_SINK_SOURCES='1')
        self.check('ssp', None, **dict(env, RAR_QUMOND_EMPTY_PIC='1'))
        self.check('ssp', None, **dict(env, RAR_QUMOND_STELLAR_SOURCES='0'))
        for bad in ('legacy','decay','metal','sink','dust','rt','cold','wind','mass','files',
                    'dm','species','old','wrong','future','nan'):
            self.check('ssp_'+bad, None, **env)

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
            # The wrapping matches Intel output from Grammar run 1279399.
            for i,t in enumerate((-50.465186692076426,-50.44518669207643,-50.42518669207643)):
                step = max(0,i-1)
                rows.append(f' RAR_NATIVE_PARTICLE_SOURCE_V1  {step} {t:.14E} 0\n'
                            '  0  0.000000000000000E+000  0.000000000000000E+000\n'
                            '  0.000000000000000E+000')
                (path / f'particles_epoch_{i:05}.tsv').write_text(
                    f'# cloud_width 0.125 baryon\n# epoch {step} {t:.16E}\n# slot id species mass\n')
                if i:
                    rows.append(f' RAR_NATIVE_PARTICLE_END_V1  {step} {t:.14E} 0\n  0.000000000000000E+000')
                    (path / f'particle_step_{step:05}.tsv').write_text('# slot id species mass\n')
            valid = '\n'.join(rows)
            log.write_text(valid)
            self.assertEqual(len(check_empty_exports(path, 2)),3)
            for broken in ('\n'.join(rows[:-1]), valid.rsplit('\n',1)[0],
                           valid.replace('  0  0.000','  1  0.000',1),
                           valid.replace('  0  0.000','  0  NaN',1),
                           valid.replace('  0  0.000','  0  1.000',1),
                           valid.replace('END_V1  1','END_V1  0'),
                           valid.replace('E+000\n  0.000000000000000E+000\n RAR_', 'E+000\n RAR_',1)):
                log.write_text(broken)
                with self.assertRaises(ValueError):
                    check_empty_exports(path, 2)
            log.write_text(valid)
            (path / 'particle_step_00001.tsv').write_text('# slot id species mass\n1 1\n')
            with self.assertRaises(ValueError):
                check_empty_exports(path, 2)
