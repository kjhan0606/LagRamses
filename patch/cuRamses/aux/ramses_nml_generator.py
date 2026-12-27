#!/usr/bin/env python3
"""
RAMSES Namelist Generator
=========================
Interactive and CLI tool for generating RAMSES namelist (.nml) files.
Supports presets, parameter editing, validation, import/export.

Usage:
  python3 ramses_nml_generator.py                                    # Interactive
  python3 ramses_nml_generator.py --preset hr5_production -o out.nml # Non-interactive
  python3 ramses_nml_generator.py --import old.nml -o new.nml        # Import+edit
  python3 ramses_nml_generator.py --list-presets                     # Show presets

Requires: Python 3.6+ (no external dependencies)
"""
from __future__ import print_function
import argparse
import copy
import math
import os
import re
import sys
from collections import OrderedDict

# ============================================================================
# Parameter Definition
# ============================================================================
class ParamDef:
    """Definition of a single RAMSES namelist parameter."""
    __slots__ = ('name', 'ftype', 'default', 'group', 'section', 'desc',
                 'visible_when', 'choices', 'validate')
    def __init__(self, name, ftype, default, group, section, desc,
                 visible_when='', choices=None, validate=''):
        self.name = name
        self.ftype = ftype          # 'int','real','bool','str','int_arr','real_arr','str_arr'
        self.default = default
        self.group = group          # Fortran namelist group
        self.section = section      # UI section for interactive display
        self.desc = desc
        self.visible_when = visible_when
        self.choices = choices
        self.validate = validate

# --- Section names ---
S_SIMTYPE  = '1. Simulation Type'
S_COSMO    = '2. Cosmology'
S_AMR      = '3. AMR Grid'
S_IC       = '4. Initial Conditions'
S_OUTPUT   = '5. Output'
S_TIME     = '6. Time Stepping'
S_DOMAIN   = '7. Domain Decomposition'
S_HYDRO    = '8. Hydro Solver'
S_REFINE   = '9. Refinement'
S_FPR      = '10. FPR / Holdback'
S_COOL     = '11. Cooling & Star Formation'
S_FEED     = '12. Feedback (SN/AGN)'
S_GPU      = '13. GPU & FFTW'
S_MODGRAV  = '14. Modified Gravity'
S_DE       = '15. Dark Energy'
S_NU       = '16. Neutrino'
S_SIDM     = '17. SIDM'
S_SGS      = '18. SGS Turbulence'
S_POISSON  = '19. Poisson Solver'
S_LIGHTCONE = '20. Lightcone'

# --- Full parameter database ---
PARAMS = [
    # ====== RUN_PARAMS ======
    ParamDef('cosmo',   'bool', False, 'RUN_PARAMS', S_SIMTYPE, 'Cosmological simulation'),
    ParamDef('pic',     'bool', False, 'RUN_PARAMS', S_SIMTYPE, 'Particle-in-cell (N-body)'),
    ParamDef('poisson', 'bool', False, 'RUN_PARAMS', S_SIMTYPE, 'Self-gravity (Poisson solver)'),
    ParamDef('hydro',   'bool', False, 'RUN_PARAMS', S_SIMTYPE, 'Hydrodynamics'),
    ParamDef('sink',    'bool', False, 'RUN_PARAMS', S_SIMTYPE, 'Sink particles (BH/stars)'),
    ParamDef('create_sinks', 'bool', True, 'SINK_PARAMS', S_SIMTYPE,
             'Form new sinks (requires hydro and self-gravity; false keeps existing sinks)',
             visible_when='sink==True'),
    ParamDef('radiation_transport','str','none','RUN_PARAMS',S_SIMTYPE,
             'Single local transport selector; UV background, non-equilibrium chemistry and dust remain separate physics controls',
             choices=['none','snrt_sn','snrt_mn','ramses_rt','aton']),
    ParamDef('lightcone','bool',False, 'RUN_PARAMS', S_SIMTYPE, 'Lightcone output'),
    ParamDef('clumpfind','bool',False, 'RUN_PARAMS', S_SIMTYPE, 'Clump finder'),
    ParamDef('verbose', 'bool', False, 'RUN_PARAMS', S_SIMTYPE, 'Verbose output'),
    ParamDef('debug',   'bool', False, 'RUN_PARAMS', S_SIMTYPE, 'Debug mode'),
    ParamDef('static',  'bool', False, 'RUN_PARAMS', S_SIMTYPE, 'Static grid (no refinement)'),

    # Time stepping
    ParamDef('nrestart',   'int',  0,      'RUN_PARAMS', S_TIME, 'Restart from output number (0=fresh)'),
    ParamDef('ncontrol',   'int',  1,      'RUN_PARAMS', S_TIME, 'Steps between control output'),
    ParamDef('nstepmax',   'int',  1000000,'RUN_PARAMS', S_TIME, 'Maximum number of coarse steps'),
    ParamDef('nsubcycle',  'int_arr','1,1,2','RUN_PARAMS',S_TIME, 'Subcycling per level (csv)'),

    # Domain decomposition
    ParamDef('nremap',     'int',  5,      'RUN_PARAMS', S_DOMAIN, 'Remap interval (0 for automatic)'),
    ParamDef('ordering',   'str',  'hilbert','RUN_PARAMS',S_DOMAIN,'Domain ordering',
             choices=['hilbert','morton','ksection']),
    ParamDef('memory_balance','bool',True,'RUN_PARAMS', S_DOMAIN, 'Memory-based load balancing'),
    ParamDef('time_balance_alpha','real',0.0,'RUN_PARAMS', S_DOMAIN, 'Measured work fraction (0 to 1)',
             visible_when='memory_balance==False'),
    ParamDef('lb_timing_interval','int',4,'RUN_PARAMS', S_DOMAIN, 'Coarse steps between work samples',
             visible_when='memory_balance==False'),
    ParamDef('lb_timing_ema_alpha','real',0.25,'RUN_PARAMS', S_DOMAIN, 'Weight of newest timing sample',
             visible_when='memory_balance==False'),
    ParamDef('remap_thresh','real',0.05,'RUN_PARAMS', S_DOMAIN, 'Automatic remap threshold when nremap=0'),
    ParamDef('ksec_level_balance_alpha','real',0.0,'RUN_PARAMS', S_DOMAIN, 'K-section level imbalance weight'),
    ParamDef('mem_weight_grid','int',270,  'RUN_PARAMS', S_DOMAIN, 'Memory weight per grid cell (bytes)',
             visible_when='memory_balance==True'),
    ParamDef('mem_weight_part','int',12,   'RUN_PARAMS', S_DOMAIN, 'Memory weight per particle (bytes)',
             visible_when='memory_balance==True'),
    ParamDef('mem_weight_sink','int',500,  'RUN_PARAMS', S_DOMAIN, 'Memory weight per sink (bytes)',
             visible_when='memory_balance==True'),
    ParamDef('exchange_method','str','auto','RUN_PARAMS', S_DOMAIN,'MPI exchange method',
             choices=['auto','alltoall','ksection','p2p']),
    ParamDef('overload',   'real', 1.0,    'RUN_PARAMS', S_DOMAIN, 'Load imbalance tolerance factor'),
    ParamDef('cost_weighting','bool',True,'RUN_PARAMS', S_DOMAIN, 'AMR subcycle weighting'),
    ParamDef('bisec_tol',  'real', 0.05,   'RUN_PARAMS', S_DOMAIN, 'Bisection tolerance'),

    # GPU & FFTW
    ParamDef('gpu_hydro',  'bool', False,  'RUN_PARAMS', S_GPU, 'GPU-accelerated hydro'),
    ParamDef('gpu_poisson','bool', False,  'RUN_PARAMS', S_GPU, 'GPU-accelerated Poisson MG'),
    ParamDef('mg_dynamic_hybrid','bool',False,'RUN_PARAMS',S_GPU,
             'Experimental dynamic CPU/GPU dispatch inside each MG red/black color; requires gpu_poisson',
             visible_when='gpu_poisson==True'),
    ParamDef('gpu_fft',    'bool', False,  'RUN_PARAMS', S_GPU, 'GPU FFT for direct Poisson'),
    ParamDef('gpu_sink',   'bool', False,  'RUN_PARAMS', S_GPU, 'GPU sink particle'),
    ParamDef('gpu_auto_tune','bool',True,  'RUN_PARAMS', S_GPU, 'Auto-tune CPU vs GPU (disable for benchmarks)'),
    ParamDef('use_fftw',   'bool', True,   'RUN_PARAMS', S_GPU, 'FFTW3 CPU direct Poisson solver'),

    # SNRT representation detail; it is not a second transport selector.
    ParamDef('snrt_moment_order','int',3,'RUN_PARAMS',S_HYDRO,
             'Tensor M_N order 1/2/3/4/5 stores 4/9/16/25/36 moments per spectral group',
             visible_when="radiation_transport=='snrt_mn'",choices=[1,2,3,4,5]),
    ParamDef('jobcontrolfile','str','',    'RUN_PARAMS', S_TIME, 'Job control file path'),
    ParamDef('dump_pk',    'bool', False,  'RUN_PARAMS', S_OUTPUT, 'Dump power spectrum'),
    ParamDef('sinkprops',  'bool', False,  'RUN_PARAMS', S_SIMTYPE, 'Output sink properties'),

    # Physics toggles in RUN_PARAMS
    ParamDef('use_neutrino','bool',False,  'RUN_PARAMS', S_NU,  'Massive neutrino linear response'),
    ParamDef('sidm',       'bool', False,  'RUN_PARAMS', S_SIDM,'Self-interacting dark matter'),
    ParamDef('de_perturb', 'bool', False,  'RUN_PARAMS', S_DE,  'Dark energy perturbations'),
    ParamDef('use_mond',   'bool', False,  'RUN_PARAMS', S_MODGRAV,'MOND (QUMOND/AQUAL)'),
    ParamDef('use_fR',     'bool', False,  'RUN_PARAMS', S_MODGRAV,'f(R) Hu-Sawicki gravity'),
    ParamDef('use_nDGP',   'bool', False,  'RUN_PARAMS', S_MODGRAV,'nDGP braneworld gravity'),
    ParamDef('use_symmetron','bool',False, 'RUN_PARAMS', S_MODGRAV,'Symmetron scalar field'),
    ParamDef('use_dilaton','bool', False,  'RUN_PARAMS', S_MODGRAV,'Dilaton scalar field'),
    ParamDef('use_galileon','bool',False,  'RUN_PARAMS', S_MODGRAV,'Galileon scalar field'),
    ParamDef('use_coupled_de','bool',False,'RUN_PARAMS', S_DE,  'Coupled dark energy'),
    ParamDef('use_ede',    'bool', False,  'RUN_PARAMS', S_DE,  'Early dark energy'),
    ParamDef('use_sgs',    'bool', False,  'RUN_PARAMS', S_SGS, 'SGS turbulence model'),

    # ====== COSMO_PARAMS ======
    ParamDef('omega_b',  'real', 0.045,  'COSMO_PARAMS', S_COSMO, 'Baryon density parameter'),
    ParamDef('omega_m',  'real', 0.3,    'COSMO_PARAMS', S_COSMO, 'Matter density parameter'),
    ParamDef('omega_l',  'real', 0.7,    'COSMO_PARAMS', S_COSMO, 'Dark energy density parameter'),
    ParamDef('h0',       'real', 0.7,    'COSMO_PARAMS', S_COSMO, 'Hubble parameter (H0/100)'),

    # ====== OUTPUT_PARAMS ======
    ParamDef('noutput',   'int',  1,     'OUTPUT_PARAMS', S_OUTPUT, 'Number of output snapshots'),
    ParamDef('foutput',   'int',  10000, 'OUTPUT_PARAMS', S_OUTPUT, 'Steps between forced outputs'),
    ParamDef('fbackup',   'int',  10000, 'OUTPUT_PARAMS', S_OUTPUT, 'Steps between backup outputs'),
    ParamDef('aout',      'real_arr','',  'OUTPUT_PARAMS', S_OUTPUT, 'Output scale factors (csv)',
             visible_when='cosmo==True'),
    ParamDef('tout',      'real_arr','',  'OUTPUT_PARAMS', S_OUTPUT, 'Output times (csv)',
             visible_when='cosmo==False'),
    ParamDef('outformat', 'str',  '',     'OUTPUT_PARAMS', S_OUTPUT, 'Output format',
             choices=['original','hdf5']),
    ParamDef('informat', 'str', '', 'OUTPUT_PARAMS', S_OUTPUT,
             'Restart format (live SNRT AGN requires hdf5 and an HDF5 build)',
             choices=['original','hdf5']),
    ParamDef('output_mode','str', '',     'OUTPUT_PARAMS', S_OUTPUT, 'Output mode'),
    ParamDef('walltime_hrs','real',0.0,   'OUTPUT_PARAMS', S_OUTPUT, 'Walltime limit (hours, 0=off)'),
    ParamDef('minutes_dump','real',0.0,   'OUTPUT_PARAMS', S_OUTPUT, 'Minutes before walltime to dump'),

    # ====== INIT_PARAMS ======
    ParamDef('filetype',  'str',  'grafic','INIT_PARAMS', S_IC, 'IC file type',
             choices=['grafic','ascii','gadget','one','two']),
    ParamDef('initfile(1)','str', '',      'INIT_PARAMS', S_IC, 'IC directory path'),
    ParamDef('multiple',  'bool', False,   'INIT_PARAMS', S_IC, 'Multiple IC files'),
    ParamDef('aexp_ini',  'real', 0.0,     'INIT_PARAMS', S_IC, 'Initial expansion factor',
             visible_when='cosmo==True'),

    # ====== AMR_PARAMS ======
    ParamDef('levelmin',  'int',  7,       'AMR_PARAMS', S_AMR, 'Minimum refinement level'),
    ParamDef('levelmax',  'int',  7,       'AMR_PARAMS', S_AMR, 'Maximum refinement level'),
    ParamDef('nexpand',   'int',  1,       'AMR_PARAMS', S_AMR, 'Buffer cells for refinement'),
    ParamDef('ngridtot',  'int',  0,       'AMR_PARAMS', S_AMR, 'Total grid allocation (0=auto)'),
    ParamDef('nparttot',  'int',  0,       'AMR_PARAMS', S_AMR, 'Total particle allocation (0=auto)'),
    ParamDef('ngridmax',  'int',  0,       'AMR_PARAMS', S_AMR, 'Max grids per CPU (0=auto)'),
    ParamDef('npartmax',  'int',  0,       'AMR_PARAMS', S_AMR, 'Max particles per CPU (0=auto)'),
    ParamDef('boxlen',    'real', 1.0,     'AMR_PARAMS', S_AMR, 'Box length (code units)'),
    ParamDef('nsinkmax',  'int',  2000,    'AMR_PARAMS', S_AMR, 'Max number of sink particles',
             visible_when='sink==True'),

    # ====== LIGHTCONE_PARAMS ======
    ParamDef('zmax_cone', 'real', 0.0,     'LIGHTCONE_PARAMS', S_LIGHTCONE, 'Max redshift for lightcone',
             visible_when='lightcone==True'),

    # ====== REFINE_PARAMS ======
    ParamDef('m_refine',  'real_arr','',   'REFINE_PARAMS', S_REFINE, 'Mass refinement threshold per level'),
    ParamDef('ivar_refine','int', -1,      'REFINE_PARAMS', S_REFINE, 'Variable for refinement (0=mass)'),
    ParamDef('interpol_var','int', 0,      'REFINE_PARAMS', S_REFINE, 'AMR interpolation (0=conserved total energy,1=internal energy,2=internal energy/velocity)'),
    ParamDef('interpol_type','int',1,      'REFINE_PARAMS', S_REFINE, 'Interpolation type (0=minmod,1=linear)'),
    ParamDef('jeans_refine','real_arr','',  'REFINE_PARAMS', S_REFINE, 'Jeans refinement criteria per level'),
    ParamDef('mass_sph',  'real', 0.0,     'REFINE_PARAMS', S_REFINE, 'SPH kernel mass for refinement'),
    ParamDef('err_grad_d','real', -1.0,    'REFINE_PARAMS', S_REFINE, 'Density gradient error threshold'),
    ParamDef('err_grad_p','real', -1.0,    'REFINE_PARAMS', S_REFINE, 'Pressure gradient error threshold'),
    ParamDef('err_grad_u','real', -1.0,    'REFINE_PARAMS', S_REFINE, 'Velocity gradient error threshold'),
    ParamDef('sink_refine','bool', False,  'REFINE_PARAMS', S_REFINE, 'Refine around sink particles',
             visible_when='sink==True'),
    ParamDef('var_cut_refine','real',-1.0, 'REFINE_PARAMS', S_REFINE, 'Variable cut for refinement'),

    # FPR / Holdback
    ParamDef('q_refine_holdback','bool',False,'REFINE_PARAMS',S_FPR, 'Graduated levelmax (holdback)'),
    ParamDef('dr_proper', 'real', 0.0,     'REFINE_PARAMS', S_FPR, 'Proper resolution target [kpc]'),
    ParamDef('jeans_ncells','int', 0,       'PHYSICS_PARAMS',S_FPR, 'Jeans floor: N cells per Jeans length',
             visible_when='dr_proper>0'),
    ParamDef('d_jeans_thre','real',0.0,    'REFINE_PARAMS', S_REFINE, 'Jeans AMR minimum hydrogen density [cm^-3]'),
    ParamDef('jeans_refine_overdensity','real',0.0,'REFINE_PARAMS',S_REFINE,
             'Jeans AMR minimum density relative to the cosmic mean baryon density (0=off)',
             visible_when='cosmo==True', validate='x>=0'),

    # ====== HYDRO_PARAMS ======
    ParamDef('mhd_enabled','bool',False,'HYDRO_PARAMS',S_HYDRO,
             'Ideal gas MHD: requires SOLVER=mhd build; CT+HLLD',visible_when='hydro==True'),
    ParamDef('mhd_omp','bool',False,'HYDRO_PARAMS',S_HYDRO,
             'Parallel MHD grid batches; shared CT/reflux updates serialized',visible_when='mhd_enabled==True'),
    ParamDef('mhd_gpu_faces','bool',False,'HYDRO_PARAMS',S_HYDRO,
             'HLLD face batches: free CUDA stream or CPU fallback; USE_CUDA=1, NENER=0',visible_when='mhd_enabled==True'),
    ParamDef('mhd_seed','real_arr','0,0,0','HYDRO_PARAMS',S_HYDRO,
             'Uniform Bx,By,Bz in code units (magnetic energy=B^2/2), not gauss',visible_when='mhd_enabled==True'),
    ParamDef('riemann2d','str','hlld','HYDRO_PARAMS',S_HYDRO,
             'CT edge EMF solver',visible_when='mhd_enabled==True',choices=['hlld']),
    ParamDef('mhd_initial_condition','str','uniform','HYDRO_PARAMS',S_HYDRO,
             'Uniform seed or gas-only analytic verification IC',visible_when='mhd_enabled==True',
             choices=['uniform','alfven_x','brio_wu_x']),
    ParamDef('slope_mag_type','int',1,'HYDRO_PARAMS',S_HYDRO,
             'Magnetic slope limiter',visible_when='mhd_enabled==True',choices=[1,2]),
    ParamDef('interpol_mag_type','int',1,'HYDRO_PARAMS',S_HYDRO,
             'Divergence-preserving magnetic AMR interpolation',visible_when='mhd_enabled==True',choices=[0,1,2]),
    ParamDef('gamma',     'real', 1.4,     'HYDRO_PARAMS', S_HYDRO, 'Adiabatic index',
             visible_when='hydro==True'),
    ParamDef('courant_factor','real',0.8,  'HYDRO_PARAMS', S_HYDRO, 'Courant number (CFL)',
             visible_when='hydro==True', validate='0<x<=1'),
    ParamDef('scheme',    'str',  'muscl', 'HYDRO_PARAMS', S_HYDRO, 'Hydro scheme',
             visible_when='hydro==True', choices=['muscl','plmde','induction']),
    ParamDef('slope_type','int',  1,       'HYDRO_PARAMS', S_HYDRO, 'Slope limiter (1=minmod,2=MC,3=superbee)',
             visible_when='hydro==True'),
    ParamDef('riemann',   'str',  'hllc',  'HYDRO_PARAMS', S_HYDRO, 'Riemann solver',
             visible_when='hydro==True', choices=['exact','hll','hllc','hlld','roe','llf','acoustic']),
    ParamDef('smallr',    'real', 1e-10,   'HYDRO_PARAMS', S_HYDRO, 'Minimum density',
             visible_when='hydro==True'),
    ParamDef('smallc',    'real', 1e-10,   'HYDRO_PARAMS', S_HYDRO, 'Minimum sound speed',
             visible_when='hydro==True'),
    ParamDef('difmag',    'real', 0.0,     'HYDRO_PARAMS', S_HYDRO, 'Magnetic diffusivity',
             visible_when='hydro==True'),
    ParamDef('hydro_entropy_limit','bool',False,'HYDRO_PARAMS', S_HYDRO,
             'Conservative face and AMR entropy limiter for periodic 3-D CPU MUSCL gas'),
    ParamDef('pressure_fix','bool',False,  'HYDRO_PARAMS', S_HYDRO, 'Pressure fix for low-p regions',
             visible_when='hydro==True'),
    ParamDef('beta_fix',  'real', 0.0,     'HYDRO_PARAMS', S_HYDRO, 'Beta for pressure fix',
             visible_when='hydro==True'),
    ParamDef('niter_riemann','int',10,     'HYDRO_PARAMS', S_HYDRO, 'Iterations for exact Riemann',
             visible_when='hydro==True'),

    # ====== POISSON_PARAMS ======
    ParamDef('epsilon',   'real', 1e-4,    'POISSON_PARAMS', S_POISSON, 'Poisson solver tolerance',
             visible_when='poisson==True'),
    ParamDef('gravity_type','int',0,       'POISSON_PARAMS', S_POISSON, 'Gravity type (0=self, 1-3=external, -2=disc, -3=disc+halo, -5=profiles)',
             visible_when='poisson==True'),
    ParamDef('gravity_params','real_arr','', 'POISSON_PARAMS', S_POISSON,
             'Gravity parameters in code units (up to ten values, see README)',
             visible_when='poisson==True'),
    ParamDef('cg_levelmin','int', 0,       'POISSON_PARAMS', S_POISSON, 'CG solver min level',
             visible_when='poisson==True'),

    # ====== PHYSICS_PARAMS ======
    # Cooling & SF
    ParamDef('cooling',   'bool', False,   'PHYSICS_PARAMS', S_COOL, 'Radiative cooling'),
    ParamDef('haardt_madau','bool',False,   'PHYSICS_PARAMS', S_COOL,
             'Haardt-Madau metagalactic UV background; independent of local radiation_transport'),
    ParamDef('neq_chem','bool',False,'PHYSICS_PARAMS',S_COOL,
             'RAMSES non-equilibrium chemistry/cooling; independent of local radiation_transport'),
    ParamDef('metal',     'bool', False,   'PHYSICS_PARAMS', S_COOL, 'Metal cooling'),
    ParamDef('isothermal','bool', False,   'PHYSICS_PARAMS', S_COOL, 'Isothermal EOS'),
    ParamDef('cooling_method','str','original','PHYSICS_PARAMS',S_COOL,'Cooling method',
             choices=['original','exact','grackle_neq']),
    ParamDef('grackle_neq_data_file','str','','PHYSICS_PARAMS',S_COOL,
             'Modern Grackle HDF5 cooling/UV table (not the exact binary table)',
             visible_when="cooling_method=='grackle_neq'"),
    ParamDef('grackle_neq_h2_shielding','int',0,'PHYSICS_PARAMS',S_COOL,
             'H2 shielding: 0 off, 2 cell width, 3 local Jeans length',
             choices=[0,2,3],visible_when="cooling_method=='grackle_neq'"),
    ParamDef('grackle_neq_initial_hii','real',2e-4,'PHYSICS_PARAMS',S_COOL,
             'Initial ionized fraction of H nuclei',visible_when="cooling_method=='grackle_neq'"),
    ParamDef('grackle_neq_initial_h2','real',2e-6,'PHYSICS_PARAMS',S_COOL,
             'Initial fraction of H nuclei in H2',visible_when="cooling_method=='grackle_neq'"),
    ParamDef('grackle_table','str','',     'PHYSICS_PARAMS', S_COOL, 'Grackle/Eunha cooling table file',
             visible_when="cooling_method=='exact'"),
    ParamDef('z_reion',   'real', 8.5,     'PHYSICS_PARAMS', S_COOL, 'Reionization redshift',
             visible_when='cooling==True'),
    ParamDef('z_ave',     'real', 0.0,     'PHYSICS_PARAMS', S_COOL, 'Average metallicity'),
    ParamDef('J21',       'real', 0.0,     'PHYSICS_PARAMS', S_COOL,
             'LW background intensity; independent of local radiation_transport'),
    ParamDef('a_spec',    'real', 1.0,     'PHYSICS_PARAMS', S_COOL, 'UV spectral index'),
    ParamDef('self_shielding','bool',False,'PHYSICS_PARAMS', S_COOL, 'Self-shielding from UV'),
    ParamDef('T2max',     'real', 0.0,     'PHYSICS_PARAMS', S_COOL, 'Max temperature for cooling'),

    # Star formation
    ParamDef('eps_star',  'real', 0.0,     'PHYSICS_PARAMS', S_COOL, 'Star formation efficiency'),
    ParamDef('n_star',    'real', 0.1,     'PHYSICS_PARAMS', S_COOL, 'SF density threshold [H/cc]'),
    ParamDef('m_star',    'real', 0.0,     'PHYSICS_PARAMS', S_COOL, 'Star particle mass (code units, 0=auto)'),
    ParamDef('t_star',    'real', 0.0,     'PHYSICS_PARAMS', S_COOL, 'SF timescale [Gyr]'),
    ParamDef('T2_star',   'real', 0.0,     'PHYSICS_PARAMS', S_COOL, 'Polytropic floor temperature [K]'),
    ParamDef('g_star',    'real', 1.0,     'PHYSICS_PARAMS', S_COOL, 'Polytropic index for SF EOS'),
    ParamDef('del_star',  'real', 200.0,   'PHYSICS_PARAMS', S_COOL, 'SF overdensity threshold'),
    ParamDef('T2thres_SF','real', 0.0,     'PHYSICS_PARAMS', S_COOL, 'Temperature threshold for SF'),
    ParamDef('sf_virial', 'bool', False,   'PHYSICS_PARAMS', S_COOL, 'Virial SF criterion'),
    ParamDef('sf_model',  'int',  0,       'PHYSICS_PARAMS', S_COOL, 'SF model selection'),
    ParamDef('star_maker','str',  'density', 'PHYSICS_PARAMS', S_COOL, 'Star maker label'),
    ParamDef('star_imf',  'str',  '',      'PHYSICS_PARAMS', S_COOL, 'IMF type'),

    # Feedback (SN)
    ParamDef('dust_mass_enabled','bool',False,'PHYSICS_PARAMS',S_FEED,
             'Dust mass/thermal evolution switch; independent of local transport except explicitly radiative dust submodels'),
    ParamDef('dust_relative_motion','bool',False,'PHYSICS_PARAMS',S_FEED,
             'Experimental first-order gas/grain dynamics; CHIMES+D03 CPU/OpenMP comparison, bounded Fe+PAH integration/restart verified'),
    ParamDef('dust_drag_collision_cross_section_cm2','real',0.0,'PHYSICS_PARAMS',S_FEED,
             'Explicit positive neutral hard-sphere gas cross section [cm2] for mean-free-path validity; no universal value/default',
             visible_when='dust_relative_motion==True'),
    ParamDef('dust_mass_model','str','bulk_v1','PHYSICS_PARAMS',S_FEED,
             'Dust mass closure; composition model uses C/MgFeSiO4 with fixed mixed optics',
             choices=['bulk_v1','carbon_olivine_v1','carbon_olivine_2size_v1']),
    ParamDef('dust_material_model','str','fixed_mix','PHYSICS_PARAMS',S_FEED,
             'Fixed material or local DL01 composition U(T) plus size-based gas collision area; common grain T, fixed optics',
             choices=['fixed_mix','dl01_composition_v1']),
    ParamDef('dust_optics_model','str','fixed_mix','PHYSICS_PARAMS',S_FEED,
             'D03 local four-bin absorption/emission and Qsca*(1-g) transport; requires DL01, radii 1e-6/1e-5, density 2.2/3.8',
             choices=['fixed_mix','d03_transport_v1']),
    ParamDef('dust_sublimation','str','none','PHYSICS_PARAMS',S_FEED,
             'Vacuum sublimation with phase energy; graphite-only or graphite+crystalline olivine comparison; DL01 two-size required',
             choices=['none','gd89_graphite_bulk_v1','gd89_xu25_olivine_v1','gd89_xu25_olivine_rt_v1']),
    ParamDef('dust_iron_model','str','none','PHYSICS_PARAMS',S_FEED,
             'Cold electric/eddy Fe: legacy <=4 eV, full thermal-retention limit <=10000 eV, or CHIMES trace-charge UV cycles <=13.6 eV; not full Fe physics',
             choices=['none','fe_electric_compare_v1','fe_thermal_limit_v1','fe_uv_cycle_v1']),
    ParamDef('dust_fe_condensation','real',0.0,'PHYSICS_PARAMS',S_FEED,
             'Uncalibrated fraction [0,1] of non-Ia ejecta Fe remaining after olivine; all-large metallic Fe injection'),
    ParamDef('dust_fe_kinetics','bool',False,'PHYSICS_PARAMS',S_FEED,
             'Opt-in Fe seed accretion + Choban26/Nozawa06 thermal sputtering; no unresolved SN shocks or nonthermal erosion',
             visible_when="dust_iron_model!='none'"),
    ParamDef('dust_fe_sticking','real',0.0,'PHYSICS_PARAMS',S_FEED,
             'Fe geometric sticking [0,1]; kinetics and dust_growth required. No nucleation/charge/adsorption heat',
             visible_when='dust_fe_kinetics==True'),
    ParamDef('dust_pah_model','str','none','PHYSICS_PARAMS',S_FEED,
             'C24H12 absolute-IR comparisons; optional H/charge/H2 chemistry or named mono hard-photon atomization limit, not broadband survival',
             choices=['none','pah_neutral_absolute_v1','pah_charge_fixed_h_v1','pah_hydrogen_m13_dl01_v1','pah_h2_rehydrogenation_v1','pah_h2_catalytic_v1','pah_atomization_limit_v1']),
    ParamDef('dust_pah_condensation','real',0.0,'PHYSICS_PARAMS',S_FEED,
             'Uncalibrated fraction [0,1] of non-Ia carbon after graphite; hydrogen taken from the same ejecta'),
    ParamDef('dust_size_radius_cm','real_arr','5e-7,1e-5','PHYSICS_PARAMS',S_FEED,
             'Two-size reference radii, small/large [cm]'),
    ParamDef('dust_size_density','real_arr','2.2,3.3','PHYSICS_PARAMS',S_FEED,
             'Carbon/silicate solid density [g/cm3], two-size model'),
    ParamDef('dust_small_injection_fraction','real_arr','0.,0.','PHYSICS_PARAMS',S_FEED,
             'Small fraction of injected carbon/silicate dust; default all large'),
    ParamDef('dust_coagulation','bool',True,'PHYSICS_PARAMS',S_FEED,
             'Two-size coagulation, resolved nH>=1000 cm-3 and T<10000 K only'),
    ParamDef('dust_shattering','bool',True,'PHYSICS_PARAMS',S_FEED,
             'Two-size shattering at nH<1000 cm-3'),
    ParamDef('dust_sn_shocks','bool',False,'PHYSICS_PARAMS',S_FEED,
             'Two-size ambient SN destruction: coupled energy/1e51 erg comparison; fresh ejecta protected, not resolution-calibrated'),
    ParamDef('dust_cooling','str','none','PHYSICS_PARAMS',S_FEED,
             'none, depleted Z, WSS09 CIE, H/He NEQ plus CIE metals, or native CHIMES NEQ; spectral selection is SNRT_SPECTRAL_MODEL environment, not a namelist field',
             choices=['none','depleted_scalar','wss09_cie','snrt_hhe_cie_metals','chimes_neq_v1']),
    ParamDef('dust_growth','bool',True,'PHYSICS_PARAMS',S_FEED,'Enable cold gas metal accretion'),
    ParamDef('dust_sputtering','bool',True,'PHYSICS_PARAMS',S_FEED,'Enable thermal sputtering'),
    ParamDef('dust_condensation','real_arr','0.,0.2,0.15','PHYSICS_PARAMS',S_FEED,
             'Fractions of wind, AGB, SNII returned metals condensing into dust; SNIa excluded'),
    ParamDef('dust_grain_radius_cm','real',1e-5,'PHYSICS_PARAMS',S_FEED,'Fixed characteristic radius [cm]'),
    ParamDef('dust_grain_density','real',3.,'PHYSICS_PARAMS',S_FEED,'Bulk solid density [g/cm3]'),
    ParamDef('dust_sticking','real',.3,'PHYSICS_PARAMS',S_FEED,'Cold accretion sticking probability [0,1]'),
    ParamDef('dust_growth_max_temperature','real',300.,'PHYSICS_PARAMS',S_FEED,'Maximum gas T for accretion [K]'),
    ParamDef('dust_metal_atom_mass','real',24.,'PHYSICS_PARAMS',S_FEED,'Effective accreting metal atomic mass [mp]'),
    ParamDef('dust_injection_temperature','real',20.,'PHYSICS_PARAMS',S_FEED,'Dust temperature at stellar injection [K]'),
    ParamDef('cr_enabled', 'bool', False, 'PHYSICS_PARAMS', S_FEED,
             'Trapped CR fluid (compile NENER=1, CPU hydro, HDF5, no sinks)'),
    ParamDef('cr_transport', 'str', 'advective', 'PHYSICS_PARAMS', S_FEED,
             'CR transport closure; diffusion/streaming not included', choices=['advective']),
    ParamDef('cr_sn_fraction', 'real', 0.0, 'PHYSICS_PARAMS', S_FEED,
             'Fraction of SNII total injected energy assigned to CR [0,1]'),
    ParamDef('cr_snia_fraction', 'real', 0.0, 'PHYSICS_PARAMS', S_FEED,
             'Fraction of coupled SNIa thermal budget assigned to CR [0,1]'),
    ParamDef('cr_sf_support', 'bool', False, 'PHYSICS_PARAMS', S_FEED,
             'Trapped CR effective sound speed in virial SF models 1,2,4'),
    ParamDef('f_w',       'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'SN mass loading factor'),
    ParamDef('f_ek',      'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'SN kinetic energy fraction'),
    ParamDef('delayed_cooling','bool',False,'PHYSICS_PARAMS',S_FEED, 'Delayed cooling after SN'),
    ParamDef('delayed_cooling_model','str','first_event_fixed','PHYSICS_PARAMS',S_FEED,
             'Delayed-cooling timer semantics',visible_when='delayed_cooling==True',
             choices=['first_event_fixed','legacy_accumulating']),
    ParamDef('t_diss','real',20.0,'PHYSICS_PARAMS',S_FEED,
             'Delayed-cooling duration [Myr]',visible_when='delayed_cooling==True'),
    ParamDef('rbubble',   'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'SN bubble radius [cells]'),
    ParamDef('ndebris',   'int',  0,       'PHYSICS_PARAMS', S_FEED, 'Number of SN debris particles'),
    ParamDef('mass_gmc',  'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'GMC mass [Msun]'),
    ParamDef('kappa_IR',  'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'IR opacity [cm^2/g]'),
    ParamDef('eps_sn1',   'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'SNIa energy parameter'),
    ParamDef('eps_sn2',   'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'SNII energy parameter'),
    ParamDef('tol',       'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'Tolerance for feedback'),
    ParamDef('E_SNII',    'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'SNII energy [erg]'),
    ParamDef('M_SNII',    'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'SNII progenitor mass [Msun]'),
    ParamDef('SF_kick_kms','real',0.0,     'PHYSICS_PARAMS', S_FEED, 'SF natal kick [km/s]'),
    ParamDef('SN_dT2_min','real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'SN minimum temperature boost'),
    ParamDef('ir_feedback','bool',False,   'PHYSICS_PARAMS', S_FEED, 'IR radiation feedback'),

    # AGN/Sink feedback
    ParamDef('n_sink',    'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'Sink formation density [H/cc]'),
    ParamDef('agn',       'bool', False,   'PHYSICS_PARAMS', S_FEED, 'Legacy AGN physics mode switch'),
    ParamDef('sink_AGN',  'bool', False,   'PHYSICS_PARAMS', S_FEED, 'AGN feedback from sinks',
             visible_when='sink==True'),
    ParamDef('bondi',     'bool', False,   'PHYSICS_PARAMS', S_FEED, 'Bondi accretion',
             visible_when='sink==True'),
    ParamDef('drag',      'bool', False,   'PHYSICS_PARAMS', S_FEED, 'Dynamical friction on BH',
             visible_when='sink==True'),
    ParamDef('spin_bh',   'bool', False,   'PHYSICS_PARAMS', S_FEED, 'BH spin evolution',
             visible_when='sink==True'),
    ParamDef('mad_jet',   'bool', False,   'PHYSICS_PARAMS', S_FEED, 'MAD jet model',
             visible_when='sink==True'),
    ParamDef('rAGN',      'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'AGN feedback radius [cells]',
             visible_when='sink_AGN==True'),
    ParamDef('eAGN_K',    'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'AGN kinetic efficiency',
             visible_when='sink_AGN==True'),
    ParamDef('eAGN_T',    'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'AGN thermal efficiency',
             visible_when='sink_AGN==True'),
    ParamDef('TAGN',      'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'AGN temperature threshold [K]',
             visible_when='sink_AGN==True'),
    ParamDef('X_floor',   'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'Accretion rate floor',
             visible_when='sink_AGN==True'),
    ParamDef('r_gal',     'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'Galaxy radius [kpc]',
             visible_when='sink_AGN==True'),
    ParamDef('boost_acc', 'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'Bondi accretion boost factor',
             visible_when='sink_AGN==True'),
    ParamDef('boost_drag','real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'Drag boost factor',
             visible_when='sink_AGN==True'),
    ParamDef('Mseed',     'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'BH seed mass [Msun]',
             visible_when='sink==True'),
    ParamDef('T2maxAGN',  'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'AGN max temperature [K]',
             visible_when='sink_AGN==True'),
    ParamDef('vrel_merge','bool', False,   'PHYSICS_PARAMS', S_FEED, 'Relative velocity for BH merger',
             visible_when='sink==True'),
    ParamDef('rmerge',    'real', 0.0,     'PHYSICS_PARAMS', S_FEED, 'BH merger radius [cells]',
             visible_when='sink==True'),
    ParamDef('random_jet','bool', False,   'PHYSICS_PARAMS', S_FEED, 'Randomized jet direction',
             visible_when='sink_AGN==True'),

    # Units
    ParamDef('units_density','real',1.0,   'PHYSICS_PARAMS', S_COOL, 'Density unit [g/cm^3]'),
    ParamDef('units_time',   'real',1.0,   'PHYSICS_PARAMS', S_COOL, 'Time unit [s]'),
    ParamDef('units_length', 'real',1.0,   'PHYSICS_PARAMS', S_COOL, 'Length unit [cm]'),

    # Misc physics
    ParamDef('omega_b',   'real', 0.0,     'PHYSICS_PARAMS', S_COSMO,'Baryon fraction (physics_params)',
             visible_when='cosmo==True'),
    ParamDef('yieldtablefilename','str','', 'PHYSICS_PARAMS', S_FEED, 'Yield table filename'),

    # Native channel-resolved feedback. These are shared by CLI and GUI.
    ParamDef('feedback_mode', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Native feedback implementation', choices=['channel_resolved', 'legacy']),
    ParamDef('imf_id', 'int', None, 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'IMF: 2 Chabrier (default), 1 Kroupa, 0 Salpeter, 4 Miller-Scalo, 3 PopIII',
             choices=[0, 1, 2, 3, 4]),
    ParamDef('population_model', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Stellar population', choices=['single_star_ssp', 'binary_ssp', 'effective_ssp']),
    ParamDef('yield_source_basis', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Yield normalization', choices=['per_star_cumulative']),
    ParamDef('imf_mass_min_msun', 'real', None, 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'IMF lower mass [Msun]'),
    ParamDef('imf_mass_max_msun', 'real', None, 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'IMF upper mass [Msun]'),
    ParamDef('binary_fraction', 'real', None, 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'Binary fraction'),
    ParamDef('channel_mass_min_msun', 'real_arr', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Lower masses: wind, AGB, SNII, SNIa, PISN'),
    ParamDef('channel_mass_max_msun', 'real_arr', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Upper masses: wind, AGB, SNII, SNIa, PISN'),
    ParamDef('fate_policy', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Fate admission (not enabled by selecting an endpoint preset)',
             choices=['review_only_unresolved', 'approved_terminal_map_v1', 'user_selected_model_v1']),
    ParamDef('fate_map_sha256', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'Fate table fingerprint'),
    ParamDef('fate_approval_id', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'Fate approval identifier'),
    ParamDef('high_mass_preset', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Endpoint model; v1-v3 <=120 Msun, v4/v5 <=600 Msun require source_consistent',
             choices=['source_consistent', 'wind_only_collapse', 'mixed_remnant']),
    ParamDef('high_mass_history_path', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Native history: v1=40--120, v2=13--120, v3=CCSN subdomain, v4=massive PARSEC, v5=mixed/truncated 2--600 comparison (no SNIa); match channel bounds and radiation package; requires user_selected_model_v1 and HDF5 I/O'),
    ParamDef('radioactive_model', 'str', 'none', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Gas-only Al26/Fe60 subsets; RADIOACTIVE=1; transparent decay photons, no heating',
             choices=['none', 'lc18_al26_fe60_transparent_v1']),
    ParamDef('radioactive_companion_path', 'str', '', 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Matched LC18 prompt-projected v2 isotope companion; not PARSEC; no dust/CHIMES/SGS'),
    ParamDef('high_mass_remnant_adjust_max_fraction', 'real', None, 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Mixed-model maximum remnant adjustment / INITIAL mass; explicit nonzero limit required'),
    ParamDef('use_wind', 'bool', True, 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'Enable stellar wind source'),
    ParamDef('use_agb', 'bool', True, 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'Enable AGB source (requires its own rows)'),
    ParamDef('use_snii', 'bool', True, 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'Enable core-collapse source/remnant accounting'),
    ParamDef('use_ccsn_remnant', 'bool', None, 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Enable unresolved CCSN remnant momentum with a mixed v5 source; periodic 3-D hydro, delayed cooling off'),
    ParamDef('use_snia', 'bool', False, 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'Enable SNIa; requires matching binary SSP and DTD/event input; strict WD or explicitly approved effective SSP accounting'),
    ParamDef('allow_legacy_prompt_snia', 'bool', False, 'STELLAR_ENRICHMENT_PARAMS', S_FEED,
             'Enable prompt-table SNIa for comparison in legacy feedback mode'),
    ParamDef('use_pisn', 'bool', False, 'STELLAR_ENRICHMENT_PARAMS', S_FEED, 'Enable P(P)ISN: requires v4 or explicit mixed v5 history and matching wind/SNII/PISN windows'),

    # ====== CPL_PARAMS (Dark Energy) ======
    ParamDef('w0',   'real', -1.0, 'CPL_PARAMS', S_DE, 'DE equation of state w0',
             visible_when='cosmo==True'),
    ParamDef('wa',   'real',  0.0, 'CPL_PARAMS', S_DE, 'DE equation of state wa',
             visible_when='cosmo==True'),
    ParamDef('cs2_de','real', 1.0, 'CPL_PARAMS', S_DE, 'DE sound speed squared',
             visible_when='de_perturb==True'),
    ParamDef('de_table','str','',  'CPL_PARAMS', S_DE, 'DE table file',
             visible_when='de_perturb==True'),

    # ====== NEUTRINO_PARAMS ======
    ParamDef('omega_nu',     'real', 0.0,  'NEUTRINO_PARAMS', S_NU, 'Neutrino density parameter',
             visible_when='use_neutrino==True'),
    ParamDef('neutrino_table','str', '',    'NEUTRINO_PARAMS', S_NU, 'Neutrino transfer function table',
             visible_when='use_neutrino==True'),

    # ====== FR_PARAMS ======
    ParamDef('fR0',     'real', 1e-6,  'FR_PARAMS', S_MODGRAV, 'f(R) amplitude |fR0|',
             visible_when='use_fR==True'),
    ParamDef('fR_n',    'int',  1,     'FR_PARAMS', S_MODGRAV, 'f(R) power-law index',
             visible_when='use_fR==True'),
    ParamDef('n_iter_fR','int', 10,    'FR_PARAMS', S_MODGRAV, 'f(R) solver iterations',
             visible_when='use_fR==True'),
    ParamDef('fR_eps',  'real', 1e-6,  'FR_PARAMS', S_MODGRAV, 'f(R) solver tolerance',
             visible_when='use_fR==True'),

    # ====== NDGP_PARAMS ======
    ParamDef('omega_rc',   'real', 0.25, 'NDGP_PARAMS', S_MODGRAV, 'nDGP crossover parameter',
             visible_when='use_nDGP==True'),
    ParamDef('nDGP_branch','int',  1,    'NDGP_PARAMS', S_MODGRAV, 'nDGP branch (+1=normal,-1=self-acc)',
             visible_when='use_nDGP==True'),
    ParamDef('n_iter_nDGP','int',  10,   'NDGP_PARAMS', S_MODGRAV, 'nDGP solver iterations',
             visible_when='use_nDGP==True'),
    ParamDef('nDGP_eps',   'real', 1e-6, 'NDGP_PARAMS', S_MODGRAV, 'nDGP solver tolerance',
             visible_when='use_nDGP==True'),

    # ====== SYMMETRON_PARAMS ======
    ParamDef('a_ssb',       'real', 0.5,  'SYMMETRON_PARAMS', S_MODGRAV, 'Symmetron SSB scale factor',
             visible_when='use_symmetron==True'),
    ParamDef('beta_symmetron','real',1.0, 'SYMMETRON_PARAMS', S_MODGRAV, 'Symmetron coupling',
             visible_when='use_symmetron==True'),
    ParamDef('L_symmetron',  'real',1.0,  'SYMMETRON_PARAMS', S_MODGRAV, 'Symmetron Compton wavelength',
             visible_when='use_symmetron==True'),
    ParamDef('n_iter_symmetron','int',10, 'SYMMETRON_PARAMS', S_MODGRAV, 'Symmetron solver iterations',
             visible_when='use_symmetron==True'),
    ParamDef('symmetron_eps','real',1e-6, 'SYMMETRON_PARAMS', S_MODGRAV, 'Symmetron solver tolerance',
             visible_when='use_symmetron==True'),

    # ====== DILATON_PARAMS ======
    ParamDef('beta_dilaton','real',1.0,   'DILATON_PARAMS', S_MODGRAV, 'Dilaton coupling',
             visible_when='use_dilaton==True'),
    ParamDef('L_dilaton',   'real',1.0,   'DILATON_PARAMS', S_MODGRAV, 'Dilaton Compton wavelength',
             visible_when='use_dilaton==True'),
    ParamDef('a0_dilaton',  'real',0.5,   'DILATON_PARAMS', S_MODGRAV, 'Dilaton a0 parameter',
             visible_when='use_dilaton==True'),
    ParamDef('n_iter_dilaton','int',10,   'DILATON_PARAMS', S_MODGRAV, 'Dilaton solver iterations',
             visible_when='use_dilaton==True'),
    ParamDef('dilaton_eps', 'real',1e-6,  'DILATON_PARAMS', S_MODGRAV, 'Dilaton solver tolerance',
             visible_when='use_dilaton==True'),

    # ====== GALILEON_PARAMS ======
    ParamDef('c2_galileon','real',0.0,    'GALILEON_PARAMS', S_MODGRAV, 'Galileon c2 coefficient',
             visible_when='use_galileon==True'),
    ParamDef('c3_galileon','real',0.0,    'GALILEON_PARAMS', S_MODGRAV, 'Galileon c3 coefficient',
             visible_when='use_galileon==True'),
    ParamDef('n_iter_galileon','int',10,  'GALILEON_PARAMS', S_MODGRAV, 'Galileon solver iterations',
             visible_when='use_galileon==True'),
    ParamDef('galileon_eps','real',1e-6,  'GALILEON_PARAMS', S_MODGRAV, 'Galileon solver tolerance',
             visible_when='use_galileon==True'),

    # ====== COUPLED_DE_PARAMS ======
    ParamDef('beta_cde', 'real', 0.0,     'COUPLED_DE_PARAMS', S_DE, 'Coupled DE coupling constant',
             visible_when='use_coupled_de==True'),

    # ====== EDE_PARAMS ======
    ParamDef('omega_ede','real', 0.0,     'EDE_PARAMS', S_DE, 'Early dark energy density',
             visible_when='use_ede==True'),
    ParamDef('z_ede',    'real', 0.0,     'EDE_PARAMS', S_DE, 'EDE transition redshift',
             visible_when='use_ede==True'),
    ParamDef('w_ede',    'real', 0.0,     'EDE_PARAMS', S_DE, 'EDE equation of state',
             visible_when='use_ede==True'),

    # ====== MOND_PARAMS ======
    ParamDef('a0_mond',    'real', 1.2e-8,'MOND_PARAMS', S_MODGRAV, 'MOND acceleration scale [cm/s^2]',
             visible_when='use_mond==True'),
    ParamDef('mond_mu_type','int', 1,     'MOND_PARAMS', S_MODGRAV, 'MOND mu function type',
             visible_when='use_mond==True'),
    ParamDef('mond_type',  'int',  0,     'MOND_PARAMS', S_MODGRAV, 'MOND type (0=algebraic,1=QUMOND,2=AQUAL)',
             visible_when='use_mond==True'),
    ParamDef('n_iter_mond','int',  10,    'MOND_PARAMS', S_MODGRAV, 'MOND solver iterations',
             visible_when='use_mond==True'),
    ParamDef('mond_eps',   'real', 1e-6,  'MOND_PARAMS', S_MODGRAV, 'MOND solver tolerance',
             visible_when='use_mond==True'),
    ParamDef('g_ext_mond', 'real_arr','0,0,0','MOND_PARAMS', S_MODGRAV, 'External field [cm/s^2] (3 components)',
             visible_when='use_mond==True'),

    # ====== SGS_PARAMS ======
    ParamDef('sgs_C_prod','real', 0.04,   'SGS_PARAMS', S_SGS, 'SGS production coefficient',
             visible_when='use_sgs==True'),
    ParamDef('sgs_C_diss','real', 0.5,    'SGS_PARAMS', S_SGS, 'SGS dissipation coefficient',
             visible_when='use_sgs==True'),
    ParamDef('sgs_C_smag','real', 0.0,    'SGS_PARAMS', S_SGS, 'Prescribed SGS shear driving coefficient',
             visible_when='use_sgs==True'),
    ParamDef('sgs_floor', 'real', 1e-30,  'SGS_PARAMS', S_SGS, 'SGS energy floor',
             visible_when='use_sgs==True'),
    ParamDef('sgs_cap',   'real', 1e30,   'SGS_PARAMS', S_SGS, 'SGS energy cap',
             visible_when='use_sgs==True'),
    ParamDef('sgs_e_init','real', 0.0,    'SGS_PARAMS', S_SGS, 'SGS initial energy',
             visible_when='use_sgs==True'),
    ParamDef('sgs_hydro', 'bool', True,   'SGS_PARAMS', S_SGS, 'SGS affects hydro',
             visible_when='use_sgs==True'),

    # ====== SIDM_PARAMS ======
    ParamDef('sidm_cross_section','real',1.0,'SIDM_PARAMS',S_SIDM,'SIDM cross section [cm^2/g]',
             visible_when='sidm==True'),
    ParamDef('sidm_npart_min','int',2,    'SIDM_PARAMS', S_SIDM, 'Min particles per cell for scattering',
             visible_when='sidm==True'),
    ParamDef('sidm_type', 'str', 'constant', 'SIDM_PARAMS', S_SIDM, 'Cross-section model',
             visible_when='sidm==True', choices=['constant', 'yukawa', 'yukawa_born', 'power_law']),
    ParamDef('sidm_v0',    'real', 100.0, 'SIDM_PARAMS', S_SIDM, 'SIDM velocity scale [km/s]',
             visible_when='sidm==True'),
    ParamDef('sidm_power', 'real', -4.0,   'SIDM_PARAMS', S_SIDM, 'SIDM velocity power-law index',
             visible_when='sidm==True'),
    ParamDef('sidm_courant','real',0.1,   'SIDM_PARAMS', S_SIDM, 'SIDM timestep Courant factor',
             visible_when='sidm==True'),
    ParamDef('sidm_angular', 'str', 'isotropic', 'SIDM_PARAMS', S_SIDM, 'Scattering angle distribution',
             visible_when='sidm==True', choices=['isotropic', 'rutherford', 'yukawa']),
    ParamDef('sidm_macro_eff', 'bool', False, 'SIDM_PARAMS', S_SIDM, 'Use effective transfer cross section per oct',
             visible_when='sidm==True'),
    ParamDef('sidm_macro_nmin', 'int', 32, 'SIDM_PARAMS', S_SIDM, 'Minimum DM particles per oct for macro estimate',
             visible_when='sidm_macro_eff==True'),
    ParamDef('sidm_epsilon','real',0.01,   'SIDM_PARAMS', S_SIDM, 'Anisotropy parameter',
             visible_when='sidm==True'),
    ParamDef('sidm_inelastic','bool',False,'SIDM_PARAMS',S_SIDM, 'Inelastic scattering (iSIDM)',
             visible_when='sidm==True'),
    ParamDef('sidm_delta', 'real', 0.0,   'SIDM_PARAMS', S_SIDM, 'Inelastic mass splitting [keV]',
             visible_when='sidm==True'),
    ParamDef('sidm_frac_excited','real',0.0,'SIDM_PARAMS',S_SIDM,'Initial excited state fraction',
             visible_when='sidm==True'),
]

# Build lookup dict (case-insensitive keys)
PARAM_BY_NAME = OrderedDict()
for _p in PARAMS:
    PARAM_BY_NAME[_p.name.lower()] = _p

# ============================================================================
# Presets
# ============================================================================
PRESETS = OrderedDict([
    ('cosmo_uniform', {
        'desc': 'Cosmological uniform box (no zoom-in)',
        'values': {
            'cosmo': True, 'pic': True, 'poisson': True, 'hydro': True,
            'levelmin': 9, 'levelmax': 9, 'nexpand': 1,
            'filetype': 'grafic', 'ordering': 'hilbert',
            'gamma': 1.6666667, 'courant_factor': 0.8,
            'scheme': 'muscl', 'slope_type': 1,
        }
    }),
    ('cosmo_zoomin', {
        'desc': 'Cosmological zoom-in with AMR + SF + cooling',
        'values': {
            'cosmo': True, 'pic': True, 'poisson': True, 'hydro': True,
            'sink': True,
            'levelmin': 9, 'levelmax': 16, 'nexpand': 1,
            'filetype': 'grafic', 'ordering': 'ksection',
            'memory_balance': True, 'use_fftw': True,
            'nsubcycle': '1,1,2',
            'gamma': 1.6666667, 'courant_factor': 0.8,
            'scheme': 'muscl', 'slope_type': 1,
            'm_refine': '9*8.',
            'q_refine_holdback': True,
            'cooling': True, 'haardt_madau': True, 'metal': True,
            'eps_star': 0.02, 'del_star': 55.0, 'n_star': 0.1,
            'T2_star': 750, 'g_star': 1.66667, 'jeans_ncells': 4,
        }
    }),
    ('restart', {
        'desc': 'Restart from existing output (nrestart>0)',
        'values': {
            'nrestart': 1,
        }
    }),
    ('gravity_only', {
        'desc': 'N-body only (no hydro)',
        'values': {
            'cosmo': True, 'pic': True, 'poisson': True, 'hydro': False,
            'levelmin': 9, 'levelmax': 9,
            'filetype': 'grafic', 'ordering': 'hilbert',
        }
    }),
    ('hr5_production', {
        'desc': 'HR5 production run (full physics)',
        'values': {
            'cosmo': True, 'pic': True, 'poisson': True, 'hydro': True,
            'sink': True,
            'levelmin': 9, 'levelmax': 16, 'nexpand': 1,
            'filetype': 'grafic', 'ordering': 'ksection',
            'memory_balance': True, 'use_fftw': True,
            'nsubcycle': '1,1,2', 'ncontrol': 1, 'nremap': 5,
            'gamma': 1.6666667, 'courant_factor': 0.8,
            'scheme': 'muscl', 'slope_type': 1,
            'm_refine': '9*8.', 'ivar_refine': 0,
            # The level-boundary repair was tested with internal-energy
            # interpolation plus the limited MinMod slope.
            'interpol_var': 1, 'interpol_type': 1,
            'q_refine_holdback': True, 'dr_proper': 2.27,
            'jeans_ncells': 4,
            'cooling': True, 'haardt_madau': True, 'metal': True,
            'cooling_method': 'exact',
            'grackle_table': 'grackle_multi_z.bin',
            'eps_star': 0.02, 'del_star': 55.0, 'n_star': 0.1,
            'm_star': 0.2, 'T2_star': 750, 'g_star': 1.66667,
            'z_ave': 1.0e-3, 'z_reion': 10.0,
            'f_w': 3.0, 'f_ek': 0.3, 'delayed_cooling': True,
            'eps_sn1': 2.0, 'eps_sn2': 2.0, 'tol': 1e-3,
            'Mseed': 1e4,
            'sink_AGN': True, 'bondi': True, 'drag': True,
            'rAGN': 4.0, 'X_floor': 1e-2,
            'eAGN_K': 1.0, 'eAGN_T': 0.15, 'TAGN': 0.0,
            'r_gal': 50.0, 'T2maxAGN': 1e8,
            'boost_acc': 2.0, 'boost_drag': 2.0,
            'vrel_merge': True, 'rmerge': 4.0,
            'spin_bh': True, 'mad_jet': True,
            'omega_b': 0.04,
            'yieldtablefilename': 'yield_table.asc',
        }
    }),
])

# ============================================================================
# Validation
# ============================================================================
class ValidationMsg:
    """A validation message (error or warning)."""
    def __init__(self, level, msg):
        self.level = level  # 'ERROR' or 'WARNING'
        self.msg = msg
    def __str__(self):
        return '[{}] {}'.format(self.level, self.msg)


def apply_simple_physics_options(values, *, dmo=False, hydro=False,
                                 no_dust=False, no_ray=False, no_uvb=False,
                                 no_agn=False, nspecies=None,
                                 grackle_data_file=None, hydro_entropy_limit=False):
    """Expand short run switches into supported low-level namelist fields.

    ``nspecies=basic`` selects the existing nine-species Grackle network; it
    is a generator convenience, not a new Fortran namelist variable.
    """
    result = OrderedDict(values)

    def set_value(name, value):
        key = next((item for item in result if item.lower() == name.lower()), name)
        result[key] = value

    if nspecies not in (None, 'basic'):
        raise ValueError("nspecies must be omitted or 'basic'.")
    if dmo and hydro:
        raise ValueError("Choose either DMO or hydro, not both.")
    if dmo and nspecies == 'basic':
        raise ValueError("DMO has no gas chemistry; omit --nspecies for a DMO run.")
    if grackle_data_file and nspecies != 'basic':
        raise ValueError("--grackle-data-file requires --nspecies basic.")

    if hydro_entropy_limit:
        if dmo or not (hydro or result.get('hydro')):
            raise ValueError("--hydro-entropy-limit requires a hydro run.")
        set_value('hydro_entropy_limit', True)
        set_value('gpu_hydro', False)
        set_value('interpol_var', 0)

    if dmo:
        for name, value in (
            ('cosmo', True), ('pic', True), ('poisson', True), ('hydro', False),
            ('sink', False), ('create_sinks', False), ('sink_AGN', False),
            ('bondi', False), ('drag', False), ('spin_bh', False), ('mad_jet', False),
            ('cooling', False), ('metal', False), ('haardt_madau', False),
            ('neq_chem', False), ('isothermal', False), ('cooling_method', 'original'),
            ('radiation_transport', 'none'), ('snrt_moment_order', 3),
            ('dust_mass_enabled', False),
            ('dust_relative_motion', False), ('dust_cooling', 'none'),
            ('dust_iron_model', 'none'), ('dust_pah_model', 'none'),
            ('dust_growth', False), ('dust_sputtering', False),
            ('dust_coagulation', False), ('dust_shattering', False),
            ('dust_sn_shocks', False), ('ir_feedback', False),
            ('cr_enabled', False), ('mhd_enabled', False), ('gpu_hydro', False),
            ('hydro_entropy_limit', False),
            ('delayed_cooling', False), ('use_sgs', False),
        ):
            set_value(name, value)
        no_dust = True
        no_ray = True
        no_uvb = True
        no_agn = True

    if hydro:
        for name, value in (
            ('cosmo', True), ('pic', True), ('poisson', True), ('hydro', True),
        ):
            set_value(name, value)

    if nspecies == 'basic':
        for name, value in (
            ('hydro', True), ('cooling', True), ('metal', True),
            ('cooling_method', 'grackle_neq'), ('neq_chem', False),
            ('radiation_transport', 'none'), ('snrt_moment_order', 3),
            ('dust_mass_enabled', False),
            ('dust_relative_motion', False), ('dust_cooling', 'none'),
            ('gamma', 5.0 / 3.0), ('interpol_var', 0), ('interpol_type', 1),
            ('self_shielding', False), ('gpu_hydro', False),
            ('outformat', 'hdf5'), ('informat', 'hdf5'),
        ):
            set_value(name, value)
        data_file = grackle_data_file or result.get('grackle_neq_data_file') or \
            os.environ.get('GRACKLE_NEQ_DATA_FILE', '')
        if data_file:
            set_value('grackle_neq_data_file', data_file)
        no_dust = True
        no_ray = True
    elif grackle_data_file:
        set_value('grackle_neq_data_file', grackle_data_file)

    if no_dust or nspecies == 'basic':
        for name, value in (
            ('dust_mass_enabled', False), ('dust_relative_motion', False),
            ('dust_mass_model', 'bulk_v1'), ('dust_cooling', 'none'),
            ('dust_sublimation', 'none'),
            ('dust_material_model', 'fixed_mix'), ('dust_optics_model', 'fixed_mix'),
            ('dust_iron_model', 'none'), ('dust_pah_model', 'none'),
            ('dust_fe_kinetics', False), ('dust_fe_condensation', 0.0),
            ('dust_pah_condensation', 0.0), ('dust_growth', False),
            ('dust_sputtering', False), ('dust_coagulation', False),
            ('dust_shattering', False), ('dust_sn_shocks', False),
            ('dust_condensation', '0,0,0'), ('ir_feedback', False),
        ):
            set_value(name, value)

    if no_ray:
        # Local transport only; the metagalactic UV background is independent.
        set_value('radiation_transport', 'none')
        set_value('snrt_moment_order', 3)

    if no_uvb:
        set_value('haardt_madau', False)

    if no_agn:
        for name, value in (
            ('sink', False), ('create_sinks', False), ('agn', False),
            ('sink_AGN', False), ('bondi', False), ('drag', False),
            ('spin_bh', False), ('mad_jet', False), ('random_jet', False),
            ('ir_feedback', False),
        ):
            set_value(name, value)

    return result


def check_sidm_macro_input(name, raw):
    """Check before the general parser truncates floats or treats unknown booleans as false."""
    if name == 'sidm_macro_nmin' and not re.fullmatch(r'[+-]?[0-9]+', raw.strip()):
        raise ValueError('sidm_macro_nmin must be an integer')
    if name == 'sidm_macro_eff' and raw.strip().lower() not in (
            '.true.', 'true', '1', 't', 'yes', '.false.', 'false', '0', 'f', 'no'):
        raise ValueError('sidm_macro_eff must be a logical value')


def _sidm_model_error(values):
    """Mirror the SIDM model restrictions in read_params.jaehyun.f90."""
    if not values.get('sidm'):
        return None

    def setting(name):
        return values.get(name, PARAM_BY_NAME[name].default)

    model = setting('sidm_type')
    angular = setting('sidm_angular')
    for name, value in (('sidm_type', model), ('sidm_angular', angular)):
        choices = PARAM_BY_NAME[name].choices
        if value not in choices:
            return '{} must be one of {}'.format(name, ', '.join(choices))
    v0 = setting('sidm_v0')
    if type(v0) not in (int, float) or not math.isfinite(v0):
        return 'sidm_v0 must be a finite velocity in km/s'
    if (model != 'constant' or angular == 'yukawa') and v0 <= 0:
        return 'Velocity-dependent sidm_type requires sidm_v0 > 0'
    if setting('sidm_macro_eff'):
        nmin = setting('sidm_macro_nmin')
        if type(nmin) is not int or nmin < 2:
            return 'sidm_macro_eff requires integer sidm_macro_nmin >= 2'
        if model == 'yukawa' or angular != 'isotropic':
            return 'sidm_macro_eff requires constant, yukawa_born or power_law and sidm_angular=isotropic'
        if values.get('sidm_inelastic') or _parse_value(str(values.get('sidm_fdiss', 0)), 'real') != 0:
            return 'sidm_macro_eff requires elastic scattering (sidm_inelastic=False, sidm_fdiss=0)'
    elif model == 'yukawa_born' and angular != 'yukawa':
        return 'sidm_type=yukawa_born requires sidm_angular=yukawa without sidm_macro_eff'
    return None


def validate_params(values):
    """Run all validation rules. Returns list of ValidationMsg."""
    values = _normalize_values(values)
    msgs = []

    try:
        jeans_overdensity = float(str(values.get('jeans_refine_overdensity',0)).lower().replace('d','e'))
    except (TypeError, ValueError):
        jeans_overdensity = float('nan')
    if not math.isfinite(jeans_overdensity) or jeans_overdensity < 0:
        msgs.append(ValidationMsg('ERROR','jeans_refine_overdensity must be finite and nonnegative'))
    elif jeans_overdensity > 0 and not (values.get('cosmo') and values.get('hydro')):
        msgs.append(ValidationMsg('ERROR','jeans_refine_overdensity requires cosmological hydro'))

    if values.get('mg_dynamic_hybrid') and not values.get('gpu_poisson'):
        msgs.append(ValidationMsg('ERROR',
            'mg_dynamic_hybrid requires gpu_poisson=.true.; it is an experimental CUDA/OpenMP MG path'))
    elif values.get('mg_dynamic_hybrid'):
        msgs.append(ValidationMsg('WARNING',
            'mg_dynamic_hybrid is experimental and currently supports the 3-D red/black MG smoother only'))

    transport = str(values.get('radiation_transport','none')).strip("'\"")
    if values.get('hydro_entropy_limit'):
        def is_zero(name):
            try:
                return float(str(values.get(name, 0)).lower().replace('d', 'e')) == 0
            except (TypeError, ValueError):
                return False

        scheme = str(values.get('scheme', 'muscl')).strip("'\"")
        incompatible = ('gpu_hydro', 'mhd_enabled', 'isothermal', 'dust_relative_motion', 'use_sgs')
        if (not values.get('hydro') or scheme != 'muscl'
                or any(values.get(key) for key in incompatible)
                or not all(is_zero(key) for key in ('nboundary', 'beta_fix', 'eeos_poly_coeff', 'interpol_var'))):
            msgs.append(ValidationMsg('ERROR',
                'hydro_entropy_limit needs periodic CPU MUSCL hydro with MHD, isothermal, '
                'relative dust and SGS off, and interpol_var=beta_fix=eeos_poly_coeff=0. Use NDIM=3, NENER=0.'))
    delayed_model = str(values.get('delayed_cooling_model','first_event_fixed')).strip("'\"").lower()
    if delayed_model not in ('first_event_fixed','legacy_accumulating'):
        msgs.append(ValidationMsg('ERROR',
            'delayed_cooling_model must be first_event_fixed or legacy_accumulating'))
    if values.get('delayed_cooling'):
        try:
            delayed_duration = float(values.get('t_diss',20.0))
        except (TypeError,ValueError):
            delayed_duration = float('nan')
        if not math.isfinite(delayed_duration) or delayed_duration <= 0.0:
            msgs.append(ValidationMsg('ERROR',
                'delayed_cooling requires a finite t_diss > 0 Myr'))
    if str(values.get('cooling_method','original')).strip("'\"")=='grackle_neq':
        if values.get('gpu_hydro'):
            msgs.append(ValidationMsg('ERROR','grackle_neq requires CPU closure-consistent hydro; GPU Poisson remains available'))
        if not values.get('grackle_neq_data_file'):
            msgs.append(ValidationMsg('ERROR','grackle_neq requires its HDF5 data file'))
        if transport!='none' or values.get('dust_mass_enabled') or values.get('neq_chem') or values.get('use_sgs'):
            msgs.append(ValidationMsg('ERROR','grackle_neq requires dust/RT, SGS and legacy neq_chem off'))
        if not values.get('hydro') or not values.get('metal') or not values.get('cooling'):
            msgs.append(ValidationMsg('ERROR','grackle_neq requires hydro, metal and cooling'))
        if str(values.get('interpol_var',0)).strip()!='0':
            msgs.append(ValidationMsg('WARNING','Grackle conservative AMR limiter requires interpol_var=0; internal-energy interpolation is not total-energy conservative'))
        msgs.append(ValidationMsg('WARNING','Rebuild GRACKLE_NEQ=1 HDF5=1; nine species are separate passive densities; equilibrium metal cooling'))
    transports = ('none','snrt_sn','snrt_mn','ramses_rt','aton')
    if transport not in transports:
        msgs.append(ValidationMsg('ERROR','radiation_transport must be one of: '+', '.join(transports)))
    order = values.get('snrt_moment_order',3)
    if isinstance(order,str) and re.fullmatch(r'[1-5]',order.strip()):
        order = int(order.strip())  # Imported namelists carry raw Fortran strings.
    if type(order) is not int or order not in (1,2,3,4,5):
        msgs.append(ValidationMsg('ERROR','snrt_moment_order must be integer 1, 2, 3, 4 or 5'))
    if transport == 'snrt_mn':
        msgs.append(ValidationMsg('WARNING','tensor_mn requires SNRT=1 and HDF5=1. Band mode uses native bounded endpoint moments and a distinct restart identity. CHIMES/dust require their compiled modules and compatible physical inputs; GPU requires USE_CUDA=1; no SN fallback.'))
        if str(values.get('outformat','hdf5')).strip("'\"") != 'hdf5':
            msgs.append(ValidationMsg('ERROR','radiation_transport=snrt_mn requires HDF5 output for its typed compact radiation payload.'))
    elif transport!='snrt_mn' and type(order) is int and order!=3:
        msgs.append(ValidationMsg('ERROR','snrt_moment_order is only meaningful for radiation_transport=snrt_mn'))
    if transport=='snrt_sn':
        msgs.append(ValidationMsg('WARNING','radiation_transport=snrt_sn requires a binary built with SNRT=1.'))
    if transport=='ramses_rt':
        msgs.append(ValidationMsg('WARNING','radiation_transport=ramses_rt requires a binary built with RT.'))
    if transport=='aton':
        msgs.append(ValidationMsg('WARNING','radiation_transport=aton requires an ATON-enabled binary.'))

    if not values.get('mhd_enabled') and any(values.get(k,False) for k in ('mhd_omp','mhd_gpu_faces')):
        msgs.append(ValidationMsg('ERROR','MHD execution flags require mhd_enabled and SOLVER=mhd'))

    if values.get('mhd_enabled'):
        clean_mhd=lambda key: str(values.get(key,'')).strip("'\"").lower()
        if (not values.get('hydro') or values.get('gpu_hydro',True) or
                any(values.get(k,False) for k in ('use_sgs','dust_relative_motion')) or
                clean_mhd('riemann')!='hlld' or clean_mhd('scheme') not in ('','muscl') or
                clean_mhd('outformat')!='hdf5' or
                (values.get('nrestart',0)>0 and clean_mhd('informat')!='hdf5')):
            msgs.append(ValidationMsg('ERROR','Gas MHD requires hydro, CPU hydro, muscl/hlld, HDF5; no SGS or separate dust dynamics'))
        if any(values.get(k,False) for k in ('sink','sink_agn','agn')):
            msgs.append(ValidationMsg('WARNING','MHD sink/AGN requires NENER=0; accretion retains magnetic face flux on the mesh.'))
        ic=clean_mhd('mhd_initial_condition')
        if ic not in ('','uniform','alfven_x','brio_wu_x'):
            msgs.append(ValidationMsg('ERROR','Unknown mhd_initial_condition'))
        if ic in ('alfven_x','brio_wu_x') and values.get('cosmo'):
            msgs.append(ValidationMsg('ERROR','Analytic MHD wave/shock ICs require cosmo=false'))
        if ic=='brio_wu_x' and abs(float(values.get('gamma',1.4))-2)>1e-12:
            msgs.append(ValidationMsg('ERROR','Brio-Wu reference requires gamma=2'))
        try:
            raw=values.get('mhd_seed','0,0,0')
            seed=raw if isinstance(raw,(list,tuple)) else str(raw).split(',')
            if len(seed)!=3 or not all(math.isfinite(float(str(x).lower().replace('d','e'))) for x in seed):
                raise ValueError('seed')
        except (TypeError,ValueError):
            msgs.append(ValidationMsg('ERROR','mhd_seed requires three finite code-unit components'))
        msgs.append(ValidationMsg('WARNING','Use a separately built SOLVER=mhd HDF5 binary: B-left=6:8, CR/passives shift by 3, B-right=NVAR+1:NVAR+3. No dust Lorentz force or field-aligned CR transport.'))

    if values.get('dust_mass_enabled'):
        clean = lambda key: str(values.get(key, '')).strip("'\"").lower()
        flag = lambda key: clean(key) in ('true', '.true.', 't', '1')
        fractions=[]
        try:
            fractions = [float(x.replace('d','e')) for x in str(values.get('dust_condensation','0.,0.2,0.15')).split(',')]
            valid = len(fractions)==3 and all(math.isfinite(x) and 0<=x<=1 for x in fractions)
            for key in ('dust_grain_radius_cm','dust_grain_density','dust_growth_max_temperature',
                        'dust_metal_atom_mass','dust_injection_temperature'):
                x=float(values.get(key,PARAM_BY_NAME[key].default));valid=valid and math.isfinite(x) and x>0
            x=float(values.get('dust_sticking',.3));valid=valid and math.isfinite(x) and 0<=x<=1
            for key in ('dust_size_radius_cm','dust_size_density','dust_small_injection_fraction'):
                pair=[float(x.strip().lower().replace('d','e')) for x in
                      str(values.get(key,PARAM_BY_NAME[key].default)).split(',')]
                valid=valid and len(pair)==2 and all(math.isfinite(x) for x in pair)
                if key=='dust_small_injection_fraction':
                    valid=valid and all(0<=x<=1 for x in pair)
                else:
                    valid=valid and all(x>0 for x in pair)
                if key=='dust_size_radius_cm':
                    valid=valid and len(pair)==2 and pair[0]<pair[1]
            valid=valid and float(clean('nboundary') or '0')==0
        except (TypeError,ValueError):
            valid=False
        valid=valid and flag('hydro') and flag('metal') and clean('feedback_mode')=='channel_resolved'
        valid=valid and not any(flag(k) for k in ('neq_chem','delayed_cooling'))
        model=clean('dust_mass_model') or 'bulk_v1'
        coupling=clean('dust_cooling') or 'none'
        material=clean('dust_material_model') or 'fixed_mix'
        relative=flag('dust_relative_motion')
        sublimation=clean('dust_sublimation') or 'none'
        valid=valid and sublimation in ('none','gd89_graphite_bulk_v1','gd89_xu25_olivine_v1','gd89_xu25_olivine_rt_v1')
        if sublimation!='none':
            valid=valid and model=='carbon_olivine_2size_v1' and material=='dl01_composition_v1'
            if sublimation=='gd89_xu25_olivine_rt_v1':
                valid=valid and coupling=='chimes_neq_v1' and clean('dust_optics_model')=='d03_transport_v1'
                msgs.append(ValidationMsg('WARNING','Coupled vacuum sublimation uses adaptive native CPU/OpenMP material, lagged opacities/Cv and an exchange-enabled hot IR contract; select radiation_transport=snrt_sn or snrt_mn.'))
            else:
                msgs.append(ValidationMsg('WARNING','Vacuum sublimation is split before RT; requires a matching native binary/hot material contract. No PAH evaporation or vapor backpressure.'))
            if sublimation in ('gd89_xu25_olivine_v1','gd89_xu25_olivine_rt_v1'):
                msgs.append(ValidationMsg('WARNING','Olivine uses crystalline Xu surface rates and an ideal-endmember atomic phase reference, not a measured amorphous evaporation/latent-heat model.'))
        valid=valid and material in ('fixed_mix','dl01_composition_v1')
        if material=='dl01_composition_v1':
            valid=valid and model=='carbon_olivine_2size_v1'
        optics=clean('dust_optics_model') or 'fixed_mix'
        iron=clean('dust_iron_model') or 'none'
        valid=valid and iron in ('none','fe_electric_compare_v1','fe_thermal_limit_v1','fe_uv_cycle_v1')
        try:
            fe_fraction=float(str(values.get('dust_fe_condensation',0)).lower().replace('d','e'))
            fe_sticking=float(str(values.get('dust_fe_sticking',0)).lower().replace('d','e'))
            valid=valid and math.isfinite(fe_fraction) and 0<=fe_fraction<=1
            valid=valid and math.isfinite(fe_sticking) and 0<=fe_sticking<=1
            if iron=='none':
                valid=valid and fe_fraction==0 and fe_sticking==0 and not flag('dust_fe_kinetics')
            else:
                valid=valid and float(values.get('dust_injection_temperature',20))<=300
        except (ValueError,TypeError):
            valid=False
        if flag('dust_fe_kinetics'):
            valid=valid and not flag('dust_sn_shocks')
        else:
            valid=valid and fe_sticking==0
        if iron!='none':
            valid=valid and optics=='d03_transport_v1' and sublimation=='none'
            if coupling!='chimes_neq_v1':
                valid=valid and coupling=='none' and not relative and fe_fraction==0 and not flag('dust_fe_kinetics')
                valid=valid and not any(flag(k) for k in ('dust_growth','dust_sputtering','dust_coagulation','dust_shattering','dust_sn_shocks'))
                try:
                    valid=valid and all(float(v.lower().replace('d','e'))==0 for v in
                        str(values.get('dust_condensation','0,.2,.15')).split(','))
                except (ValueError,TypeError):
                    valid=False
            if iron=='fe_electric_compare_v1':
                msgs.append(ValidationMsg('WARNING','Fe electric-only comparison needs DUST_IRON=1, CPU/OpenMP material and matching contract. CHIMES=0 permits only static seeds: all grain mass reactions off, NVAR>=32 for NENER1/virial. CHIMES=1 retains kinetics/injection options. Rejects grain T>300 K or absorption above 4 eV; spectral mode tests actual nodes, not a group mean. No magnetic opacity or photoelectron escape.'))
            else:
                valid=valid and not relative and clean('dust_pah_model') in ('','none')
                if iron=='fe_uv_cycle_v1':
                    valid=valid and coupling=='chimes_neq_v1'
                    msgs.append(ValidationMsg('WARNING','Fe UV stationary trace-charge OML/HD2017 comparison: photons<=13.6 eV, Tdust<=300 K, CHIMES and v4 exchange-enabled IR contract required. Actual attenuation data and identity required; no PAH/relative motion. Fixed-group RT only; runtime checks the environment/source domain.'))
                else:
                    msgs.append(ValidationMsg('WARNING','Fe thermal-retention limit: photons<=10000 eV, Tdust<=300 K, all Fe absorbed energy retained as heat, no photoelectron escape. Fixed-group RT only, no PAH/relative motion. CHIMES=0 permits static seeds only, all grain mass reactions off.'))
                msgs.append(ValidationMsg('WARNING','New Fe photon binary required: DUST_IRON=1, DUST_LIVE=1, CPU/OpenMP material, matching contract. Two Fe fields: NVAR189 with CHIMES or NVAR32 without, for the NENER1/virial profile. Not full magnetic-opacity or production qualification.'))
        pah=clean('dust_pah_model') or 'none'
        valid=valid and pah in ('none','pah_neutral_absolute_v1','pah_charge_fixed_h_v1','pah_hydrogen_m13_dl01_v1','pah_h2_rehydrogenation_v1','pah_h2_catalytic_v1','pah_atomization_limit_v1')
        try:
            pah_fraction=float(str(values.get('dust_pah_condensation',0)).lower().replace('d','e'))
            valid=valid and math.isfinite(pah_fraction) and 0<=pah_fraction<=1
            if pah=='none': valid=valid and pah_fraction==0
        except (ValueError,TypeError):
            valid=False
        if pah!='none':
            valid=valid and coupling=='chimes_neq_v1' and optics=='d03_transport_v1' and sublimation=='none'
            valid=valid and not flag('cosmo')
            pah_nvar=(330 if relative else 315)+(8 if relative else 2)*(iron!='none')
            if pah in ('pah_hydrogen_m13_dl01_v1','pah_h2_rehydrogenation_v1','pah_h2_catalytic_v1','pah_atomization_limit_v1'):
                valid=valid and not relative and iron=='none'
                msgs.append(ValidationMsg('WARNING','H-state charged PAH: DUST_PAH=1 DUST_PAH_CHARGE=1 DUST_PAH_H=1 CHIMES ABI5, hydro NVAR=3771. H0--13, 3584 carriers; M13 rates with DL01 modes and shared normal-H optics/cooling. Noncosmo, no Fe/drift, gas 10--10000 K, photons <=13.6 eV. No carbon destruction, H2 or higher charge states.'))
                if pah=='pah_h2_rehydrogenation_v1':
                    msgs[-1]=ValidationMsg('WARNING',msgs[-1].msg.replace('No carbon destruction, H2 or higher charge states.',
                        'Vacancy-refilling H2 capture at the M13 bound rate, k=5e-13 cm3/s: cation H0--10 -> H2--12. '
                        'Not an upper bound on H2 effects. No carbon destruction, H2 formation/superhydrogenation or higher charges.'))
                elif pah in ('pah_h2_catalytic_v1','pah_atomization_limit_v1'):
                    msgs[-1]=ValidationMsg('WARNING',msgs[-1].msg.replace('No carbon destruction, H2 or higher charge states.',
                        'H2 vacancy capture plus barrierless H13+H abstraction (0.06 Angstrom^2, one site). '
                        'Explicit M13/Boschman hybrid: ground H2, 1.2781 eV/event gas heat, unchanged PAH excitation. '
                        'No carbon destruction, H>13, higher charges or resolved H2 pumping.'))
                    if pah=='pah_atomization_limit_v1':
                        msgs[-1]=ValidationMsg('WARNING',msgs[-1].msg.replace('photons <=13.6 eV',
                            'fixed groups: soft <=13.6 eV plus current mono 869.634 eV only').replace(
                            'No carbon destruction, H>13, higher charges or resolved H2 pumping.',
                            'Unit complete atomization to atomic C/C+/H with all retained excess as local heat. '
                            'Atomic-donor formation binding heat only on actual injection. '
                            'Other occupied hard groups (~17/34/106/4023 eV) reject; not broadband destruction or production physics. '
                            'Same 3584 states/NVAR3771; explicit new atomization binary and original neutral/ion tables required. '
                            'No H>13, higher charges or resolved H2 pumping.'))
            elif pah=='pah_charge_fixed_h_v1':
                valid=valid and not relative and iron=='none'
                msgs.append(ValidationMsg('WARNING','Fixed-H charged PAH: DUST_PAH=1 DUST_PAH_CHARGE=1 CHIMES=1/ABI5, hydro NVAR=443; SNRT_PAH_NEUTRAL_TABLE and SNRT_PAH_ION_TABLE. Co-advection, no Fe, noncosmo; Tgas 10--10000 K, photons <=13.6 eV. No H loss/addition, destruction or general survival qualification.'))
            else:
                msgs.append(ValidationMsg('WARNING',f'PAH needs DUST_PAH=1/CHIMES=1, NVAR={pah_nvar}, SNRT_PAH_NEUTRAL_TABLE and absolute IR. Neutral C24H12, Rayleigh continuation beyond 1000 micron, primary <=4 eV; no charging/destruction/cosmological bath.'))
        valid=valid and optics in ('fixed_mix','d03_transport_v1')
        if optics=='d03_transport_v1':
            valid=valid and material=='dl01_composition_v1'
            try:
                for key,expected in [('dust_size_radius_cm',[1e-6,1e-5]),('dust_size_density',[2.2,3.8])]:
                    raw=str(values.get(key,'')).replace('D','e').replace('d','e')
                    valid=valid and [float(x) for x in raw.split(',')]==expected
            except (TypeError,ValueError):
                valid=False
        valid=valid and model in ('bulk_v1','carbon_olivine_v1','carbon_olivine_2size_v1') and coupling in ('none','depleted_scalar','wss09_cie','snrt_hhe_cie_metals','chimes_neq_v1')
        if coupling=='chimes_neq_v1':
            valid=valid and model=='carbon_olivine_2size_v1' and material=='dl01_composition_v1'
            try:
                valid=valid and abs(float(str(values.get('gamma',5/3)).lower().replace('d','e'))-5/3)<1e-12
            except (ValueError,TypeError):
                valid=False
            msgs.append(ValidationMsg('WARNING','CHIMES requires CHIMES=1/DUST_LIVE=1/NVAR>=187, native pinned tables and nine-group RT; first-order split and local molecular shielding.'))
            msgs.append(ValidationMsg('WARNING','Optional SNRT_SPECTRAL_MODEL=chimes_hot_atomic_maxent128_fs2010_v1 requires SNRT_CHIMES_BAND_TABLE, T>1e5 K, zero molecules/dust and all dust mass processes off; it is NOT the default grey molecular receiver.'))
            msgs.append(ValidationMsg('WARNING','Optional chimes_cold_d03_maxent128_fs2010_v1 requires both atomic/molecular spectral banks, D03 optics, T=10--95499 K and fixed C/silicate grain masses; Fe/PAH/drift and hot fallback are not admitted. mkrun opt-in is SNRT_CHIMES_SPECTRAL_MODEL.'))
            msgs.append(ValidationMsg('WARNING','chimes_transition_d03_maxent128_fs2010_v1 is a separate 10--1e9 K rapid-dissociation comparison with CHIMES receiver ABI6 and ATcT energy debit. Optional C/silicate condensation, SN shocks, growth, sputtering, size exchange and sublimation use existing switches and gas-species reconciliation. Grain opacity is frozen during photo absorption: split sublimation precedes RT, coupled-IR sublimation follows photo in material/IR; first-order split, not simultaneous opacity evolution. No Fe/PAH or full high-T molecular kinetics. Explicit matching CPU/OpenMP binary and pinned spectral banks required.'))
            if relative:
                msgs.append(ValidationMsg('WARNING','Kind7 relative C/silicate grains permit split sublimation only, no sinks or coupled-IR sublimation. Accepted node captures supply per-phase absorption heat/momentum. Scattering reconstructs nodes for photon-weighted group-grey phase opacities, then uses the existing nine-group moving-scatter solver, not node-resolved scattering. It replaces stationary primary scattering, with mechanical work charged once and no cross-group transfer. Kind6 remains fixed-grain/coadvected without sublimation.'))
        if relative:
            relative_valid=(model=='carbon_olivine_2size_v1' and coupling=='chimes_neq_v1' and
                            material=='dl01_composition_v1' and optics=='d03_transport_v1' and
                            sublimation!='gd89_xu25_olivine_rt_v1' and
                            not any(flag(k) for k in ('gpu_hydro','use_sgs','pressure_fix','isothermal')))
            try:
                floor=float((clean('t2_star') or '0').replace('d','e'))
                cross_section=float((clean('dust_drag_collision_cross_section_cm2') or '0').replace('d','e'))
                relative_valid=relative_valid and math.isfinite(floor) and floor<=0 and math.isfinite(cross_section) and cross_section>0
                relative_valid=relative_valid and float(clean('interpol_var') or '0')==0
            except (TypeError,ValueError):
                relative_valid=False
            valid=valid and relative_valid
            if not relative_valid:
                msgs.append(ValidationMsg('ERROR','Relative dust needs CHIMES+D03/two-size/DL01, CPU hydro, interpol_var=0, positive explicit gas collision cross section; no SGS, pressure_fix, isothermal, T2_star>0 or IR-coupled sublimation.'))
            phases=4+2*(iron!='none')+(pah!='none')
            nvar=187+2*(iron!='none')+128*(pah!='none')+3*phases
            msgs.append(ValidationMsg('WARNING',f'EXPERIMENTAL bounded first-order relative dust: DUST_DYNAMICS=1 SNRT=1 DUST_LIVE=1 CHIMES=1 NENER=1 NVAR={nvar}, {phases} grain phases. Primary paired transport and material require OpenMP, not forced CUDA; explicit matching SNRT_DUST_DYNAMICS_BINARY and version-4 gas-exchange-enabled SNRT_DUST_DYNAMICS_CONTRACT required. Existing fixed-spectrum Fe+PAH MPI2/OMP2 two-step integration/restart was verified, not kind7 Fe/PAH admission or automatic production qualification.'))
        valid=valid and flag('cooling')==(coupling!='none')
        if flag('dust_sn_shocks'):
            valid=valid and model=='carbon_olivine_2size_v1'
        if coupling in ('wss09_cie','snrt_hhe_cie_metals'):
            valid=valid and model in ('carbon_olivine_v1','carbon_olivine_2size_v1')
        if model in ('carbon_olivine_v1','carbon_olivine_2size_v1'):
            valid=valid and not flag('gpu_hydro')
        if coupling!='none':
            valid=valid and clean('cooling_method') in ('','original')
            valid=valid and not flag('haardt_madau') and not flag('self_shielding') and values.get('j21',0)==0
        valid=valid and clean('outformat')=='hdf5' and (values.get('nrestart',0)==0 or clean('informat')=='hdf5')
        if any(flag(k) for k in ('sink','sink_agn','agn')):
            sink_valid=(all(flag(k) for k in ('sink','sink_agn','agn','bondi')) and
                clean('accretion_scheme')=='bondi' and
                not any(flag(k) for k in ('create_sinks','mad_jet','cr_enabled','mhd_enabled')) and
                model=='carbon_olivine_2size_v1' and coupling=='chimes_neq_v1' and
                optics=='d03_transport_v1' and not relative and iron=='none' and pah=='none' and
                sublimation=='none' and not flag('dust_sn_shocks'))
            valid=valid and sink_valid
            msgs.append(ValidationMsg('WARNING','Periodic sink clouds have radius 4*dx_min; keep this strictly below half the box to avoid antipodal centroid ambiguity. The kind7 comparison wizard uses levelmax=4 with refinement disabled.'))
            msgs.append(ValidationMsg('WARNING','Dust/Bondi requires NENER=0 hydro, material-transfer CPU/OpenMP binary, SNRT_AGN_MODEL=partition_reference_v1 and SNRT_SPECTRAL_MODEL=chimes_transition_d03_maxent128_fs2010_v1; runtime checks these environment/build choices. Existing sinks and optional condensation only; no SN shocks, sublimation, relative motion or Fe/PAH.'))
        if flag('cosmo'):
            valid=valid and model=='carbon_olivine_2size_v1' and material=='dl01_composition_v1'
            valid=valid and coupling=='chimes_neq_v1' and optics=='d03_transport_v1'
            valid=valid and not relative and iron=='none' and pah=='none' and sublimation=='none'
            valid=valid and not any(flag(k) for k in ('sink','sink_agn','agn','cr_enabled','use_sgs',
                                                     'mhd_enabled','dust_sn_shocks'))
            msgs.append(ValidationMsg('WARNING','Cosmological dust requires NENER=0 CPU material, kind7 CHIMES, SNRT transport selection and exchange-enabled v4 IR. Analytic optically thin CMB at 2.727/a with explicit energy receipt; no 10 K floor. Fixed-group IR dilutes as a^-3 without spectral redshift. This is not galaxy-calibration qualification.'))
        if not valid:
            msgs.append(ValidationMsg('ERROR','Dust needs valid parameters, periodic metal hydro, channel feedback, HDF5; cosmology only coadvected C/silicate kind7/NENER=0 with CHIMES/DL01/D03 and no sinks/CR/SGS; cooling requires explicit closure/original/no UV'))
        msgs.append(ValidationMsg('WARNING','Dust needs active SNRT v4 material; D03 is an explicit common-T/transport comparison. WSS09 CIE is not local-radiation/NEQ cooling; no T/He extrapolation'))
    elif (str(values.get('dust_relative_motion',False)).strip("'\"").lower() in ('true','.true.','t','1') or
          str(values.get('dust_mass_model','bulk_v1')).strip("'\"")!='bulk_v1' or
          str(values.get('dust_pah_model','none')).strip("'\"")!='none' or values.get('dust_pah_condensation',0)!=0 or
          str(values.get('dust_iron_model','none')).strip("'\"")!='none' or values.get('dust_fe_condensation',0)!=0 or
          values.get('dust_fe_sticking',0)!=0 or
          str(values.get('dust_fe_kinetics',False)).strip("'\"").lower() in ('true','.true.','t','1') or
          str(values.get('dust_sublimation','none')).strip("'\"")!='none' or
          str(values.get('dust_cooling','none')).strip("'\"")!='none' or values.get('dust_sn_shocks',False) or
          str(values.get('dust_material_model','fixed_mix')).strip("'\"")!='fixed_mix' or
          str(values.get('dust_optics_model','fixed_mix')).strip("'\"")!='fixed_mix'):
        msgs.append(ValidationMsg('ERROR','Dust composition/cooling options require dust_mass_enabled'))

    cr_on = values.get('cr_enabled', False)
    fractions = [values.get('cr_sn_fraction', 0.0), values.get('cr_snia_fraction', 0.0)]
    try:
        fractions = [float(x) for x in fractions]
        cr_valid = all(math.isfinite(x) and 0 <= x <= 1 for x in fractions)
    except (TypeError, ValueError):
        cr_valid = False
    if not cr_valid:
        msgs.append(ValidationMsg('ERROR', 'CR source fractions must be finite and in [0,1]'))
    if not cr_on and (any(fractions) or values.get('cr_sf_support', False)):
        msgs.append(ValidationMsg('ERROR', 'CR sources/SF support require cr_enabled'))
    if cr_on:
        clean = lambda key: str(values.get(key, '')).strip("'\"").lower()
        flag = lambda key: clean(key) in ('true', '.true.', 't', '1')
        try:
            periodic = float(clean('nboundary').replace('d', 'e') or '0') == 0
        except ValueError:
            periodic = False
        if (not values.get('hydro') or values.get('gpu_hydro') or values.get('cosmo') or
                not periodic or
                clean('riemann') not in (('', 'hlld') if values.get('mhd_enabled') else ('', 'hllc', 'hll', 'llf')) or
                any(flag(key) for key in ('sink', 'sink_agn', 'agn', 'delayed_cooling')) or
                clean('outformat') != 'hdf5' or
                (values.get('nrestart', 0) > 0 and clean('informat') != 'hdf5') or
                clean('feedback_mode') != 'channel_resolved' or
                clean('cr_transport') not in ('', 'advective')):
            msgs.append(ValidationMsg('ERROR', 'CR requires noncosmo periodic CPU hydro (hllc/hll/llf), HDF5, channel_resolved feedback, advective transport, no sinks/delayed cooling'))
        if values.get('cr_sf_support') and (not values.get('sf_virial') or values.get('sf_model') not in (1, 2, 4)):
            msgs.append(ValidationMsg('ERROR', 'CR SF support requires sf_virial=True and sf_model=1,2,4'))
        msgs.append(ValidationMsg('WARNING', 'CR requires a separate NENER=1 HDF5 build and gamma_rad(1)=4/3; not a diffusive/streaming CR model'))

    preset = str(values.get('high_mass_preset') or 'source_consistent').strip().strip("'\"").lower()
    try:
        limit = float(values.get('high_mass_remnant_adjust_max_fraction') or 0.0)
        valid = math.isfinite(limit) and (
            (preset in ('source_consistent', 'wind_only_collapse') and limit == 0.0) or
            (preset == 'mixed_remnant' and 0.0 < limit <= 1.0))
    except (TypeError, ValueError):
        valid = False
    if not valid:
        msgs.append(ValidationMsg('ERROR', 'Invalid high-mass preset/remnant adjustment limit'))
    feedback_mode = str(values.get('feedback_mode', '')).strip("'\"").lower()
    if feedback_mode == 'legacy' and preset != 'source_consistent':
        msgs.append(ValidationMsg('ERROR', 'Legacy feedback cannot consume a high-mass model override'))
    if (_fmt_fortran_value(values.get('allow_legacy_prompt_snia', False), 'bool') == '.true.' and
            feedback_mode != 'legacy'):
        msgs.append(ValidationMsg('ERROR', 'allow_legacy_prompt_snia requires feedback_mode=legacy'))
    fate = str(values.get('fate_policy') or '').strip("'\"").lower()
    history = str(values.get('high_mass_history_path') or '').strip("'\"")
    if _fmt_fortran_value(values.get('use_ccsn_remnant'), 'bool') == '.true.':
        hydro, metal, snii, delayed = (_fmt_fortran_value(values.get(key, default), 'bool') == '.true.'
                                      for key, default in (('hydro', False), ('metal', False),
                                                           ('use_snii', True), ('delayed_cooling', False)))
        try:
            periodic = float(str(values.get('nboundary', 0)).lower().replace('d', 'e')) == 0
        except (TypeError, ValueError):
            periodic = False
        if (feedback_mode != 'channel_resolved' or not history or
                not (hydro and metal and snii and periodic) or delayed):
            msgs.append(ValidationMsg('ERROR',
                'use_ccsn_remnant requires channel_resolved metal hydro with SNII, a mixed v5 '
                'history and periodic boundaries, with delayed cooling off'))
    radioactive = str(values.get('radioactive_model') or 'none').strip("'\"").lower()
    radioactive_path = str(values.get('radioactive_companion_path') or '').strip("'\"")
    if radioactive not in ('none', 'lc18_al26_fe60_transparent_v1'):
        msgs.append(ValidationMsg('ERROR', 'Unknown radioactive comparison model'))
    if (radioactive != 'none') != bool(radioactive_path):
        msgs.append(ValidationMsg('ERROR', 'Radioactive model and companion path must be supplied together'))
    if radioactive != 'none':
        if (not values.get('hydro') or not values.get('metal') or
                str(values.get('feedback_mode', '')).strip("'\"") != 'channel_resolved' or
                not history or values.get('dust_mass_enabled') or values.get('use_sgs') or
                values.get('cosmo') or values.get('gpu_hydro') or values.get('mhd_enabled') or
                str(values.get('scheme') or 'muscl').strip("'\"") != 'muscl'):
            msgs.append(ValidationMsg('ERROR', 'Radioactive comparison requires noncosmo metal CPU/OpenMP MUSCL hydro, channel-resolved LC18 history, no dust/CHIMES/SGS/MHD'))
        msgs.append(ValidationMsg('WARNING', 'Use a RADIOACTIVE=1 noncosmo gas-only build with two additional isotope fields; matched LC18 v2 only, no decay heating'))
    if (fate == 'user_selected_model_v1') != bool(history):
        msgs.append(ValidationMsg('ERROR', 'User-selected fate policy and high_mass_history_path must be supplied together'))
    if fate == 'user_selected_model_v1':
        if (str(values.get('feedback_mode', '')).strip("'\"") != 'channel_resolved' or
                not values.get('pic') or str(values.get('outformat', '')).strip("'\"") != 'hdf5' or
                (values.get('nrestart', 0) > 0 and str(values.get('informat', '')).strip("'\"") != 'hdf5')):
            msgs.append(ValidationMsg('ERROR', 'User-selected source requires channel-resolved PIC and HDF5 I/O'))
        if (str(values.get('yield_source_basis', '')).strip("'\"") != 'per_star_cumulative' or
                not values.get('use_wind', True) or not values.get('use_snii', True)):
            msgs.append(ValidationMsg('ERROR', 'User-selected source requires per-star wind+SNII'))
        if values.get('use_pisn', False):
            if preset != 'source_consistent':
                msgs.append(ValidationMsg('ERROR', 'P(P)ISN v4/v5 requires source_consistent'))
            try:
                def mass_window(name):
                    raw = values.get(name, '')
                    parts = raw.split(',') if isinstance(raw, str) else raw
                    return [float(str(x).strip().lower().replace('d', 'e')) for x in parts]
                lo, hi = mass_window('channel_mass_min_msun'), mass_window('channel_mass_max_msun')
                il, ih = float(values['imf_mass_min_msun']), float(values['imf_mass_max_msun'])
                good = (len(lo) == len(hi) == 5 and all(math.isfinite(x) for x in lo+hi+[il, ih])
                        and lo[0] == lo[2] == lo[4] and hi[0] == hi[2] == hi[4]
                        and 0.08 <= il <= lo[0] < hi[0] <= ih and lo[0] >= 2 and hi[0] <= 600)
            except (KeyError, TypeError, ValueError):
                good = False
            if not good:
                msgs.append(ValidationMsg('ERROR', 'P(P)ISN v4/v5 needs matching five-entry wind/SNII/PISN mass windows, nested in its IMF and source domain'))
            msgs.append(ValidationMsg('WARNING', 'P(P)ISN requires validated v4 or mixed v5 history: native checks exact source domain and ownership; v5 needs matching AGB window and single-star or explicit effective SSP accounting'))
        population = str(values.get('population_model', '')).strip("'\"")
        try:
            fraction = float(values.get('binary_fraction', 0.0))
            valid_population = ((population == 'single_star_ssp' and fraction == 0.0 and not values.get('use_snia', False)) or
                                (population == 'binary_ssp' and 0.0 < fraction <= 1.0 and values.get('use_snia', False)
                                 and values.get('use_agb', True)) or
                                (population == 'effective_ssp' and fraction == 0.0 and values.get('use_snia', False)
                                 and values.get('use_agb', True)))
        except (TypeError, ValueError):
            valid_population = False
        if not valid_population:
            msgs.append(ValidationMsg('ERROR', 'SNIa requires matching binary SSP or explicit effective_ssp (binary=0), and AGB; single-star mode requires SNIa off'))
        if population == 'effective_ssp':
            msgs.append(ValidationMsg('WARNING', 'effective_ssp requires native mixed v5 histories and an empirical full-initial-mass DTD sidecar with effective_ssp accounting; not a resolved WD/binary model'))
        if values.get('fate_map_sha256') or values.get('fate_approval_id'):
            msgs.append(ValidationMsg('ERROR', 'User-selected source must not claim an approved fate package'))

    # --- Mutual exclusion: modified gravity (max 1) ---
    mg_flags = ['use_fr', 'use_ndgp', 'use_mond',
                'use_symmetron', 'use_dilaton', 'use_galileon']
    active_mg = [f for f in mg_flags if values.get(f, False)]
    if len(active_mg) > 1:
        msgs.append(ValidationMsg('ERROR',
            'Modified gravity mutual exclusion: only 1 allowed, got: {}'.format(
                ', '.join(active_mg))))

    # --- Dependencies ---
    if values.get('hydro') and not values.get('gamma'):
        msgs.append(ValidationMsg('WARNING', 'hydro=True but gamma not set'))

    if values.get('cooling') and not values.get('z_reion'):
        msgs.append(ValidationMsg('WARNING', 'cooling=True but z_reion not set'))

    if values.get('sink') and not values.get('mseed'):
        msgs.append(ValidationMsg('WARNING', 'sink=True but Mseed not set'))

    # Active VPATH selects patch/cuRamses/pm_parameters.f90: default is True.
    if values.get('sink') and values.get('create_sinks', True):
        if not values.get('hydro') or not values.get('poisson'):
            msgs.append(ValidationMsg('ERROR',
                'sink creation requires hydro=True and poisson=True; '
                'use create_sinks=False for existing-sink-only runs'))

    dr = values.get('dr_proper', 0)
    if isinstance(dr, (int, float)) and dr > 0:
        jn = values.get('jeans_ncells', 0)
        if not jn or (isinstance(jn, (int, float)) and jn <= 0):
            msgs.append(ValidationMsg('WARNING',
                'FPR active (dr_proper={}) but jeans_ncells not set (eEOS floor needed)'.format(dr)))

    if values.get('use_sgs') and values.get('metal') and values.get('feedback_mode') == 'channel_resolved':
        msgs.append(ValidationMsg('ERROR', 'SGS energy aliases helium in the channel-resolved layout'))

    if values.get('use_sgs') and not values.get('hydro'):
        msgs.append(ValidationMsg('ERROR', 'use_sgs=True requires hydro=True (also build with NVAR=12)'))

    if values.get('sidm') and not values.get('pic'):
        msgs.append(ValidationMsg('ERROR', 'sidm=True requires pic=True'))
    sidm_error = _sidm_model_error(values)
    if sidm_error:
        msgs.append(ValidationMsg('ERROR', sidm_error))

    if values.get('use_neutrino') and not values.get('use_fftw'):
        msgs.append(ValidationMsg('WARNING', 'use_neutrino=True typically requires use_fftw=True'))

    # --- Range checks ---
    cf = values.get('courant_factor')
    if cf is not None and isinstance(cf, (int, float)):
        if cf <= 0 or cf > 1:
            msgs.append(ValidationMsg('ERROR',
                'courant_factor={} out of range (0,1]'.format(cf)))

    lmin = values.get('levelmin', 1)
    lmax = values.get('levelmax', 1)
    if isinstance(lmin, int) and isinstance(lmax, int):
        if lmin < 1 or lmin > 30:
            msgs.append(ValidationMsg('ERROR', 'levelmin={} out of range [1,30]'.format(lmin)))
        if lmax < 1 or lmax > 30:
            msgs.append(ValidationMsg('ERROR', 'levelmax={} out of range [1,30]'.format(lmax)))
        if lmax < lmin:
            msgs.append(ValidationMsg('ERROR',
                'levelmax={} < levelmin={}'.format(lmax, lmin)))

    return msgs

# ============================================================================
# Fortran Namelist Formatter
# ============================================================================

# Canonical group ordering
GROUP_ORDER = [
    'RUN_PARAMS', 'COSMO_PARAMS', 'OUTPUT_PARAMS', 'INIT_PARAMS',
    'AMR_PARAMS', 'LIGHTCONE_PARAMS', 'REFINE_PARAMS',
    'HYDRO_PARAMS', 'POISSON_PARAMS', 'PHYSICS_PARAMS', 'SINK_PARAMS', 'STELLAR_ENRICHMENT_PARAMS',
    # Optional groups (only emitted when relevant)
    'CPL_PARAMS', 'NEUTRINO_PARAMS',
    'FR_PARAMS', 'NDGP_PARAMS', 'SYMMETRON_PARAMS',
    'DILATON_PARAMS', 'GALILEON_PARAMS',
    'COUPLED_DE_PARAMS', 'EDE_PARAMS',
    'MOND_PARAMS', 'SGS_PARAMS', 'SIDM_PARAMS',
]

# Groups that are always emitted (even if empty)
ALWAYS_EMIT = {
    'RUN_PARAMS', 'OUTPUT_PARAMS', 'INIT_PARAMS', 'AMR_PARAMS',
    'LIGHTCONE_PARAMS', 'REFINE_PARAMS', 'HYDRO_PARAMS',
    'POISSON_PARAMS', 'PHYSICS_PARAMS',
}

# Groups that require a toggle to be True
GROUP_REQUIRES = {
    'SINK_PARAMS': 'sink',
    'COSMO_PARAMS': 'cosmo',
    'CPL_PARAMS': None,  # emitted if w0 or wa differ from defaults
    'NEUTRINO_PARAMS': 'use_neutrino',
    'FR_PARAMS': 'use_fR',
    'NDGP_PARAMS': 'use_nDGP',
    'SYMMETRON_PARAMS': 'use_symmetron',
    'DILATON_PARAMS': 'use_dilaton',
    'GALILEON_PARAMS': 'use_galileon',
    'COUPLED_DE_PARAMS': 'use_coupled_de',
    'EDE_PARAMS': 'use_ede',
    'MOND_PARAMS': 'use_mond',
    'SGS_PARAMS': 'use_sgs',
    'SIDM_PARAMS': 'sidm',
}


def _fmt_fortran_value(val, ftype):
    """Convert Python value to Fortran namelist string."""
    if ftype == 'bool':
        if isinstance(val, str):
            val = val.strip().lower() in ('true', '.true.', '1', 'yes', 't')
        return '.true.' if val else '.false.'
    elif ftype == 'str':
        s = str(val).strip()
        if not s:
            return None  # skip empty strings
        # Don't double-quote if already quoted
        if s.startswith("'") and s.endswith("'"):
            return s
        return "'{}'".format(s)
    elif ftype in ('int_arr', 'real_arr', 'str_arr'):
        s = str(val).strip()
        if not s:
            return None  # skip empty arrays
        return s
    elif ftype == 'int':
        if isinstance(val, float):
            val = int(val)
        return str(int(val))
    elif ftype == 'real':
        return _fmt_real(val)
    return str(val)


def _fmt_real(val):
    """Format a real number for Fortran, preserving Fortran-style notation."""
    if isinstance(val, str):
        val = val.strip()
        # Already in Fortran notation? Pass through
        if 'd' in val.lower() or 'e' in val.lower():
            return val
        try:
            val = float(val)
        except ValueError:
            return val
    if isinstance(val, int):
        val = float(val)
    if val == 0.0:
        return '0.0'
    # For very large/small values, use Fortran d notation
    av = abs(val)
    if av >= 1e6 or av < 1e-3:
        s = '{:.6e}'.format(val)
        # Clean up trailing zeros in mantissa
        m, e = s.split('e')
        m = m.rstrip('0').rstrip('.')
        if '.' not in m:
            m += '.0'
        exp = int(e)
        return '{}d{}'.format(m, exp)
    else:
        # Plain float
        s = '{:.10g}'.format(val)
        if '.' not in s:
            s += '.'
        return s


def _normalize_values(values):
    """Normalize all keys to lowercase for consistent lookup."""
    return OrderedDict((k.lower(), v) for k, v in values.items())


def apply_adaptive_balance(values, ordering):
    """Select measured spatial load balancing for the next coarse step."""
    if ordering not in ('hilbert', 'ksection'):
        raise ValueError('Adaptive balance requires hilbert or ksection.')
    return dict(values, ordering=ordering, memory_balance=False, cost_weighting=True,
                nremap=0, remap_thresh=0.05, time_balance_alpha=0.3,
                lb_timing_interval=1, lb_timing_ema_alpha=0.25)


def format_namelist(values, emit_defaults=False):
    """Generate complete Fortran namelist string from values dict."""
    values = _normalize_values(values)
    # The text/template writer treats validation messages as advisory.
    sidm_error = _sidm_model_error(values)
    if sidm_error:
        raise ValueError(sidm_error)
    # Collect parameters by group
    group_params = OrderedDict()
    for g in GROUP_ORDER:
        group_params[g] = []

    for p in PARAMS:
        if p.group not in group_params:
            group_params[p.group] = []
        val = values.get(p.name.lower())
        if val is None:
            if p.name.lower()=='radiation_transport':
                val=p.default
            elif (p.name.lower()=='gpu_hydro' and
                  (values.get('hydro_entropy_limit') or
                   str(values.get('cooling_method','original')).strip("'\"")=='grackle_neq')):
                # CUDA builds default to GPU gas hydro. These options
                # require the CPU gas update.
                val=False
            elif emit_defaults and p.default is not None:
                val = p.default
            else:
                continue
        # Preserve supplied GPU hydro and AMR interpolation choices explicitly.
        # CUDA's gpu_hydro default is True, unlike the setup database's False;
        # backend/interpolation choices must not depend on hidden build defaults.
        if not emit_defaults:
            explicit_run_choice = (p.name.lower() in ('radiation_transport','gpu_hydro') or
                                   (p.name.lower() in ('ordering','memory_balance','cost_weighting','nremap',
                                                       'lb_timing_interval','lb_timing_ema_alpha','remap_thresh')
                                    and p.name.lower() in values and values.get('time_balance_alpha')) or
                                   (values.get('delayed_cooling',False) and
                                    p.name.lower() in ('delayed_cooling_model','t_diss')) or
                                   (p.name.lower() in ('interpol_var','interpol_type') and
                                    p.name.lower() in values))
            if val == p.default and not explicit_run_choice:
                continue
        # Format the value
        fval = _fmt_fortran_value(val, p.ftype)
        if fval is None:
            continue
        group_params[p.group].append((p.name, fval))

    # Build output
    lines = []
    first = True
    for g in GROUP_ORDER:
        params = group_params.get(g, [])

        # Should we emit this group?
        if g in ALWAYS_EMIT:
            emit = True
        elif g in GROUP_REQUIRES:
            req = GROUP_REQUIRES[g]
            if req is None:
                # Emit only if there are params to write
                emit = len(params) > 0
            else:
                emit = bool(values.get(req.lower(), False))
        else:
            emit = len(params) > 0

        if not emit:
            continue

        if not first:
            lines.append('')
        first = False

        lines.append('&{}'.format(g))
        for name, fval in params:
            lines.append('{}={}'.format(name, fval))
        lines.append('/')

    return '\n'.join(lines) + '\n'

# ============================================================================
# Namelist Parser (Import)
# ============================================================================

def parse_namelist(text):
    """Parse a Fortran namelist file into a dict of {param_name: raw_string_value}.
    Returns (values_dict, group_order_list)."""
    values = OrderedDict()
    groups_seen = []

    # Remove comments (but preserve strings)
    cleaned_lines = []
    for line in text.split('\n'):
        # Simple comment removal: strip everything after ! not inside quotes
        quote = None
        result = []
        for ch in line:
            if ch in ("'", '"') and quote is None:
                quote = ch
            elif ch == quote:
                quote = None
            elif ch == '!' and quote is None:
                break
            result.append(ch)
        cleaned_lines.append(''.join(result))

    content = '\n'.join(cleaned_lines)

    # Only an unquoted slash terminates a group; absolute source paths and
    # slashes in model labels must survive import by both CLI and GUI.
    pattern = r'''&(\w+)\s*((?:'[^']*(?:''[^']*)*'|"[^"]*(?:""[^"]*)*"|[^/'"])*?)/'''
    for m in re.finditer(pattern, content, re.DOTALL):
        group_name = m.group(1).upper()
        body = m.group(2)
        groups_seen.append(group_name)

        # Parse assignments: name=value (possibly multi-line, comma-separated values)
        # We need to handle things like: m_refine=9*8.,\nivar_refine=0
        # Strategy: split on pattern `name=` but be careful with strings
        assignments = _parse_assignments(body)
        for name, raw_val in assignments:
            values[name.strip().lower()] = raw_val.strip()

    return values, groups_seen


def _parse_assignments(body):
    """Parse 'name=value' pairs from a namelist group body."""
    assignments = []
    # Tokenize: find all `identifier = ` patterns
    # We look for pattern: word = value, where value extends until next word= or end
    tokens = []
    i = 0
    chars = body
    n = len(chars)

    while i < n:
        # Skip whitespace
        while i < n and chars[i] in ' \t\n\r':
            i += 1
        if i >= n:
            break

        # Try to match identifier=
        m = re.match(r'([a-zA-Z_]\w*(?:\(\d+\))?)\s*=', chars[i:])
        if m:
            name = m.group(1)
            i += m.end()
            # Now collect value until next `identifier=` or end
            val_start = i
            while i < n:
                # Check if we're at a new assignment
                m2 = re.match(r'\s+([a-zA-Z_]\w*(?:\(\d+\))?)\s*=', chars[i:])
                if m2:
                    # Check it's not inside a string
                    # Simple heuristic: count quotes before this position
                    preceding = chars[val_start:i]
                    if preceding.count("'") % 2 == 0:
                        break
                i += 1
            val = chars[val_start:i].strip().rstrip(',').strip()
            assignments.append((name, val))
        else:
            i += 1

    return assignments


def import_to_values(raw_parsed):
    """Convert raw parsed string values to typed Python values using PARAM_BY_NAME."""
    values = OrderedDict()
    for name, raw in raw_parsed.items():
        pdef = PARAM_BY_NAME.get(name)
        if pdef is None:
            # Unknown parameter - keep as string
            values[name] = raw
            continue
        check_sidm_macro_input(name, raw)
        values[name] = _parse_value(raw, pdef.ftype)
    return values


def _parse_value(raw, ftype):
    """Parse a raw string value into a Python type."""
    raw = raw.strip()
    if ftype == 'bool':
        return raw.lower() in ('.true.', 'true', '1', 't', 'yes')
    elif ftype == 'int':
        try:
            return int(float(raw))
        except (ValueError, TypeError):
            return raw
    elif ftype == 'real':
        # Handle Fortran d notation
        raw_clean = raw.lower().replace('d', 'e')
        try:
            return float(raw_clean)
        except (ValueError, TypeError):
            return raw
    elif ftype == 'str':
        return raw.strip("'\"")
    elif ftype in ('int_arr', 'real_arr', 'str_arr'):
        return raw
    return raw

# ============================================================================
# Interactive TUI
# ============================================================================

def get_sections():
    """Get ordered list of unique sections."""
    seen = set()
    sections = []
    for p in PARAMS:
        if p.section not in seen:
            seen.add(p.section)
            sections.append(p.section)
    return sections


def _eval_condition(cond, values):
    """Evaluate a simple visibility condition against current values."""
    if not cond:
        return True
    cond = cond.strip()

    # Handle simple comparisons: "param==value", "param>0", "param=='str'"
    for op in ['==', '!=', '>=', '<=', '>', '<']:
        if op in cond:
            parts = cond.split(op, 1)
            if len(parts) == 2:
                param_name = parts[0].strip()
                expected = parts[1].strip()
                actual = values.get(param_name.lower())
                if actual is None:
                    # Check defaults
                    pdef = PARAM_BY_NAME.get(param_name.lower())
                    if pdef:
                        actual = pdef.default
                    else:
                        return False

                # Parse expected value
                if expected.lower() in ('true', '.true.'):
                    expected_val = True
                elif expected.lower() in ('false', '.false.'):
                    expected_val = False
                elif expected.startswith("'") and expected.endswith("'"):
                    expected_val = expected.strip("'")
                else:
                    try:
                        expected_val = float(expected)
                        if expected_val == int(expected_val):
                            expected_val = int(expected_val)
                    except ValueError:
                        expected_val = expected

                if op == '==':
                    return actual == expected_val
                elif op == '!=':
                    return actual != expected_val
                elif op == '>':
                    try:
                        return float(actual) > float(expected_val)
                    except (ValueError, TypeError):
                        return False
                elif op == '<':
                    try:
                        return float(actual) < float(expected_val)
                    except (ValueError, TypeError):
                        return False
                elif op == '>=':
                    try:
                        return float(actual) >= float(expected_val)
                    except (ValueError, TypeError):
                        return False
                elif op == '<=':
                    try:
                        return float(actual) <= float(expected_val)
                    except (ValueError, TypeError):
                        return False
    return True


def interactive_edit(values):
    """Interactive section-by-section parameter editing."""
    sections = get_sections()

    print('\n--- Editing parameters (section by section) ---')
    print("  Type 'param=value' to change, Enter to keep, 'n' for next section, 'q' to finish\n")

    for section in sections:
        # Collect visible params for this section
        visible = []
        for p in PARAMS:
            if p.section != section:
                continue
            if not _eval_condition(p.visible_when, values):
                continue
            visible.append(p)

        if not visible:
            continue

        print('--- {} ---'.format(section))
        for p in visible:
            val = values.get(p.name.lower())
            if val is None:
                val = p.default
            # Display
            display_val = _fmt_display(val, p.ftype)
            desc = '  # {}'.format(p.desc) if p.desc else ''
            if p.choices:
                desc += '  [{}]'.format('|'.join(str(c) for c in p.choices))
            print('  {:<25s} = {}{}'.format(p.name, display_val, desc))

        while True:
            try:
                inp = input('> ').strip()
            except (EOFError, KeyboardInterrupt):
                print()
                return values

            if inp == '' or inp.lower() == 'n':
                break
            if inp.lower() == 'q':
                return values

            # Parse param=value
            if '=' not in inp:
                print("  (Use 'param=value' format, 'n' for next, 'q' to finish)")
                continue

            eq_pos = inp.index('=')
            pname = inp[:eq_pos].strip().lower()
            pval = inp[eq_pos+1:].strip()

            # Find param definition
            pdef = PARAM_BY_NAME.get(pname)
            if pdef is None:
                # Allow arbitrary params
                values[pname] = pval
                print('  {} = {} (custom parameter)'.format(pname, pval))
                continue

            # Validate choices
            if pdef.choices:
                clean_val = pval.strip("'\"")
                if clean_val not in [str(c) for c in pdef.choices]:
                    print('  Invalid choice. Options: {}'.format(pdef.choices))
                    continue

            # Parse and set
            try:
                check_sidm_macro_input(pname, pval)
            except ValueError as exc:
                print('  {}'.format(exc))
                continue
            typed_val = _parse_value(pval, pdef.ftype)
            values[pname] = typed_val
            print('  {} = {}'.format(pname, _fmt_display(typed_val, pdef.ftype)))

        print()

    return values


def _fmt_display(val, ftype):
    """Format a value for display."""
    if ftype == 'bool':
        if isinstance(val, str):
            val = val.strip().lower() in ('true', '.true.', '1', 'yes', 't')
        return '.true.' if val else '.false.'
    elif ftype == 'str':
        return "'{}'".format(val) if val else "''"
    elif ftype in ('int_arr', 'real_arr', 'str_arr'):
        return str(val) if val else '(empty)'
    elif ftype == 'real':
        return _fmt_real(val) if val is not None else '0.0'
    elif ftype == 'int':
        return str(int(val)) if val is not None else '0'
    return str(val)


def show_review(values):
    """Show final namelist review before writing."""
    print('\n' + '='*60)
    print('FINAL NAMELIST REVIEW')
    print('='*60)
    output = format_namelist(values)
    print(output)

    # Run validation
    msgs = validate_params(values)
    if msgs:
        print('--- Validation Messages ---')
        for m in msgs:
            print('  {}'.format(m))
        print()

    return output

# ============================================================================
# CLI
# ============================================================================

def list_presets():
    """Print available presets."""
    print('\nAvailable presets:')
    for i, (name, info) in enumerate(PRESETS.items(), 1):
        print('  [{}] {:<20s} - {}'.format(i, name, info['desc']))
    print()


def main():
    parser = argparse.ArgumentParser(
        description='RAMSES Namelist Generator',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  %(prog)s                                         # Interactive mode
  %(prog)s --preset hr5_production -o cosmo.nml     # Non-interactive
  %(prog)s --import old.nml -o new.nml              # Import & re-export
  %(prog)s --import old.nml                         # Import & interactive edit
  %(prog)s --import old.nml --no-dust --no-ray --no-uvb --no-agn -o lean.nml
  %(prog)s --import hydro.nml --nspecies basic --grackle-data-file rates.h5 -o basic.nml
  %(prog)s --import hydro_base.nml --hydro --no-ray --no-dust -o hydro.nml
  %(prog)s --list-presets                            # Show presets
""")
    parser.add_argument('--preset', '-p', help='Use preset (name or number)')
    parser.add_argument('--output', '-o', help='Output namelist file')
    parser.add_argument('--import-nml', '--import', dest='import_nml',
                        help='Import existing namelist file')
    parser.add_argument('--list-presets', action='store_true',
                        help='List available presets')
    parser.add_argument('--non-interactive', '-n', action='store_true',
                        help='Skip interactive editing')
    parser.add_argument('--emit-defaults', action='store_true',
                        help='Emit all parameters including defaults')
    run_group = parser.add_mutually_exclusive_group()
    run_group.add_argument('--dmo', action='store_true',
                           help='Force cosmological dark-matter-only settings')
    run_group.add_argument('--hydro', action='store_true',
                           help='Force cosmological hydro settings')
    parser.add_argument('--no-dust', action='store_true',
                        help='Force dust mass, dust submodels and IR dust feedback off')
    parser.add_argument('--no-ray', action='store_true',
                        help='Disable local radiation transport; keep the UV background independent')
    parser.add_argument('--no-uvb', action='store_true',
                        help='Disable the metagalactic UV background independently of local radiation transport')
    parser.add_argument('--no-agn', action='store_true',
                        help='Disable the whole sink module, including non-AGN sinks, accretion, jets and sink IR feedback')
    parser.add_argument('--nspecies', choices=('basic',),
                        help='Select the basic nine-species Grackle non-equilibrium network')
    parser.add_argument('--hydro-entropy-limit', action='store_true',
                        help='Use conservative entropy limiting with CPU gas hydro')
    parser.add_argument('--grackle-data-file',
                        help='Grackle HDF5 rate/UV table for --nspecies basic')

    args = parser.parse_args()

    if args.dmo and args.hydro_entropy_limit:
        parser.error('--hydro-entropy-limit requires a hydro run')
    if args.dmo and args.nspecies:
        parser.error('--dmo and --nspecies basic are incompatible')
    if args.grackle_data_file and args.dmo:
        parser.error('--grackle-data-file is not used by DMO')
    if args.grackle_data_file and not args.nspecies:
        parser.error('--grackle-data-file requires --nspecies basic')

    if args.list_presets:
        list_presets()
        return 0

    values = OrderedDict()

    # --- Import existing namelist ---
    if args.import_nml:
        path = args.import_nml
        if not os.path.isfile(path):
            print('Error: file not found: {}'.format(path), file=sys.stderr)
            return 1
        with open(path, 'r') as f:
            text = f.read()
        raw_parsed, _ = parse_namelist(text)
        try:
            values = import_to_values(raw_parsed)
        except ValueError as exc:
            print('Invalid namelist: {}'.format(exc), file=sys.stderr)
            return 1
        print('Imported {} parameters from {}'.format(len(values), path))

    # --- Apply preset ---
    if args.preset:
        preset_name = args.preset
        # Allow numeric selection
        if preset_name.isdigit():
            idx = int(preset_name) - 1
            names = list(PRESETS.keys())
            if 0 <= idx < len(names):
                preset_name = names[idx]
            else:
                print('Error: preset index {} out of range'.format(args.preset),
                      file=sys.stderr)
                return 1
        if preset_name not in PRESETS:
            print('Error: unknown preset "{}". Use --list-presets'.format(preset_name),
                  file=sys.stderr)
            return 1
        preset = PRESETS[preset_name]
        print('Using preset: {} - {}'.format(preset_name, preset['desc']))
        for k, v in preset['values'].items():
            values[k.lower()] = v

    # --- Interactive mode ---
    is_interactive = not args.non_interactive and sys.stdin.isatty()

    if is_interactive and not args.preset and not args.import_nml:
        # Show preset selection
        print('\n=== RAMSES Namelist Generator ===')
        print('Select preset:')
        for i, (name, info) in enumerate(PRESETS.items(), 1):
            print('  [{}] {:<20s} - {}'.format(i, name, info['desc']))
        print('  [{}] {:<20s} - {}'.format(len(PRESETS)+1, 'blank', 'Start from scratch'))

        try:
            choice = input('> ').strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return 0

        if choice.isdigit():
            idx = int(choice) - 1
            names = list(PRESETS.keys())
            if 0 <= idx < len(names):
                preset_name = names[idx]
                preset = PRESETS[preset_name]
                print('Using preset: {} - {}'.format(preset_name, preset['desc']))
                for k, v in preset['values'].items():
                    values[k] = v
            elif idx == len(names):
                print('Starting from scratch...')
            else:
                print('Invalid choice, starting from scratch...')
        elif choice in PRESETS:
            preset = PRESETS[choice]
            print('Using preset: {} - {}'.format(choice, preset['desc']))
            for k, v in preset['values'].items():
                values[k] = v

    if is_interactive and not args.non_interactive:
        values = interactive_edit(values)

    shortcuts = {
        'dmo': args.dmo,
        'hydro': args.hydro,
        'hydro_entropy_limit': args.hydro_entropy_limit,
        'no_dust': args.no_dust,
        'no_ray': args.no_ray,
        'no_uvb': args.no_uvb,
        'no_agn': args.no_agn,
        'nspecies': args.nspecies,
        'grackle_data_file': args.grackle_data_file,
    }
    chosen = []
    if args.dmo:
        chosen.append('--dmo')
    if args.hydro:
        chosen.append('--hydro')
    if args.hydro_entropy_limit:
        chosen.append('--hydro-entropy-limit')
    if args.no_dust:
        chosen.append('--no-dust')
    if args.no_ray:
        chosen.append('--no-ray')
    if args.no_uvb:
        chosen.append('--no-uvb')
    if args.no_agn:
        chosen.append('--no-agn')
    if args.nspecies:
        chosen.append('--nspecies {}'.format(args.nspecies))
    if args.grackle_data_file:
        chosen.append('--grackle-data-file {}'.format(args.grackle_data_file))
    if any(value for value in shortcuts.values()):
        values = apply_simple_physics_options(values, **shortcuts)
        print('Applied simple physics options: {}'.format(', '.join(chosen)))

    # --- Generate output ---
    try:
        output = show_review(values)
    except ValueError as exc:
        print('Invalid namelist: {}'.format(exc), file=sys.stderr)
        return 1
    if any(msg.level == 'ERROR' for msg in validate_params(values)):
        print('Refusing to write an invalid namelist.', file=sys.stderr)
        return 1

    # --- Write file ---
    if args.output:
        outpath = args.output
    elif is_interactive:
        default_name = 'cosmo.nml'
        try:
            inp = input('Write to file [{}]: '.format(default_name)).strip()
        except (EOFError, KeyboardInterrupt):
            print()
            return 0
        outpath = inp if inp else default_name
    else:
        # Non-interactive, no output specified -> stdout
        return 0

    if chosen:
        output = '! Simple physics options: {}\n'.format(' '.join(chosen)) + output
    with open(outpath, 'w') as f:
        f.write(output)
    print('Written: {}'.format(outpath))
    return 0


if __name__ == '__main__':
    sys.exit(main() or 0)
