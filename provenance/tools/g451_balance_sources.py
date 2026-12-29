"""Generate two private compilation units for the G451 step-480 benchmark only."""
import json
from pathlib import Path
import sys


def replace(text, before, after):
    assert text.count(before) == 1, before
    return text.replace(before, after)


def counts(data, label):
    by_level = data["trials"][label]["first"]["per_level"]
    assert set(map(int, by_level)) == set(range(1, 13))
    rows = []
    for l in range(1, 13):
        v = by_level[str(l)]["per_rank"]
        assert len(v) == 16 and min(v) >= 0
        for j in (0, 8):
            rows.append("       " + ",".join(map(str, v[j:j+8])))
    return ", &\n".join(rows)


def restore(text, data):
    decl = """  integer :: g451_flag,g451_sum
  logical :: g451_trial
  integer,parameter :: g451_saved(16,12)=reshape([ &
%s ],[16,12])
  integer,parameter :: g451_balanced(16,12)=reshape([ &
%s ],[16,12])
""" % (counts(data, "saved"), counts(data, "hist16"))
    line = "  integer :: owned_grid_count, owned_grid_first"
    text = replace(text, line, decl + line)
    line = "  if(preserve_hilbert .or. ncpu_file /= ncpu .or. trim(ordering_file) /= trim(ordering)) then"
    text = replace(text, line, """  ! Dedicated test binary. Fail closed on other restart configurations.
  call get_environment_variable('RAR_G451_TRIAL',preserve_env,status=hdf5_attr_status)
  if(hdf5_attr_status/=0.or.(trim(preserve_env)/='0'.and.trim(preserve_env)/='1'))call hdf5_restart_abort
  g451_trial=trim(preserve_env)=='1'
  g451_flag=merge(1,0,g451_trial)
  call MPI_ALLREDUCE(g451_flag,g451_sum,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  if(info/=MPI_SUCCESS.or.g451_sum/=ncpu*g451_flag)call hdf5_restart_abort
  if(.not.qh_checkpoint_restored.or..not.preserve_hilbert.or..not.use_mond.or.extend_qumond_level.or. &
       ncpu/=16.or.nstep_coarse/=480.or.nstepmax/=484.or.levelmin/=8.or.nlevelmax/=20.or. &
       nlevelmax_header/=20.or.nrestart/=3.or..not.rar_composite_birth)call hdf5_restart_abort
  if(myid==1)write(*,'(A,1X,I0)') 'RAR_G451_TRIAL_V1',g451_flag
""" + line)
    text = replace(text, "if(preserve_hilbert) then\n        if(myid==1) write(*,*) 'HDF5: streaming",
                   "if(g451_trial)then\n        if(myid==1)write(*,*) 'HDF5: trial streaming redistribution'\n"
                   "     else if(preserve_hilbert) then\n        if(myid==1) write(*,*) 'HDF5: streaming")
    # Retain the saved rank count, header/bounds checks and no forced load_balance.
    line = """        allocate(varcpu_domain_load(ndomain))
        varcpu_domain_load = 0_8
     else if(ordering /= 'ksection') then"""
    text = replace(text, line, """        if(ndomain/=16)call hdf5_restart_abort
        order_all_min=0.0_qdp
        order_all_max=2.0_qdp**63
        do i=0,ndomain
           if(bound_key(i)/=real(i,qdp)*order_all_max/16.0_qdp)call hdf5_restart_abort
        enddo
        if(.not.g451_trial)then
           allocate(varcpu_domain_load(ndomain))
           varcpu_domain_load=0_8
        endif
     endif
     if(g451_trial)then""")
    line = "        call hilbert_bounds_from_hist(varcpu_hist, varcpu_nbin, varcpu_total_grids)"
    text = replace(text, line, """        if(varcpu_total_grids/=6928501_8.or.varcpu_nbin/=65536)call hdf5_restart_abort
""" + line)
    return replace(text, "        if(preserve_hilbert) owned_grid_count = ngrid_per_cpu(myid)", """        owned_grid_count=0
        if(ilevel<=12)then
           if(any(ngrid_per_cpu/=g451_saved(:,ilevel)))call hdf5_restart_abort
           owned_grid_count=merge(g451_balanced(myid,ilevel),g451_saved(myid,ilevel),g451_trial)
        else if(ngrid_total/=0)then
           call hdf5_restart_abort
        endif""")


def sample(text):
    # Every publication has a distinct ID, including repeated clocks after AMR.
    line = "    integer::i,j,k,lev,ids(nvector),ierr,iterations(2),cell,export_status,unit,guess_status,sample_stride"
    text = replace(text, line, line.removesuffix(",sample_stride") + """
    integer,save::g451_pass=0
    integer(i8b)::g451_ijk(3),g451_hash""")
    return replace(text, """       sample_stride=max(1,(mesh%n+255)/256)
       do i=1,mesh%n,sample_stride
          write(*,'(A,2(1X,I0),1X,ES24.16E3,1X,I0,9(1X,ES24.16E3))') &
               'RAR_QUMOND_GUESS_SAMPLE_V1',nstep_coarse,source_generation,t,mesh%level(i), &""",
                   """       g451_pass=g451_pass+1
       do i=1,mesh%n
          ! Unit periodic box. Select by cell centre, independent of rank and file order.
          g451_ijk=nint(mesh%center(:,i)*2097152.0_dp,kind=i8b)
          g451_hash=dot_product(g451_ijk,[73856093_i8b,19349663_i8b,83492791_i8b])
          if(mod(g451_hash,12289_i8b)/=0)cycle
          write(*,'(A,3(1X,I0),1X,ES24.16E3,1X,I0,9(1X,ES24.16E3))') &
               'RAR_G451_SPATIAL_V1',g451_pass,nstep_coarse,source_generation,t,mesh%level(i), &""")


src = Path(sys.argv[1])
Path("restore_hdf5.f90").write_text(restore((src/"restore_hdf5.f90").read_text(),
                                           json.loads(Path("counts.json").read_text())))
Path("qumond_composite_runtime.f90").write_text(sample((src/"qumond_composite_runtime.f90").read_text()))
