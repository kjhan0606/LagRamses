! Link against the AMR module objects in bin with OpenMP enabled.
program test_spatial_work
  use amr_commons
  implicit none
  integer :: i,j
  integer(kind=8) :: total
  real(dp) :: residual
  myid=1
  allocate(headl(1,2),numbl(1,2),next(3))
  headl(1,:)=[1,2]
  numbl(1,:)=[2,1]
  next=[3,0,0]
  memory_balance=.false.
  cost_weighting=.true.
  time_balance_alpha=0.5d0
  lb_timing_interval=1
  work_weight_grid=10*twotondim
  do i=1,2
     residual=0d0
     ordering=merge('hilbert ','ksection',i==1)
     if(.not.lb_spatial_enabled())error stop 'missing spatial mode'
     if(lb_leaf_cost(1,1,0,0,2_8,residual)/=20_8)error stop 'cold start'
     call lb_reserve_grids(3)
     call lb_observe_grids(1,10d0,0.5d0)
     if(any(lb_grid_ratio/=[1.5d0,1d0,1.5d0]))error stop 'clamp, EMA or level isolation'
     if(lb_leaf_cost(3,1,0,0,2_8,residual)/=25_8)error stop 'work plus subcycles'
     call lb_observe_grids(2,0d0,1d0)
     if(lb_leaf_cost(2,2,0,0,2_8,residual)/=15_8)error stop 'lower limit'
     call lb_reserve_grids(4)
     if(any(lb_grid_ratio/=[1.5d0,.5d0,1.5d0,1d0]))error stop 'capacity growth'
     ! Each leaf contributes 10.075, so eight must round to 81, not 80.
     lb_grid_ratio(1)=1.025d0
     time_balance_alpha=0.3d0
     residual=0d0
     total=0_8
     do j=1,twotondim
        total=total+lb_leaf_cost(1,1,0,0,1_8,residual)
     enddo
     if(total/=nint(10.075d0*twotondim,kind=8))error stop 'sub-integer spatial signal lost'
     time_balance_alpha=0d0
     if(lb_leaf_cost(1,1,0,0,2_8,residual)/=20_8)error stop 'analytic fallback'
     time_balance_alpha=0.5d0
     memory_balance=.true.
     if(lb_spatial_enabled())error stop 'memory mode'
     if(lb_leaf_cost(1,1,0,0,2_8,residual)/=domain_leaf_cost(0,0,2_8,1d0))error stop 'memory fallback'
     memory_balance=.false.
     deallocate(lb_grid_ratio)
  enddo
  print *, 'SPATIAL_WORK_PASS'
end program test_spatial_work
