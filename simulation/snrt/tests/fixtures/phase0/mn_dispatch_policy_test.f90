! Exercise the real M_N dispatcher with a deliberately unavailable stream.
! No CUDA hardware or RAMSES state is needed for this prelaunch policy test.
program mn_dispatch_policy_test
  use snrt_runtime_backend
  use snrt_moment_transport
  use snrt_moment_dispatch
  implicit none
  type(mn_basis) :: b
  type(mn_angular_replay) :: replay
  real(mn_dp),allocatable :: angular(:,:),moments(:,:),input(:,:),projected(:,:),cache(:,:),warm(:,:)
  real(mn_dp),allocatable :: harmonic(:,:),flux(:,:)
  real(mn_dp) :: weight(1),direction(3,1),left(4,1,1),right(4,1,1),geometry(5,1)
  real(mn_dp) :: tensor(4,4)
  integer, parameter :: batch_cells=513
  integer :: status,order,i,q,slot
  ! Actual source-bearing AMR tails. A finite entropy solution must not
  ! be rejected solely because roundoff in the compact coefficients
  ! prevents a direct replay at the original moment tolerance.
  real(mn_dp),parameter :: stellar_tail(36,4)=reshape([ &
       5.2597857137197264E-032_mn_dp, 8.8076667467478022E-033_mn_dp, 5.9858633992545350E-032_mn_dp, &
       -5.9858634017345334E-032_mn_dp, -5.6895059403134517E-032_mn_dp, 1.2728508217602621E-032_mn_dp, &
       -1.2728508269028493E-032_mn_dp, 2.1979340527975517E-042_mn_dp, -7.6337149184952068E-032_mn_dp, &
       -1.9256344278342878E-032_mn_dp, -5.3439557802304512E-032_mn_dp, 5.3439557719938969E-032_mn_dp, &
       -3.2968249520450835E-042_mn_dp, -1.9186490879346970E-032_mn_dp, -3.9375445131905312E-032_mn_dp, &
       -3.9375445159402921E-032_mn_dp, 5.4047919826272606E-032_mn_dp, -2.2838692931993237E-032_mn_dp, &
       2.2838692812933295E-032_mn_dp, -1.1466358670155851E-041_mn_dp, 6.1940126329019133E-032_mn_dp, &
       -1.1222157192838189E-032_mn_dp, -1.1222157199885293E-032_mn_dp, -3.0135351117483731E-032_mn_dp, &
       -4.5266059899617120E-041_mn_dp, 2.9995065478489052E-032_mn_dp, 4.8608072821384998E-032_mn_dp, &
       -4.8608072979785324E-032_mn_dp, -1.5749781922018681E-041_mn_dp, 3.0972528087888375E-032_mn_dp, &
       2.9999366709835573E-032_mn_dp, 2.9999366732807130E-032_mn_dp, -9.4963505486418541E-033_mn_dp, &
       -1.4785907921654753E-041_mn_dp, -5.0084459935569526E-033_mn_dp, 5.0084458917644337E-033_mn_dp, &
       1.8577406189618610E-070_mn_dp, 3.4843791610006044E-071_mn_dp, -3.2153644886068084E-072_mn_dp, &
       -1.7991027102900078E-070_mn_dp, 1.0398174720292478E-070_mn_dp, -7.8339215105402146E-071_mn_dp, &
       1.5628544620916396E-070_mn_dp, -1.5939955967145491E-070_mn_dp, -4.1031588973668182E-071_mn_dp, &
       2.9491655530152916E-070_mn_dp, -8.5872646186702752E-071_mn_dp, -3.8359292250572331E-071_mn_dp, &
       2.1677451192094953E-070_mn_dp, 6.2414698613146180E-071_mn_dp, -6.4853712768588353E-071_mn_dp, &
       1.5115773161229487E-070_mn_dp, 8.8678106636519417E-071_mn_dp, -9.5368310540334561E-071_mn_dp, &
       -2.0674048010559697E-070_mn_dp, -3.8038289885659654E-071_mn_dp, -1.9668240925032759E-072_mn_dp, &
       8.1502433233837511E-071_mn_dp, -2.1215921640719404E-070_mn_dp, 1.3513198768765106E-070_mn_dp, &
       7.8016646109569102E-071_mn_dp, 8.6999767372461948E-071_mn_dp, -1.6368783309484307E-070_mn_dp, &
       1.0707377192907148E-070_mn_dp, -7.8297083506394005E-071_mn_dp, -7.6339835563512872E-072_mn_dp, &
       -5.6987505207039893E-071_mn_dp, 1.0577153351216575E-070_mn_dp, -2.0246101777951939E-070_mn_dp, &
       -1.1688233430886035E-070_mn_dp, 8.7948044441222341E-071_mn_dp, -1.1504260476418173E-070_mn_dp, &
       2.17641036368974775E-078_mn_dp, 3.39126343206506490E-078_mn_dp, -5.35959421476115496E-079_mn_dp, &
       6.19609484399276603E-079_mn_dp, 3.76331408562995399E-078_mn_dp, -1.05676905929095810E-078_mn_dp, &
       7.47308245984373386E-079_mn_dp, -4.06056842251920886E-079_mn_dp, -1.72103633182621746E-079_mn_dp, &
       4.04678576352255953E-078_mn_dp, -1.56206635178114496E-078_mn_dp, 3.70148429027316161E-079_mn_dp, &
       -4.09609743578222175E-079_mn_dp, -2.46321194303667204E-079_mn_dp, 1.48341035214438008E-079_mn_dp, &
       -4.41572732631936254E-079_mn_dp, 4.61380008586923720E-078_mn_dp, -2.12653533932621957E-078_mn_dp, &
       -6.32542144050308321E-081_mn_dp, 1.08914426306031862E-079_mn_dp, -1.95145645052807583E-079_mn_dp, &
       1.91836455281026772E-079_mn_dp, -5.97327677042172957E-079_mn_dp, 4.41309925137665039E-079_mn_dp, &
       2.16703081713803026E-079_mn_dp, 5.27929681252181704E-078_mn_dp, -2.83771056440029277E-078_mn_dp, &
       1.66802140875974740E-079_mn_dp, 8.40277807642330038E-079_mn_dp, -1.18043542428317348E-079_mn_dp, &
       6.59932854189533365E-080_mn_dp, -2.91339027605755875E-079_mn_dp, 6.72457072237188435E-079_mn_dp, &
       3.27432354892080425E-079_mn_dp, -2.94851889115627297E-079_mn_dp, 3.69717066416645482E-079_mn_dp, &
       6.44345856422549576E-078_mn_dp, 1.02936723752497674E-077_mn_dp, -1.92624059034094473E-078_mn_dp, &
       1.32105195390151831E-078_mn_dp, 1.18531983269789082E-077_mn_dp, -2.89531912683940098E-078_mn_dp, &
       2.62363934684171301E-078_mn_dp, 9.54648892919771207E-079_mn_dp, -4.89871743903093934E-079_mn_dp, &
       1.29940452551359899E-077_mn_dp, -2.88192931257449471E-078_mn_dp, 3.90735240734939810E-078_mn_dp, &
       1.08942175075404970E-078_mn_dp, -8.30488160256944260E-079_mn_dp, -9.54966295430209986E-079_mn_dp, &
       3.36505912111170795E-079_mn_dp, 1.45928630996908445E-077_mn_dp, -2.95191409030183865E-078_mn_dp, &
       5.33957509754370409E-078_mn_dp, 1.63256238138094101E-079_mn_dp, -9.84388476587514976E-079_mn_dp, &
       -1.28257484757179247E-078_mn_dp, 4.75540907582784964E-079_mn_dp, 9.72642659863434094E-079_mn_dp, &
       -4.69216096413179312E-079_mn_dp, 1.62624982312700901E-077_mn_dp, -4.27167770574086073E-078_mn_dp, &
       7.11824625420663316E-078_mn_dp, -1.15222711650213494E-078_mn_dp, -1.17761142095166409E-078_mn_dp, &
       -5.96695236173816973E-079_mn_dp, 2.95043879584357322E-079_mn_dp, 1.47542807091006940E-078_mn_dp, &
       -7.11912485286150351E-079_mn_dp, -8.15536628138907362E-079_mn_dp, 6.54189165276964832E-079_mn_dp ],[36,4])

  call mn_initialize(b,5,status)
  if(status/=mn_ok.or.b%nq/=384.or.b%nm/=36)stop 1
  allocate(angular(b%nq,2),moments(b%nm,2),input(b%nm,2),projected(b%nm,2), &
       cache(b%nm+1,2),warm(b%nm-1,2),harmonic(b%nm,1),flux(b%nm,1))
  angular=1;input=0;warm=0;harmonic=0;harmonic(1,1)=1
  weight=1;direction=0;direction(1,1)=1;left=0;right=0
  left(1,1,1)=1;geometry(:,1)=[1d0,1d0,0d0,0d0,1d0]

  call mn_dispatch_initialize(status)
  if(status/=0)stop 2
  call mn_dispatch_closure(b,input,projected,cache,warm,status)
  if(status/=7.or.mn_cpu_closures/=0.or.mn_gpu_closures/=0)stop 3
  call mn_dispatch_project(b,angular,moments,status)
  if(status/=7)stop 4
  call mn_dispatch_flux(harmonic,weight,direction,left,right,geometry,flux,status)
  if(status/=7.or.mn_cpu_faces/=0.or.mn_gpu_faces/=0)stop 5

  test_choice=0
  call mn_dispatch_initialize(status)
  if(status/=0)stop 6
  warm=3
  call mn_dispatch_closure(b,input,projected,cache,warm,status,angular_out=angular)
  if(status/=0.or.mn_cpu_closures/=2.or.any(projected/=0).or.any(cache/=0).or. &
       any(warm/=3).or.any(angular/=0))stop 7
  input(1,2)=1
  warm(:,2)=0
  call mn_dispatch_closure(b,input,projected,cache,warm,status,angular_out=angular)
  if(status/=0.or.mn_cpu_closures/=4.or.any(projected(:,1)/=0).or.any(cache(:,1)/=0).or. &
       any(warm(:,1)/=3).or.any(angular(:,1)/=0).or.abs(projected(1,2)-1d0)>1d-12.or. &
       any(angular(:,2)<=0))stop 11
  input(1,2)=-1
  call mn_dispatch_closure(b,input,projected,cache,warm,status)
  if(status/=mn_bad_input)stop 12
  angular=1
  call mn_dispatch_project(b,angular,moments,status)
  if(status/=0.or.abs(moments(1,1)-1d0)>1d-12)stop 8
  call mn_dispatch_flux(harmonic,weight,direction,left,right,geometry,flux,status)
  if(status/=0.or.mn_cpu_faces/=1.or.abs(flux(1,1)-1d0)>1d-12)stop 9
  deallocate(angular,moments,input,projected,cache,warm,harmonic,flux)
  test_choice=1;test_threads=4
  do order=1,5
    call mn_initialize(b,order,status)
    if(status/=0)stop 13
    allocate(angular(b%nq,64),moments(b%nm,64),input(b%nm,64),projected(b%nm,64), &
         cache(b%nm+1,64),warm(b%nm-1,64))
    input=0;input(1,:)=1;warm=0
    call mn_dispatch_initialize(status)
    if(status/=0)stop 14
    call mn_dispatch_closure(b,input,projected,cache,warm,status,angular_out=angular)
    if(status/=0.or.mn_cpu_closures/=64.or.mn_gpu_closures/=0.or. &
         maxval(abs(projected-input))>1d-10.or.any(angular<=0))stop 15
    call mn_dispatch_project(b,angular,moments,status)
    if(status/=0.or.maxval(abs(moments-input))>1d-10)stop 16
    call mn_stress_tensor(b,input(:,1),tensor,status)
    if(status/=0.or.abs(tensor(1,1)-1d0)>1d-12.or. &
         abs(sum([tensor(2,2),tensor(3,3),tensor(4,4)])-1d0)>1d-12)stop 17
    deallocate(angular,moments,input,projected,cache,warm)
  enddo
  allocate(input(b%nm,size(stellar_tail,2)),projected(b%nm,size(stellar_tail,2)), &
       cache(b%nm+1,size(stellar_tail,2)),warm(b%nm-1,size(stellar_tail,2)), &
       angular(b%nq,size(stellar_tail,2)),moments(b%nm,size(stellar_tail,2)))
  input=stellar_tail;warm=0
  call mn_dispatch_closure_replay(b,input,projected,cache,warm,status,replay=replay)
  if(status/=mn_ok)stop 24
  do i=1,size(stellar_tail,2)
     slot=replay%slot(i)
     if(slot>0)then
        if(cache(b%nm+1,i)>=0)stop 25
        angular(:,i)=replay%angular(:,slot)
     else
        if(cache(b%nm+1,i)<=0)stop 26
        do q=1,b%nq
           angular(q,i)=input(1,i)*exp(dot_product(cache(1:b%nm-1,i), &
                b%harmonic(2:,q)-input(2:,i)/input(1,i))-cache(b%nm,i))/cache(b%nm+1,i)
        enddo
     endif
     if(any(angular(:,i)<0))stop 27
     call mn_project(b,angular(:,i),moments(:,i),status)
     if(status/=mn_ok.or.maxval(abs((moments(:,i)-input(:,i))/input(1,i)))>2.01d-12)stop 28
     if(maxval(abs((moments(:,i)-projected(:,i))/input(1,i)))>1d-13)stop 29
     print '(A,I0,A,ES25.17E3)','M_N_STELLAR_TAIL vector=',i, &
          ' residual=',maxval(abs((moments(:,i)-input(:,i))/input(1,i)))
  enddo
  deallocate(input,projected,cache,warm,angular,moments)
  ! A rank with four OpenMP workers and one stream must process all three
  ! CUDA tiles without treating a different worker's lease as device failure.
  test_choice=2
  lease_enabled=.true.
  allocate(input(b%nm,batch_cells),projected(b%nm,batch_cells),cache(b%nm+1,batch_cells), &
       warm(b%nm-1,batch_cells),angular(b%nq,batch_cells),moments(b%nm,batch_cells))
  input=0;warm=0;angular=0
  do i=1,batch_cells
    input(1,i)=real(i,mn_dp)
    angular(1,i)=input(1,i)
  enddo
  call mn_dispatch_initialize(status)
  if(status/=0)stop 18
  call mn_dispatch_closure(b,input,projected,cache,warm,status)
  if(status/=0.or.mn_gpu_closures/=batch_cells.or.mn_cpu_closures/=0.or.any(projected/=input))stop 19
  if(leases/=3.or.releases/=3.or.stream_held)stop 20
  call mn_dispatch_project(b,angular,moments,status)
  if(status/=0.or.any(moments/=input).or.leases/=6.or.releases/=6.or.stream_held)stop 21
  ! A numerical GPU failure in auto mode leaves the batch unpublished.
  ! Its original targets must be recomputed, while forced CUDA reports failure.
  test_choice=0;test_threads=1;closure_failure_status=mn_no_closure
  input=0;input(1,:)=1;warm=0
  call mn_dispatch_initialize(status)
  if(status/=mn_ok)stop 30
  call mn_dispatch_closure(b,input(:,1:64),projected(:,1:64),cache(:,1:64),warm(:,1:64), &
       status,angular_out=angular(:,1:64))
  if(status/=mn_ok.or.mn_cpu_closures/=64.or.mn_gpu_closures/=64.or.stream_held)stop 31
  if(maxval(abs(projected(:,1:64)-input(:,1:64)))>2d-12.or.any(angular(:,1:64)<0d0))stop 32
  test_choice=2
  call mn_dispatch_initialize(status)
  if(status/=mn_ok)stop 33
  call mn_dispatch_closure(b,input(:,1:64),projected(:,1:64),cache(:,1:64),warm(:,1:64),status)
  if(status/=mn_no_closure.or.mn_cpu_closures/=0.or.mn_gpu_closures/=64.or.stream_held)stop 34
  closure_failure_status=0
  ! An isolated numerical failure must retain all other GPU results.
  test_choice=0;partial_failure_index=7;warm=0
  call mn_dispatch_initialize(status)
  if(status/=mn_ok)stop 35
  call mn_dispatch_closure(b,input(:,1:64),projected(:,1:64),cache(:,1:64),warm(:,1:64), &
       status,angular_out=angular(:,1:64))
  if(status/=mn_ok.or.mn_cpu_closures/=1.or.mn_gpu_closures/=64.or.stream_held)stop 36
  if(maxval(abs(projected(:,1:64)-input(:,1:64)))>2d-12.or.any(angular(:,7)<=0d0))stop 37
  if(any(angular(:,1:6)/=0d0).or.any(angular(:,8:64)/=0d0).or.cache(b%nm+1,7)<=0d0)stop 38
  partial_failure_index=0
  print '(A)','MN_DISPATCH_POLICY_PASS'
end program

function test_acquire(bytes,sharers) bind(C,name='snrt_hybrid_try_acquire_c') result(slot)
  use iso_c_binding, only: c_int,c_long_long
  use omp_lib, only: omp_get_num_threads
  use snrt_runtime_backend, only: lease_enabled,stream_held,leases
  integer(c_long_long),value :: bytes
  integer(c_int),value :: sharers
  integer(c_int) :: slot
  slot=-1
  if(.not.lease_enabled)return
  ! Fail deterministically if the caller lets multiple workers race for this
  ! single stream. This models lease contention without relying on timing.
  if(omp_get_num_threads()/=1.or.stream_held)return
  stream_held=.true.
  leases=leases+1
  slot=0
end function

subroutine test_release(slot) bind(C,name='cuda_release_stream')
  use iso_c_binding, only: c_int
  use snrt_runtime_backend, only: stream_held,releases
  integer(c_int),value :: slot
  if(slot/=0.or..not.stream_held)stop 10
  stream_held=.false.
  releases=releases+1
end subroutine

function test_closure(slot,nc,nm,nq,y,w,dir,input,warm,projected,cache,angular,full_angular) &
    bind(C,name='snrt_mn_cuda_closure_replay_c') result(status)
  use iso_c_binding, only: c_int,c_double
  use snrt_runtime_backend, only: stream_held,closure_failure_status
  integer(c_int),value :: slot,nc,nm,nq,full_angular
  real(c_double) :: y(*),w(*),dir(*),input(*),warm(*),projected(*),cache(*),angular(*)
  integer(c_int) :: status
  if(slot/=0.or..not.stream_held)stop 22
  if(closure_failure_status/=0)then
    status=closure_failure_status
    return
  endif
  projected(1:nm*nc)=input(1:nm*nc)
  cache(1:(nm+1)*nc)=0
  if(full_angular/=0)angular(1:nq*nc)=0
  status=0
end function

function test_closure_partial(slot,nc,nm,nq,y,w,dir,input,warm,projected,cache,angular,full_angular,failed_cells) &
    bind(C,name='snrt_mn_cuda_closure_partial_c') result(status)
  use iso_c_binding, only: c_int,c_double
  use snrt_runtime_backend, only: stream_held,closure_failure_status,partial_failure_index
  integer(c_int),value :: slot,nc,nm,nq,full_angular
  real(c_double) :: y(*),w(*),dir(*),input(*),warm(*),projected(*),cache(*),angular(*)
  integer(c_int) :: status,failed_cells(*)
  if(slot/=0.or..not.stream_held)stop 39
  if(closure_failure_status/=0)then
    status=closure_failure_status
    return
  endif
  failed_cells(1:nc)=0
  projected(1:nm*nc)=input(1:nm*nc)
  cache(1:(nm+1)*nc)=0
  if(full_angular/=0)angular(1:nq*nc)=0
  if(partial_failure_index>0)then
    failed_cells(partial_failure_index)=1
    projected((partial_failure_index-1)*nm+1:partial_failure_index*nm)=-1d0
  endif
  status=0
end function

function test_project(slot,nc,nm,nq,y,w,angular,moments) &
    bind(C,name='snrt_mn_cuda_project_c') result(status)
  use iso_c_binding, only: c_int,c_double
  use snrt_runtime_backend, only: stream_held
  integer(c_int),value :: slot,nc,nm,nq
  real(c_double) :: y(*),w(*),angular(*),moments(*)
  integer(c_int) :: status
  integer :: cell
  if(slot/=0.or..not.stream_held)stop 23
  moments(1:nm*nc)=0
  do cell=1,nc
    moments((cell-1)*nm+1)=angular((cell-1)*nq+1)
  enddo
  status=0
end function

function unused_flux(slot,nf,nm,nq,y,w,dir,left,right,geometry,flux) &
    bind(C,name='snrt_mn_cuda_flux_c') result(status)
  use iso_c_binding, only: c_int,c_double
  integer(c_int),value :: slot,nf,nm,nq
  real(c_double) :: y(*),w(*),dir(*),left(*),right(*),geometry(*),flux(*)
  integer(c_int) :: status
  status=99
end function
