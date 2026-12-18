    ! Isolated reader probe before the first mesh construction or force solve.
    block
      integer :: ll,gg,cc,ii,idx,count,uu
      integer(8) :: xyz(3),side,key
      integer(8),allocatable :: keys(:)
      real(dp) :: vol,rr,ei,m(8),tmin,tmax,sl,st,sd,sv,sn,sT2
      character(80) :: name
      if(nstep_coarse/=0.or.nvar/=19.or.ncpu/=16.or.levelmin/=8.or.nlevelmax/=14)error stop 81
      call units(sl,st,sd,sv,sn,sT2)
      do ll=8,14
         side=2_8**ll
         vol=1d0/dble(side)**3
         count=0;m=0;tmin=huge(1d0);tmax=0
         allocate(keys(8*active(ll)%ngrid))
         do gg=1,active(ll)%ngrid
            ii=active(ll)%igrid(gg)
            do cc=1,8
               idx=ICELL_OF(ii,cc)
               xyz=nint(xg(ii,1:3)*dble(side),kind=8)-1
               xyz=xyz+[ibits(cc-1,0,1),ibits(cc-1,1,1),ibits(cc-1,2,1)]
               if(any(xyz<0).or.any(xyz>=side))error stop 82
               key=1+xyz(1)+side*(xyz(2)+side*xyz(3))
               count=count+1
               keys(count)=merge(key,-key,son(idx)==0)
               if(son(idx)/=0)cycle
               if(.not.all(ieee_is_finite(uold(idx,:))))error stop 83
               rr=uold(idx,1)
               if(rr<=0d0)error stop 84
               ei=(uold(idx,5)-.5d0*sum(uold(idx,2:4)**2)/rr)/rr
               if(.not.ieee_is_finite(ei).or.ei<=0d0)error stop 85
               m=m+vol*[rr,uold(idx,2:4),ei*rr,uold(idx,18:19),1d0]
               tmin=min(tmin,ei);tmax=max(tmax,ei)
            enddo
         enddo
         write(name,'("keys_",I2.2,"_",I2.2)')ll,myid
         open(newunit=uu,file=name,status='new',form='unformatted',access='stream')
         write(uu)keys
         close(uu)
         deallocate(keys)
         write(*,'(A,2(1X,I0),13(1X,ES26.17E3))') 'SWAP_READER',myid,ll,aexp,t,sv/1d5,m,tmin,tmax
      enddo
      call clean_stop
      error stop 86
    end block
