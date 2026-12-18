  integer::i,j,k,l,d,a,b,c,idx,loc(3),fpos(3),adj(3),sgn,unit
  real(dp)::target(5)
  logical::hit
  ! Save pre-ctoprim input only for patches containing the target or a direct neighbour.
  real(dp),save::raw(0:3,0:3,0:3,nvar)
  hit=.false.
  if(myid==4.and.nstep_coarse==9)then
     if(slope_type/=1.or.scheme/='muscl'.or.riemann/='hllc')error stop 'wrong reconstruction'
     target=uold(1063558,1:5)
     do k=0,3
     do j=0,3
     do i=0,3
        if(count([i,j,k]<1.or.[i,j,k]>2)>1)cycle
        do l=1,ngrid
           if(any(uin(l,i,j,k,1:5)/=target))cycle
           if(hit)error stop 'ambiguous patch'
           idx=l
           loc=[i,j,k]
           raw=uin(l,0:3,0:3,0:3,:)
           hit=.true.
        enddo
     enddo
     enddo
     enddo
  endif
  call unsplit(uin,gravin,flux,tmp,dx,dy,dz,dt,ngrid,uouter)
  if(.not.hit)return
  open(newunit=unit,file="faces.txt",status="unknown",position="append",action="write")
  do c=1,2
  do b=1,2
  do a=1,2
     if(sum(abs([a,b,c]-loc))>1)cycle
     write(unit,'(A,3(1X,I0),23(1X,ES26.17E3))') 'CELL',[a,b,c]-loc,dt,dx,raw(a,b,c,:),gravin(idx,a,b,c,:)
     do d=1,3
        do sgn=-1,1,2
           adj=[a,b,c]
           adj(d)=adj(d)+sgn
           fpos=[a,b,c]
           if(sgn>0)fpos(d)=fpos(d)+1
           write(unit,'(A,2(1X,I0),39(1X,ES26.17E3))') 'FACE',d,sgn,raw(adj(1),adj(2),adj(3),:), &
                gravin(idx,adj(1),adj(2),adj(3),:),flux(idx,fpos(1),fpos(2),fpos(3),:,d)
        enddo
     enddo
  enddo
  enddo
  enddo
  close(unit)
end subroutine peak_unsplit
