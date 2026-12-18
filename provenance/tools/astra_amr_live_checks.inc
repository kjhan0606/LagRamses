  subroutine live_check(lev,stage)
    integer :: lev,stage,i,j,c,n
    real(dp) :: u(18),v(18),minima(3),delta(18),scale(18),e
    if(lev<8.or.lev>14)error stop 'level'
    if(stage==0)then
       write(unit,*)'counts',lev,counts(:,lev),peak(lev),dtnew(lev)
       if(lev==14)write(unit,*)'cross',cross
       if(lev==13.and.ghost>0)write(unit,*)'ghost',unew(ghost,:)
    endif
    if(lev>=13)then
       c=receiver(lev)
       if(c>0)then
          write(unit,*)'old',lev,stage,uold(c,:)
          write(unit,*)'new',lev,stage,unew(c,:)
          if(stage==0)then
             write(unit,*)'kick',lev,kick(uold(c,:),f(c,:),dtnew(lev))
             write(unit,*)'local',lev,local(:,lev)
          endif
       endif
    endif
    if(stage==0)return
    delta=0
    scale=0
    minima=huge(1.d0)
    n=0
    do i=1,active(lev)%ngrid
       do j=1,8
          c=ICELL_OF(active(lev)%igrid(i),j)
          if(son(c)/=0)cycle
          n=n+1
          if(stage==1)then
             v=kick(uold(c,:),f(c,:),dtnew(lev))
             u=unew(c,:)+(v-uold(c,:))
             delta=delta+(unew(c,:)-uold(c,:))
             scale=scale+abs(uold(c,:))+abs(unew(c,:))
          else
             u=uold(c,:)
          endif
          if(.not.all(ieee_is_finite(u)).or.u(1)<=1.d-10)error stop 'density'
          e=internal(u)
          minima=min(minima,[u(1),e,minval(u(6:18))])
       enddo
    enddo
    if(stage==1)then
       write(unit,*)'delta',lev,delta
       write(unit,*)'scale',lev,scale
    endif
    write(unit,*)'minimum',lev,stage,n,minima
    flush(unit)
  end subroutine
