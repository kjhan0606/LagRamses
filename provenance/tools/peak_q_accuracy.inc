    ! Repeat on private arrays. Publish only the original solution.
    if(.not.have_q_guess)then
       block
         real(dp),allocatable :: tn(:),tq(:),tp(:),tg(:,:)
         real(dp) :: fp,aa,ext(3),rr(2),bal,means(6),ss(4),dv(3),v(3),cnt,radius
         integer :: it(2),stat,jj,axis,region,pass
         logical :: within
         allocate(tn(mesh%n),tq(mesh%n),tp(mesh%n),tg(3,mesh%n))
         tn=pn
         tq=pq
         call accuracy_fields(mesh,density,tn,tq,.true.,tp,fp,aa,ext,it,rr,bal,partition)
         if(fp/=fourpi.or.aa/=a0.or.any(ext/=external))call fail('changed gravity parameters')
         call composite_slopes(mesh,tq,tg,stat,partition)
         if(stat/=0.or..not.all(ieee_is_finite(tg)))call fail('invalid tighter gradient')
         if(myid==1)write(*,'(A,2(1x,i6),5(1x,es24.16))')'Q_ACCURACY_SOLVE',it,residual,rr,bal
         ! The L14 leaf cells have equal volume. Second sample uses a proper 1458 pc sphere.
         radius=0.001458d0*0.6736d0/(100.d0*aexp)
         do region=1,2
            means=0;ss=0;cnt=0
            do pass=1,2
               do jj=1,mesh%n
                  if(mesh%level(jj)/=14)cycle
                  within=sum((mesh%center(:,jj)-0.501953125d0)**2)<=radius**2
                  if(region==2.and..not.within)cycle
                  v=tg(:,jj)
                  dv=gradient(:,jj)-v
                  if(pass==1)then
                     cnt=cnt+1
                     means=means+[v,dv]
                     ss(1)=ss(1)+sum(v*v)
                     ss(2)=ss(2)+sum(dv*dv)
                  else
                     ss(3)=ss(3)+sum((v-means(1:3))**2)
                     ss(4)=ss(4)+sum((dv-means(4:6))**2)
                  endif
               enddo
               if(pass==1)then
                  cnt=composite_global_sum(partition,cnt)
                  if(cnt<=1)call fail('empty L14 force sample')
                  do axis=1,6
                     means(axis)=composite_global_sum(partition,means(axis))/cnt
                  enddo
               endif
            enddo
            do axis=1,4
               ss(axis)=composite_global_sum(partition,ss(axis))
            enddo
            if(myid==1)write(*,'(A,1x,i2,5(1x,es24.16))')'Q_ACCURACY_FORCE',region,cnt,ss
         enddo
       end block
    endif
