    if(source=='ring')then
    ! Redistribute five percent of the mass into a circular Gaussian tube.
    ! Integrate each spherical kernel over the leaf, including coarse leaves.
    rho(i)=0.95d0*rho(i)
    do j=1,128
       t=2*pi*(j-.5d0)/128
       ref3=pos-(2.18d0*.6736d0/1d5)*[cos(t),sin(t),0d0]
       r=sqrt(2d0)*.19d0*.6736d0/1d5
       if(any(abs(ref3)>dx+7*r))cycle
       rho(i)=rho(i)+.05d0*mass/128*product(.5d0*(erf((ref3+dx)/r)-erf((ref3-dx)/r)))/m%volume(i)
    enddo
    endif
