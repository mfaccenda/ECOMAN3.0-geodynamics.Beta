! compares fab_rates with the original deriv() on random orientations, for all rocktypes; then times both
!
! deriv() is in strainLPO_beta.f90: it gives the time derivatives of the direction cosines (da) and of the volume fractions
! (df) of the crystals. fab_rates() is in D-REX_M/fabric.f90: it gives the rotation rates of the crystals due to the slip (w)
! and their energy (rt). The rotation of the flow is not included, and the crystals smaller than the threshold for grain
! boundary sliding, which do not rotate and have no energy, are not considered: deriv() does it for each call, in fabric.f90 it
! is done by fab_step, and here by the subroutine rates, that also gives the derivatives of the quaternions (dq). The two
! results must be equal, except for the rounding errors
!
! names: a,q,f = direction cosines, quaternions and volume fractions of the main phase ; ae,qe,fe = the same for the minor
! phase (enstatite, only with olivine) ; anew = da computed from dq
!
program kt
 use comvar
 use fabric
 implicit none
 integer :: i,r,k,it,j1,j2,j3
 real(8), allocatable :: a(:,:,:),ae(:,:,:),f(:),fe(:),da(:,:,:),dae(:,:,:),df(:),dfe(:),anew(:,:,:),an(:,:,:)
 real(wk), allocatable :: q(:,:),qe(:,:),dq(:,:),rt(:),fw(:)
 real(wk) :: ew(6),om(3),em
 real(8) :: L0(3,3),u(4),m(4),ee(3,3),ev(3,3),va(3),x,e1,e2,t0,t1,sc
 integer(8) :: c0,c1,cr
 ! Step 1: 512 crystals and one aggregate
 size3=8; size=512; nboxnum=512
 allocate(a(size,3,3),ae(size,3,3),f(size),fe(size),da(size,3,3),dae(size,3,3),df(size),dfe(size),anew(size,3,3),an(size,3,3))
 allocate(q(size,4),qe(size,4),dq(size,4),rt(size),fw(size))
 allocate(l(1,3,3),e(1,3,3),epsnot(1),rocktype(1))
 ! Step 2: parameters of the D-Rex model. alt = permutation tensor
 alt=0d0
 alt(1,2,3)=1d0; alt(2,3,1)=1d0; alt(3,1,2)=1d0; alt(1,3,2)=-1d0; alt(2,1,3)=-1d0; alt(3,2,1)=-1d0
 pi=acos(-1d0); 
 Xol=(/0.7d0,0.6d0,0.6d0,0.8d0,0.8d0/); stressexp=(/3.5d0,3.5d0,3.5d0,3d0,3d0/); lambda=5; Mob=(/10d0,20d0,1d0,30d0,125d0/); chi=0.3d0
 ! normalised critical resolved shear stresses of the slip systems (1d60 = not active)
 tau=1d60; tau(1,1:5)=(/1d0,2d0,3d0,1d60,1d0/)
 tau(2,1:9)=5; tau(2,2)=1; tau(4,1:12)=5; tau(4,5)=1; tau(5,1:10)=5; tau(5,2)=1
 call random_seed()
 do r=1,7
 ! Step 3: 7 cases. 1-5 = rocktypes (3 has no fabric), 6 and 7 = olivine with other slip systems and stress exponents
  if(r==3) cycle
  rocktype(1)=min(r,5); 
  if(r==6) then; rocktype(1)=1; tau(1,1:5)=(/3d0,2d0,1d0,1.7d0,1.3d0/); stressexp(1)=3.2d0; end if   ! 4 active systems, general exponent
  if(r==7) then; rocktype(1)=1; tau(1,1:5)=(/2d0,1d0,3d0,1d60,1d0/); stressexp(1)=3.0d0; end if
  ! Step 4: random velocity gradient tensor. Its trace is 0, except in case 5. epsnot = largest principal strain rate
  call random_number(L0); L0=L0-0.5d0; if(r/=5) L0(3,3)=-L0(1,1)-L0(2,2)
  l(1,:,:)=L0; e(1,:,:)=0.5d0*(L0+transpose(L0)); ee=e(1,:,:); call dsyevq3(ee,ev,va); epsnot(1)=maxval(abs(va))
  ! Step 5: random orientations (unit quaternions, uniform on the sphere) and random volume fractions
  do i=1,size
    do; call random_number(u); u=2*u-1; x=sum(u*u); if(x<1.and.x>0.01) exit; end do; q(i,:)=u/sqrt(x)
    do; call random_number(u); u=2*u-1; x=sum(u*u); if(x<1.and.x>0.01) exit; end do; qe(i,:)=u/sqrt(x)
  end do
  call quat2acs(size,q,a); call quat2acs(size,qe,ae)
  call random_number(f); f=f/sum(f); call random_number(fe); fe=fe/sum(fe)
  ! Step 6: rates from both routines. fab_rates needs the strain rate and half the vorticity, divided by epsnot
  call fab_setup(size,tau,stressexp,lambda,Mob,chi,Xol)
  call deriv(1,1,df,dfe,f,fe,da,dae,a,ae)
  ew=(/e(1,1,1),e(1,2,2),e(1,3,3),e(1,2,3),e(1,1,3),e(1,1,2)/)/epsnot(1)
  om=(/l(1,3,2)-l(1,2,3),l(1,1,3)-l(1,3,1),l(1,2,1)-l(1,1,2)/)/epsnot(1)/2
  fw=f
  call rates(rocktype(1),q,fw,dq,rt,em)
  ! dA from dq by the product rule
  call dacs(q,dq,anew)
  ! largest differences, relative to the largest rate. The rate of the volume is gbm*f*(em-rt), where gbm = phase fraction *
  ! grain boundary mobility
  e1=maxval(abs(anew-da))/maxval(abs(da)); e2=maxval(abs(ss(rocktype(1))%gbm*f*(em-rt)-df))/maxval(abs(df))
  write(*,'(a,i2,a,2es10.2)') ' case',r,' main  phase: rel. max error rotation, volume =',e1,e2
  ! the same for the minor phase (index 6 in fab_rates)
  if(rocktype(1)==1) then
   fw=fe
   call rates(6,qe,fw,dq,rt,em); call dacs(qe,dq,anew)
   e1=maxval(abs(anew-dae))/maxval(abs(dae)); e2=maxval(abs(ss(6)%gbm*fe*(em-rt)-dfe))/maxval(abs(dfe))
   write(*,'(a,i2,a,2es10.2)') ' case',r,' minor phase: rel. max error rotation, volume =',e1,e2
  end if
  ! Step 7: mean time of one call: 200 calls of deriv, 4000 of rates (both phases)
  call system_clock(c0,cr); do it=1,200; call deriv(1,1,df,dfe,f,fe,da,dae,a,ae); end do; call system_clock(c1); t0=dble(c1-c0)/cr/200
  fw=f
  call system_clock(c0,cr)
  do it=1,4000
   call rates(rocktype(1),q,fw,dq,rt,em)
   if(rocktype(1)==1) call rates(6,qe,fw,dq,rt,em)
  end do
  call system_clock(c1); t1=dble(c1-c0)/cr/4000
  write(*,'(a,2f9.2,f8.1)') '      time original, new (us), ratio:',t0*1d6,t1*1d6,t0/t1
 end do
contains
 ! rates of phase ip, with grain boundary sliding below the volume chi/size, and mean energy
 subroutine rates(ip,p,v,d,en,enm)
  integer :: ip,j
  real(wk) :: p(size,4),v(size),d(size,4),en(size),enm,vmin,w(size,3),o(3)
  call fab_rates(ip,size,ew,p,w,en)
  ! derivative of the quaternions: rotation of the flow (o) and rotation due to the slip (w)
  o=om/2
  !$omp simd
  do j=1,size
   d(j,1)=-(o(1)-w(j,1))*p(j,2)-(o(2)-w(j,2))*p(j,3)-(o(3)-w(j,3))*p(j,4)
   d(j,2)= (o(1)-w(j,1))*p(j,1)+(o(2)+w(j,2))*p(j,4)-(o(3)+w(j,3))*p(j,3)
   d(j,3)= (o(2)-w(j,2))*p(j,1)+(o(3)+w(j,3))*p(j,2)-(o(1)+w(j,1))*p(j,4)
   d(j,4)= (o(3)-w(j,3))*p(j,1)+(o(1)+w(j,1))*p(j,3)-(o(2)+w(j,2))*p(j,2)
  end do
  vmin=chi(min(ip,5))/size; if(ip==6) vmin=chi(1)/size
  enm=0
  !$omp simd reduction(+:enm)
  do j=1,size
   if(v(j)<vmin) then; d(j,1)=0; d(j,2)=0; d(j,3)=0; d(j,4)=0; en(j)=0; end if
   enm=enm+v(j)*en(j)
  end do
 end subroutine
 ! derivative of the direction cosines, from the quaternions p and their derivatives d: central difference
 subroutine dacs(p,d,r)
  real(wk) :: p(size,4),d(size,4); real(8) :: r(size,3,3),x1(size,3,3),x2(size,3,3)
  real(wk) :: h
  h=1e-2
  call quat2acs(size,p+h*d,x1); call quat2acs(size,p-h*d,x2); r=(x1-x2)/(2*h)   ! exact: quadratic in q
 end subroutine
end program
