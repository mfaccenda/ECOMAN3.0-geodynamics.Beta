!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! module FABRIC - fast D-Rex kernel and compact storage of the fabrics   !!!
!!!                                                                        !!!
!!! Same model as deriv()/strain() of ECOMAN3.0 beta (Kaminski & Ribe 2001,!!!
!!! Kaminski et al. 2004), written so that                                 !!!
!!!  - the orientation of a crystal is a unit quaternion (4 numbers)       !!!
!!!    instead of a 3x3 matrix of direction cosines (9 numbers);           !!!
!!!  - slip rates are computed in the crystal reference frame, where the   !!!
!!!    slip systems are constant. For olivine only 3 components of the     !!!
!!!    rotated strain rate tensor are needed;                              !!!
!!!  - all loops run over crystals, so that they are vectorised.           !!!
!!!                                                                        !!!
!!! The module does not depend on comvar: parameters are set by fab_setup. !!!
!!!                                                                        !!!
!!! Equations solved for each crystal (s = slip system with slip direction !!!
!!! l, normal to the slip plane n and strength tau; e = strain rate)       !!!
!!!  1) resolved strain rate          I(s)   = l.e.n                       !!!
!!!  2) slip rate relative to the     g(s)   = |I(s)/tau(s)|^nexp, divided !!!
!!!     softest system                         by its maximum, sign of I(s)!!!
!!!  3) slip rate on the softest      gam0   = value for which the slip    !!!
!!!     system                                 reproduces e as well as     !!!
!!!                                            possible (least squares)    !!!
!!!  4) rotation rate of the crystal  half the vorticity of the flow minus !!!
!!!                                   the rotation due to the slip         !!!
!!!  5) dislocation density           rho(s) = tau(s)^(1.5-nexp) *         !!!
!!!                                            |g(s)*gam0|^(1.5/nexp)      !!!
!!!  6) strain energy                 E      = SUM( rho*EXP(-lam*rho^2) )  !!!
!!!     (lam: nucleation, reduces the energy of the most deformed crystals)!!!
!!!  7) growth of the volume f        df/dt  = X*Mob*f*(<E> - E), where <E>!!!
!!!     (grain boundary migration)    is the mean energy, X the fraction   !!!
!!!                                   of the phase and Mob the mobility    !!!
!!! Crystals with f < chi/(number of crystals) deform by grain boundary    !!!
!!! sliding: their rotation rate and energy are 0.                         !!!
!!! All the rates are divided by the reference strain rate epsnot, so that !!!
!!! the independent variable is the strain and not the time                !!!
!!!                                                                        !!!
!!! Order of the calls                                                     !!!
!!!  - fab_setup (once): constants of the slip systems                     !!!
!!!  - fab_step (each strain increment): new orientations and volumes. It  !!!
!!!    calls 4 times fab_rates, which selects rates_ol, rates_en, rates_gen!!!
!!!                                                                        !!!
!!! Conventions                                                            !!!
!!!  acs(p,:) = p-th crystal axis in the external frame (as in D-Rex)      !!!
!!!  quaternion (q1;q2,q3,q4) rotates the external onto the crystal axes   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE fabric

   USE fabric_kind, ONLY : wk

   IMPLICIT NONE

   INTEGER, PARAMETER :: dp = KIND(1d0), sp = KIND(1e0)
   INTEGER, PARAMETER :: i8 = SELECTED_INT_KIND(18)

   !!! Lower bound that avoids divisions by zero
   REAL(wk), PARAMETER :: tinyw = 1e-30_wk

   !!! Crystals are processed in blocks that fit in the L1 cache
   INTEGER, PARAMETER :: nblk = 128

   !!! Slip systems of a phase. ip = 1..5: main phase of rocktype 1..5 ; ip = 6: enstatite
   TYPE slipset
      INTEGER  :: ns = 0                  ! active slip systems
      INTEGER  :: nmode = 0               ! 1: stress exponent 3.5 ; 2: 3.0 ; 0: any other value
      REAL(wk) :: S(6,12) = 0             ! l*n + n*l in the crystal frame (11,22,33,23,13,12)
      REAL(wk) :: W(3,12) = 0             ! half axial vector of l*n - n*l in the crystal frame, x2
      REAL(wk) :: itau(12) = 0            ! 1/tau
      REAL(wk) :: ctau(12) = 0            ! tau^(1.5-n)
      REAL(wk) :: rn = 3.5                ! stress exponent n
      REAL(wk) :: pr = 0                  ! 1.5/n
      REAL(wk) :: lam = 0                 ! nucleation parameter
      REAL(wk) :: fgbs = 0                ! chi/size: threshold for grain boundary sliding
      REAL(wk) :: gbm = 0                 ! phase fraction * mobility
      REAL(wk) :: gfac = 1                ! enstatite: weight relative to olivine
      LOGICAL  :: stdol = .FALSE.         ! olivine: n = 3.5 and [001](100) inactive
   END TYPE slipset

   TYPE(slipset), SAVE :: ss(6)

   CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Constant quantities of the slip systems                                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fab_setup(ncry,tau,stressexp,lambda,Mob,chi,Xol)

   INTEGER, INTENT(IN) :: ncry
   DOUBLE PRECISION, INTENT(IN) :: tau(5,12),stressexp(5),lambda(5),Mob(5),chi(5),Xol(5)
   DOUBLE PRECISION :: sd(3,12),nr(3,12),ax(3,3),t1(3,3),t2(3,3),t3(3,3),t4(3,3),xn
   DOUBLE PRECISION, PARAMETER :: tauoff = 1d20 ! systems with larger tau do not contribute
   INTEGER :: ip,j,k,ns

   !Step 1: axes of a crystal in its own reference frame, where the slip systems never change
   ax = 0d0 ; ax(1,1) = 1d0 ; ax(2,2) = 1d0 ; ax(3,3) = 1d0

   DO ip = 1, 6

      !Step 2: slip direction (sd) and normal to the slip plane (nr) of each slip system. Normals and directions that are
      !not parallel to an axis are found by rotating the axes (function rotax). Ringwoodite (ip = 3) has no fabric.
      !Enstatite (ip = 6) uses the parameters of the upper mantle (k = 1)
      ss(ip) = slipset()
      IF(ip == 3) CYCLE
      k = ip ; IF(ip == 6) k = 1
      xn = stressexp(k)
      sd = 0d0 ; nr = 0d0

      SELECT CASE (ip)

      CASE (1) ! Olivine
         ns = 4
         sd(:,1) = ax(1,:) ; nr(:,1) = ax(2,:) ! [100](010)
         sd(:,2) = ax(1,:) ; nr(:,2) = ax(3,:) ! [100](001)
         sd(:,3) = ax(3,:) ; nr(:,3) = ax(2,:) ! [001](010)
         sd(:,4) = ax(3,:) ; nr(:,4) = ax(1,:) ! [001](100)

      CASE (2) ! Wadsleyite
         ns = 9
         t1 = rotax(ax,ax(1,:), 35.5d0)    ! normal to (011)  = 3rd row
         t2 = rotax(ax,ax(1,:), 19.6287d0) ! normal to (021)  = 3rd row
         t3 = rotax(ax,ax(2,:), 55.5d0)    ! normal to (10-1) = 3rd row
         t4 = rotax(ax,ax(2,:),-55.5d0)    ! normal to (101)  = 3rd row
         sd(:,1) = ax(1,:) ; nr(:,1) = ax(3,:) ! [100](001)
         sd(:,2) = ax(1,:) ; nr(:,2) = ax(2,:) ! [100](010)
         sd(:,3) = ax(1,:) ; nr(:,3) = t1(3,:) ! [100](011)
         sd(:,4) = ax(1,:) ; nr(:,4) = t2(3,:) ! [100](021)
         nr(:,5) = t3(3,:) ; nr(:,7) = t3(3,:)
         nr(:,6) = t4(3,:) ; nr(:,8) = t4(3,:)
         t1 = rotax(ax,ax(3,:),-63.9119d0)
         t2 = rotax(t1,t1(2,:), 32.6447d0) ; sd(:,5) = t2(1,:) ! [111](10-1)
         t2 = rotax(t1,t1(2,:),-32.6447d0) ; sd(:,6) = t2(1,:) ! [11-1](101)
         t1 = rotax(ax,ax(3,:), 63.9119d0)
         t2 = rotax(t1,t1(2,:), 32.6447d0) ; sd(:,7) = t2(1,:) ! [1-11](10-1)
         t2 = rotax(t1,t1(2,:),-32.6447d0) ; sd(:,8) = t2(1,:) ! [1-1-1](101)
         sd(:,9) = ax(3,:) ; nr(:,9) = ax(2,:) ! [001](010)

      CASE (4,5) ! Bridgmanite, post-perovskite
         sd(:,1) = ax(1,:) ; nr(:,1) = ax(2,:) ! [100](010)
         sd(:,2) = ax(1,:) ; nr(:,2) = ax(3,:) ! [100](001)
         sd(:,3) = ax(2,:) ; nr(:,3) = ax(1,:) ! [010](100)
         sd(:,4) = ax(2,:) ; nr(:,4) = ax(3,:) ! [010](001)
         sd(:,5) = ax(3,:) ; nr(:,5) = ax(1,:) ! [001](100)
         sd(:,6) = ax(3,:) ; nr(:,6) = ax(2,:) ! [001](010)
         IF(ip == 4) THEN
            ns = 12
            t1 = rotax(ax,ax(3,:),-45.8392d0)  ! normal to ( 110) = 1st row
            t2 = rotax(ax,ax(3,:), 45.8392d0)  ! normal to (-110) = 1st row
            sd(:,7)  = ax(3,:) ; nr(:,7)  = t1(1,:) ! [001](110)
            sd(:,8)  = ax(3,:) ; nr(:,8)  = t2(1,:) ! [001](-110)
            sd(:,9)  = t1(1,:) ; nr(:,9)  = ax(3,:) ! [110](001)
            sd(:,10) = t2(1,:) ; nr(:,10) = ax(3,:) ! [-110](001)
            sd(:,11) = t1(1,:) ; nr(:,11) = t2(1,:) ! [110](-110)
            sd(:,12) = t2(1,:) ; nr(:,12) = t1(1,:) ! [-110](110)
         ELSE
            ns = 10
            t1 = rotax(ax,ax(3,:), 73.0173d0)
            t2 = rotax(ax,ax(3,:),-73.0173d0)
            sd(:,7)  = ax(3,:) ; nr(:,7)  = t1(1,:) ! [001](110)
            sd(:,8)  = ax(3,:) ; nr(:,8)  = t2(1,:) ! [001](-110)
            sd(:,9)  = t1(1,:) ; nr(:,9)  = t1(2,:) ! [110](1-10)
            sd(:,10) = t2(1,:) ; nr(:,10) = t2(2,:) ! [-110](110)
         END IF

      CASE (6) ! Enstatite, [001](100) only
         ns = 0

      END SELECT

      !Step 3: parameters of the phase in the precision wk. nmode selects a faster formula for the most common exponents
      ss(ip)%ns = 0
      IF(ABS(xn-3.5d0) < 1d-12) ss(ip)%nmode = 1
      IF(ABS(xn-3.0d0) < 1d-12) ss(ip)%nmode = 2
      ss(ip)%rn   = REAL(xn,wk)
      ss(ip)%pr   = REAL(1.5d0/xn,wk)
      ss(ip)%lam  = REAL(lambda(k),wk)
      ss(ip)%fgbs = REAL(chi(k)/DBLE(ncry),wk)
      ss(ip)%gbm  = REAL(Xol(k)*Mob(k),wk)

      !Step 4: tensors of the active slip systems. S is the symmetric part of the slip (strain), W the antisymmetric part
      !(rotation). Only the 6 independent components of S are saved
      DO j = 1, ns
         IF(tau(k,j) >= tauoff) CYCLE
         ss(ip)%ns = ss(ip)%ns + 1
         associate (s => ss(ip)%ns)
         ss(ip)%S(1:3,s) = REAL(2d0*sd(:,j)*nr(:,j),wk)
         ss(ip)%S(4,s)   = REAL(sd(2,j)*nr(3,j)+sd(3,j)*nr(2,j),wk)
         ss(ip)%S(5,s)   = REAL(sd(1,j)*nr(3,j)+sd(3,j)*nr(1,j),wk)
         ss(ip)%S(6,s)   = REAL(sd(1,j)*nr(2,j)+sd(2,j)*nr(1,j),wk)
         ss(ip)%W(1,s)   = REAL(sd(3,j)*nr(2,j)-sd(2,j)*nr(3,j),wk)
         ss(ip)%W(2,s)   = REAL(sd(1,j)*nr(3,j)-sd(3,j)*nr(1,j),wk)
         ss(ip)%W(3,s)   = REAL(sd(2,j)*nr(1,j)-sd(1,j)*nr(2,j),wk)
         end associate
      END DO

      !Step 5: constants with the strength tau, so that no power of tau is computed for each crystal
      IF(ip < 6) THEN
         k = 0
         DO j = 1, ns
            IF(tau(ip,j) >= tauoff) CYCLE
            k = k + 1
            ss(ip)%itau(k) = REAL(1d0/tau(ip,j),wk) ; ss(ip)%ctau(k) = REAL(tau(ip,j)**(1.5d0-xn),wk)
         END DO
         IF(ip == 1) ss(1)%stdol = ss(1)%nmode == 1 .AND. k == 3 .AND. tau(1,4) >= tauoff
      ELSE
         !Enstatite: its fraction is 1 - fraction of olivine
         ss(6)%gbm  = REAL((1d0-Xol(1))*Mob(1),wk)
         ss(6)%gfac = REAL((1d0/tau(1,5))**xn,wk)
         ss(6)%ctau(1) = REAL(tau(1,5)**(1.5d0-xn),wk)
      END IF

   END DO

   CONTAINS

      !!! Same rotation as rot3D: rows of a rotated about axis u by ang (degrees)
      FUNCTION rotax(a,u,ang) RESULT(b)
      DOUBLE PRECISION, INTENT(IN) :: a(3,3),u(3),ang
      DOUBLE PRECISION :: b(3,3),r(3,3),c,s
      c = COS(ang/180d0*ACOS(-1d0)) ; s = SIN(ang/180d0*ACOS(-1d0))
      r(1,:) = (/ c+(1-c)*u(1)*u(1)     , (1-c)*u(1)*u(2)-s*u(3), (1-c)*u(1)*u(3)+s*u(2) /)
      r(2,:) = (/ (1-c)*u(2)*u(1)+s*u(3), c+(1-c)*u(2)*u(2)     , (1-c)*u(2)*u(3)-s*u(1) /)
      r(3,:) = (/ (1-c)*u(3)*u(1)-s*u(2), (1-c)*u(3)*u(2)+s*u(1), c+(1-c)*u(3)*u(3)      /)
      b = MATMUL(a,r)
      END FUNCTION rotax

   END SUBROUTINE fab_setup

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Rates of rotation and energy for a set of crystals                     !!!
!!!  e(6)  strain rate/epsnot (11,22,33,23,13,12) ; om(3) half vorticity/epsnot
!!!  q,f   orientations and volume fractions                               !!!
!!!  dq    time derivative of q ; rt = strain energy ; em = SUM(f*rt)      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fab_rates(ip,n,e,om,q,f,dq,rt,em)

   INTEGER, INTENT(IN) :: ip,n
   REAL(wk), INTENT(IN) :: e(6),om(3),q(n,4),f(n)
   REAL(wk), INTENT(OUT) :: dq(n,4),rt(n),em

   IF(ip == 1 .AND. ss(1)%stdol) THEN
      CALL rates_ol(n,e,om,q(:,1),q(:,2),q(:,3),q(:,4),f,dq(:,1),dq(:,2),dq(:,3),dq(:,4),rt,em)
   ELSE IF(ip == 6) THEN
      CALL rates_en(n,e,om,q(:,1),q(:,2),q(:,3),q(:,4),f,dq(:,1),dq(:,2),dq(:,3),dq(:,4),rt,em)
   ELSE
      CALL rates_gen(ip,n,e,om,q,f,dq,rt,em)
   END IF

   END SUBROUTINE fab_rates

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Olivine with stress exponent 3.5 and [100](010), [100](001), [001](010)!!!
!!! (the standard case; anything else is treated by rates_gen)             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rates_ol(n,e,om,q1,q2,q3,q4,f,d1,d2,d3,d4,rt,em)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: e(6),om(3)
   REAL(wk), DIMENSION(n), INTENT(IN) :: q1,q2,q3,q4,f
   REAL(wk), DIMENSION(n), INTENT(OUT) :: d1,d2,d3,d4,rt
   REAL(wk), INTENT(OUT) :: em
   REAL(wk) :: e1,e2,e3,e4,e5,e6,o1,o2,o3,t1,t2,t3,c1,c2,c3,lam,pr,fgbs
   REAL(wk) :: a11,a12,a13,a21,a22,a23,a31,a32,a33,u1,u2,u3,v1,v2,v3
   REAL(wk) :: s12,s13,s23,r1,r2,r3,g1,g2,g3,qm,h1,h2,h3,gam0,gp
   REAL(wk) :: x1,x2,x3,w1,w2,w3,act,rr
   INTEGER :: i

   !Local copies of the constants, so that the loop below is vectorised
   e1 = e(1) ; e2 = e(2) ; e3 = e(3) ; e4 = e(4) ; e5 = e(5) ; e6 = e(6)
   o1 = om(1) ; o2 = om(2) ; o3 = om(3)
   t1 = ss(1)%itau(1) ; t2 = ss(1)%itau(2) ; t3 = ss(1)%itau(3)
   c1 = ss(1)%ctau(1) ; c2 = ss(1)%ctau(2) ; c3 = ss(1)%ctau(3)
   lam = ss(1)%lam ; pr = ss(1)%pr ; fgbs = ss(1)%fgbs
   em = 0

!$omp simd reduction(+:em) private(a11,a12,a13,a21,a22,a23,a31,a32,a33,u1,u2,u3,v1,v2,v3, &
!$omp&   s12,s13,s23,r1,r2,r3,g1,g2,g3,qm,h1,h2,h3,gam0,gp,x1,x2,x3,w1,w2,w3,act,rr)
   DO i = 1, n

      !Step 1: crystal axes in the external frame, from the quaternion. a(p,:) is the p-th axis
      a11 = 1-2*(q3(i)*q3(i)+q4(i)*q4(i)) ; a12 = 2*(q2(i)*q3(i)+q1(i)*q4(i)) ; a13 = 2*(q2(i)*q4(i)-q1(i)*q3(i))
      a21 = 2*(q2(i)*q3(i)-q1(i)*q4(i)) ; a22 = 1-2*(q2(i)*q2(i)+q4(i)*q4(i)) ; a23 = 2*(q3(i)*q4(i)+q1(i)*q2(i))
      a31 = 2*(q2(i)*q4(i)+q1(i)*q3(i)) ; a32 = 2*(q3(i)*q4(i)-q1(i)*q2(i)) ; a33 = 1-2*(q2(i)*q2(i)+q3(i)*q3(i))

      !Step 2: strain rate resolved on the slip systems. In the crystal frame they are the components 12 of the strain rate
      !for [100](010), 13 for [100](001) and 23 for [001](010): u = e.a2, v = e.a3, and then the product with a1 or a3
      u1 = e1*a21+e6*a22+e5*a23 ; u2 = e6*a21+e2*a22+e4*a23 ; u3 = e5*a21+e4*a22+e3*a23
      v1 = e1*a31+e6*a32+e5*a33 ; v2 = e6*a31+e2*a32+e4*a33 ; v3 = e5*a31+e4*a32+e3*a33
      s12 = a11*u1+a12*u2+a13*u3
      s13 = a11*v1+a12*v2+a13*v3
      s23 = a31*u1+a32*u2+a33*u3

      !Step 3: slip rates relative to the softest system, the one with the largest r = |resolved strain rate|/tau:
      !h = (r/rmax)^1.5 ; g = (r/rmax)^3.5 = r^2*h, with only one square root and no powers
      r1 = ABS(s12)*t1 ; r2 = ABS(s13)*t2 ; r3 = ABS(s23)*t3
      qm = 1/MAX(MAX(r1,r2),MAX(r3,tinyw))
      r1 = r1*qm ; r2 = r2*qm ; r3 = r3*qm
      h1 = r1*SQRT(r1) ; h2 = r2*SQRT(r2) ; h3 = r3*SQRT(r3)
      g1 = SIGN(r1*r1*h1,s12) ; g2 = SIGN(r2*r2*h2,s13) ; g3 = SIGN(r3*r3*h3,s23)

      !Step 4: slip rate on the softest slip system (least squares)
      gam0 = (g1*s12+g2*s13+g3*s23)/MAX(g1*g1+g2*g2+g3*g3,tinyw)

      !Step 5: dislocation density of each slip system (x1,x2,x3) and strain energy of the crystal (rr)
      gp = MAX(ABS(gam0),tinyw)**pr
      x1 = c1*h1*gp ; x2 = c2*h2*gp ; x3 = c3*h3*gp
      rr = x1*EXP(-lam*x1*x1) + x2*EXP(-lam*x2*x2) + x3*EXP(-lam*x3*x3)

      !Step 6: grain boundary sliding for small grains: act = 0, no rotation and no energy. em is the mean energy
      act = MERGE(1._wk,0._wk,f(i) >= fgbs)
      rt(i) = act*rr
      em = em + f(i)*rt(i)

      !Step 7: rotation rate as derivative of the quaternion: 1/2 om*q (rotation of the flow, in the external frame)
      !- 1/2 gam0 q*w (rotation due to the slip, in the crystal frame)
      act = 0.5_wk*act
      w1 = gam0*g3 ; w2 = gam0*g2 ; w3 = -gam0*g1
      d1(i) = act*( -(o1-w1)*q2(i) - (o2-w2)*q3(i) - (o3-w3)*q4(i) )
      d2(i) = act*(  (o1-w1)*q1(i) + (o2+w2)*q4(i) - (o3+w3)*q3(i) )
      d3(i) = act*(  (o2-w2)*q1(i) + (o3+w3)*q2(i) - (o1+w1)*q4(i) )
      d4(i) = act*(  (o3-w3)*q1(i) + (o1+w1)*q3(i) - (o2+w2)*q2(i) )

   END DO

   END SUBROUTINE rates_ol

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Enstatite: [001](100) only, for which gam0 = 13 component of the strain!!!
!!! rate in the crystal frame                                              !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rates_en(n,e,om,q1,q2,q3,q4,f,d1,d2,d3,d4,rt,em)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: e(6),om(3)
   REAL(wk), DIMENSION(n), INTENT(IN) :: q1,q2,q3,q4,f
   REAL(wk), DIMENSION(n), INTENT(OUT) :: d1,d2,d3,d4,rt
   REAL(wk), INTENT(OUT) :: em
   REAL(wk) :: e1,e2,e3,e4,e5,e6,o1,o2,o3,lam,pr,fgbs,c5,gfac
   REAL(wk) :: a11,a12,a13,a31,a32,a33,gam0,x,w2,act
   INTEGER :: i

   e1 = e(1) ; e2 = e(2) ; e3 = e(3) ; e4 = e(4) ; e5 = e(5) ; e6 = e(6)
   o1 = om(1) ; o2 = om(2) ; o3 = om(3)
   lam = ss(6)%lam ; pr = ss(6)%pr ; fgbs = ss(6)%fgbs ; c5 = ss(6)%ctau(1) ; gfac = ss(6)%gfac
   em = 0

!$omp simd reduction(+:em) private(a11,a12,a13,a31,a32,a33,gam0,x,w2,act)
   DO i = 1, n

      !Step 1: axes [100] and [001] in the external frame
      a11 = 1-2*(q3(i)*q3(i)+q4(i)*q4(i)) ; a12 = 2*(q2(i)*q3(i)+q1(i)*q4(i)) ; a13 = 2*(q2(i)*q4(i)-q1(i)*q3(i))
      a31 = 2*(q2(i)*q4(i)+q1(i)*q3(i)) ; a32 = 2*(q3(i)*q4(i)-q1(i)*q2(i)) ; a33 = 1-2*(q2(i)*q2(i)+q3(i)*q3(i))

      !Step 2: slip rate = component 13 of the strain rate in the crystal frame, weighted relative to olivine
      gam0 = gfac*( a31*(e1*a11+e6*a12+e5*a13) + a32*(e6*a11+e2*a12+e4*a13) + a33*(e5*a11+e4*a12+e3*a13) )

      !Step 3: dislocation density, strain energy and grain boundary sliding
      x = c5*MAX(ABS(gam0),tinyw)**pr

      act = MERGE(1._wk,0._wk,f(i) >= fgbs)
      rt(i) = act*x*EXP(-lam*x*x)
      em = em + f(i)*rt(i)

      !Step 4: derivative of the quaternion, as for olivine. The slip rotates the crystal only about its [010] axis
      act = 0.5_wk*act
      w2 = -gam0
      d1(i) = act*( -o1*q2(i) - (o2-w2)*q3(i) - o3*q4(i) )
      d2(i) = act*(  o1*q1(i) + (o2+w2)*q4(i) - o3*q3(i) )
      d3(i) = act*(  (o2-w2)*q1(i) + o3*q2(i) - o1*q4(i) )
      d4(i) = act*(  o3*q1(i) + o1*q3(i) - (o2+w2)*q2(i) )

   END DO

   END SUBROUTINE rates_en

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Any set of slip systems (wadsleyite, bridgmanite, post-perovskite)     !!!
!!! Same steps as in rates_ol, but the sums over the slip systems are in   !!!
!!! the outer loops and those over the crystals in the inner ones. The     !!!
!!! crystals are divided in blocks of nblk, whose data remain in the cache !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rates_gen(ip,n,e,om,q,f,dq,rt,em)

   INTEGER, INTENT(IN) :: ip,n
   REAL(wk), INTENT(IN) :: e(6),om(3),q(n,4),f(n)
   REAL(wk), INTENT(OUT) :: dq(n,4),rt(n),em
   REAL(wk), DIMENSION(nblk) :: c1,c2,c3,c4,c5,c6,qm,b1,b2,b3,b4,b5,b6,w1,w2,w3,gp,rr,g
   REAL(wk) :: r(nblk,12),h(nblk,12)
   REAL(wk) :: a11,a12,a13,a21,a22,a23,a31,a32,a33,u1,u2,u3,v1,v2,v3,x,gam0,act
   REAL(wk) :: e1,e2,e3,e4,e5,e6,o1,o2,o3,s1,s2,s3,s4,s5,s6,lam,pr,rn,ct,z1,z2,z3
   INTEGER :: i,k,i0,nb,s,ns,nmode

   e1 = e(1) ; e2 = e(2) ; e3 = e(3) ; e4 = e(4) ; e5 = e(5) ; e6 = e(6)
   o1 = om(1) ; o2 = om(2) ; o3 = om(3)
   ns = ss(ip)%ns ; nmode = ss(ip)%nmode ; rn = ss(ip)%rn ; pr = ss(ip)%pr ; lam = ss(ip)%lam
   em = 0

   DO i0 = 0, n-1, nblk

      nb = MIN(nblk,n-i0)

      !Steps 1 and 2: strain rate tensor in the crystal frame, c1..c6 = 11,22,33,23,13,12 (c1 comes from the trace), and
      !sums set to 0
!$omp simd private(k,a11,a12,a13,a21,a22,a23,a31,a32,a33,u1,u2,u3,v1,v2,v3)
      DO i = 1, nb
         k = i0 + i
         a11 = 1-2*(q(k,3)*q(k,3)+q(k,4)*q(k,4)) ; a12 = 2*(q(k,2)*q(k,3)+q(k,1)*q(k,4)) ; a13 = 2*(q(k,2)*q(k,4)-q(k,1)*q(k,3))
         a21 = 2*(q(k,2)*q(k,3)-q(k,1)*q(k,4)) ; a22 = 1-2*(q(k,2)*q(k,2)+q(k,4)*q(k,4)) ; a23 = 2*(q(k,3)*q(k,4)+q(k,1)*q(k,2))
         a31 = 2*(q(k,2)*q(k,4)+q(k,1)*q(k,3)) ; a32 = 2*(q(k,3)*q(k,4)-q(k,1)*q(k,2)) ; a33 = 1-2*(q(k,2)*q(k,2)+q(k,3)*q(k,3))
         u1 = e1*a21+e6*a22+e5*a23 ; u2 = e6*a21+e2*a22+e4*a23 ; u3 = e5*a21+e4*a22+e3*a23
         v1 = e1*a31+e6*a32+e5*a33 ; v2 = e6*a31+e2*a32+e4*a33 ; v3 = e5*a31+e4*a32+e3*a33
         c6(i) = a11*u1+a12*u2+a13*u3
         c5(i) = a11*v1+a12*v2+a13*v3
         c4(i) = a21*v1+a22*v2+a23*v3
         c2(i) = a21*u1+a22*u2+a23*u3
         c3(i) = a31*v1+a32*v2+a33*v3
         c1(i) = (e1+e2+e3) - c2(i) - c3(i)
         qm(i) = 0 ; b1(i) = 0 ; b2(i) = 0 ; b3(i) = 0 ; b4(i) = 0 ; b5(i) = 0 ; b6(i) = 0
         w1(i) = 0 ; w2(i) = 0 ; w3(i) = 0 ; rr(i) = 0
      END DO

      !Resolved strain rate/tau on each slip system (r), and its maximum (qm)
      DO s = 1, ns
         x = ss(ip)%itau(s)
         s1 = 0.5_wk*ss(ip)%S(1,s)*x ; s2 = 0.5_wk*ss(ip)%S(2,s)*x ; s3 = 0.5_wk*ss(ip)%S(3,s)*x
         s4 = ss(ip)%S(4,s)*x ; s5 = ss(ip)%S(5,s)*x ; s6 = ss(ip)%S(6,s)*x
!$omp simd
         DO i = 1, nb
            r(i,s) = s1*c1(i)+s2*c2(i)+s3*c3(i)+s4*c4(i)+s5*c5(i)+s6*c6(i)
            qm(i) = MAX(qm(i),ABS(r(i,s)))
         END DO
      END DO

!$omp simd
      DO i = 1, nb
         qm(i) = 1/MAX(qm(i),tinyw)
      END DO

      !Step 3: slip rates relative to the softest system (g). Their sum gives the strain (b1..b6) and rotation (w1..w3) by slip
      DO s = 1, ns
         s1 = ss(ip)%S(1,s) ; s2 = ss(ip)%S(2,s) ; s3 = ss(ip)%S(3,s)
         s4 = ss(ip)%S(4,s) ; s5 = ss(ip)%S(5,s) ; s6 = ss(ip)%S(6,s)
         z1 = ss(ip)%W(1,s) ; z2 = ss(ip)%W(2,s) ; z3 = ss(ip)%W(3,s)
!$omp simd private(x)
         DO i = 1, nb
            x = ABS(r(i,s))*qm(i)
            h(i,s) = x*SQRT(x)
            g(i) = x*x*x
         END DO
         !The loop above gives g for the exponent 3. Here for 3.5 (nmode = 1) and for any other value (nmode = 0)
         IF(nmode == 1) THEN
!$omp simd private(x)
            DO i = 1, nb
               x = ABS(r(i,s))*qm(i) ; g(i) = x*x*h(i,s)
            END DO
         ELSE IF(nmode == 0) THEN
!$omp simd
            DO i = 1, nb
               g(i) = (ABS(r(i,s))*qm(i))**rn
            END DO
         END IF
!$omp simd private(x)
         DO i = 1, nb
            x = SIGN(g(i),r(i,s))
            b1(i) = b1(i)+x*s1 ; b2(i) = b2(i)+x*s2 ; b3(i) = b3(i)+x*s3
            b4(i) = b4(i)+x*s4 ; b5(i) = b5(i)+x*s5 ; b6(i) = b6(i)+x*s6
            w1(i) = w1(i)+x*z1 ; w2(i) = w2(i)+x*z2 ; w3(i) = w3(i)+x*z3
         END DO
      END DO

      !Step 4: slip rate on the softest slip system (least squares)
!$omp simd private(gam0)
      DO i = 1, nb
         gam0 = ( 2*(b4(i)*c4(i)+b5(i)*c5(i)+b6(i)*c6(i)) + b1(i)*c1(i)+b2(i)*c2(i)+b3(i)*c3(i) ) / &
                MAX( 2*(b4(i)*b4(i)+b5(i)*b5(i)+b6(i)*b6(i)) + b1(i)*b1(i)+b2(i)*b2(i)+b3(i)*b3(i), tinyw)
         w1(i) = w1(i)*gam0 ; w2(i) = w2(i)*gam0 ; w3(i) = w3(i)*gam0
         gp(i) = MAX(ABS(gam0),tinyw)**pr
      END DO

      !Step 5: dislocation density and strain energy
      DO s = 1, ns
         ct = ss(ip)%ctau(s)
!$omp simd private(x)
         DO i = 1, nb
            x = ct*h(i,s)*gp(i)
            rr(i) = rr(i) + x*EXP(-lam*x*x)
         END DO
      END DO

      !Steps 6 and 7: grain boundary sliding, mean energy and derivative of the quaternion
!$omp simd reduction(+:em) private(k,act)
      DO i = 1, nb
         k = i0 + i
         act = MERGE(1._wk,0._wk,f(k) >= ss(ip)%fgbs)
         rt(k) = act*rr(i)
         em = em + f(k)*rt(k)
         act = 0.5_wk*act
         dq(k,1) = act*( -(o1-w1(i))*q(k,2) - (o2-w2(i))*q(k,3) - (o3-w3(i))*q(k,4) )
         dq(k,2) = act*(  (o1-w1(i))*q(k,1) + (o2+w2(i))*q(k,4) - (o3+w3(i))*q(k,3) )
         dq(k,3) = act*(  (o2-w2(i))*q(k,1) + (o3+w3(i))*q(k,2) - (o1+w1(i))*q(k,4) )
         dq(k,4) = act*(  (o3-w3(i))*q(k,1) + (o1+w1(i))*q(k,3) - (o2+w2(i))*q(k,2) )
      END DO

   END DO

   END SUBROUTINE rates_gen

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! One 4th-order Runge-Kutta step of strain increment h                   !!!
!!!    q,f    orientations and volume fractions, updated at the end        !!!
!!!    qi,fi  intermediate values, where the rates of the next stage are   !!!
!!!           computed                                                     !!!
!!!    qa,fa  sum of the 4 stages with weights 1/6, 2/6, 2/6, 1/6          !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fab_step(ip,n,e,om,h,q,f)

   INTEGER, INTENT(IN) :: ip,n
   REAL(wk), INTENT(IN) :: e(6),om(3),h
   REAL(wk), INTENT(INOUT) :: q(n,4),f(n)
   REAL(wk) :: qi(n,4),qa(n,4),dq(n,4),fi(n),fa(n),rt(n)
   REAL(wk) :: em,kf,c,w,gbm,sf
   REAL(wk), PARAMETER :: cs(3) = (/ 0.5_wk,0.5_wk,1._wk /), ws(4) = (/ 1._wk,2._wk,2._wk,1._wk /)
   INTEGER :: i,k,is

   gbm = ss(ip)%gbm

   DO is = 1, 4

      !Step 1: rates at the start (is = 1), twice at the middle (is = 2, 3) and at the end (is = 4) of the increment
      IF(is == 1) THEN
         CALL fab_rates(ip,n,e,om,q,f,dq,rt,em)
      ELSE
         CALL fab_rates(ip,n,e,om,qi,fi,dq,rt,em)
      END IF

      !Step 2: kf is the rate of change of the volume of a crystal (grain boundary migration). Add this stage to the
      !weighted sum, and move from the start to the point where the next stage is computed
      w = h*ws(is)/6
      IF(is == 1) THEN

         c = h*cs(1) ; sf = 0
!$omp simd private(kf) reduction(+:sf)
         DO i = 1, n
            kf = gbm*f(i)*(em-rt(i))
            fa(i) = f(i) + w*kf
            fi(i) = MAX(0._wk,f(i)+c*kf) ; sf = sf + fi(i)
         END DO
         DO k = 1, 4
!$omp simd
            DO i = 1, n
               qa(i,k) = q(i,k) + w*dq(i,k)
               qi(i,k) = q(i,k) + c*dq(i,k)
            END DO
         END DO

      ELSE IF(is < 4) THEN

         c = h*cs(is) ; sf = 0
!$omp simd private(kf) reduction(+:sf)
         DO i = 1, n
            kf = gbm*fi(i)*(em-rt(i))
            fa(i) = fa(i) + w*kf
            fi(i) = MAX(0._wk,f(i)+c*kf) ; sf = sf + fi(i)
         END DO
         DO k = 1, 4
!$omp simd
            DO i = 1, n
               qa(i,k) = qa(i,k) + w*dq(i,k)
               qi(i,k) = q(i,k) + c*dq(i,k)
            END DO
         END DO

      ELSE

         sf = 0
!$omp simd private(kf) reduction(+:sf)
         DO i = 1, n
            kf = gbm*fi(i)*(em-rt(i))
            f(i) = fa(i) + w*kf ; sf = sf + f(i)
         END DO

      END IF

      !Step 3: the sum of the volume fractions must remain 1
      IF(is < 4) THEN
         sf = 1/sf
!$omp simd
         DO i = 1, n
            fi(i) = fi(i)*sf
         END DO
      END IF

   END DO

   !Step 4: final volume fractions, normalised, and quaternions of the last stage, divided by their length
   sf = 1/sf
!$omp simd private(c)
   DO i = 1, n
      f(i) = f(i)*sf
      qa(i,1) = qa(i,1)+w*dq(i,1) ; qa(i,2) = qa(i,2)+w*dq(i,2)
      qa(i,3) = qa(i,3)+w*dq(i,3) ; qa(i,4) = qa(i,4)+w*dq(i,4)
      c = 1/SQRT(qa(i,1)*qa(i,1)+qa(i,2)*qa(i,2)+qa(i,3)*qa(i,3)+qa(i,4)*qa(i,4))
      q(i,1) = c*qa(i,1) ; q(i,2) = c*qa(i,2) ; q(i,3) = c*qa(i,3) ; q(i,4) = c*qa(i,4)
   END DO

   END SUBROUTINE fab_step

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Conversions between direction cosines and quaternions                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !!! From direction cosines to quaternions

   SUBROUTINE acs2quat(n,acs,q)

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: acs(n,3,3)
   REAL(wk), INTENT(OUT) :: q(n,4)
   DOUBLE PRECISION :: a(3,3),t(4),p(4),s
   INTEGER :: i,k

   DO i = 1, n
      a = acs(i,:,:)
      !t(k) is 4 times the square of component k. The largest one is used to find the others, to avoid divisions by ~0
      t(1) = 1 + a(1,1) + a(2,2) + a(3,3)
      t(2) = 1 + a(1,1) - a(2,2) - a(3,3)
      t(3) = 1 - a(1,1) + a(2,2) - a(3,3)
      t(4) = 1 - a(1,1) - a(2,2) + a(3,3)
      k = MAXLOC(t,1) ; s = 0.5d0/SQRT(t(k))
      SELECT CASE (k)
      CASE (1) ; p = (/ t(1), a(2,3)-a(3,2), a(3,1)-a(1,3), a(1,2)-a(2,1) /)
      CASE (2) ; p = (/ a(2,3)-a(3,2), t(2), a(1,2)+a(2,1), a(1,3)+a(3,1) /)
      CASE (3) ; p = (/ a(3,1)-a(1,3), a(1,2)+a(2,1), t(3), a(2,3)+a(3,2) /)
      CASE (4) ; p = (/ a(1,2)-a(2,1), a(1,3)+a(3,1), a(2,3)+a(3,2), t(4) /)
      END SELECT
      !The sign of a quaternion is free (q and -q are the same orientation). Rounding errors are removed from its length
      p = p*s ; p = p/SQRT(SUM(p*p))
      q(i,:) = REAL(p,wk)
   END DO

   END SUBROUTINE acs2quat

   !!! From quaternions to direction cosines
   SUBROUTINE quat2acs(n,q,acs)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: q(n,4)
   DOUBLE PRECISION, INTENT(OUT) :: acs(n,3,3)
   DOUBLE PRECISION :: a,b,c,d
   INTEGER :: i

!$omp simd private(a,b,c,d)
   DO i = 1, n
      a = q(i,1) ; b = q(i,2) ; c = q(i,3) ; d = q(i,4)
      acs(i,1,1) = 1-2*(c*c+d*d) ; acs(i,1,2) = 2*(b*c+a*d) ; acs(i,1,3) = 2*(b*d-a*c)
      acs(i,2,1) = 2*(b*c-a*d) ; acs(i,2,2) = 1-2*(b*b+d*d) ; acs(i,2,3) = 2*(c*d+a*b)
      acs(i,3,1) = 2*(b*d+a*c) ; acs(i,3,2) = 2*(c*d-a*b) ; acs(i,3,3) = 1-2*(b*b+c*c)
   END DO

   END SUBROUTINE quat2acs

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Rigid rotation of all crystals: acs = MATMUL(acs,rot)                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fab_rotate(n,rot,q)

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: rot(3,3)
   REAL(wk), INTENT(INOUT) :: q(n,4)
   DOUBLE PRECISION :: r1(1,3,3)
   REAL(wk) :: p(1,4)

   !The rotation matrix becomes a quaternion, which is then multiplied by those of the crystals
   r1(1,:,:) = rot
   CALL acs2quat(1,r1,p)
   CALL fab_qrotate(n,p,q)

   END SUBROUTINE fab_rotate

   !!! Same rotation, given by the quaternion p: product p*q for each crystal, divided by its length
   SUBROUTINE fab_qrotate(n,p,q)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: p(1,4)
   REAL(wk), INTENT(INOUT) :: q(n,4)
   REAL(wk) :: a,b,c,d,s
   INTEGER :: i

!$omp simd private(a,b,c,d,s)
   DO i = 1, n
      a = p(1,1)*q(i,1) - p(1,2)*q(i,2) - p(1,3)*q(i,3) - p(1,4)*q(i,4)
      b = p(1,1)*q(i,2) + p(1,2)*q(i,1) + p(1,3)*q(i,4) - p(1,4)*q(i,3)
      c = p(1,1)*q(i,3) - p(1,2)*q(i,4) + p(1,3)*q(i,1) + p(1,4)*q(i,2)
      d = p(1,1)*q(i,4) + p(1,2)*q(i,3) - p(1,3)*q(i,2) + p(1,4)*q(i,1)
      s = 1/SQRT(a*a+b*b+c*c+d*d)
      q(i,1) = s*a ; q(i,2) = s*b ; q(i,3) = s*c ; q(i,4) = s*d
   END DO

   END SUBROUTINE fab_qrotate

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! True if x is NaN or infinite. Tests the bits of the exponent, so that  !!!
!!! it also works with compiler options that assume that no NaN exists     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   LOGICAL FUNCTION notfinite(x)

   DOUBLE PRECISION, INTENT(IN) :: x
   INTEGER(i8), PARAMETER :: mexp = 9218868437227405312_i8 ! bits of +infinity

   notfinite = IAND(TRANSFER(x,1_i8),mexp) == mexp

   END FUNCTION notfinite

   END MODULE fabric

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! module FABSTORE - fabrics of all aggregates                            !!!
!!!                                                                        !!!
!!! fab(1,m): main phase, fab(2,m): minor phase of aggregate m.            !!!
!!! Memory is allocated only when the fabric of an aggregate is modified   !!!
!!! for the first time: an aggregate without memory has the initial fabric.!!!
!!!                                                                        !!!
!!! Compact storage (wk = single precision), 12 bytes per crystal:         !!!
!!!  - orientation: 8 bytes. The largest component of the quaternion is    !!!
!!!    dropped (it follows from the unit norm), the other three, between   !!!
!!!    -1/sqrt(2) and 1/sqrt(2), are stored as 20 bit integers, together   !!!
!!!    with the index of the dropped one. Rounding error < 7e-7 (8e-5 deg) !!!
!!!  - volume fraction: 4 bytes (single precision)                         !!!
!!! Full storage (wk = double precision), 40 bytes per crystal             !!!
!!!                                                                        !!!
!!! Use: fab_get(ip,m,q,f) reads a fabric, fab_step (module fabric) changes!!!
!!! it, fab_put(ip,m,q,f) saves it. The rest of the code never uses the    !!!
!!! array fab directly                                                     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE fabstore

   USE fabric
   USE, INTRINSIC :: iso_c_binding, ONLY : c_loc,c_f_pointer

   IMPLICIT NONE

   LOGICAL, PARAMETER :: compact = wk == sp

   !!! Fabric of one phase of one aggregate: words of 8 bytes, whose content depends on the storage
   TYPE fabphase
      INTEGER(i8), ALLOCATABLE :: b(:)
   END TYPE fabphase

   TYPE(fabphase), ALLOCATABLE, TARGET, SAVE :: fab(:,:)
   REAL(wk), ALLOCATABLE, SAVE :: q0(:,:)      ! initial orientations
   INTEGER, SAVE :: ncr = 0                    ! crystals per phase

   !!! Maximum strain increment of a fabric update
   DOUBLE PRECISION, PARAMETER :: dsmax = 1d-2

   !!! D-REX_M: consecutive strain increments of an aggregate are added until they reach dsmax, and only then the
   !!! fabric is updated. D-REX_S updates the fabric at every step, because its steps are already equal to dsmax
   LOGICAL, SAVE :: accumulate = .FALSE.
   DOUBLE PRECISION, ALLOCATABLE, SAVE :: acL(:,:,:),acstr(:),acrot(:,:)  ! displacement gradient, strain, rotation

   !!! Compact storage: a component x of a quaternion becomes the integer NINT(x*pscal) + ioff, from 0 to 2^20-1
   INTEGER, PARAMETER :: ioff = 2**19
   REAL(wk), PARAMETER :: pscal = 741453.8_wk  ! (2^19-1)*sqrt(2)

   CONTAINS

   !!! Initial orientations (direction cosines acs0), the same for all the aggregates, and memory for nmark aggregates
   SUBROUTINE fab_init(nmark,n,acs0,acc)

   INTEGER, INTENT(IN) :: nmark,n
   DOUBLE PRECISION, INTENT(IN) :: acs0(n,3,3)
   LOGICAL, INTENT(IN) :: acc   ! accumulate the strain increments

   ncr = n
   accumulate = acc
   ALLOCATE(q0(n,4),fab(2,nmark))
   IF(accumulate) THEN
      ALLOCATE(acL(3,3,nmark),acstr(nmark),acrot(4,nmark))
      acL = 0d0 ; acstr = 0d0 ; acrot = 0d0 ; acrot(1,:) = 1d0
   END IF
   CALL acs2quat(n,acs0,q0)

   END SUBROUTINE fab_init

   !!! Number of 8 byte words for one phase of one aggregate
   INTEGER FUNCTION fab_words(n)
   INTEGER, INTENT(IN) :: n
   fab_words = 5*n
   IF(compact) fab_words = n + (n+1)/2
   END FUNCTION fab_words

   !!! Back to the initial fabric
   SUBROUTINE fab_reset(m)
   INTEGER, INTENT(IN) :: m
   IF(ALLOCATED(fab(1,m)%b)) DEALLOCATE(fab(1,m)%b)
   IF(ALLOCATED(fab(2,m)%b)) DEALLOCATE(fab(2,m)%b)
   IF(accumulate) THEN
      acL(:,:,m) = 0d0 ; acstr(m) = 0d0 ; acrot(:,m) = (/ 1d0,0d0,0d0,0d0 /)
   END IF
   END SUBROUTINE fab_reset

   !!! Read the fabric of phase ip of aggregate m
   SUBROUTINE fab_get(ip,m,q,f)

   INTEGER, INTENT(IN) :: ip,m
   REAL(wk), INTENT(OUT) :: q(ncr,4),f(ncr)
   REAL(sp), POINTER, CONTIGUOUS :: fs(:)
   REAL(dp), POINTER, CONTIGUOUS :: d(:,:)
   INTEGER :: i

   !Never deformed: initial orientations and equal volumes. Compact storage: n words with the orientations, then the volume
   !fractions (two in each word, read as single precision numbers). Full storage: 5 numbers in double precision per crystal
   IF(.NOT. ALLOCATED(fab(ip,m)%b)) THEN
      q = q0 ; f = 1._wk/REAL(ncr,wk)
   ELSE IF(compact) THEN
      CALL unpackq(ncr,fab(ip,m)%b,q)
      CALL c_f_pointer(c_loc(fab(ip,m)%b(ncr+1)),fs,(/ncr/))
      DO i = 1, ncr ; f(i) = REAL(fs(i),wk) ; END DO
   ELSE
      CALL c_f_pointer(c_loc(fab(ip,m)%b(1)),d,(/ncr,5/))
      q = REAL(d(:,1:4),wk) ; f = REAL(d(:,5),wk)
   END IF

   END SUBROUTINE fab_get

   !!! Save the fabric of phase ip of aggregate m
   SUBROUTINE fab_put(ip,m,q,f)

   INTEGER, INTENT(IN) :: ip,m
   REAL(wk), INTENT(IN) :: q(ncr,4),f(ncr)
   REAL(sp), POINTER, CONTIGUOUS :: fs(:)
   REAL(dp), POINTER, CONTIGUOUS :: d(:,:)
   INTEGER :: i

   !Allocate the memory the first time, then write in the same order as in fab_get
   IF(.NOT. ALLOCATED(fab(ip,m)%b)) ALLOCATE(fab(ip,m)%b(fab_words(ncr)))
   IF(compact) THEN
      CALL packq(ncr,q,fab(ip,m)%b)
      CALL c_f_pointer(c_loc(fab(ip,m)%b(ncr+1)),fs,(/ncr/))
      DO i = 1, ncr ; fs(i) = REAL(f(i),sp) ; END DO
   ELSE
      CALL c_f_pointer(c_loc(fab(ip,m)%b(1)),d,(/ncr,5/))
      d(:,1:4) = q ; d(:,5) = f
   END IF

   END SUBROUTINE fab_put

   !!! Same as fab_get/fab_put with direction cosines and double precision
   SUBROUTINE fab_getacs(ip,m,acs,odf)

   INTEGER, INTENT(IN) :: ip,m
   DOUBLE PRECISION, INTENT(OUT) :: acs(ncr,3,3),odf(ncr)
   REAL(wk) :: q(ncr,4),f(ncr)

   CALL fab_get(ip,m,q,f)
   CALL quat2acs(ncr,q,acs)
   odf = f

   END SUBROUTINE fab_getacs

   SUBROUTINE fab_putacs(ip,m,acs,odf)

   INTEGER, INTENT(IN) :: ip,m
   DOUBLE PRECISION, INTENT(IN) :: acs(ncr,3,3),odf(ncr)
   REAL(wk) :: q(ncr,4),f(ncr)

   CALL acs2quat(ncr,acs,q)
   f = REAL(odf,wk)
   CALL fab_put(ip,m,q,f)

   END SUBROUTINE fab_putacs

   !!! Compression of unit quaternions in 8 bytes
   SUBROUTINE packq(n,q,p)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: q(n,4)
   INTEGER(i8), INTENT(OUT) :: p(n)
   REAL(wk) :: a1,a2,a3,a4,x,y,z,s
   LOGICAL :: l1,l2,l3
   INTEGER :: i,k,ix,iy,iz

!$omp simd private(a1,a2,a3,a4,x,y,z,s,l1,l2,l3,k,ix,iy,iz)
   DO i = 1, n
      !Step 1: index k (0-3) of the largest component. MERGE is used in place of IF, so that the loop is vectorised
      a1 = ABS(q(i,1)) ; a2 = ABS(q(i,2)) ; a3 = ABS(q(i,3)) ; a4 = ABS(q(i,4))
      l1 = a1 >= MAX(a2,MAX(a3,a4))
      l2 = (.NOT. l1) .AND. a2 >= MAX(a3,a4)
      l3 = (.NOT. l1) .AND. (.NOT. l2) .AND. a3 >= a4
      k = MERGE(0,MERGE(1,MERGE(2,3,l3),l2),l1)
      !Step 2: change the sign of the quaternion if the largest component is < 0, so that it can be found from the others
      s = MERGE(q(i,1),MERGE(q(i,2),MERGE(q(i,3),q(i,4),l3),l2),l1)
      s = SIGN(pscal,s)
      !Step 3: the other three components, in their order
      x = MERGE(q(i,2),q(i,1),l1)
      y = MERGE(q(i,3),q(i,2),l1 .OR. l2)
      z = MERGE(q(i,4),q(i,3),l1 .OR. l2 .OR. l3)
      !Step 4: convert them to integers and put them in one word: k in bits 60-61, x in 40-59, y in 20-39, z in 0-19
      ix = NINT(x*s)+ioff ; iy = NINT(y*s)+ioff ; iz = NINT(z*s)+ioff
      p(i) = IOR(ISHFT(INT(k,i8),60),IOR(ISHFT(INT(ix,i8),40),IOR(ISHFT(INT(iy,i8),20),INT(iz,i8))))
   END DO

   END SUBROUTINE packq

   !!! Inverse of packq
   SUBROUTINE unpackq(n,p,q)

   INTEGER, INTENT(IN) :: n
   INTEGER(i8), INTENT(IN) :: p(n)
   REAL(wk), INTENT(OUT) :: q(n,4)
   REAL(wk) :: x,y,z,d
   REAL(wk), PARAMETER :: rs = 1/pscal
   INTEGER, PARAMETER :: m20 = 2**20-1
   INTEGER :: i,k

!$omp simd private(x,y,z,d,k)
   DO i = 1, n
      !Step 1: read the index of the largest component and the three integers, and convert them to real numbers
      k = INT(ISHFT(p(i),-60))
      x = rs*REAL(INT(IAND(ISHFT(p(i),-40),INT(m20,i8)))-ioff,wk)
      y = rs*REAL(INT(IAND(ISHFT(p(i),-20),INT(m20,i8)))-ioff,wk)
      z = rs*REAL(INT(IAND(p(i),INT(m20,i8)))-ioff,wk)
      !Step 2: largest component, from the unit length of the quaternion
      d = SQRT(MAX(0._wk,1-x*x-y*y-z*z))
      !Step 3: put the four components back in their order
      q(i,1) = MERGE(d,x,k == 0)
      q(i,2) = MERGE(x,MERGE(d,y,k == 1),k == 0)
      q(i,3) = MERGE(y,MERGE(d,z,k == 2),k <= 1)
      q(i,4) = MERGE(z,d,k <= 2)
   END DO

   END SUBROUTINE unpackq

   END MODULE fabstore
