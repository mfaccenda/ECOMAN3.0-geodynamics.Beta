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
!!!    calls fab_rates, which selects rates_ol, rates_en or rates_gen      !!!
!!!  These calls are done by fab_update, in module fabstore below          !!!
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
      REAL(wk) :: yt = 0                  ! LOG(chi): threshold for grain boundary sliding, see fab_step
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
      ss(ip)%yt   = REAL(LOG(MAX(chi(k),1d-30)),wk)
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
!!! Exponential and natural logarithm. In single precision they are        !!!
!!! computed here with polynomials (relative error < 1e-5), so that any    !!!
!!! compiler can vectorise the loops over the crystals                     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ELEMENTAL REAL(wk) FUNCTION fexp(x)
!$omp declare simd(fexp) notinbranch

   REAL(wk), INTENT(IN) :: x
   REAL(sp) :: z,r
   INTEGER :: k

   IF(wk == dp) THEN
      fexp = EXP(x)
   ELSE
      !exp(x) = 2^(z-127) = 2^(k-127) * 2^r, where k is the integer part of z and r (0-1) the rest. The bits of the first
      !number are those of k, the second one is a polynomial
      z = MAX(1.44269504_sp*REAL(x,sp) + 127._sp,1._sp)
      k = INT(z)
      r = z - REAL(k,sp)
      r = (((1.353416049e-2_sp*r + 5.201147487e-2_sp)*r + 2.414427485e-1_sp)*r + 6.930038360e-1_sp)*r + 1.000002593_sp
      fexp = REAL(r*TRANSFER(ISHFT(k,23),1._sp),wk)
   END IF

   END FUNCTION fexp

   !!! x^p, for x > 0
   ELEMENTAL REAL(wk) FUNCTION fpow(x,p)
!$omp declare simd(fpow) uniform(p) notinbranch

   REAL(wk), INTENT(IN) :: x
   REAL(wk), VALUE :: p
   REAL(sp) :: z,r
   INTEGER :: k
   INTEGER, PARAMETER :: i1 = 4913933, i2 = 8388607, i3 = 1060439283 ! bits of 1 - bits of SQRT(1/2), 2^23-1, bits of SQRT(1/2)

   IF(wk == dp) THEN
      fpow = x**p
   ELSE
      !Logarithm of x in base 2: exponent of x + log2(1+r), with 1+r between SQRT(1/2) and SQRT(2)
      k = TRANSFER(REAL(x,sp),1) + i1
      r = TRANSFER(IAND(k,i2) + i3,1._sp) - 1._sp
      z = (((-2.066033330e-1_sp*r + 3.221424622e-1_sp)*r - 3.674840004e-1_sp)*r + 4.793497254e-1_sp)*r - 7.211322590e-1_sp
      z = (z*r + 1.442713420_sp)*r + REAL(ISHFT(k,-23),sp)
      !Then 2^(p*log2(x)), as in fexp
      z = REAL(p,sp)*z + 127._sp*(1._sp - REAL(p,sp))
      k = INT(z)
      r = z - REAL(k,sp)
      r = (((1.353416049e-2_sp*r + 5.201147487e-2_sp)*r + 2.414427485e-1_sp)*r + 6.930038360e-1_sp)*r + 1.000002593_sp
      fpow = REAL(r*TRANSFER(ISHFT(k,23),1._sp),wk)
   END IF

   END FUNCTION fpow

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Rotation rate and strain energy of the crystals that deform by         !!!
!!! dislocation creep                                                      !!!
!!!  e(6)  strain rate/epsnot (11,22,33,23,13,12)                          !!!
!!!  q     orientations                                                    !!!
!!!  w     1/2 of the rotation rate due to the slip, about the crystal axes!!!
!!!        (the rotation of the flow is added in fab_middle and fab_grow)  !!!
!!!  en    strain energy                                                   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fab_rates(ip,n,e,q,w,en)

   INTEGER, INTENT(IN) :: ip,n
   REAL(wk), INTENT(IN) :: e(6),q(n,4)
   REAL(wk), INTENT(OUT) :: w(n,3),en(n)

   IF(ip == 1 .AND. ss(1)%stdol) THEN
      CALL rates_ol(n,e,q(:,1),q(:,2),q(:,3),q(:,4),w(:,1),w(:,2),w(:,3),en)
   ELSE IF(ip == 6) THEN
      CALL rates_en(n,e,q(:,1),q(:,2),q(:,3),q(:,4),w(:,1),w(:,2),w(:,3),en)
   ELSE
      CALL rates_gen(ip,n,e,q,w,en)
   END IF

   END SUBROUTINE fab_rates

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Olivine with stress exponent 3.5 and [100](010), [100](001), [001](010)!!!
!!! (the standard case; anything else is treated by rates_gen)             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rates_ol(n,e,q1,q2,q3,q4,w1,w2,w3,en)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: e(6)
   REAL(wk), DIMENSION(n), INTENT(IN) :: q1,q2,q3,q4
   REAL(wk), DIMENSION(n), INTENT(OUT) :: w1,w2,w3,en
   REAL(wk) :: e1,e2,e3,e4,e5,e6,t1,t2,t3,c1,c2,c3,lam,pr
   REAL(wk) :: a11,a12,a13,a21,a22,a23,a31,a32,a33,u1,u2,u3,v1,v2,v3
   REAL(wk) :: s12,s13,s23,r1,r2,r3,g1,g2,g3,qm,h1,h2,h3,gam0,gp
   REAL(wk) :: x1,x2,x3,p1,p2,p3,p4,t4
   INTEGER :: i

   !Local copies of the constants, so that the loop below is vectorised
   e1 = e(1) ; e2 = e(2) ; e3 = e(3) ; e4 = e(4) ; e5 = e(5) ; e6 = e(6)
   t1 = ss(1)%itau(1) ; t2 = ss(1)%itau(2) ; t3 = ss(1)%itau(3)
   c1 = ss(1)%ctau(1) ; c2 = ss(1)%ctau(2) ; c3 = ss(1)%ctau(3)
   lam = -ss(1)%lam ; pr = ss(1)%pr

!$omp simd private(a11,a12,a13,a21,a22,a23,a31,a32,a33,u1,u2,u3,v1,v2,v3, &
!$omp&   s12,s13,s23,r1,r2,r3,g1,g2,g3,qm,h1,h2,h3,gam0,gp,x1,x2,x3,p1,p2,p3,p4,t4)
   DO i = 1, n

      !Step 1: crystal axes in the external frame, from the quaternion. a(p,:) is the p-th axis
      p1 = 2*q1(i) ; p2 = 2*q2(i) ; p3 = 2*q3(i) ; p4 = 2*q4(i)
      t4 = 1 - p4*q4(i) ; a11 = t4 - p3*q3(i) ; a22 = t4 - p2*q2(i) ; a33 = 1 - p2*q2(i) - p3*q3(i)
      x1 = p1*q4(i) ; a12 = p2*q3(i) + x1 ; a21 = p2*q3(i) - x1
      x2 = p1*q3(i) ; a31 = p2*q4(i) + x2 ; a13 = p2*q4(i) - x2
      x3 = p1*q2(i) ; a23 = p3*q4(i) + x3 ; a32 = p3*q4(i) - x3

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

      !Step 5: dislocation density of each slip system (x1,x2,x3) and strain energy of the crystal
      gp = fpow(MAX(ABS(gam0),tinyw),pr)
      x1 = c1*h1*gp ; x2 = c2*h2*gp ; x3 = c3*h3*gp
      en(i) = x1*fexp(lam*x1*x1) + x2*fexp(lam*x2*x2) + x3*fexp(lam*x3*x3)

      !Step 6: rotation rate
      gam0 = 0.5_wk*gam0
      w1(i) = gam0*g3 ; w2(i) = gam0*g2 ; w3(i) = -gam0*g1

   END DO

   END SUBROUTINE rates_ol

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Enstatite: [001](100) only, for which gam0 = 13 component of the strain!!!
!!! rate in the crystal frame                                              !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rates_en(n,e,q1,q2,q3,q4,w1,w2,w3,en)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: e(6)
   REAL(wk), DIMENSION(n), INTENT(IN) :: q1,q2,q3,q4
   REAL(wk), DIMENSION(n), INTENT(OUT) :: w1,w2,w3,en
   REAL(wk) :: e1,e2,e3,e4,e5,e6,lam,pr,c5,gfac
   REAL(wk) :: a11,a12,a13,a31,a32,a33,gam0,x
   INTEGER :: i

   e1 = e(1) ; e2 = e(2) ; e3 = e(3) ; e4 = e(4) ; e5 = e(5) ; e6 = e(6)
   lam = -ss(6)%lam ; pr = ss(6)%pr ; c5 = ss(6)%ctau(1) ; gfac = ss(6)%gfac

!$omp simd private(a11,a12,a13,a31,a32,a33,gam0,x)
   DO i = 1, n

      !Step 1: axes [100] and [001] in the external frame
      a11 = 1-2*(q3(i)*q3(i)+q4(i)*q4(i)) ; a12 = 2*(q2(i)*q3(i)+q1(i)*q4(i)) ; a13 = 2*(q2(i)*q4(i)-q1(i)*q3(i))
      a31 = 2*(q2(i)*q4(i)+q1(i)*q3(i)) ; a32 = 2*(q3(i)*q4(i)-q1(i)*q2(i)) ; a33 = 1-2*(q2(i)*q2(i)+q3(i)*q3(i))

      !Step 2: slip rate = component 13 of the strain rate in the crystal frame, weighted relative to olivine
      gam0 = gfac*( a31*(e1*a11+e6*a12+e5*a13) + a32*(e6*a11+e2*a12+e4*a13) + a33*(e5*a11+e4*a12+e3*a13) )

      !Step 3: dislocation density and strain energy
      x = c5*fpow(MAX(ABS(gam0),tinyw),pr)
      en(i) = x*fexp(lam*x*x)

      !Step 4: the slip rotates the crystal only about its [010] axis
      w1(i) = 0 ; w2(i) = -0.5_wk*gam0 ; w3(i) = 0

   END DO

   END SUBROUTINE rates_en

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Any set of slip systems (wadsleyite, bridgmanite, post-perovskite)     !!!
!!! Same steps as in rates_ol, but the sums over the slip systems are in   !!!
!!! the outer loops and those over the crystals in the inner ones. The     !!!
!!! crystals are divided in blocks of nblk, whose data remain in the cache !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rates_gen(ip,n,e,q,w,en)

   INTEGER, INTENT(IN) :: ip,n
   REAL(wk), INTENT(IN) :: e(6),q(n,4)
   REAL(wk), INTENT(OUT) :: w(n,3),en(n)
   REAL(wk), DIMENSION(nblk) :: c1,c2,c3,c4,c5,c6,qm,b1,b2,b3,b4,b5,b6,w1,w2,w3,gp,rr,g
   REAL(wk) :: r(nblk,12),h(nblk,12)
   REAL(wk) :: a11,a12,a13,a21,a22,a23,a31,a32,a33,u1,u2,u3,v1,v2,v3,x,gam0
   REAL(wk) :: e1,e2,e3,e4,e5,e6,s1,s2,s3,s4,s5,s6,lam,pr,rn,ct,z1,z2,z3
   INTEGER :: i,k,i0,nb,s,ns,nmode

   e1 = e(1) ; e2 = e(2) ; e3 = e(3) ; e4 = e(4) ; e5 = e(5) ; e6 = e(6)
   ns = ss(ip)%ns ; nmode = ss(ip)%nmode ; rn = ss(ip)%rn ; pr = ss(ip)%pr ; lam = -ss(ip)%lam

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
         !h = x^1.5 and g = x^n, where x = r/rmax: exponent n = 3.5 (nmode = 1), 3 (nmode = 2), any other value (nmode = 0)
!$omp simd private(x)
         DO i = 1, nb
            x = ABS(r(i,s))*qm(i)
            h(i,s) = x*SQRT(x)
            g(i) = x*x*x
         END DO
         IF(nmode == 1) THEN
!$omp simd private(x)
            DO i = 1, nb
               x = ABS(r(i,s))*qm(i) ; g(i) = x*x*h(i,s)
            END DO
         ELSE IF(nmode == 0) THEN
!$omp simd
            DO i = 1, nb
               g(i) = fpow(MAX(ABS(r(i,s))*qm(i),tinyw),rn)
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
         gp(i) = fpow(MAX(ABS(gam0),tinyw),pr)
         gam0 = 0.5_wk*gam0
         w(i0+i,1) = w1(i)*gam0 ; w(i0+i,2) = w2(i)*gam0 ; w(i0+i,3) = w3(i)*gam0
      END DO

      !Step 5: dislocation density and strain energy
      DO s = 1, ns
         ct = ss(ip)%ctau(s)
!$omp simd private(x)
         DO i = 1, nb
            x = ct*h(i,s)*gp(i)
            rr(i) = rr(i) + x*fexp(lam*x*x)
         END DO
      END DO

      en(i0+1:i0+nb) = rr(1:nb)

   END DO

   END SUBROUTINE rates_gen

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! One step of strain increment h                                         !!!
!!!                                                                        !!!
!!!    om     1/2 of the vorticity/epsnot                                  !!!
!!!    q,f    orientations and volume fractions, updated at the end        !!!
!!!    y      LOG(f*n), i.e., logarithm of the volume relative to the mean !!!
!!!    w,en   rotation rates by slip and energies (see fab_rates) at the   !!!
!!!           middle of the previous step, and then of this one            !!!
!!!    em     mean energy during the previous step (< 0: w, en and em are  !!!
!!!           not known), and then during this one                         !!!
!!!                                                                        !!!
!!! Midpoint method (second order): rotation rates and energies at the     !!!
!!! middle of the step give the fabric at its end. The orientations at the !!!
!!! middle are found with the rates of the previous step, so that they are !!!
!!! computed only once per step. For given energies, the change of the     !!!
!!! volumes and the grain boundary sliding are not approximated. The       !!!
!!! logarithm of a volume changes with constant rate:                      !!!
!!!                                                                        !!!
!!!    dy/dt = gbm*(<E> - E)  dislocation creep (volume >= threshold)      !!!
!!!    dy/dt = gbm*<E>        grain boundary sliding (volume < threshold)  !!!
!!!                                                                        !!!
!!! and the time at which it reaches the threshold is known. A crystal     !!!
!!! with E > <E> shrinks to the threshold and then remains there, because  !!!
!!! below it it would grow: it deforms by dislocation creep only for the   !!!
!!! fraction <E>/E of the time, so that its volume does not change.        !!!
!!! These crystals are the reason why much smaller steps are needed when   !!!
!!! the energy is simply set to 0 below the threshold                      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fab_step(ip,n,e,om,h,q,f,y,w,en,em)

   INTEGER, INTENT(IN) :: ip,n
   REAL(wk), INTENT(IN) :: e(6),om(3),h
   REAL(wk), INTENT(INOUT) :: q(n,4),f(n),y(n),w(n,3),en(n),em
   REAL(wk) :: qm(n,4),yt
   INTEGER :: i

   !Step 1: rates at the start, if those of the previous step are not known
   IF(em < 0) THEN
      CALL fab_rates(ip,n,e,q,w,en)
      em = 0 ; yt = ss(ip)%yt
!$omp simd reduction(+:em)
      DO i = 1, n
         em = em + MERGE(f(i)*en(i),0._wk,y(i) >= yt)
      END DO
   END IF

   !Step 2: orientations and rates at the middle
   CALL fab_middle(ip,n,0.5_wk*h,om,q,y,w,en,em,qm)
   CALL fab_rates(ip,n,e,qm,w,en)

   !Step 3: fabric at the end
   CALL fab_grow(ip,n,h,om,qm,w,en,q,f,y,em)

   END SUBROUTINE fab_step

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Orientations qm after a strain h, from those at the start (q). act =   !!!
!!! strain during which a crystal deforms by dislocation creep and rotates !!!
!!! (see fab_grow)                                                         !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fab_middle(ip,n,h,om,q,y,w,en,em,qm)

   INTEGER, INTENT(IN) :: ip,n
   REAL(wk), INTENT(IN) :: h,om(3),q(n,4),y(n),w(n,3),en(n),em
   REAL(wk), INTENT(OUT) :: qm(n,4)
   REAL(wk) :: rgbm,yt,rb,z,r,act,p1,p2,p3,p4,c,o1,o2,o3
   INTEGER :: i

   rgbm = 1/MAX(ss(ip)%gbm,tinyw) ; yt = ss(ip)%yt ; rb = 1/MAX(ss(ip)%gbm*em,tinyw)
   o1 = 0.5_wk*om(1) ; o2 = 0.5_wk*om(2) ; o3 = 0.5_wk*om(3)

!$omp simd private(z,r,act,p1,p2,p3,p4,c)
   DO i = 1, n
      z = y(i) - yt
      r = h - MIN(h,MAX(-z,0._wk)*rb)
      act = MIN(r,(MAX(z,0._wk)*rgbm + r*em)/MAX(en(i),tinyw))
      p1 = q(i,1) - act*((o1-w(i,1))*q(i,2) + (o2-w(i,2))*q(i,3) + (o3-w(i,3))*q(i,4))
      p2 = q(i,2) + act*((o1-w(i,1))*q(i,1) + (o2+w(i,2))*q(i,4) - (o3+w(i,3))*q(i,3))
      p3 = q(i,3) + act*((o2-w(i,2))*q(i,1) + (o3+w(i,3))*q(i,2) - (o1+w(i,1))*q(i,4))
      p4 = q(i,4) + act*((o3-w(i,3))*q(i,1) + (o1+w(i,1))*q(i,3) - (o2+w(i,2))*q(i,2))
      c = p1*p1 + p2*p2 + p3*p3 + p4*p4 - 1
      c = 1 - c*(0.5_wk - 0.375_wk*c)
      qm(i,1) = c*p1 ; qm(i,2) = c*p2 ; qm(i,3) = c*p3 ; qm(i,4) = c*p4
   END DO

   END SUBROUTINE fab_middle

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Fabric q,f,y after a strain h, with constant rotation rates and        !!!
!!! energies (w,en), those at the middle of the step (orientations qm).    !!!
!!! em = mean energy, in input that of the previous step                   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fab_grow(ip,n,h,om,qm,w,en,q,f,y,em)

   INTEGER, INTENT(IN) :: ip,n
   REAL(wk), INTENT(IN) :: h,om(3),qm(n,4),w(n,3),en(n)
   REAL(wk), INTENT(INOUT) :: q(n,4),f(n),y(n),em
   REAL(wk) :: gbm,rgbm,yt,b,rb,a,z,zp,t0,t1,r,act,sd,ss1,p1,p2,p3,p4,c,o1,o2,o3
   REAL(wk), PARAMETER :: tiny0 = 1e-20_wk
   INTEGER :: i

   gbm = ss(ip)%gbm ; rgbm = 1/MAX(gbm,tinyw) ; yt = ss(ip)%yt
   o1 = 0.5_wk*om(1) ; o2 = 0.5_wk*om(2) ; o3 = 0.5_wk*om(3)

   !Step 1: mean energy during h. The time h of each crystal has three parts:
   !   t0      grain boundary sliding, from below the threshold up to it (energy 0)
   !   t1      dislocation creep above the threshold (energy en)
   !   r - t1  at the threshold, where the volume is constant and so the average energy of the crystal is equal to em
   !The sum over the crystals, sd = first two parts and ss1 = third part, gives em*h = sd + em*ss1
   b = gbm*em ; rb = 1/MAX(b,tinyw)
   sd = 0 ; ss1 = 0
!$omp simd private(z,zp,t0,t1,r) reduction(+:sd,ss1)
   DO i = 1, n
      z = y(i) - yt ; zp = MAX(z,0._wk)
      t0 = MIN(h,MAX(-z,0._wk)*rb) ; r = h - t0
      t1 = MIN(r,(zp+tiny0)/MAX(gbm*(en(i)-em),tinyw))
      sd = sd + f(i)*en(i)*t1
      ss1 = ss1 + f(i)*(r-t1)
   END DO
   em = sd/MAX(h-ss1,1e-3_wk*h)

   !Step 2: new volume and orientation. act = strain during which the crystal deforms by dislocation creep and rotates
   b = gbm*em ; rb = 1/MAX(b,tinyw)
   sd = 0
!$omp simd private(z,zp,t0,r,act,p1,p2,p3,p4,c) reduction(+:sd)
   DO i = 1, n
      z = y(i) - yt ; zp = MAX(z,0._wk)
      t0 = MIN(h,MAX(-z,0._wk)*rb) ; r = h - t0
      act = MIN(r,(zp*rgbm + r*em)/MAX(en(i),tinyw))
      y(i) = yt + MIN(z,0._wk) + b*t0 + MAX(0._wk,zp-gbm*(en(i)-em)*r)
      f(i) = fexp(y(i))
      sd = sd + f(i)
      p1 = q(i,1) - act*((o1-w(i,1))*qm(i,2) + (o2-w(i,2))*qm(i,3) + (o3-w(i,3))*qm(i,4))
      p2 = q(i,2) + act*((o1-w(i,1))*qm(i,1) + (o2+w(i,2))*qm(i,4) - (o3+w(i,3))*qm(i,3))
      p3 = q(i,3) + act*((o2-w(i,2))*qm(i,1) + (o3+w(i,3))*qm(i,2) - (o1+w(i,1))*qm(i,4))
      p4 = q(i,4) + act*((o3-w(i,3))*qm(i,1) + (o1+w(i,1))*qm(i,3) - (o2+w(i,2))*qm(i,2))
      !Length of the quaternion = 1. Its square 1+c is always very close to 1: series of 1/SQRT(1+c)
      c = p1*p1 + p2*p2 + p3*p3 + p4*p4 - 1
      c = 1 - c*(0.5_wk - 0.375_wk*c)
      q(i,1) = c*p1 ; q(i,2) = c*p2 ; q(i,3) = c*p3 ; q(i,4) = c*p4
   END DO

   !Step 3: the sum of the volume fractions must be 1
   a = 1/sd ; b = LOG(n*a)
!$omp simd
   DO i = 1, n
      f(i) = a*f(i) ; y(i) = y(i) + b
   END DO

   END SUBROUTINE fab_grow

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
   REAL(wk), INTENT(OUT) :: acs(n,3,3)
   REAL(wk) :: a,b,c,d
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

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Reference strain of D-Rex: largest eigenvalue, in absolute value, of   !!!
!!! the symmetric part of the tensor a (velocity gradient or velocity      !!!
!!! gradient * time)                                                       !!!
!!!                                                                        !!!
!!! With m = mean of the diagonal, the eigenvalues are                     !!!
!!!    m + 2*r*COS(x) , m + 2*r*COS(x + 120) , m + 2*r*COS(x - 120)        !!!
!!! where r and d = COS(3*x) come from the invariants of the tensor.       !!!
!!! c = COS(x) = COS(ACOS(d)/3) is computed with a polynomial, for d from 0!!!
!!! to 1 (relative error 1e-8)                                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PURE DOUBLE PRECISION FUNCTION maxstrain(a)

   DOUBLE PRECISION, INTENT(IN) :: a(3,3)
   DOUBLE PRECISION :: m,e1,e2,e3,e4,e5,e6,p,r,d,d2,c

   m = (a(1,1)+a(2,2)+a(3,3))/3d0
   e1 = a(1,1)-m ; e2 = a(2,2)-m ; e3 = a(3,3)-m
   e4 = 0.5d0*(a(2,3)+a(3,2)) ; e5 = 0.5d0*(a(1,3)+a(3,1)) ; e6 = 0.5d0*(a(1,2)+a(2,1))

   !Step 1: r and d, from the square of the tensor and from its determinant
   p = (e1*e1 + e2*e2 + e3*e3 + 2d0*(e4*e4 + e5*e5 + e6*e6))/6d0
   IF(.NOT. p > 0d0) THEN
      maxstrain = ABS(m)
      RETURN
   END IF
   r = SQRT(p)
   d = 0.5d0*(e1*(e2*e3-e4*e4) - e6*(e6*e3-e4*e5) + e5*(e6*e4-e2*e5))/(p*r)

   !Step 2: the largest of the three eigenvalues for |d|. If d < 0 the eigenvalues have the opposite sign
   IF(d < 0d0) m = -m
   d = MIN(1d0,ABS(d)) ; d2 = d*d
   c = (0.86602541481d0 + 0.16666519134d0*d) + d2*(-0.048079647809d0 + 0.024405840578d0*d) &
     + d2*d2*((-0.014327297069d0 + 0.0077188135544d0*d) + d2*(-0.0029619869488d0 + 0.00055367980493d0*d))
   maxstrain = m + 2d0*r*c

   !Step 3: compare it with the smallest one, m + 2*r*COS(x + 120), which can be larger in absolute value if m < 0
   IF(m < 0d0) maxstrain = MAX(ABS(maxstrain),ABS(m - r*(c + SQRT(3d0*MAX(0d0,1d0-c*c)))))

   END FUNCTION maxstrain

   END MODULE fabric

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! module FABSTORE - fabric of an aggregate                               !!!
!!!                                                                        !!!
!!! The fabric that is being computed is in a variable of type fabaggr.    !!!
!!! In D-REX_M each thread has only one: an aggregate is computed along    !!!
!!! its whole path, and then the same variable is used for another one.    !!!
!!! Only when the run is divided in several parts (see timeinterp.f90) the !!!
!!! fabrics of all the aggregates are saved at the end of each part, with  !!!
!!! 8 bytes per crystal (fab_save and fab_load)                            !!!
!!!                                                                        !!!
!!! FRAME OF THE CRYSTALS: the rotations that are the same for all the     !!!
!!! crystals (see fluid_rotation in strainLPO.f90) only change the matrix  !!!
!!! r, and not the crystals. A vector with components v in the frame of    !!!
!!! the crystals has components r*v in the external frame                  !!!
!!!                                                                        !!!
!!! STRAIN INCREMENTS: consecutive increments (velocity gradient * time)   !!!
!!! are added in the tensor a, and then the crystals are updated with only !!!
!!! one step of D-Rex (fab_update), which takes a large part of the        !!!
!!! computing time. The sum is not larger than dsmax, and its increments   !!!
!!! must have similar velocity gradients, otherwise their mean would give a!!!
!!! less accurate fabric. This is checked with the variance v of the sum,  !!!
!!! not larger than dsvar (see varsum in strainLPO.f90)                    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE fabstore

   USE fabric

   IMPLICIT NONE

   !!! Maximum strain of a step of D-Rex: larger increments are divided, smaller ones are added up to this value. With 2.5% the
   !!! error is < 0.4% of the change of the fabric in simple flows
   DOUBLE PRECISION, PARAMETER :: dsmax = 2.5d-2

   !!! Maximum variance of a sum of increments. For a sum of 2.5%, 5e-5 means that the velocity gradients (divided by the strain
   !!! rate) differ from their mean by about 4%. When the sum is smaller, larger differences are accepted
   DOUBLE PRECISION, PARAMETER :: dsvar = 5d-5

   DOUBLE PRECISION, PARAMETER :: id3(3,3) = RESHAPE((/ 1d0,0d0,0d0, 0d0,1d0,0d0, 0d0,0d0,1d0 /),(/3,3/)) ! identity

   INTEGER, SAVE :: ncr = 0                    ! crystals per phase
   REAL(wk), ALLOCATABLE, SAVE :: q0(:,:)      ! initial orientations, the same for all the aggregates

   TYPE fabaggr
      !Phase 1 = main phase, 2 = enstatite (only in the upper mantle)
      LOGICAL :: new(2) = .TRUE.               ! phase not deformed yet: initial orientations and equal volumes
      REAL(wk), ALLOCATABLE :: q(:,:,:)        ! (ncr,4,2) orientations
      REAL(wk), ALLOCATABLE :: f(:,:)          ! (ncr,2) volume fractions
      REAL(wk), ALLOCATABLE :: y(:,:)          ! (ncr,2) LOG(ncr*f)
      REAL(wk), ALLOCATABLE :: w(:,:,:)        ! (ncr,3,2) rotation rates and energies during the last step, used by
      REAL(wk), ALLOCATABLE :: en(:,:)         ! (ncr,2)   the next one (see fab_step)
      REAL(wk) :: em(2) = -1                   ! mean energy during the last step (< 0: w, en and em are not known)
      DOUBLE PRECISION :: r(3,3) = id3         ! frame of the crystals, see above
      LOGICAL :: rot = .FALSE.                 ! .TRUE. if r is not the identity
      DOUBLE PRECISION :: a(3,3) = 0d0         ! sum of the increments (velocity gradient * time) not applied yet
      DOUBLE PRECISION :: s = 0d0, v = 0d0     ! size and variance of this sum
   END TYPE fabaggr

   !!! Fabric saved between two parts of the run
   TYPE fabkeep
      LOGICAL :: new(2) = .TRUE.
      INTEGER(i8), ALLOCATABLE :: p1(:),p2(:)  ! orientation and volume of the crystals of the two phases, see packf
      DOUBLE PRECISION :: r(3,3) = id3, a(3,3) = 0d0, s = 0d0, v = 0d0
      LOGICAL :: rot = .FALSE.
   END TYPE fabkeep

   TYPE(fabkeep), ALLOCATABLE, SAVE :: fabk(:)

   !!! Compact storage: 15 bits for each of 3 components of a quaternion, 2 for the index of the 4th one, 17 for the
   !!! logarithm of the volume, from ymin to ymin + (2^17-1)/yscal
   INTEGER, PARAMETER :: ioff = 2**14, iymax = 2**17-1
   REAL(wk), PARAMETER :: pscal = 23169.06_wk  ! (2^14-1)*sqrt(2)
   REAL(wk), SAVE :: ymin = 0,yscal = 1

   CONTAINS

   !!! Initial orientations (direction cosines acs0)
   SUBROUTINE fab_init(n,acs0)

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: acs0(n,3,3)

   ncr = n
   ALLOCATE(q0(n,4))
   CALL acs2quat(n,acs0,q0)

   END SUBROUTINE fab_init

   !!! Memory to save the fabrics of nmark aggregates between two parts of the run. The volume of a crystal goes from the
   !!! threshold for grain boundary sliding, below which it can only grow, to that of the whole aggregate. ymin is the
   !!! minimum for all the phases
   SUBROUTINE fab_keep(nmark)

   INTEGER, INTENT(IN) :: nmark

   ALLOCATE(fabk(nmark))
   ymin = MAX(MINVAL(ss%yt),-30._wk) - 0.5_wk
   yscal = iymax/(LOG(REAL(ncr,wk)) + 0.01_wk - ymin)

   END SUBROUTINE fab_keep

   !!! Back to the initial fabric
   SUBROUTINE fab_reset(fa)

   TYPE(fabaggr), INTENT(INOUT) :: fa

   fa%new = .TRUE. ; fa%em = -1
   fa%r = id3 ; fa%rot = .FALSE.
   fa%a = 0d0 ; fa%s = 0d0 ; fa%v = 0d0

   END SUBROUTINE fab_reset

   !!! Set the arrays of phase ip, if they still have to be set
   SUBROUTINE fab_first(fa,ip)

   TYPE(fabaggr), INTENT(INOUT) :: fa
   INTEGER, INTENT(IN) :: ip

   IF(.NOT. ALLOCATED(fa%q)) ALLOCATE(fa%q(ncr,4,2),fa%f(ncr,2),fa%y(ncr,2),fa%w(ncr,3,2),fa%en(ncr,2))
   IF(.NOT. fa%new(ip)) RETURN

   fa%q(:,:,ip) = q0 ; fa%f(:,ip) = 1._wk/REAL(ncr,wk) ; fa%y(:,ip) = 0
   fa%em(ip) = -1
   fa%new(ip) = .FALSE.

   END SUBROUTINE fab_first

   !!! Set a given fabric for phase ip: direction cosines acs and volume fractions odf
   SUBROUTINE fab_set(fa,ip,acs,odf)

   TYPE(fabaggr), INTENT(INOUT) :: fa
   INTEGER, INTENT(IN) :: ip
   DOUBLE PRECISION, INTENT(IN) :: acs(ncr,3,3),odf(ncr)

   CALL fab_first(fa,ip)
   CALL acs2quat(ncr,acs,fa%q(1,1,ip))
   fa%f(:,ip) = REAL(odf/SUM(odf),wk)
   fa%y(:,ip) = LOG(MAX(ncr*fa%f(:,ip),tinyw))
   fa%em(ip) = -1

   END SUBROUTINE fab_set

   !!! One step of D-Rex, with the sum of the strain increments. rt = rocktype ; np = number of phases (1 or 2)
   SUBROUTINE fab_update(fa,rt,np)

   TYPE(fabaggr), INTENT(INOUT) :: fa
   INTEGER, INTENT(IN) :: rt,np
   DOUBLE PRECISION :: s
   REAL(wk) :: ew(6),om(3)
   INTEGER :: ip,k

   !Step 1: strain and half vorticity divided by the reference strain s
   s = maxstrain(fa%a)
   IF(s > 1d-20) THEN
      ew = REAL((/ fa%a(1,1),fa%a(2,2),fa%a(3,3),0.5d0*(fa%a(2,3)+fa%a(3,2)),0.5d0*(fa%a(1,3)+fa%a(3,1)), &
                   0.5d0*(fa%a(1,2)+fa%a(2,1)) /)/s,wk)
      om = REAL(0.5d0*(/ fa%a(3,2)-fa%a(2,3),fa%a(1,3)-fa%a(3,1),fa%a(2,1)-fa%a(1,2) /)/s,wk)

      !Step 2: new orientations and volumes of the crystals of each phase. Enstatite is phase 6 in module fabric
      DO ip = 1, np
         CALL fab_first(fa,ip)
         k = rt ; IF(ip == 2) k = 6
         CALL fab_step(k,ncr,ew,om,REAL(s,wk),fa%q(1,1,ip),fa%f(1,ip),fa%y(1,ip),fa%w(1,1,ip),fa%en(1,ip),fa%em(ip))
      END DO
   END IF

   !Step 3: start a new sum
   fa%a = 0d0 ; fa%s = 0d0 ; fa%v = 0d0

   END SUBROUTINE fab_update

   !!! Rotate the crystals to the external frame
   SUBROUTINE fab_external(fa,np)

   TYPE(fabaggr), INTENT(INOUT) :: fa
   INTEGER, INTENT(IN) :: np
   INTEGER :: ip

   IF(.NOT. fa%rot) RETURN
   DO ip = 1, np
      CALL fab_first(fa,ip)
      CALL fab_rotate(ncr,TRANSPOSE(fa%r),fa%q(1,1,ip))
   END DO
   fa%r = id3 ; fa%rot = .FALSE.

   END SUBROUTINE fab_external

   !!! Direction cosines and volume fractions of the crystals of phase ip, in the external frame if fab_external has been called
   SUBROUTINE fab_getacs(fa,ip,acs,f)

   TYPE(fabaggr), INTENT(IN) :: fa
   INTEGER, INTENT(IN) :: ip
   REAL(wk), INTENT(OUT) :: acs(ncr,3,3),f(ncr)

   IF(fa%new(ip)) THEN
      CALL quat2acs(ncr,q0,acs)
      f = 1._wk/REAL(ncr,wk)
   ELSE
      CALL quat2acs(ncr,fa%q(1,1,ip),acs)
      f = fa%f(:,ip)
   END IF

   END SUBROUTINE fab_getacs

   !!! Save the fabric of an aggregate in fabk(m)
   SUBROUTINE fab_save(fa,m)

   TYPE(fabaggr), INTENT(IN) :: fa
   INTEGER, INTENT(IN) :: m

   fabk(m)%new = fa%new
   fabk(m)%r = fa%r ; fabk(m)%rot = fa%rot
   fabk(m)%a = fa%a ; fabk(m)%s = fa%s ; fabk(m)%v = fa%v

   IF(fa%new(1)) THEN
      IF(ALLOCATED(fabk(m)%p1)) DEALLOCATE(fabk(m)%p1)
   ELSE
      IF(.NOT. ALLOCATED(fabk(m)%p1)) ALLOCATE(fabk(m)%p1(ncr))
      CALL packf(ncr,fa%q(1,1,1),fa%y(1,1),fabk(m)%p1)
   END IF
   IF(fa%new(2)) THEN
      IF(ALLOCATED(fabk(m)%p2)) DEALLOCATE(fabk(m)%p2)
   ELSE
      IF(.NOT. ALLOCATED(fabk(m)%p2)) ALLOCATE(fabk(m)%p2(ncr))
      CALL packf(ncr,fa%q(1,1,2),fa%y(1,2),fabk(m)%p2)
   END IF

   END SUBROUTINE fab_save

   !!! Read the fabric saved in fabk(m)
   SUBROUTINE fab_load(fa,m)

   TYPE(fabaggr), INTENT(INOUT) :: fa
   INTEGER, INTENT(IN) :: m

   CALL fab_reset(fa)
   IF(.NOT. fabk(m)%new(1)) THEN
      CALL fab_first(fa,1)
      CALL unpackf(ncr,fabk(m)%p1,fa%q(1,1,1),fa%f(1,1),fa%y(1,1))
   END IF
   IF(.NOT. fabk(m)%new(2)) THEN
      CALL fab_first(fa,2)
      CALL unpackf(ncr,fabk(m)%p2,fa%q(1,1,2),fa%f(1,2),fa%y(1,2))
   END IF
   fa%r = fabk(m)%r ; fa%rot = fabk(m)%rot
   fa%a = fabk(m)%a ; fa%s = fabk(m)%s ; fa%v = fabk(m)%v

   END SUBROUTINE fab_load

   !!! Unit quaternion and logarithm of the volume of a crystal in 8 bytes
   SUBROUTINE packf(n,q,y,p)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: q(n,4),y(n)
   INTEGER(i8), INTENT(OUT) :: p(n)
   REAL(wk) :: a1,a2,a3,a4,x1,x2,x3,s,y0,ys
   LOGICAL :: l1,l2,l3
   INTEGER :: i,k,i1,i2,i3,iy

   y0 = ymin ; ys = yscal

!$omp simd private(a1,a2,a3,a4,x1,x2,x3,s,l1,l2,l3,k,i1,i2,i3,iy)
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
      !Step 3: the other three components, in their order, as integers from 0 to 2^15-1. Then the logarithm of the volume
      x1 = MERGE(q(i,2),q(i,1),l1)
      x2 = MERGE(q(i,3),q(i,2),l1 .OR. l2)
      x3 = MERGE(q(i,4),q(i,3),l1 .OR. l2 .OR. l3)
      i1 = NINT(x1*s)+ioff ; i2 = NINT(x2*s)+ioff ; i3 = NINT(x3*s)+ioff
      iy = NINT(MIN(REAL(iymax,wk),MAX(0._wk,(y(i)-y0)*ys)))
      !Step 4: put the 5 numbers in one word: k in bits 62-63, i1 in 47-61, i2 in 32-46, i3 in 17-31, iy in 0-16
      p(i) = IOR(IOR(ISHFT(INT(k,i8),62),ISHFT(INT(i1,i8),47)), &
                 IOR(ISHFT(INT(i2,i8),32),IOR(ISHFT(INT(i3,i8),17),INT(iy,i8))))
   END DO

   END SUBROUTINE packf

   !!! Inverse of packf. f = volume fractions, with sum = 1
   SUBROUTINE unpackf(n,p,q,f,y)

   INTEGER, INTENT(IN) :: n
   INTEGER(i8), INTENT(IN) :: p(n)
   REAL(wk), INTENT(OUT) :: q(n,4),f(n),y(n)
   REAL(wk) :: x1,x2,x3,d,y0,ys,s
   REAL(wk), PARAMETER :: rs = 1/pscal
   INTEGER(i8), PARAMETER :: m15 = 2**15-1, m17 = iymax
   INTEGER :: i,k

   y0 = ymin ; ys = 1/yscal
   s = 0

!$omp simd private(x1,x2,x3,d,k) reduction(+:s)
   DO i = 1, n
      !Step 1: read the integers, and convert them to real numbers
      k = INT(ISHFT(p(i),-62))
      x1 = rs*REAL(INT(IAND(ISHFT(p(i),-47),m15))-ioff,wk)
      x2 = rs*REAL(INT(IAND(ISHFT(p(i),-32),m15))-ioff,wk)
      x3 = rs*REAL(INT(IAND(ISHFT(p(i),-17),m15))-ioff,wk)
      y(i) = y0 + ys*REAL(INT(IAND(p(i),m17)),wk)
      !Step 2: largest component, from the unit length of the quaternion
      d = SQRT(MAX(0._wk,1-x1*x1-x2*x2-x3*x3))
      !Step 3: put the four components back in their order
      q(i,1) = MERGE(d,x1,k == 0)
      q(i,2) = MERGE(x1,MERGE(d,x2,k == 1),k == 0)
      q(i,3) = MERGE(x2,MERGE(d,x3,k == 2),k <= 1)
      q(i,4) = MERGE(x3,d,k <= 2)
      f(i) = fexp(y(i))
      s = s + f(i)
   END DO
   f = f/s
   y = y + LOG(ncr/s)

   END SUBROUTINE unpackf

   END MODULE fabstore
