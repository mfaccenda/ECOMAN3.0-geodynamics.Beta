!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! ODFTEX: evolution of the olivine and enstatite textures with dynamic recrystallization
!
! Developed by Neil Ribe (Laboratoire FAST, Universit\'e Paris-Saclay, CNRS, Orsay, 91405, France)
! Modifications by Manuele Faccenda (Dipartimento di Geoscienze, Universita' di Padova)
!
! Related article:
! Ribe, N., Faccenda, M., VanderBeek, B.P. ODFTEX: A continuum model for texture evolution with
! dynamic recrystallization. Geophysical Journal International, 2026
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
! Model. Only the slip system (010)[100] of olivine is active. With a, b, c = crystal axes [100],
! [010], [001], E = strain rate tensor and W = spin of the flow (half the vorticity)
!
!     da/dt = W x a + s b ,   db/dt = W x b - s a ,   dc/dt = W x c ,   s = a.E.b
!     d(ln v)/dt = 2 lambda (s**2 - mean)/eii ,   eii = sqrt(E:E/2)
!
! where v is the volume fraction of the crystals that started in a small element of the orientation
! space. All the elements must have the same volume at the start: any set of evenly spaced
! orientations can be used.
!
! Solution. c only follows the rotation of the flow, which is the same for all the crystals. In the
! frame that rotates with the flow each crystal thus turns by an angle psi about its fixed axis c.
! With d = (a0.E.a0 - b0.E.b0)/2 and o = a0.E.b0, where a0, b0 are the initial axes in this frame,
! and E constant during a time step h,
!
!     (cos psi, sin psi) --> (I + tanh(r h)/r | d  o |) (cos psi, sin psi), normalised ; r = sqrt(d**2+o**2)
!                                             | o -d |
!     change of ln v = lambda * change of (a.E.a)
!
! which are exact and do not need trigonometric functions.
!
! Change of E during a step. In the rotating frame E changes with time, also in a steady flow. The strain
! of consecutive cycles is added in this frame until it reaches odfstep, together with its first moment
! e1 = integral of (t - h/2) E dt / h, i.e., a linear change of E is taken into account (fourth order method).
! With d1, o1 = as d and o, but with e1 in place of E:
!     - the matrix has also an antisymmetric part w = 2 h (d1 o - o1 d) (second term of the Magnus
!       expansion), added to its component 12 and subtracted from the 21, and r**2 = d**2 + o**2 - (w/h)**2
!     - the change of ln v is the integral of 2 lambda s**2, see odf_advance
! In this way the crystals are updated only a few times for each unit of strain
!
! Order of the calls
!    odf_init (once): coefficients of d and o for each crystal
!    odftex_step (each strain increment, in strainLPO.f90): rotates the frame with the flow and adds the strain
!    odf_flush, odf_advance: apply the added strain to the crystals (x = cos psi, y = sin psi, ln v)
!    odf_getacs (output): orientations and volume fractions, needed by the elastic tensors
!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE odfstore

   USE fabric_kind

   IMPLICIT NONE

   TYPE odfaggr
      REAL(wk), ALLOCATABLE :: v(:,:) ! (nodf,3): cos(psi), sin(psi), ln(volume fraction) + constant
      !v is allocated when it changes for the first time. Before, the texture is the initial one
      DOUBLE PRECISION :: q(4) = (/ 1d0,0d0,0d0,0d0 /) ! rotation of the flow since the start (unit quaternion)
      DOUBLE PRECISION :: s = 0d0                      ! strain (eii*time) not yet applied to v
      DOUBLE PRECISION :: es(5) = 0d0                  ! same for E11-E33, E22-E33, E23, E13, E12, rotating frame
      DOUBLE PRECISION :: em(5) = 0d0                  ! sum of the increments of es multiplied by the strain at their middle
      DOUBLE PRECISION :: size = 0d0                   ! size (see incsize in strainLPO.f90) of the strain not yet applied
   END TYPE odfaggr

   !Textures of all the aggregates, saved between two parts of the run (see timeinterp.f90). During a part, each thread has
   !only the texture of the aggregate that it is computing
   TYPE(odfaggr), ALLOCATABLE, SAVE :: odfa(:)

   INTEGER, SAVE :: nodf = 0                            ! number of crystals
   DOUBLE PRECISION, ALLOCATABLE, SAVE :: odfacs0(:,:,:) ! initial orientations, evenly spaced
   REAL(wk), ALLOCATABLE, SAVE :: odfg(:,:)             ! (nodf,10): coefficients of E in d and o

   !Maximum size of the strain applied in one step. With 0.05 the error of the elastic tensors is < 0.2%
   DOUBLE PRECISION, PARAMETER :: odfstep = 5d-2

   CONTAINS

   !!! Initial texture with n crystals
   SUBROUTINE odf_init(n,acs0)

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: acs0(n,3,3)
   INTEGER, PARAMETER :: p(5) = (/ 1,2,2,1,1 /), q(5) = (/ 1,2,3,3,2 /)
   INTEGER :: i,k

   nodf = n
   ALLOCATE(odfacs0(n,3,3),odfg(n,10))
   odfacs0 = acs0

   !The strain rate has no trace, and 5 numbers are sufficient: E11-E33, E22-E33, E23, E13, E12. d and o are linear functions
   !of them. Here are their coefficients for each crystal: columns 1-5 for d = (a0.E.a0 - b0.E.b0)/2, 6-10 for o = a0.E.b0.
   !The components with p /= q appear twice in the products
   DO k = 1, 5 ; DO i = 1, n
      odfg(i,k) = REAL(0.5d0*(acs0(i,1,p(k))*acs0(i,1,q(k)) - acs0(i,2,p(k))*acs0(i,2,q(k))),wk)
      odfg(i,k+5) = REAL(0.5d0*(acs0(i,1,p(k))*acs0(i,2,q(k)) + acs0(i,2,p(k))*acs0(i,1,q(k))),wk)
      IF(p(k) /= q(k)) odfg(i,(/k,k+5/)) = 2*odfg(i,(/k,k+5/))
   END DO ; END DO

   END SUBROUTINE odf_init

   !!! Number of 8 byte words for one aggregate
   DOUBLE PRECISION FUNCTION odf_words(n)
   INTEGER, INTENT(IN) :: n
   odf_words = 3d0*n*STORAGE_SIZE(1._wk)/64 + 16d0
   END FUNCTION odf_words

   !!! Back to the initial texture
   SUBROUTINE odf_reset(od)
   TYPE(odfaggr), INTENT(INOUT) :: od
   IF(ALLOCATED(od%v)) DEALLOCATE(od%v)
   od%q = (/ 1d0,0d0,0d0,0d0 /) ; od%s = 0d0 ; od%es = 0d0 ; od%em = 0d0 ; od%size = 0d0
   END SUBROUTINE odf_reset

   !!! Save the texture of an aggregate in odfa(m), and read it. The arrays are moved, not copied
   SUBROUTINE odf_save(od,m)
   TYPE(odfaggr), INTENT(INOUT) :: od
   INTEGER, INTENT(IN) :: m
   CALL MOVE_ALLOC(od%v,odfa(m)%v)
   odfa(m)%q = od%q ; odfa(m)%s = od%s ; odfa(m)%es = od%es ; odfa(m)%em = od%em ; odfa(m)%size = od%size
   END SUBROUTINE odf_save

   SUBROUTINE odf_load(od,m)
   TYPE(odfaggr), INTENT(INOUT) :: od
   INTEGER, INTENT(IN) :: m
   CALL MOVE_ALLOC(odfa(m)%v,od%v)
   od%q = odfa(m)%q ; od%s = odfa(m)%s ; od%es = odfa(m)%es ; od%em = odfa(m)%em ; od%size = odfa(m)%size
   END SUBROUTINE odf_load

   !!! Direction cosines of the olivine axes (acs) and volume fractions (odf, with sum = 1)
   SUBROUTINE odf_getacs(od,rlam,acs,odf)

   TYPE(odfaggr), INTENT(IN) :: od
   DOUBLE PRECISION, INTENT(IN) :: rlam
   REAL(wk), INTENT(OUT) :: acs(nodf,3,3),odf(nodf)
   DOUBLE PRECISION :: r(3,3),x,y,a(3),b(3)
   REAL(wk) :: v(nodf,3)
   INTEGER :: i,j

   !Step 1: copy with all the strain applied
   CALL odf_current(od,rlam,v)

   !Step 2: axes in the rotating frame, a = cos(psi)*a0 + sin(psi)*b0 ; b = cos(psi)*b0 - sin(psi)*a0 ; c = c0, and then in
   !the external frame (matrix r)
   r = odf_rotmat(od%q)

   DO j = 1, 3
!$omp simd private(x,y,a,b)
      DO i = 1, nodf
         x = v(i,1) ; y = v(i,2)
         a(1) = odfacs0(i,1,1) ; a(2) = odfacs0(i,1,2) ; a(3) = odfacs0(i,1,3)
         b(1) = odfacs0(i,2,1) ; b(2) = odfacs0(i,2,2) ; b(3) = odfacs0(i,2,3)
         acs(i,1,j) = REAL(r(j,1)*(x*a(1)+y*b(1)) + r(j,2)*(x*a(2)+y*b(2)) + r(j,3)*(x*a(3)+y*b(3)),wk)
         acs(i,2,j) = REAL(r(j,1)*(x*b(1)-y*a(1)) + r(j,2)*(x*b(2)-y*a(2)) + r(j,3)*(x*b(3)-y*a(3)),wk)
         acs(i,3,j) = REAL(r(j,1)*odfacs0(i,3,1) + r(j,2)*odfacs0(i,3,2) + r(j,3)*odfacs0(i,3,3),wk)
      END DO
   END DO

   !Step 3: volume fractions, from their logarithms. The maximum is subtracted to avoid too large numbers
   odf = EXP(v(:,3) - MAXVAL(v(:,3)))
   odf = odf/SUM(odf)

   END SUBROUTINE odf_getacs

   !!! v = texture including the strain not yet applied
   SUBROUTINE odf_current(od,rlam,v)

   TYPE(odfaggr), INTENT(IN) :: od
   DOUBLE PRECISION, INTENT(IN) :: rlam
   REAL(wk), INTENT(OUT) :: v(nodf,3)

   !Not allocated: initial texture, psi = 0
   IF(ALLOCATED(od%v)) THEN
      v = od%v
   ELSE
      v(:,1) = 1._wk ; v(:,2:3) = 0._wk
   END IF
   IF(od%s > 0d0) CALL odf_advance(nodf,odfg,REAL(od%es/od%s,wk),REAL(od%em/od%s-0.5d0*od%es,wk),REAL(od%s,wk), &
                                   REAL(rlam,wk),v(:,1),v(:,2),v(:,3))

   END SUBROUTINE odf_current

   !!! Apply the strain added so far to the texture
   SUBROUTINE odf_flush(od,rlam)

   TYPE(odfaggr), INTENT(INOUT) :: od
   DOUBLE PRECISION, INTENT(IN) :: rlam

   !es/s is the mean strain rate, divided by eii, during the strain s ; em/s - es/2 its first moment
   IF(od%s <= 0d0) RETURN
   IF(.NOT. ALLOCATED(od%v)) THEN
      ALLOCATE(od%v(nodf,3))
      od%v(:,1) = 1._wk ; od%v(:,2:3) = 0._wk
   END IF
   CALL odf_advance(nodf,odfg,REAL(od%es/od%s,wk),REAL(od%em/od%s-0.5d0*od%es,wk),REAL(od%s,wk), &
                    REAL(rlam,wk),od%v(:,1),od%v(:,2),od%v(:,3))
   od%s = 0d0 ; od%es = 0d0 ; od%em = 0d0 ; od%size = 0d0

   END SUBROUTINE odf_flush

   !!! Enstatite: its axes [100],[010],[001] are parallel to [010],[001],[100] of olivine
   SUBROUTINE odf_ol2opx(acs_ol,acs_opx)
   REAL(wk), INTENT(IN) :: acs_ol(nodf,3,3)
   REAL(wk), INTENT(OUT) :: acs_opx(nodf,3,3)
   acs_opx(:,1,:) = acs_ol(:,2,:)
   acs_opx(:,2,:) = acs_ol(:,3,:)
   acs_opx(:,3,:) = acs_ol(:,1,:)
   END SUBROUTINE odf_ol2opx

   !!! Add to the olivine tensor C0 (6x6) that of enstatite, C1, multiplied by w and written in the
   !!! axes of olivine: the two phases have the same texture and one average is sufficient
   SUBROUTINE odf_addopx(w,C1,C0)
   DOUBLE PRECISION, INTENT(IN) :: w,C1(6,6)
   DOUBLE PRECISION, INTENT(INOUT) :: C0(6,6)
   INTEGER, PARAMETER :: p(6) = (/ 2,3,1,5,6,4 /)
   C0(p,p) = C0(p,p) + w*C1
   END SUBROUTINE odf_addopx

   !!! One step h (strain) of all the crystals. en = E11-E33, E22-E33, E23, E13, E12, divided by eii, in the frame that
   !!! rotates with the flow: mean during the step ; e1 = first moment, see above
   SUBROUTINE odf_advance(n,g,en,e1,h,rlam,x,y,lnv)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: g(n,10),en(5),e1(5),h,rlam
   REAL(wk), INTENT(INOUT) :: x(n),y(n),lnv(n)
   REAL(wk) :: d,o,d1,o1,w,t,u,v,r,c0,s0,cn,sn,b0,bn,h6
   INTEGER :: i

   h6 = 6/h

!$omp simd private(d,o,d1,o1,w,t,u,v,r,c0,s0,cn,sn,b0,bn)
   DO i = 1, n
      !Step 1: coefficients d and o of this crystal for the mean strain rate, d1 and o1 for its first moment
      d  = g(i,1)*en(1) + g(i,2)*en(2) + g(i,3)*en(3) + g(i,4)*en(4) + g(i,5)*en(5)
      o  = g(i,6)*en(1) + g(i,7)*en(2) + g(i,8)*en(3) + g(i,9)*en(4) + g(i,10)*en(5)
      d1 = g(i,1)*e1(1) + g(i,2)*e1(2) + g(i,3)*e1(3) + g(i,4)*e1(4) + g(i,5)*e1(5)
      o1 = g(i,6)*e1(1) + g(i,7)*e1(2) + g(i,8)*e1(3) + g(i,9)*e1(4) + g(i,10)*e1(5)
      !Step 2: antisymmetric part w (divided by h), and t = tanh(r*h)/r, r*h <= odfstep. Series with 3 terms, sufficient for
      !so small values
      w = 2*(d1*o - o1*d)
      t = (d*d + o*o - w*w)*h*h
      t = h*(1._wk - t*(1._wk/3 - t*(2._wk/15)))
      !Step 3: cosine and sine of 2*psi at the start (c0,s0), new cos(psi) and sin(psi), and then those of 2*psi (cn,sn)
      c0 = x(i)*x(i) - y(i)*y(i) ; s0 = 2*x(i)*y(i)
      u = x(i) + t*(d*x(i) + (o+w)*y(i))
      v = y(i) + t*((o-w)*x(i) - d*y(i))
      r = 1._wk/SQRT(u*u + v*v)
      x(i) = u*r
      y(i) = v*r
      cn = x(i)*x(i) - y(i)*y(i) ; sn = 2*x(i)*y(i)
      !Step 4: change of the logarithm of the volume = 2*lambda * integral of s**2, where s = a.E.b = o*cos(2*psi) - d*sin(2*psi).
      !If E is constant it is equal to lambda * change of a.E.a (first line). The second line is the correction for a linear
      !change of E (trapezoidal rule corrected with the derivatives at the ends). b0,bn = a.e1.b at the start and at the end.
      !The mean over the crystals is not needed, because the volumes are normalised in odf_getacs
      b0 = o1*c0 - d1*s0 ; bn = o1*cn - d1*sn
      lnv(i) = lnv(i) + rlam*(d*(cn-c0) + o*(sn-s0) &
             + 2*((o*cn-d*sn)*bn - (o*c0-d*s0)*b0 + h6*(bn*bn+b0*b0)))
   END DO

   END SUBROUTINE odf_advance

   !!! Quaternion of the rotation vector v (radians)
   FUNCTION odf_rotvec(v) RESULT(q)
   DOUBLE PRECISION, INTENT(IN) :: v(3)
   DOUBLE PRECISION :: q(4),a
   a = SQRT(SUM(v**2))
   q = (/ 1d0,0d0,0d0,0d0 /)
   IF(a > 0d0) THEN ; q(1) = COS(a/2) ; q(2:4) = v*SIN(a/2)/a ; END IF
   END FUNCTION odf_rotvec

   !!! Rotation b followed by rotation a
   FUNCTION odf_qmul(a,b) RESULT(q)
   DOUBLE PRECISION, INTENT(IN) :: a(4),b(4)
   DOUBLE PRECISION :: q(4)
   q(1) = a(1)*b(1) - a(2)*b(2) - a(3)*b(3) - a(4)*b(4)
   q(2) = a(1)*b(2) + a(2)*b(1) + a(3)*b(4) - a(4)*b(3)
   q(3) = a(1)*b(3) - a(2)*b(4) + a(3)*b(1) + a(4)*b(2)
   q(4) = a(1)*b(4) + a(2)*b(3) - a(3)*b(2) + a(4)*b(1)
   q = q/SQRT(SUM(q**2))
   END FUNCTION odf_qmul

   !!! Rotation matrix: external components = r * components in the rotating frame
   FUNCTION odf_rotmat(q) RESULT(r)
   DOUBLE PRECISION, INTENT(IN) :: q(4)
   DOUBLE PRECISION :: r(3,3),w,x,y,z
   w = q(1) ; x = q(2) ; y = q(3) ; z = q(4)
   r(1,1) = 1d0-2d0*(y*y+z*z) ; r(1,2) = 2d0*(x*y-w*z)     ; r(1,3) = 2d0*(x*z+w*y)
   r(2,1) = 2d0*(x*y+w*z)     ; r(2,2) = 1d0-2d0*(x*x+z*z) ; r(2,3) = 2d0*(y*z-w*x)
   r(3,1) = 2d0*(x*z-w*y)     ; r(3,2) = 2d0*(y*z+w*x)     ; r(3,3) = 1d0-2d0*(x*x+y*y)
   END FUNCTION odf_rotmat

   !!! .TRUE. if the semiaxes a1 > a2 > a3 of the finite strain ellipsoid certainly have ln(a1/a2) and
   !!! ln(a2/a3) <= rmax. Uses a1**2 <= tr(F*F') and 1/a3**2 <= tr((F*F')**-1): the eigenvalues,
   !!! which take longer, are needed only when it is .FALSE.
   LOGICAL FUNCTION odf_fsesmall(f,rmax)
   DOUBLE PRECISION, INTENT(IN) :: f(3,3),rmax
   DOUBLE PRECISION :: a(3,3),det,t
   INTEGER :: i,j,i1,i2,j1,j2
   DO j = 1, 3 ; DO i = 1, 3
      i1 = MOD(i,3)+1 ; i2 = MOD(i+1,3)+1 ; j1 = MOD(j,3)+1 ; j2 = MOD(j+1,3)+1
      a(i,j) = f(i1,j1)*f(i2,j2) - f(i1,j2)*f(i2,j1)
   END DO ; END DO
   det = f(1,1)*a(1,1) + f(1,2)*a(1,2) + f(1,3)*a(1,3)
   t = SUM(f**2)
   odf_fsesmall = t < 1d6 .AND. t*SUM(a**2) < det**2*EXP(2d0*MIN(rmax,14d0))
   END FUNCTION odf_fsesmall

   END MODULE odfstore
