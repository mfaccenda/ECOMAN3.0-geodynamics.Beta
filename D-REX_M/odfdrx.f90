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
! which are exact and do not need trigonometric functions. The only error comes from the change of
! E in the rotating frame during h, for which the average is used (second order). For the same reason
! the strain of consecutive cycles is added, in the rotating frame, and applied to the crystals when it
! reaches odfstep: the crystals are not updated at each cycle when the time step is small
!
! Order of the calls
!    odf_init (once): coefficients of d and o for each crystal
!    odftex_step (each cycle and aggregate): rotates the frame with the flow and adds the strain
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
   END TYPE odfaggr

   TYPE(odfaggr), ALLOCATABLE, SAVE :: odfa(:)

   INTEGER, SAVE :: nodf = 0                            ! number of crystals
   DOUBLE PRECISION, ALLOCATABLE, SAVE :: odfacs0(:,:,:) ! initial orientations, evenly spaced
   REAL(wk), ALLOCATABLE, SAVE :: odfg(:,:)             ! (nodf,10): coefficients of E in d and o

   !Maximum strain (eii*time) applied in one step. With 0.02 the error of the elastic tensors is < 0.2%
   DOUBLE PRECISION, PARAMETER :: odfstep = 2d-2

   CONTAINS

   !!! Initial texture of nmark aggregates with n crystals
   SUBROUTINE odf_init(nmark,n,acs0)

   INTEGER, INTENT(IN) :: nmark,n
   DOUBLE PRECISION, INTENT(IN) :: acs0(n,3,3)
   INTEGER, PARAMETER :: p(5) = (/ 1,2,2,1,1 /), q(5) = (/ 1,2,3,3,2 /)
   INTEGER :: i,k

   nodf = n
   ALLOCATE(odfa(nmark),odfacs0(n,3,3),odfg(n,10))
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
   odf_words = 3d0*n*STORAGE_SIZE(1._wk)/64 + 10d0
   END FUNCTION odf_words

   !!! Back to the initial texture
   SUBROUTINE odf_reset(m)
   INTEGER, INTENT(IN) :: m
   IF(ALLOCATED(odfa(m)%v)) DEALLOCATE(odfa(m)%v)
   odfa(m)%q = (/ 1d0,0d0,0d0,0d0 /) ; odfa(m)%s = 0d0 ; odfa(m)%es = 0d0
   END SUBROUTINE odf_reset

   !!! Direction cosines of the olivine axes (acs) and volume fractions (odf, with sum = 1) of aggregate m
   SUBROUTINE odf_getacs(m,rlam,acs,odf)

   INTEGER, INTENT(IN) :: m
   DOUBLE PRECISION, INTENT(IN) :: rlam
   DOUBLE PRECISION, INTENT(OUT) :: acs(nodf,3,3),odf(nodf)
   DOUBLE PRECISION :: r(3,3),x,y,a(3),b(3)
   REAL(wk) :: v(nodf,3)
   INTEGER :: i,j

   !Step 1: copy with all the strain applied
   CALL odf_current(m,rlam,v)

   !Step 2: axes in the rotating frame, a = cos(psi)*a0 + sin(psi)*b0 ; b = cos(psi)*b0 - sin(psi)*a0 ; c = c0, and then in
   !the external frame (matrix r)
   r = odf_rotmat(odfa(m)%q)

   DO j = 1, 3
!$omp simd private(x,y,a,b)
      DO i = 1, nodf
         x = v(i,1) ; y = v(i,2)
         a(1) = odfacs0(i,1,1) ; a(2) = odfacs0(i,1,2) ; a(3) = odfacs0(i,1,3)
         b(1) = odfacs0(i,2,1) ; b(2) = odfacs0(i,2,2) ; b(3) = odfacs0(i,2,3)
         acs(i,1,j) = r(j,1)*(x*a(1)+y*b(1)) + r(j,2)*(x*a(2)+y*b(2)) + r(j,3)*(x*a(3)+y*b(3))
         acs(i,2,j) = r(j,1)*(x*b(1)-y*a(1)) + r(j,2)*(x*b(2)-y*a(2)) + r(j,3)*(x*b(3)-y*a(3))
         acs(i,3,j) = r(j,1)*odfacs0(i,3,1) + r(j,2)*odfacs0(i,3,2) + r(j,3)*odfacs0(i,3,3)
      END DO
   END DO

   !Step 3: volume fractions, from their logarithms. The maximum is subtracted to avoid too large numbers
   odf = EXP(DBLE(v(:,3)) - MAXVAL(v(:,3)))
   odf = odf/SUM(odf)

   END SUBROUTINE odf_getacs

   !!! v = texture of aggregate m, including the strain not yet applied
   SUBROUTINE odf_current(m,rlam,v)

   INTEGER, INTENT(IN) :: m
   DOUBLE PRECISION, INTENT(IN) :: rlam
   REAL(wk), INTENT(OUT) :: v(nodf,3)

   !Not allocated: initial texture, psi = 0
   IF(ALLOCATED(odfa(m)%v)) THEN
      v = odfa(m)%v
   ELSE
      v(:,1) = 1._wk ; v(:,2:3) = 0._wk
   END IF
   IF(odfa(m)%s > 0d0) CALL odf_advance(nodf,odfg,REAL(odfa(m)%es/odfa(m)%s,wk),REAL(odfa(m)%s,wk), &
                                        REAL(rlam,wk),v(:,1),v(:,2),v(:,3))

   END SUBROUTINE odf_current

   !!! Apply the strain added so far to the texture of aggregate m
   SUBROUTINE odf_flush(m,rlam)

   INTEGER, INTENT(IN) :: m
   DOUBLE PRECISION, INTENT(IN) :: rlam

   !es/s is the mean strain rate, divided by eii, during the strain s
   IF(odfa(m)%s <= 0d0) RETURN
   IF(.NOT. ALLOCATED(odfa(m)%v)) THEN
      ALLOCATE(odfa(m)%v(nodf,3))
      odfa(m)%v(:,1) = 1._wk ; odfa(m)%v(:,2:3) = 0._wk
   END IF
   CALL odf_advance(nodf,odfg,REAL(odfa(m)%es/odfa(m)%s,wk),REAL(odfa(m)%s,wk),REAL(rlam,wk), &
                    odfa(m)%v(:,1),odfa(m)%v(:,2),odfa(m)%v(:,3))
   odfa(m)%s = 0d0 ; odfa(m)%es = 0d0

   END SUBROUTINE odf_flush

   !!! Enstatite: its axes [100],[010],[001] are parallel to [010],[001],[100] of olivine
   SUBROUTINE odf_ol2opx(acs_ol,acs_opx)
   DOUBLE PRECISION, INTENT(IN) :: acs_ol(nodf,3,3)
   DOUBLE PRECISION, INTENT(OUT) :: acs_opx(nodf,3,3)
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

   !!! One step h (strain) of all the crystals. en = E11-E33, E22-E33, E23, E13, E12, divided by eii,
   !!! in the frame that rotates with the flow
   SUBROUTINE odf_advance(n,g,en,h,rlam,x,y,lnv)

   INTEGER, INTENT(IN) :: n
   REAL(wk), INTENT(IN) :: g(n,10),en(5),h,rlam
   REAL(wk), INTENT(INOUT) :: x(n),y(n),lnv(n)
   REAL(wk) :: d,o,t,u,v,r,s
   INTEGER :: i

!$omp simd private(d,o,t,u,v,r,s)
   DO i = 1, n
      !Step 1: coefficients d and o of this crystal for the present strain rate
      d = g(i,1)*en(1) + g(i,2)*en(2) + g(i,3)*en(3) + g(i,4)*en(4) + g(i,5)*en(5)
      o = g(i,6)*en(1) + g(i,7)*en(2) + g(i,8)*en(3) + g(i,9)*en(4) + g(i,10)*en(5)
      !Step 2: t = tanh(r*h)/r, r*h <= odfstep. Series with 3 terms, sufficient for so small values
      t = (d*d + o*o)*h*h
      t = h*(1._wk - t*(1._wk/3 - t*(2._wk/15)))
      !Step 3: s = part of a.E.a that depends on psi, before the step. Then new cos(psi) and sin(psi), normalised (see above)
      u = d*x(i) + o*y(i)
      v = o*x(i) - d*y(i)
      s = x(i)*u + y(i)*v
      u = x(i) + t*u
      v = y(i) + t*v
      r = 1._wk/SQRT(u*u + v*v)
      x(i) = u*r
      y(i) = v*r
      !Step 4: change of the logarithm of the volume = lambda * change of a.E.a. The mean over the crystals is not needed,
      !because the volumes are normalised in odf_getacs
      lnv(i) = lnv(i) + rlam*(x(i)*(d*x(i) + o*y(i)) + y(i)*(o*x(i) - d*y(i)) - s)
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

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Texture of aggregate m after the time dt, from the velocity gradient   !!!
!!! l(tid,:,:). fractdisl = fraction of deformation by dislocation creep   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE odftex_step(tid,m,fractdisl)

   USE comvar
   USE odfstore

   IMPLICIT NONE

   INTEGER, intent(in) :: tid,m
   DOUBLE PRECISION, intent(in) :: fractdisl
   INTEGER :: i,nstep
   DOUBLE PRECISION :: eii,h,rlam,r12,r23,qh(4),q(4),ec(3,3),r(3,3),evects(3,3),evals(3)
   LOGICAL :: limited

   !Step 1: square root of the second invariant of the strain rate tensor
   eii = SQRT(0.5d0*SUM(e(tid,:,:)**2))
   IF(.NOT. eii*fractdisl > 0d0) RETURN
   rlam = lambda(rocktype(m))

   IF(dt*eii > 1d0) THEN
      write(6,*) 'ODFTEX: strain > 1 in one cycle. dt, eii, aggregate = ',dt,eii,m
      stop
   END IF

   !Step 2: limits the FSE to prevent excessively concentrated textures: when it is too long only the
   !rotation of the flow is applied
   limited = .FALSE.
   IF(.NOT. odf_fsesmall(Fij(:,:,m),Mob(rocktype(m)))) THEN
      CALL eigen(m,Fij(:,:,m),evects,evals,1)
      r12 = LOG(evals(3)/evals(2))
      r23 = LOG(evals(2)/evals(1))
      limited = r12 > Mob(rocktype(m)) .OR. r23 > Mob(rocktype(m))
   END IF

   !Step 3: divide the cycle in steps with a strain of odfstep at most
   nstep = MAX(1,CEILING(dt*fractdisl*eii/odfstep - 1d-6))
   h = dt*fractdisl/nstep

   !Step 4: rotation of the flow in half a step. The vector is half the vorticity (axial vector of the spin) * h/2
   qh = odf_rotvec(0.25d0*h*(/ l(tid,3,2)-l(tid,2,3), l(tid,1,3)-l(tid,3,1), l(tid,2,1)-l(tid,1,2) /))

   q = odfa(m)%q
   DO i = 1, nstep

      !Step 5: frame at the middle of the step
      q = odf_qmul(qh,q)

      !Step 6: add the strain of this step, with the components in the rotating frame (ec). If the sum would exceed odfstep,
      !apply first the strain of the previous steps to the crystals
      IF(.NOT. limited) THEN
         IF(odfa(m)%s + h*eii > odfstep*(1d0 + 1d-6)) CALL odf_flush(m,rlam)
         r = odf_rotmat(q)
         ec = MATMUL(TRANSPOSE(r),MATMUL(e(tid,:,:),r))
         odfa(m)%es = odfa(m)%es + h*(/ ec(1,1)-ec(3,3),ec(2,2)-ec(3,3),ec(2,3),ec(1,3),ec(1,2) /)
         odfa(m)%s = odfa(m)%s + h*eii
      END IF

      !Step 7: frame at the end of the step
      q = odf_qmul(qh,q)

   END DO
   odfa(m)%q = q

   END SUBROUTINE odftex_step
