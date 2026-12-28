 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------
 !!
 !!    Copyright (c) 2018-2026, Universita' di Padova, Manuele Faccenda
 !!    All rights reserved.
 !!
 !!    This software package was developed at:
 !!
 !!         Dipartimento di Geoscienze
 !!         Universita' di Padova, Padova         
 !!         via Gradenigo 6,            
 !!         35131 Padova, Italy 
 !!
 !!    project:    ECOMAN
 !!    funded by:  ERC StG 758199 - NEWTON
 !!
 !!    ECOMAN is free software package: you can redistribute it and/or modify
 !!    it under the terms of the GNU General Public License as published
 !!    by the Free Software Foundation, version 3 of the License.
 !!
 !!    ECOMAN is distributed WITHOUT ANY WARRANTY; without even the implied
 !!    warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 !!    See the GNU General Public License for more details.
 !!
 !!    You should have received a copy of the GNU General Public License
 !!    along with ECOMAN. If not, see <http://www.gnu.org/licenses/>.
 !!
 !!
 !!    Contact:
 !!        Manuele Faccenda    [manuele.faccenda@unipd.it]
 !!        Brandon VanderBeek  [brandon.vanderbeek@unipd.it]
 !!
 !!
 !!    Main development team:
 !!        Manuele Faccenda    [manuele.faccenda@unipd.it]
 !!        Brandon VanderBeek  [brandon.vanderbeek@unipd.it]
 !!        Albert de Montserrat Navarro
 !!        Jianfeng Yang   
 !!
 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! module DEFORM - deformation of an aggregate: finite strain ellipsoid   !!!
!!! (FSE) and fabric, computed with D-Rex (fabric.f90) or ODFTEX           !!!
!!! (odfdrx.f90)                                                           !!!
!!!                                                                        !!!
!!! The path of an aggregate is a list of strain increments (velocity      !!!
!!! gradient * time). For each of them, in order of time, call strain. Call!!!
!!! strain_end before the rocktype changes and before the fabric is used   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE deform

   USE fabstore
   USE odfstore

   IMPLICIT NONE

   TYPE aggregate
      DOUBLE PRECISION :: fse(3,3) = id3       ! finite strain tensor
      DOUBLE PRECISION :: ax(3,3) = id3        ! axes of the FSE (eigenvectors of fse*fse'), found by fluid_rotation
      TYPE(fabaggr) :: fab                     ! fabric of D-Rex
      TYPE(odfaggr) :: odf                     ! texture of ODFTEX
   END TYPE aggregate

   CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Undeformed aggregate, and fabric of aggregate m saved between two      !!!
!!! parts of the run (see timeinterp.f90)                                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE aggregate_reset(ag)

   TYPE(aggregate), INTENT(INOUT) :: ag

   ag%fse = id3 ; ag%ax = id3
   CALL fab_reset(ag%fab)
   CALL odf_reset(ag%odf)

   END SUBROUTINE aggregate_reset

   SUBROUTINE aggregate_save(ag,m)

   USE comvar, ONLY : texmod,fsemod,Fij

   TYPE(aggregate), INTENT(INOUT) :: ag
   INTEGER, INTENT(IN) :: m

   Fij(:,:,m) = ag%fse
   IF(fsemod > 0) RETURN
   IF(texmod == 0) CALL fab_save(ag%fab,m)
   IF(texmod > 0) CALL odf_save(ag%odf,m)

   END SUBROUTINE aggregate_save

   SUBROUTINE aggregate_load(ag,m)

   USE comvar, ONLY : texmod,fsemod,Fij

   TYPE(aggregate), INTENT(INOUT) :: ag
   INTEGER, INTENT(IN) :: m

   ag%fse = Fij(:,:,m) ; ag%ax = id3
   IF(fsemod > 0) RETURN
   IF(texmod == 0) CALL fab_load(ag%fab,m)
   IF(texmod > 0) CALL odf_load(ag%odf,m)

   END SUBROUTINE aggregate_load

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Size of an increment: the largest of the strain and of 1/4 of the angle!!!
!!! of rotation of the flow (radians), so that 1% of strain is at most 0.04!!!
!!! radians of rotation. eps = maxstrain(a)                                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PURE DOUBLE PRECISION FUNCTION incsize(a,eps)

   DOUBLE PRECISION, INTENT(IN) :: a(3,3),eps

   incsize = MAX(eps,0.125d0*SQRT((a(3,2)-a(2,3))**2 + (a(1,3)-a(3,1))**2 + (a(2,1)-a(1,2))**2))

   END FUNCTION incsize

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Variance of a sum of increments a1 + a2 + ... with sizes s1, s2, ... : !!!
!!!    v = s1*(a1/s1 - g)**2 + s2*(a2/s2 - g)**2 + ...                     !!!
!!! where g = (a1 + a2 + ...)/(s1 + s2 + ...). It is 0 if all the velocity !!!
!!! gradients, divided by the strain rate, are equal. When two sums are    !!!
!!! added, their variance is v1 + v2 + varsum(a1,s1,a2,s2)                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PURE DOUBLE PRECISION FUNCTION varsum(a1,s1,a2,s2)

   DOUBLE PRECISION, INTENT(IN) :: a1(3,3),s1,a2(3,3),s2

   varsum = SUM((a2*s1 - a1*s2)**2)/MAX(s1*s2*(s1+s2),1d-60)

   END FUNCTION varsum

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine STRAIN - deform aggregate m, with rocktype rt, with one     !!!
!!! increment                                                              !!!
!!!    a     velocity gradient * time                                      !!!
!!!    ac    part of a accommodated by dislocation creep                   !!!
!!!    size  size (incsize) of a and of ac, and variance of a (0 if a is   !!!
!!!          not a sum of increments)                                      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE strain(ag,m,rt,a,ac,size)

   USE comvar, ONLY : texmod,fsemod

   TYPE(aggregate), INTENT(INOUT) :: ag
   INTEGER, INTENT(IN) :: m,rt
   DOUBLE PRECISION, INTENT(IN) :: a(3,3),ac(3,3),size(3)

   DOUBLE PRECISION :: h,ds,v,m1(3,3),md(3,3),b(3,3),bs(3,3),r1(3,3),q(3,3)
   INTEGER :: k,nsub,irot
   LOGICAL :: lpo,fluid

!!! Step 1: D-Rex computes the fabric of all the phases, except ringwoodite that is almost isotropic. The creep mechanisms
!!! other than dislocation creep rotate the crystals
   lpo = texmod == 0 .AND. fsemod == 0 .AND. rt /= 3
   fluid = lpo .AND. ANY(a /= ac)

!!! Step 2: divide the increment in nsub parts not larger than dsmax, and find the change of the FSE in each of them
   nsub = MAX(1,CEILING(size(1)/dsmax*(1d0-1d-9)))
   h = 1d0/nsub
   m1 = expgrad(h*a)
   IF(fluid) md = expgrad(h*(a-ac))
   b = h*ac
   ds = h*size(2)

   DO k = 1, nsub

!!! Step 3: texture with ODFTEX
      IF(texmod > 0) CALL odftex_step(ag%odf,rt,b,ds,ag%fse)

!!! Step 4: rotation q due to the creep mechanisms other than dislocation creep
      irot = 0
      IF(fluid) CALL fluid_rotation(ag,md,q,irot)

!!! Step 5: finite strain tensor
      ag%fse = MATMUL(m1,ag%fse)
      IF(.NOT. lpo) CYCLE

!!! Step 6: if the FSE is too long the fabric is always the initial one
      IF(irot == 2) THEN
         CALL fab_reset(ag%fab)
         CYCLE
      END IF

!!! Step 7: strain by dislocation creep in the frame of the crystals. This frame rotates during the increment: mean of the
!!! strain in the initial and final frames
      bs = b
      IF(ag%fab%rot) bs = MATMUL(TRANSPOSE(ag%fab%r),MATMUL(b,ag%fab%r))
      IF(irot == 1) THEN
         r1 = MATMUL(q,ag%fab%r)
         bs = 0.5d0*(bs + MATMUL(TRANSPOSE(r1),MATMUL(b,r1)))
         ag%fab%r = r1 ; ag%fab%rot = .TRUE.
      END IF

!!! Step 8: add it to the previous increments. If the sum would be too large, or if the velocity gradients are too different,
!!! apply first the previous ones to the crystals
      v = size(3)
      IF(ag%fab%s > 0d0) THEN
         v = v + ag%fab%v + varsum(ag%fab%a,ag%fab%s,bs,ds)
         IF(ag%fab%s + ds > dsmax*(1d0+1d-9) .OR. v > dsvar) THEN
            CALL fabric_step(ag,m,rt)
            v = size(3)
         END IF
      END IF
      ag%fab%a = ag%fab%a + bs
      ag%fab%s = ag%fab%s + ds
      ag%fab%v = v

   END DO

   END SUBROUTINE strain

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine STRAIN_END - apply the strain increments that have not been !!!
!!! applied to the crystals yet, and rotate the crystals to the external   !!!
!!! frame                                                                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE strain_end(ag,m,rt)

   USE comvar, ONLY : texmod,fsemod

   TYPE(aggregate), INTENT(INOUT) :: ag
   INTEGER, INTENT(IN) :: m,rt

   IF(texmod > 0 .OR. fsemod > 0 .OR. rt > 5 .OR. rt == 3) RETURN
   IF(ag%fab%s > 1d-6*dsmax) CALL fabric_step(ag,m,rt)
   CALL fab_external(ag%fab,nphases(rt))

   END SUBROUTINE strain_end

   !!! Number of phases with fabric: enstatite is computed only in the upper mantle
   INTEGER FUNCTION nphases(rt)
   USE comvar, ONLY : Xol
   INTEGER, INTENT(IN) :: rt
   nphases = 1
   IF(rt == 1 .AND. Xol(1) < 1d0) nphases = 2
   END FUNCTION nphases

   !!! Step of D-Rex. Reset the aggregate if the result is not a number
   SUBROUTINE fabric_step(ag,m,rt)
   TYPE(aggregate), INTENT(INOUT) :: ag
   INTEGER, INTENT(IN) :: m,rt
   CALL fab_update(ag%fab,rt,nphases(rt))
   IF(notfinite(DBLE(SUM(ag%fab%em)))) THEN
      print *,"acs or odf Nan at",m,rt
      CALL fab_reset(ag%fab)
      ag%fse = id3
   END IF
   END SUBROUTINE fabric_step

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FLUID_ROTATION - the deformation by the creep mechanisms    !!!
!!! other than dislocation creep (md) rotates the crystals together with   !!!
!!! the axes of the FSE. q = rotation from the old to the new axes         !!!
!!! irot = 0: no rotation ; 1: rotation q ; 2: FSE too long                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fluid_rotation(ag,md,q,irot)

   TYPE(aggregate), INTENT(INOUT) :: ag
   DOUBLE PRECISION, INTENT(IN) :: md(3,3)
   DOUBLE PRECISION, INTENT(OUT) :: q(3,3)
   INTEGER, INTENT(OUT) :: irot

   DOUBLE PRECISION :: v0(3,3),lam0(3),lam(3)
   INTEGER :: j

   irot = 0

   !Skip undeformed FSE
   IF(ag%fse(1,1) == 1d0 .AND. ag%fse(2,2) == 1d0 .AND. ag%fse(3,3) == 1d0) RETURN

   !Step 1: axes of the FSE before (v0) and after (ax) this deformation. The search starts from those of the previous
   !increment, which are already very close
   CALL fse_axes(ag%fse,ag%ax,lam0)
   v0 = ag%ax
   CALL fse_axes(MATMUL(md,ag%fse),ag%ax,lam)
   IF(MAX(lam0(3),lam(3)) > 1d8) THEN
      irot = 2
      RETURN
   END IF

   !Step 2: an axis has no sign: of its two halves, choose the one closer to the old axis
   DO j = 1, 3
      IF(SUM(v0(:,j)*ag%ax(:,j)) < 0d0) ag%ax(:,j) = -ag%ax(:,j)
   END DO

   !Step 3: no rotation if it is too large. This happens when two axes swap (an ellipsoid that becomes spherical and then
   !an ellipsoid again)
   q = MATMUL(ag%ax,TRANSPOSE(v0))
   IF(q(1,1) >= 0.5d0 .AND. q(2,2) >= 0.5d0 .AND. q(3,3) >= 0.5d0) irot = 1

   END SUBROUTINE fluid_rotation

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FSE_AXES - axes of the finite strain ellipsoid of the tensor!!!
!!! f, from the shortest to the longest: eigenvectors (columns of v) and   !!!
!!! eigenvalues (lam, squares of the semiaxes) of f*f'                     !!!
!!!                                                                        !!!
!!! Jacobi method: f*f' is written in the frame v given in input, and then !!!
!!! each rotation of v sets to 0 one of its components out of the diagonal.!!!
!!! If v is already close to the solution, one or two loops are sufficient !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fse_axes(f,v,lam)

   DOUBLE PRECISION, INTENT(IN) :: f(3,3)
   DOUBLE PRECISION, INTENT(INOUT) :: v(3,3)
   DOUBLE PRECISION, INTENT(OUT) :: lam(3)

   !Rotation k is in the plane of the axes i1(k),i2(k). k1(k),k2(k) = the other two planes
   INTEGER, PARAMETER :: i1(3) = (/ 1,1,2 /), i2(3) = (/ 2,3,3 /), k1(3) = (/ 2,1,1 /), k2(3) = (/ 3,3,2 /)
   DOUBLE PRECISION :: g(3,3),e(3),t,t2,c,s,x(3),y
   INTEGER :: it,i,k,p,q
   LOGICAL :: done

   !Step 1: f*f' in the frame v: components on the diagonal (lam) and out of it (e(k) = component i1(k),i2(k))
   g = MATMUL(TRANSPOSE(v),f)
   DO k = 1, 3
      lam(k) = g(k,1)*g(k,1) + g(k,2)*g(k,2) + g(k,3)*g(k,3)
      e(k) = g(i1(k),1)*g(i2(k),1) + g(i1(k),2)*g(i2(k),2) + g(i1(k),3)*g(i2(k),3)
   END DO

   !Step 2: rotations about the three axes, until the angles still needed are smaller than 1e-7 radians. The angle is about
   !e/(difference of the eigenvalues): in this way the axes are precise also when the FSE is almost a sphere
   DO it = 1, 30
      done = .TRUE.
      DO k = 1, 3
         p = i1(k) ; q = i2(k)
         y = lam(q) - lam(p)
         IF(e(k)**2 <= 1d-14*y*y + 1d-30*lam(p)*lam(q)) CYCLE
         done = .FALSE.
         !Tangent t, cosine c and sine s of the angle that sets e(k) to 0
         IF(ABS(e(k)) < 0.02d0*ABS(y)) THEN
            !Small angle: series of the formulas used below, faster and with the same precision
            t = e(k)/y ; t2 = t*t
            t = t*(1d0 - t2*(1d0 - t2*(2d0 - 5d0*t2))) ; t2 = t*t
            c = 1d0 - t2*(0.5d0 - t2*(0.375d0 - 0.3125d0*t2))
         ELSE
            t = 0.5d0*y/e(k)
            t = SIGN(1d0,t)/(ABS(t)+SQRT(t*t+1d0))
            c = 1d0/SQRT(t*t+1d0)
         END IF
         s = t*c
         !Components in the new axes
         lam(p) = lam(p) - t*e(k) ; lam(q) = lam(q) + t*e(k) ; e(k) = 0d0
         y = e(k1(k)) ; e(k1(k)) = c*y - s*e(k2(k)) ; e(k2(k)) = s*y + c*e(k2(k))
         DO i = 1, 3
            y = v(i,p) ; v(i,p) = c*y - s*v(i,q) ; v(i,q) = s*y + c*v(i,q)
         END DO
      END DO
      IF(done) EXIT
   END DO

   !Step 3: order of the axes
   DO k = 1, 3
      p = MERGE(2,1,k == 2)
      IF(lam(p) > lam(p+1)) THEN
         y = lam(p) ; lam(p) = lam(p+1) ; lam(p+1) = y
         x = v(:,p) ; v(:,p) = v(:,p+1) ; v(:,p+1) = x
      END IF
   END DO

   END SUBROUTINE fse_axes

   !!! Exponential of the tensor a: change of the finite strain tensor for a constant velocity gradient. The error of the
   !!! series is < 1e-8 with an increment of 2.5% (dsmax)
   PURE FUNCTION expgrad(a) RESULT(b)
   DOUBLE PRECISION, INTENT(IN) :: a(3,3)
   DOUBLE PRECISION :: b(3,3),a2(3,3)
   a2 = MATMUL(a,a)
   b = id3 + a + 0.5d0*a2 + MATMUL(a2,a/6d0 + a2/24d0 + MATMUL(a2,a)/120d0)
   END FUNCTION expgrad

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine ODFTEX_STEP - texture after a strain increment ac by        !!!
!!! dislocation creep, of size sinc (see odfdrx.f90)                       !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE odftex_step(od,rt,ac,sinc,fse)

   USE comvar, ONLY : lambda,Mob

   TYPE(odfaggr), INTENT(INOUT) :: od
   INTEGER, INTENT(IN) :: rt
   DOUBLE PRECISION, INTENT(IN) :: ac(3,3),sinc
   DOUBLE PRECISION, INTENT(INOUT) :: fse(3,3)

   DOUBLE PRECISION :: s,rlam,qh(4),ee(3,3),ec(3,3),es(5),r(3,3),v(3,3),lam(3)
   LOGICAL :: limited

   !Step 1: strain = square root of the second invariant of the strain tensor
   ee = 0.5d0*(ac + TRANSPOSE(ac))
   s = SQRT(0.5d0*SUM(ee**2))
   IF(.NOT. s > 0d0) RETURN
   rlam = lambda(rt)

   !Step 2: limits the FSE to prevent excessively concentrated textures: when it is too long only the
   !rotation of the flow is applied
   limited = .FALSE.
   IF(.NOT. odf_fsesmall(fse,Mob(rt))) THEN
      v = id3
      CALL fse_axes(fse,v,lam)
      IF(lam(3) > 1d8) THEN
         fse = id3
      ELSE
         limited = 0.5d0*LOG(lam(3)/lam(2)) > Mob(rt) .OR. 0.5d0*LOG(lam(2)/lam(1)) > Mob(rt)
      END IF
   END IF

   !Step 3: frame at the middle of the step. The rotation of the flow is half the vorticity (axial vector of the spin)
   qh = odf_rotvec(0.25d0*(/ ac(3,2)-ac(2,3), ac(1,3)-ac(3,1), ac(2,1)-ac(1,2) /))
   od%q = odf_qmul(qh,od%q)

   !Step 4: add the strain, with the components in the rotating frame (ec). If the sum would exceed odfstep, apply first the
   !strain of the previous increments to the crystals
   IF(.NOT. limited) THEN
      IF(od%size + sinc > odfstep*(1d0 + 1d-6)) CALL odf_flush(od,rlam)
      r = odf_rotmat(od%q)
      ec = MATMUL(TRANSPOSE(r),MATMUL(ee,r))
      es = (/ ec(1,1)-ec(3,3),ec(2,2)-ec(3,3),ec(2,3),ec(1,3),ec(1,2) /)
      od%es = od%es + es
      od%em = od%em + (od%s + 0.5d0*s)*es
      od%s = od%s + s
      od%size = od%size + sinc
   END IF

   !Step 5: frame at the end of the step
   od%q = odf_qmul(qh,od%q)

   END SUBROUTINE odftex_step

   END MODULE deform
