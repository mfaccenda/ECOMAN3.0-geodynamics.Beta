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
!!! subroutine STRAIN - Calculation of strain along pathlines              !!!
!!!                                                                        !!!
!!! The rates of crystal rotation and grain boundary migration (formerly   !!!
!!! deriv) are in module fabric, the storage of the fabrics in fabstore    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE strain(tid,m,fractdisl)

   USE comvar 
   USE fabstore
   USE omp_lib

   IMPLICIT NONE

   INTEGER, intent(in) :: m,tid
   DOUBLE PRECISION, intent(in) :: fractdisl

   INTEGER :: nnum,N_strain,irot
   ! loop counters

   DOUBLE PRECISION :: dt_straintot
   ! time spent on a given point of the streamline and DRex time step

   DOUBLE PRECISION, DIMENSION(3,3) :: ll,fse,fse0,Q
   ! local velocity gradient and finite deformation tensors

   REAL(wk) :: ew(6),om(3),h
   ! strain rate, half vorticity and strain increment normalised by the reference strain rate

   REAL(wk), DIMENSION(size,4) :: qol,qen
   REAL(wk), DIMENSION(size) :: fol,fen
   ! orientations and volume fractions of the main and minor phases

   LOGICAL :: lpo,minor,changed,ok

!!! ODFTEX
   IF(texmod>0) CALL odftex_step(tid,m,fractdisl)

!!! Local copies: l and e are shared among threads
   ll = l(tid,:,:)
   ew = REAL((/ e(tid,1,1),e(tid,2,2),e(tid,3,3),e(tid,2,3),e(tid,1,3),e(tid,1,2) /)/epsnot(tid),wk)
   om = REAL((/ ll(3,2)-ll(2,3),ll(1,3)-ll(3,1),ll(2,1)-ll(1,2) /)/epsnot(tid)/2d0,wk)

!!! Compute fabric for two-phase mantle aggregates, except lower transition zone as ringwoodite and majoritic garnet are almost isotropic
!!! Compute fabric for both phases for upper mantle aggregates   
   lpo = texmod == 0 .AND. fsemod == 0 .AND. rocktype(m) /= 3

!!! Small strain increments (up to dsmax = 1% in this cycle): add them to those of the previous cycles. The fabric, that
!!! takes most of the computing time, is updated only when their sum reaches dsmax (see strain_accumulate below)
!!! Larger increments: apply first those of the previous cycles, then divide this cycle in steps of dsmax
   IF(lpo .AND. accumulate) THEN
      IF(dt*epsnot(tid) <= dsmax) THEN
         CALL strain_accumulate
         RETURN
      END IF
      CALL strain_flush(m)
   END IF

   minor = lpo .AND. rocktype(m) == 1 .AND. Xol(1) < 1d0
   changed = .FALSE.
   IF(lpo) CALL fab_get(1,m,qol,fol)
   IF(minor) CALL fab_get(2,m,qen,fen)

!! time stepping for LPO calculation
   dt_straintot = MIN(dt,dsmax/epsnot(tid))

!! number of iterations in the LPO loop
   N_strain = NINT(dt/dt_straintot)

!!! Account for time left over
   IF(dt - REAL(N_strain)*dt_straintot > 1d-9*dt) N_strain = N_strain + 1

!!! Dummy fse
   fse0= Fij(:,:,m) 

!!! Main strain cycle
   DO nnum = 1 , N_strain

   IF(N_strain > 1 .AND. nnum == N_strain) dt_straintot = dt - REAL(N_strain - 1)*dt_straintot

   IF(dt_straintot < 0 .OR. dt_straintot > dt ) THEN
      print *,dt_straintot, timesum,N_strain,dt,REAL(N_strain)*dt_straintot
      stop
   END IF

!!! Calculate new fse
   CALL fse_step(ll,dt_straintot,fse0,fse)

   IF(lpo) THEN

!!! Strain-induced LPO when dislocation creep is active           
   IF(fractdisl > 0d0) THEN

      !!! Scale time stepping for amount of deformation accommodated by disl. creep/anisotropic phases 
      h = REAL(dt_straintot*fractdisl*epsnot(tid),wk)

      !!! Main phase
      CALL fab_step(rocktype(m),size,ew,om,h,qol,fol)

      !!! Minor phase
      IF(minor) CALL fab_step(6,size,ew,om,h,qen,fen)

      changed = .TRUE.

   END IF
!!! End Strain-induced LPO when dislocation creep is active           

!!! Fluid Deformation Rotation when creep mechanisms other than dislocation creep are active
   IF(fractdisl < 1d0) THEN

      CALL fluid_rotation(dt_straintot*(1d0-fractdisl),irot)

      IF(irot == 1) THEN

         !Rotate crystals
         CALL fab_rotate(size,Q,qol)
         IF(minor) CALL fab_rotate(size,Q,qen)
         changed = .TRUE.

      ELSE IF(irot == 2) THEN

         !Too big FSE: reset LPO of the aggregate
         qol = q0 ; fol = 1._wk/REAL(size,wk)
         IF(minor) THEN ; qen = q0 ; fen = fol ; END IF
         CALL fab_reset(m)
         changed = .FALSE.

      END IF

   END IF
!!! End Fluid Deformation Rotation

   END IF
!!! End Compute fabric for two-phase mantle aggregates

   fse0 = fse

   END DO
!!! End Main strain cycle

   IF(changed) THEN

      ok = .NOT. (notfinite(DBLE(SUM(fol))) .OR. notfinite(DBLE(SUM(qol))))
      IF(minor) ok = ok .AND. .NOT. (notfinite(DBLE(SUM(fen))) .OR. notfinite(DBLE(SUM(qen))))

      IF(ok) THEN
         CALL fab_put(1,m,qol,fol)
         IF(minor) CALL fab_put(2,m,qen,fen)
      ELSE
         print *,"acs or odf Nan at",m,rocktype(m),mx1(m),mx2(m)
         CALL fab_reset(m)
         fse = 0d0; fse(1,1) = 1d0; fse(2,2) = 1d0 ; fse(3,3) = 1d0
      END IF

   END IF

!!! Update aggregate fse   
   Fij(:,:,m) = fse
   
   RETURN

   CONTAINS

      !!! Rotation of the crystals (matrix Q) that follows the axes of the FSE during a time dts
      !!! irot = 0: no rotation ; 1: rotate acs = MATMUL(acs,Q) ; 2: FSE too big
      SUBROUTINE fluid_rotation(dts,irot)

      DOUBLE PRECISION, intent(in) :: dts
      INTEGER, intent(out) :: irot
      DOUBLE PRECISION, DIMENSION(3,3) :: fsediff,fseacs,fseacs0
      DOUBLE PRECISION, DIMENSION(3) :: evals
      INTEGER :: j

      irot = 0

      !Skip undeformed FSE
      IF(fse0(1,1) == 1d0 .AND. fse0(2,2) == 1d0 .AND. fse0(3,3) == 1d0) RETURN

      !Eigenvectors of the initial fse and of the fse after the diffusion deformation
      CALL eigen_fse(fse0,fseacs0,evals,1,ok)
      IF(ok) THEN
         CALL fse_step(ll,dts,fse0,fsediff)
         CALL eigen_fse(fsediff,fseacs,evals,1,ok)
      END IF
      IF(.NOT. ok) THEN ; irot = 2 ; RETURN ; END IF

      !Cosine direction matrix between pair of eigenvectors of fseacs0 and fseacs 
      Q = MATMUL(TRANSPOSE(fseacs0),fseacs)

      !Check if semiaxis is too far, then choose its other half
      DO j = 1, 3 
         IF(Q(j,j) < 0d0) fseacs(:,j) = -fseacs(:,j)
      END DO

      !Q = f1*f2' --> First rotate forward with f1, then rotate backward with f2
      Q = MATMUL(fseacs0,TRANSPOSE(fseacs))

      !Check if too much rotation, which can be caused by swapping of semiaxes
      !after deformation (an ellipsoidal fse which becomes spherical and then
      !ellipsoidal again)
      IF(Q(1,1) >= 0.5d0 .AND. Q(2,2) >= 0.5d0 .AND. Q(3,3) >= 0.5d0) irot = 1

      END SUBROUTINE fluid_rotation

      !!! Add the strain increment of this cycle to those not yet applied to the fabric
      !!!    acL   = sum of the velocity gradients multiplied by the time (only the part of dislocation creep)
      !!!    acstr = sum of the strain increments
      !!!    acrot = product of the rotations due to the other creep mechanisms (quaternion)
      SUBROUTINE strain_accumulate

      DOUBLE PRECISION :: ds
      REAL(wk) :: p(1,4),r(1,4)
      DOUBLE PRECISION :: r1(1,3,3)

      !Step 1: deform the FSE. This is done at every cycle
      fse0 = Fij(:,:,m)
      CALL fse_step(ll,dt,fse0,fse)

      !Step 2: rotation of the crystals due to the creep mechanisms other than dislocation creep
      irot = 0
      IF(fractdisl < 1d0) CALL fluid_rotation(dt*(1d0-fractdisl),irot)

      IF(irot == 2) THEN

         !FSE too big: reset the fabric
         CALL fab_reset(m)

      ELSE

         !Step 3: if the sum would exceed dsmax with this cycle, update the fabric with the previous increments
         ds = dt*fractdisl*epsnot(tid)
         IF(acstr(m) > 0d0 .AND. acstr(m)+ds > dsmax) CALL strain_flush(m)

         !Step 4: add the increment of this cycle
         acL(:,:,m) = acL(:,:,m) + ll*dt*fractdisl
         acstr(m) = acstr(m) + ds

         !Step 5: add the rotation of step 2
         IF(irot == 1) THEN
            r1(1,:,:) = Q
            CALL acs2quat(1,r1,p)
            r(1,:) = REAL(acrot(:,m),wk)
            CALL fab_qrotate(1,p,r)
            acrot(:,m) = r(1,:)
         END IF

      END IF

      Fij(:,:,m) = fse

      END SUBROUTINE strain_accumulate

      !!! 4th order Runge-Kutta step for the finite strain tensor
      SUBROUTINE fse_step(lt,dts,f0,f1)

      DOUBLE PRECISION, intent(in) :: lt(3,3),dts,f0(3,3)
      DOUBLE PRECISION, intent(out) :: f1(3,3)
      DOUBLE PRECISION, DIMENSION(3,3) :: k1,k2,k3,k4

      k1 = MATMUL(lt,f0)*dts
      k2 = MATMUL(lt,f0 + 0.5d0*k1)*dts
      k3 = MATMUL(lt,f0 + 0.5d0*k2)*dts
      k4 = MATMUL(lt,f0 + k3)*dts
      f1 = f0 + (k1/2d0+k2+k3+k4/2d0)/3d0

      END SUBROUTINE fse_step

   END SUBROUTINE strain

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Update the fabric with the accumulated strain increments               !!!
!!! To be called before rocktype(m) changes and before using the fabric    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE strain_flush(m)

   USE comvar
   USE fabstore

   IMPLICIT NONE

   INTEGER, intent(in) :: m
   INTEGER :: ip,k
   DOUBLE PRECISION :: a(3,3),ee(3,3),ev(3,3),va(3),ds
   REAL(wk) :: ew(6),om(3),p(1,4),q(size,4),f(size)
   LOGICAL :: rot

   IF(.NOT. accumulate) RETURN
   rot = ANY(acrot(2:4,m) /= 0d0)
   IF((acstr(m) <= 0d0 .AND. .NOT. rot) .OR. rocktype(m) > 5 .OR. rocktype(m) == 3) RETURN

!!! Step 1: total strain of the accumulated increments (largest eigenvalue of its symmetric part), and total rotation
   a = acL(:,:,m)
   ee = 0.5d0*(a+TRANSPOSE(a))
   CALL DSYEVQ3(ee,ev,va)
   ds = MAXVAL(ABS(va))
   p(1,:) = REAL(acrot(:,m),wk)

!!! Step 2: update the fabric of the main phase (ip = 1) and of the minor phase (ip = 2, only in the upper mantle) with
!!! one step of D-Rex, then rotate the crystals
   DO ip = 1, 2

      IF(ip == 2 .AND. (rocktype(m) /= 1 .OR. Xol(1) >= 1d0)) EXIT
      CALL fab_get(ip,m,q,f)
      IF(ds > 0d0) THEN
         ew = REAL((/ a(1,1),a(2,2),a(3,3),0.5d0*(a(2,3)+a(3,2)),0.5d0*(a(1,3)+a(3,1)),0.5d0*(a(1,2)+a(2,1)) /)/ds,wk)
         om = REAL((/ a(3,2)-a(2,3),a(1,3)-a(3,1),a(2,1)-a(1,2) /)/ds/2d0,wk)
         k = rocktype(m) ; IF(ip == 2) k = 6
         CALL fab_step(k,size,ew,om,REAL(ds,wk),q,f)
      END IF
      IF(rot) CALL fab_qrotate(size,p,q)
      IF(notfinite(DBLE(SUM(f))) .OR. notfinite(DBLE(SUM(q)))) THEN
         print *,"acs or odf Nan at",m,rocktype(m),mx1(m),mx2(m)
         CALL fab_reset(m)
         Fij(:,:,m) = 0d0; Fij(1,1,m) = 1d0; Fij(2,2,m) = 1d0 ; Fij(3,3,m) = 1d0
         RETURN
      END IF
      CALL fab_put(ip,m,q,f)

   END DO

!!! Step 3: start a new sum
   acL(:,:,m) = 0d0 ; acstr(m) = 0d0 ; acrot(:,m) = (/ 1d0,0d0,0d0,0d0 /)

   END SUBROUTINE strain_flush

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE eigen(m,fse,evects,evals,stretchmod)

   USE comvar
   USE fabstore

   IMPLICIT NONE

   INTEGER :: m,stretchmod
   DOUBLE PRECISION, DIMENSION(3,3) :: fse,evects
   DOUBLE PRECISION, DIMENSION(3) :: evals
   LOGICAL :: ok

   CALL eigen_fse(fse,evects,evals,stretchmod,ok)

   !!! Reset LPO and FSE of aggregate
   IF(.NOT. ok) THEN
     if(texmod == 0 ) CALL fab_reset(m)
     fse = 0d0; fse(1,1) = 1d0; fse(2,2) = 1d0 ; fse(3,3) = 1d0
   END IF

   END SUBROUTINE eigen 

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Semiaxes of the finite strain ellipsoid, from smallest to biggest      !!!
!!! ok = .FALSE. (with evals = 1, evects = identity) if the FSE is too big !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE eigen_fse(fse,evects,evals,stretchmod,ok)

   IMPLICIT NONE

   INTEGER, intent(in) :: stretchmod
   DOUBLE PRECISION, intent(in) :: fse(3,3)
   DOUBLE PRECISION, intent(out) :: evects(3,3),evals(3)
   LOGICAL, intent(out) :: ok

   INTEGER :: j,ti(1)
   DOUBLE PRECISION, DIMENSION(3,3) :: dum,V2
   DOUBLE PRECISION, DIMENSION(3) :: evals2
   
   !Left stretch tensor
   IF(stretchmod == 1) V2 = MATMUL(fse,TRANSPOSE(fse))
   !Right stretch tensor
   IF(stretchmod == 2) V2 = MATMUL(TRANSPOSE(fse),fse)
   CALL DSYEVQ3(V2,dum,evals2)

   ok = .NOT. (MINVAL(evals2)<0d0 .OR. MAXVAL(evals2)>1e+8)

   IF(.NOT. ok) THEN
      evals = 1d0
      evects = 0d0 ; evects(1,1) = 1d0 ; evects(2,2) = 1d0 ; evects(3,3) = 1d0
      RETURN
   END IF

   !Sort semiaxes from smallest to biggest
   DO j = 1,3
      ti = MINLOC(evals2) 
      evects(:,j) = dum(:,ti(1))
      evals(j) = evals2(ti(1))**0.5d0
      evals2(ti(1))= 1d60
   END DO

   END SUBROUTINE eigen_fse

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
