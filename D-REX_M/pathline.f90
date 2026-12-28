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
!!! module PATHLINE: path of an aggregate                                  !!!
!!!                                                                        !!!
!!! The final position of an aggregate is known (Lagrangian grid). Its path!!!
!!! is computed backward in time, one cycle after the other, and gives the !!!
!!! list of the strain increments that the aggregate has undergone. Then   !!!
!!! the list is read in the opposite order (see D-REX_M.f90) to deform the !!!
!!! FSE and the fabric                                                     !!!
!!!                                                                        !!!
!!! INCREMENT: velocity gradient * time, with the same rocktype. The small !!!
!!! increments of consecutive cycles are added, if their velocity gradients!!!
!!! are similar (see add_increment)                                        !!!
!!!                                                                        !!!
!!! ROCKTYPE: 1-5    phases (see the input file)                           !!!
!!!           +10    the aggregate is out of the domain                    !!!
!!!           +100   not computed: before this time the aggregate has      !!!
!!!                  already undergone the strain strainmax, or it is an   !!!
!!!                  aggregate of the Yang grid overlapping the Yin grid   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE pathline

   USE comvar
   USE timeinterp
   USE eulerian
   USE deform, ONLY : incsize,varsum,dsmax,dsvar
   USE fabric, ONLY : maxstrain

   IMPLICIT NONE

   TYPE pathtype
      !State of the aggregate at the present time
      DOUBLE PRECISION :: x(3) = 0d0                  ! position
      DOUBLE PRECISION :: strain = 0d0                ! strain by dislocation creep from this time to the end of the run
      INTEGER :: rt = 1,yy = 1,db = 1                 ! rocktype, grid (1 = Yin, 2 = Yang), thermodynamic database
      !List of the strain increments, from the last to the first one
      INTEGER :: n = 0
      DOUBLE PRECISION, ALLOCATABLE :: a(:,:,:)       ! velocity gradient * time: a(3,3,n)
      DOUBLE PRECISION, ALLOCATABLE :: ac(:,:,:)      ! part of a accommodated by dislocation creep
      DOUBLE PRECISION, ALLOCATABLE :: s(:,:)         ! size of a and of ac, and variance of a: s(3,n), see strainLPO.f90
      INTEGER, ALLOCATABLE :: rti(:)                  ! rocktype
      LOGICAL, ALLOCATABLE :: change(:)               ! .TRUE. if the rocktype changes at the end of the increment
      !Cells of the Eulerian grid at the ends of a cycle, at its middle, and for temperature and pressure
      TYPE(celltype) :: c1,c2
      INTEGER :: itp(3) = 0
      INTEGER :: nostrain = 0                         ! number of cycles without strain rate
   END TYPE pathtype

   CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine BACKWARD_PATH, path during the cycles in memory (see        !!!
!!! load_part), from the last to the first one. In input the state of the  !!!
!!! aggregate is that at the end of the last cycle, in output that at the  !!!
!!! start of the first one                                                 !!!
!!! list = .FALSE.: only the state, without the list of the increments     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE backward_path(p,list)

   TYPE(pathtype), INTENT(INOUT) :: p
   LOGICAL, INTENT(IN) :: list

   DOUBLE PRECISION :: xm(3),l(3,3),fd,eps,x
   INTEGER :: ic,rt1,yy1

   p%n = 0
   p%c1%id = -1 ; p%c2%id = -1
   !Finite elements: always start the search from the table, so that the result does not depend on the previous aggregate
   IF(feactive) THEN ; p%c1%i(1) = 0 ; p%c2%i(1) = 0 ; p%itp(1) = 0 ; END IF

   DO ic = ncyc, 1, -1

      IF(p%rt >= 100) EXIT

!!! Step 1: move the aggregate to its position at the start of the cycle, and find the phase that it has there. This is the
!!! rocktype for the whole cycle
      rt1 = p%rt ; yy1 = p%yy
      CALL advection(p,ic,xm)
      IF(fabrictransformmod > 0 .AND. p%rt < 10) CALL rocktypecheck(ic,p)

!!! Step 2: compute the strain only for aggregates in the domain, or only for upper mantle aggregates
      eps = 0d0 ; fd = 1d0 ; l = 0d0
      IF((uppermantlemod == 0 .AND. p%rt < 10) .OR. (uppermantlemod > 0 .AND. p%rt == 1)) THEN

         !Velocity gradient (constant during the cycle) and fraction of dislocation creep at the middle of the path
         CALL gradient(ic,xm,yy1,p%c2,p%c1,l,fd)
         l = cyc(ic)%dt*l
         eps = maxstrain(l)

         !Scaling factor for deformation accommodated by dislocation creep
         IF(fractdislmod == 0) THEN
            fd = 1d0
         ELSE
            fd = fd*fractdislrock(p%rt)
            IF(fd > 1d0-1d-9) fd = 1d0
         END IF

         IF(.NOT. (eps > 0d0 .AND. eps < 1d10)) THEN
            p%nostrain = p%nostrain + 1
            eps = 0d0 ; l = 0d0
         END IF

!!! Step 3: total strain by dislocation creep. When it reaches strainmax the previous fabric has no effect on the final one:
!!! the path starts at the end of this cycle
         p%strain = p%strain + eps*fd
         IF(p%strain >= strainmax) THEN
            p%rt = p%rt + 100
            IF(list) THEN
               l = 0d0
               CALL add_increment(p,.TRUE.,.FALSE.,l,1d0,0d0)
            END IF
            EXIT
         END IF

      END IF

!!! Step 4: add this increment to the list
      IF(list .AND. (eps > 0d0 .OR. p%rt /= rt1)) THEN
         x = 0d0 ; IF(eps > 0d0) x = incsize(l,eps)
         CALL add_increment(p,p%rt /= rt1,cyc(ic)%last,l,fd,x)
      END IF

   END DO

   END SUBROUTINE backward_path

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine ADD_INCREMENT, add to the list the increment a, of size s   !!!
!!! and with a fraction fd of dislocation creep. It is summed to the       !!!
!!! previous one if they belong to the same file and rocktype, if the sum  !!!
!!! is not larger than dsmax, and if the velocity gradients are similar    !!!
!!! (see dsmax and dsvar in fabric.f90)                                    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE add_increment(p,change,last,a,fd,s)

   TYPE(pathtype), INTENT(INOUT) :: p
   LOGICAL, INTENT(IN) :: change,last
   ! .TRUE. if the rocktype changes at the end of this increment, or if it is the last one of a file
   DOUBLE PRECISION, INTENT(IN) :: a(3,3),fd,s

   DOUBLE PRECISION :: v
   INTEGER :: n

   n = p%n
   IF(n > 0 .AND. .NOT. change .AND. .NOT. last) THEN
      IF(p%rti(n) == p%rt .AND. p%s(1,n) + s <= dsmax) THEN
         v = p%s(3,n) + varsum(p%a(:,:,n),p%s(1,n),a,s)
         IF(v <= dsvar) THEN
            p%a(:,:,n)  = p%a(:,:,n) + a
            p%ac(:,:,n) = p%ac(:,:,n) + fd*a
            p%s(:,n) = (/ p%s(1,n) + s, p%s(2,n) + fd*s, v /)
            RETURN
         END IF
      END IF
   END IF

   n = n + 1
   IF(.NOT. ALLOCATED(p%s)) THEN
      ALLOCATE(p%a(3,3,1000),p%ac(3,3,1000),p%s(3,1000),p%rti(1000),p%change(1000))
   ELSE IF(n > UBOUND(p%s,2)) THEN
      CALL longer_list(p)
   END IF
   p%a(:,:,n) = a ; p%ac(:,:,n) = fd*a ; p%s(:,n) = (/ s,fd*s,0d0 /)
   p%rti(n) = p%rt ; p%change(n) = change
   p%n = n

   END SUBROUTINE add_increment

   !!! Double the length of the list
   SUBROUTINE longer_list(p)

   TYPE(pathtype), INTENT(INOUT) :: p
   DOUBLE PRECISION, ALLOCATABLE :: a(:,:,:),ac(:,:,:),s(:,:)
   INTEGER, ALLOCATABLE :: rti(:)
   LOGICAL, ALLOCATABLE :: change(:)
   INTEGER :: n

   n = UBOUND(p%s,2)
   ALLOCATE(a(3,3,2*n),ac(3,3,2*n),s(3,2*n),rti(2*n),change(2*n))
   a(:,:,1:n) = p%a ; ac(:,:,1:n) = p%ac ; s(:,1:n) = p%s ; rti(1:n) = p%rti ; change(1:n) = p%change
   CALL MOVE_ALLOC(a,p%a) ; CALL MOVE_ALLOC(ac,p%ac) ; CALL MOVE_ALLOC(s,p%s)
   CALL MOVE_ALLOC(rti,p%rti) ; CALL MOVE_ALLOC(change,p%change)

   END SUBROUTINE longer_list

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine ADVECTION, move an aggregate backward in time during cycle  !!!
!!! ic, from its end to its start (4th order Runge-Kutta). xm = middle of  !!!
!!! the path. The rocktype changes by 10 when the aggregate leaves the     !!!
!!! domain or comes back                                                   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE advection(p,ic,xm)

   TYPE(pathtype), INTENT(INOUT) :: p
   INTEGER, INTENT(IN) :: ic
   DOUBLE PRECISION, INTENT(OUT) :: xm(3)

   DOUBLE PRECISION :: h,lr,cr
   DOUBLE PRECISION, DIMENSION(3) :: x,k1,k2,k3,k4,d,xmin,xmax
   INTEGER :: a,per(3)
   LOGICAL :: out(3)

   !Backward in time: negative timestep
   h = -cyc(ic)%dt

   xmin = (/ x1min,x2min,x3min /) ; xmax = (/ x1max,x2max,x3max /)
   per = (/ x1periodic,x2periodic,x3periodic /)

!!! Step 1: displacements with the velocity at the start of the path (k1), two estimates at its middle (k2,k3) and one at its
!!! end (k4)
   CALL velocity(ic,p%x,p%yy,p%c1,p%c2,k1)
   k1 = h*k1
   x = p%x + 0.5d0*k1 ; CALL periodic(x)
   CALL velocity(ic,x,p%yy,p%c2,p%c1,k2)
   k2 = h*k2
   x = p%x + 0.5d0*k2 ; CALL periodic(x)
   CALL velocity(ic,x,p%yy,p%c2,p%c1,k3)
   k3 = h*k3
   x = p%x + k3 ; CALL periodic(x)
   CALL velocity(ic,x,p%yy,p%c1,p%c2,k4)
   k4 = h*k4

   d = (k1 + 2d0*(k2+k3) + k4)/6d0

!!! Step 2: middle of the path, from the mean velocity of its first half. If it is out of the domain take the closest point
!!! of the boundary. The Yin and Yang grids overlap, and the middle of the path is always inside the grid of the aggregate
   xm = p%x + 0.25d0*(k1+k2) ; CALL periodic(xm)
   DO a = 1, dimensions
      IF(per(a) == 0 .AND. (yinyang == 1 .OR. a == 2)) xm(a) = MIN(xmax(a),MAX(xmin(a),xm(a)))
   END DO

!!! Step 3: an aggregate that leaves the domain, or is out of it, moves only along the direction normal to the boundary
   IF(yinyang == 1) THEN
      x = p%x ; IF(p%rt < 10) x = x + d
      out = per == 0 .AND. (x < xmin .OR. x > xmax)
      IF(p%rt >= 10) out = p%x < xmin .OR. p%x > xmax
      DO a = 1, dimensions
         IF(out(a)) THEN
            h = d(a) ; d = 0d0 ; d(a) = h
            EXIT
         END IF
      END DO
   END IF

   p%x = p%x + d

!!! Step 4: aggregates in the domain
   IF(p%rt < 10) THEN

      IF(yinyang == 2) THEN

         !Move to the other grid before the last cell
         IF(p%x(1) < X1(2) .OR. p%x(1) > X1(nx1-1) .OR. p%x(3) < X3(2) .OR. p%x(3) > X3(nx3-1)) THEN
            CALL yin2yang(p%x(1),p%x(3),lr,cr)
            p%x(1) = lr ; p%x(3) = cr
            p%yy = 3 - p%yy
         END IF

      ELSE

         !Enter from the other side (periodic boundary) or leave the domain
         CALL periodic(p%x)
         DO a = 1, dimensions
            IF(per(a) == 0 .AND. (p%x(a) < xmin(a) .OR. p%x(a) > xmax(a))) p%rt = p%rt + 10
         END DO

      END IF

!!! Step 5: aggregates that come back to the domain
   ELSE IF(ALL(p%x(1:dimensions) > xmin(1:dimensions) .AND. p%x(1:dimensions) < xmax(1:dimensions))) THEN

      p%rt = p%rt - 10

   END IF

   CONTAINS

      SUBROUTINE periodic(x)
      DOUBLE PRECISION, INTENT(INOUT) :: x(3)
      INTEGER :: b
      IF(yinyang == 2) RETURN
      DO b = 1, dimensions
         IF(per(b) == 0) CYCLE
         IF(x(b) < xmin(b)) x(b) = xmax(b) + x(b) - xmin(b)
         IF(x(b) > xmax(b)) x(b) = xmin(b) + x(b) - xmax(b)
      END DO
      END SUBROUTINE periodic

   END SUBROUTINE advection

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine ROCKTYPECHECK, phase of an aggregate at its present position!!!
!!! from the density (ptmod = 2, fields of cycle ic) or from the depth     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rocktypecheck(ic,p)

   INTEGER, INTENT(IN) :: ic
   TYPE(pathtype), INTENT(INOUT) :: p
   DOUBLE PRECISION :: tk,pgpa,rhom
   INTEGER :: i

   IF(ptmod == 2) THEN

      CALL rhopt(ic,p%x,p%yy,p%db,p%itp,tk,pgpa,rhom)

      IF(rhom > 3000) p%rt = 1
      IF(rhom > 3650) p%rt = 2
      IF(rhom > 3870) p%rt = 3
      IF(rhom > 4150) p%rt = 4

      !Brd <-> pPv (Oganov and Ono, Nature, 2004)
      IF(p%rt == 4 .AND. pgpa > 98.7+9.56d-3*tk) p%rt = 5
      IF(p%rt == 5 .AND. pgpa < 98.7+9.56d-3*tk) p%rt = 4

   ELSE

      !1 = upper mantle (Ol + Ens), 2 = transition zone (Wd + Grt), 3 = transition zone (Rw + Grt), 4 = lower mantle (Pv + MgO)
      DO i = 1, 4
         IF(p%x(2) > minx2(i) .AND. p%x(2) <= maxx2(i)) p%rt = i
      END DO

   END IF

   END SUBROUTINE rocktypecheck

   END MODULE pathline
