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
!!! subroutine UPPERLEFT2D, calculation of upper left node for 2D model    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE upperleft2D(x10,x20,i1,i2)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   DOUBLE PRECISION :: x10,x20

   INTEGER :: i1,i2 

   !First guess for regular grids, then the same search as for irregular grids
   i1 = MAX(1,MIN(nx1-1,INT(MAX(-1d0,MIN(DBLE(nx1),(x10-x1min)/x1stp)))+1))
   i2 = MAX(1,MIN(nx2-1,INT(MAX(-1d0,MIN(DBLE(nx2),(x20-x2min)/x2stp)))+1))

   DO WHILE (i1 > 1 .AND. X1(MAX(i1,1)) >= x10) ; i1 = i1-1 ; ENDDO
   DO WHILE (X1(i1+1) .LT. x10 .AND. i1 .LT. nx1-1) ; i1 = i1+1 ; ENDDO

   DO WHILE (i2 > 1 .AND. X2(MAX(i2,1)) >= x20) ; i2 = i2-1 ; ENDDO
   DO WHILE (X2(i2+1) .LT. x20 .AND. i2 .LT. nx2-1) ; i2 = i2+1 ; ENDDO
      
   RETURN

   END SUBROUTINE upperleft2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine VELOCITYCALC2D, calculation of velocity at a given points   !!!
!!! by interpolation method given in Numerical Recipies, Press et al., p96 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE velocitycalc2D(X1s,X2s,U1s,U2s,i1s,i2s)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   DOUBLE PRECISION :: X1s,X2s
   ! x and y coordinates of the point on the streamline

   DOUBLE PRECISION :: U1s,U2s
   ! interpolated velocity at the point

   INTEGER :: i1s,i2s,ix(2),iy(2)
   ! indices of the UP-LEFT grid point closest to the extrapolation point, nodes of the staggered grid

   DOUBLE PRECISION :: y1,y2,y3,y4,xx,yy,w1,w2,h1,h2
   ! dummies for interpolation

!                          
!                          
!                 2----4   
!       +Y        |    |   
!       |         |    |  
!       |         |    | 
!       |         1----3
!       |  
!       ----- +X

   IF(basicstag == 1) THEN
   !Vx
   y1 = Ui(1,1,i1s,i2s  ,1) ; y3 = Ui(1,1,i1s+1,i2s  ,1)
   y2 = Ui(1,1,i1s,i2s+1,1) ; y4 = Ui(1,1,i1s+1,i2s+1,1)

   CALL interp2D(X1s,X2s,i1s,i2s,y1,y2,y3,y4,U1s)

   !Vy
   y1 = Ui(1,2,i1s,i2s  ,1) ; y3 = Ui(1,2,i1s+1,i2s  ,1)
   y2 = Ui(1,2,i1s,i2s+1,1) ; y4 = Ui(1,2,i1s+1,i2s+1,1)

   CALL interp2D(X1s,X2s,i1s,i2s,y1,y2,y3,y4,U2s)

   ELSE

   !Nodes shifted by half a cell: Vx along Y, Vy along X
   CALL halfnodes(X1s,i1s,X1,dX1,nx1,x1periodic,ix,w1,h1)
   CALL halfnodes(X2s,i2s,X2,dX2,nx2,x2periodic,iy,w2,h2)

   !Vx
   xx = MIN(1d0,MAX(0d0,(X1s-X1(i1s))/dX1(i1s)))

   U1s = (1d0-xx)*((1d0-w2)*Ui(1,1,i1s  ,iy(1),1) + w2*Ui(1,1,i1s  ,iy(2),1)) &
             + xx*((1d0-w2)*Ui(1,1,i1s+1,iy(1),1) + w2*Ui(1,1,i1s+1,iy(2),1))

   !Vy
   yy = MIN(1d0,MAX(0d0,(X2s-X2(i2s))/dX2(i2s)))

   U2s = (1d0-yy)*((1d0-w1)*Ui(1,2,ix(1),i2s  ,1) + w1*Ui(1,2,ix(2),i2s  ,1)) &
             + yy*((1d0-w1)*Ui(1,2,ix(1),i2s+1,1) + w1*Ui(1,2,ix(2),i2s+1,1))

   END IF

   RETURN

   END SUBROUTINE velocitycalc2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine interp, bilinear interpolation of a function                !!!
!!! following the method given in Numerical Recipies, Press et al., p96    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE interp2D(X1s,X2s,i1s,i2s,y1,y2,y3,y4,res)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   DOUBLE PRECISION :: X1s,X2s
   ! x and y coordinates of the point on the streamline

   DOUBLE PRECISION :: res
   ! result of the interpolation at the point

   INTEGER :: i1s,i2s
   ! indices of the UP-LEFT grid point closest to the considered point

   DOUBLE PRECISION :: y1,y2,y3,y4,xx,yy
   ! dummies for interpolation (numerical recipies, p96)

!                          
!                          
!                 2----4   
!       +Y        |    |   
!       |         |    |  
!       |         |    | 
!       |         1----3
!       |  
!       ----- +X

   xx = (X1s-X1(i1s))/(X1(i1s+1)-X1(i1s))
   yy = (X2s-X2(i2s))/(X2(i2s+1)-X2(i2s))

   res = (1d0-xx)*(1d0-yy)*y1 &
              +(1d0-xx)*yy*y2 &
              +xx*(1d0-yy)*y3 &
                    +xx*yy*y4

   RETURN

   END SUBROUTINE interp2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine HALFNODES, nodes of the staggered grid (at the center of    !!!
!!! the cells) on the two sides of a point, weight of the second one and   !!!
!!! distance between them                                                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE halfnodes(xs,i,x,dx,nx,xperiodic,k,w,h)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: i,nx,xperiodic
   ! cell that contains the point, number of basic nodes, periodic boundary

   DOUBLE PRECISION, INTENT(IN) :: xs,x(nx),dx(nx-1)
   ! coordinate of the point and of the basic nodes, size of the cells

   INTEGER, INTENT(OUT) :: k(2)
   DOUBLE PRECISION, INTENT(OUT) :: w,h

   DOUBLE PRECISION :: d

   !Distance from the center of the cell
   d = xs - x(i) - dx(i)/2d0

   k(1) = i ; IF(d < 0d0) k(1) = i-1

   IF(xperiodic > 0 .AND. (k(1) < 1 .OR. k(1) > nx-2)) THEN
      k(1) = nx-1 ; k(2) = 1
   ELSE
      k(1) = MAX(1,MIN(nx-2,k(1))) ; k(2) = k(1)+1
   END IF

   h = (dx(k(1))+dx(k(2)))/2d0

   IF(k(1) == i) THEN
      w = d/h
   ELSE
      w = 1d0 + d/h
   END IF
   w = MIN(1d0,MAX(0d0,w))

   RETURN

   END SUBROUTINE halfnodes

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine GRADIENTCALC2D, velocity gradient tensor at a given point   !!!
!!! It is the derivative of the velocity interpolated by velocitycalc2D    !!!
!!! from the 4 nodes of the cell that contains the point                   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE gradientcalc2D(tid,X1s,X2s,i1,i2)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   DOUBLE PRECISION :: X1s,X2s
   ! x and y coordinates of the point on the streamline

   INTEGER :: i1,i2,j,k,ix(2),iy(2)
   ! indices of the UPPER-LEFT grid point closest to the considered point, nodes of the staggered grid

   DOUBLE PRECISION :: xx,yy,w1,w2,h1,h2,hs1,hs2,u(2,2,2),v(2),g(2,2),q(2,2),r,divc,dtr
   ! weights, velocity at the nodes and at the point, gradient, rotation matrix from polar to cartesian components

   DOUBLE PRECISION, DIMENSION(3,3) :: ee
   ! dummy for reference strain rate calculation

   INTEGER :: tid
   ! number of rotations for the Jacobi
   DOUBLE PRECISION, DIMENSION(3) :: evals
   DOUBLE PRECISION, DIMENSION(3,3) :: evects
   ! eigen values and vectors in jacobi

   l(tid,:,:) = 0d0 ; e(tid,:,:) = 0d0

!                          
!              u(:,1,2)----u(:,2,2)
!       +Y        |            |   
!       |         |            |  
!       |         |            | 
!       |      u(:,1,1)----u(:,2,1)
!       |  
!       ----- +X
!                          

   !Size of the cell, position in the cell (0-1)
   h1 = dX1(i1) ; xx = MIN(1d0,MAX(0d0,(X1s-X1(i1))/h1))
   h2 = dX2(i2) ; yy = MIN(1d0,MAX(0d0,(X2s-X2(i2))/h2))

   IF(basicstag == 1) THEN

   DO k = 1, 2 ; DO j = 1, 2
      u(1,j,k) = Ui(1,1,i1+j-1,i2+k-1,1)
      u(2,j,k) = Ui(1,2,i1+j-1,i2+k-1,1)
   END DO ; END DO

   !dVi/dx, Vi, dVi/dy
   g(:,1) = (1d0-yy)*(u(:,2,1)-u(:,1,1)) + yy*(u(:,2,2)-u(:,1,2))
   v      = (1d0-yy)*u(:,1,1) + yy*u(:,1,2) + xx*g(:,1)
   g(:,2) = (1d0-xx)*(u(:,1,2)-u(:,1,1)) + xx*(u(:,2,2)-u(:,2,1))

   g(:,1) = g(:,1)/h1
   g(:,2) = g(:,2)/h2

   !Divergence at the center of the cell
   divc = (u(1,2,1)-u(1,1,1)+u(1,2,2)-u(1,1,2))/2d0/h1 + (u(2,1,2)-u(2,1,1)+u(2,2,2)-u(2,2,1))/2d0/h2
   IF(cartspher == 2) divc = divc + (u(2,1,1)+u(2,2,1)+u(2,1,2)+u(2,2,2))/2d0/(X2(i2)+X2(i2+1))

   ELSE

   !Nodes shifted by half a cell: Vx along Y, Vy along X
   CALL halfnodes(X1s,i1,X1,dX1,nx1,x1periodic,ix,w1,hs1)
   CALL halfnodes(X2s,i2,X2,dX2,nx2,x2periodic,iy,w2,hs2)

   DO k = 1, 2 ; DO j = 1, 2
      u(1,j,k) = Ui(1,1,i1+j-1,iy(k),1)
      u(2,j,k) = Ui(1,2,ix(j),i2+k-1,1)
   END DO ; END DO

   g(1,1) = ((1d0-w2)*(u(1,2,1)-u(1,1,1)) + w2*(u(1,2,2)-u(1,1,2)))/h1
   g(1,2) = ((1d0-xx)*(u(1,1,2)-u(1,1,1)) + xx*(u(1,2,2)-u(1,2,1)))/hs2
   g(2,1) = ((1d0-yy)*(u(2,2,1)-u(2,1,1)) + yy*(u(2,2,2)-u(2,1,2)))/hs1
   g(2,2) = ((1d0-w1)*(u(2,1,2)-u(2,1,1)) + w1*(u(2,2,2)-u(2,2,1)))/h2

   !Divergence at the center of the cell
   divc = (Ui(1,1,i1+1,i2,1)-Ui(1,1,i1,i2,1))/h1 + (Ui(1,2,i1,i2+1,1)-Ui(1,2,i1,i2,1))/h2

   END IF

   !Polar coordinates: V = R*v(1)*ePhi + v(2)*eR, with v(1) in rad/s and v(2) in m/s
   IF(cartspher == 2) THEN

      r = X2s

      !Components ePhi,eR of (dV/dPhi)/R
      g(1,1) = g(1,1) + v(2)/r
      g(2,1) = g(2,1)/r - v(1)
      !Components ePhi,eR of dV/dR
      g(1,2) = r*g(1,2) + v(1)

      !Now in cartesian coordinates
      q(1,1) =-sin(X1s) ; q(1,2) = cos(X1s)
      q(2,1) = cos(X1s) ; q(2,2) = sin(X1s)

      g = MATMUL(q,MATMUL(g,TRANSPOSE(q)))

   END IF

   !The interpolated velocity does not conserve the volume in each point of the cell: use the divergence at its center
   !(0 with ODFTEX, that requires incompressibility)
   IF(texmod > 0) divc = 0d0
   dtr = (g(1,1)+g(2,2)-divc)/2d0
   g(1,1) = g(1,1) - dtr
   g(2,2) = g(2,2) - dtr

   l(tid,1:2,1:2) = g

!!! strain rate tensor
   e(tid,1,1) = l(tid,1,1) ; e(tid,2,2) = l(tid,2,2)
   e(tid,1,2) = (l(tid,2,1)+l(tid,1,2))/2d0 ; e(tid,2,1) = e(tid,1,2)

!! reference strain rate
   ee = e(tid,:,:)
   CALL DSYEVQ3(ee,evects,evals)
   epsnot(tid) = MAXVAL(ABS(evals))

   RETURN
   
   END SUBROUTINE gradientcalc2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine MIDPOINT2D, middle of the path of an aggregate during a     !!!
!!! cycle. The velocity gradient changes along the path: its value at the  !!!
!!! middle is a much better mean than the value at the start, and it needs !!!
!!! only one more interpolation of the velocity (2nd order Runge-Kutta)    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE midpoint2D(X1s,X2s,dtc,X1m,X2m)

   USE comvar

   IMPLICIT NONE

   DOUBLE PRECISION, INTENT(IN) :: X1s,X2s,dtc
   ! position at the start of the cycle, duration of the cycle (> 0)

   DOUBLE PRECISION, INTENT(OUT) :: X1m,X2m
   ! position at the middle of the cycle

   INTEGER :: i1,i2
   DOUBLE PRECISION :: U1s,U2s

   !Step 1: velocity at the start of the cycle
   CALL upperleft2D(X1s,X2s,i1,i2)
   CALL velocitycalc2D(X1s,X2s,U1s,U2s,i1,i2)

   !Step 2: move the point with this velocity for half of the cycle
   X1m = X1s + 0.5d0*dtc*U1s
   X2m = X2s + 0.5d0*dtc*U2s

   !Step 3: if the point is out of the domain, enter from the other side (periodic boundary) or stay on the boundary
   IF(x1periodic > 0) THEN
      IF(X1m < x1min) X1m = x1max + X1m - x1min
      IF(X1m > x1max) X1m = x1min + X1m - x1max
   ELSE
      X1m = MIN(x1max,MAX(x1min,X1m))
   END IF

   IF(x2periodic > 0) THEN
      IF(X2m < x2min) X2m = x2max + X2m - x2min
      IF(X2m > x2max) X2m = x2min + X2m - x2max
   ELSE
      X2m = MIN(x2max,MAX(x2min,X2m))
   END IF

   END SUBROUTINE midpoint2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine PATHLINE - Calculation of tracers pathlines                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE advection2D(m)

   USE comvar 
   USE omp_lib

   IMPLICIT NONE

   INTEGER :: m,i1,i2
   ! indices of the closest upper-left grid point

   DOUBLE PRECISION :: X1i,X2i,U1i,U2i
   ! intermediate velocity components on the streamline

   DOUBLE PRECISION :: kx1,kx2,kx3,kx4,dx
   DOUBLE PRECISION :: ky1,ky2,ky3,ky4,dy
   ! RGK intermediate for streamlines calculation 

   ! value of the dimensionless strain for which any former
   ! LPO has been erased. From Kaminski and Ribe 2002, 10
   ! is a safe value. Should be tested for a given flow though.


!!! X PERIODIC MUST BE TAKEN INTO ACCOUNT

   X1i = mx1(m) ; X2i = mx2(m) 

   CALL upperleft2D(X1i,X2i,i1,i2)
   CALL velocitycalc2D(X1i,X2i,U1i,U2i,i1,i2)

   kx1 = U1i*dt ; ky1 = U2i*dt 

   X1i = mx1(m) + 0.5d0*kx1
   X2i = mx2(m) + 0.5d0*ky1

!!! Check if marker position out of domain 
   !!! Check for periodicity along x1
   IF(x1periodic > 0) THEN
      IF(X1i < x1min) X1i = x1max + X1i - x1min
      IF(X1i > x1max) X1i = x1min + X1i - x1max
   ELSE
      IF(X1i < x1min) X1i = x1min ; IF (X1i > x1max) X1i = x1max
   END IF
   !!! Check for periodicity along x2
   IF(x2periodic > 0) THEN
      IF(X2i < x2min) X2i = x2max + X2i - x2min
      IF(X2i > x2max) X2i = x2min + X2i - x2max
   ELSE
      IF(X2i < x2min) X2i = x2min ; IF (X2i > x2max) X2i = x2max
   END IF

!!! find the UPPER-LEFT grid point closest to the point of calculation
      
   CALL upperleft2D(X1i,X2i,i1,i2)
   CALL velocitycalc2D(X1i,X2i,U1i,U2i,i1,i2)

   kx2 = U1i*dt ; ky2 = U2i*dt

   X1i = mx1(m) + 0.5d0*kx2
   X2i = mx2(m) + 0.5d0*ky2

!!! Check if marker position out of domain 
   !!! Check for periodicity along x1
   IF(x1periodic > 0) THEN
      IF(X1i < x1min) X1i = x1max + X1i - x1min
      IF(X1i > x1max) X1i = x1min + X1i - x1max
   ELSE
      IF(X1i < x1min) X1i = x1min ; IF (X1i > x1max) X1i = x1max
   END IF
   !!! Check for periodicity along x2
   IF(x2periodic > 0) THEN
      IF(X2i < x2min) X2i = x2max + X2i - x2min
      IF(X2i > x2max) X2i = x2min + X2i - x2max
   ELSE
      IF(X2i < x2min) X2i = x2min ; IF (X2i > x2max) X2i = x2max
   END IF

!!! find the UPPER-LEFT grid point closest to the point of calculation
      
   CALL upperleft2D(X1i,X2i,i1,i2)
   CALL velocitycalc2D(X1i,X2i,U1i,U2i,i1,i2)

   kx3 = U1i*dt ; ky3 = U2i*dt 

   X1i = mx1(m) + kx3
   X2i = mx2(m) + ky3

!!! Check if marker position out of domain 
   !!! Check for periodicity along x1
   IF(x1periodic > 0) THEN
      IF(X1i < x1min) X1i = x1max + X1i - x1min
      IF(X1i > x1max) X1i = x1min + X1i - x1max
   ELSE
      IF(X1i < x1min) X1i = x1min ; IF (X1i > x1max) X1i = x1max
   END IF
   !!! Check for periodicity along x2
   IF(x2periodic > 0) THEN
      IF(X2i < x2min) X2i = x2max + X2i - x2min
      IF(X2i > x2max) X2i = x2min + X2i - x2max
   ELSE
      IF(X2i < x2min) X2i = x2min ; IF (X2i > x2max) X2i = x2max
   END IF

!!! find the UPPER-LEFT grid point closest to the point of calculation
      
   CALL upperleft2D(X1i,X2i,i1,i2)
   CALL velocitycalc2D(X1i,X2i,U1i,U2i,i1,i2)

   kx4 = U1i*dt ; ky4 = U2i*dt

   dx = (kx1/2d0+kx2+kx3+kx4/2d0)/3d0
   dy = (ky1/2d0+ky2+ky3+ky4/2d0)/3d0

   !Orthogonal motion of external aggregates
   IF(rocktype(m) < 10) THEN
      IF(x1periodic .EQ. 0 .AND. (mx1(m)+dx < x1min .OR. mx1(m)+dx > x1max)) dy = 0
      IF(x2periodic .EQ. 0 .AND. (mx2(m)+dy < x2min .OR. mx2(m)+dy > x2max)) dx = 0
   END IF
   IF(rocktype(m) > 10) THEN
      IF(mx1(m) < x1min .OR. mx1(m) > x1max) dy = 0
      IF(mx2(m) < x2min .OR. mx2(m) > x2max) dx = 0
   END IF

   mx1(m) = mx1(m) + dx
   mx2(m) = mx2(m) + dy

   !Change rocktype to compute (< 10 ) or not ( > 10) the LPO and FSE for aggregates that, respectively, enter or leave the domain
   IF(rocktype(m) < 10) THEN

      !!! Check for periodicity along x1
      IF(x1periodic > 0) THEN
         IF(mx1(m) < x1min) mx1(m) = x1max + mx1(m) - x1min
         IF(mx1(m) > x1max) mx1(m) = x1min + mx1(m) - x1max
      ELSE
         IF(mx1(m) < x1min .OR. mx1(m) > x1max) rocktype(m) = rocktype(m) + 10
      END IF

      !!! Check for periodicity along x2
      IF(x2periodic > 0) THEN
         IF(mx2(m) < x2min) mx2(m) = x2max + mx2(m) - x2min
         IF(mx2(m) > x2max) mx2(m) = x2min + mx2(m) - x2max
      ELSE
         IF(mx2(m) < x2min .OR. mx2(m) > x2max) rocktype(m) = rocktype(m) + 10
      END IF

   ELSE IF(rocktype(m) > 10 .AND. rocktype(m) < 100 .AND. mx1(m) > x1min .AND.            &
   &       mx1(m) < x1max .AND. mx2(m) > x2min .AND. mx2(m) < x2max) THEN 

      rocktype(m) = rocktype(m) - 10 

   END IF

   RETURN

   END SUBROUTINE advection2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE disldiff2D(m,X1s,X2s,i1,i2,fractdisl)

   USE comvar
   USE omp_lib

   IMPLICIT NONE
  
   DOUBLE PRECISION X1s,X2s,fractdisl,y1,y2,y3,y4
   ! X1s,X2s: point where the fraction is computed, in the cell i1,i2
   INTEGER m,i1,i2

   !!! Fraction of dislocation creep
   y1 = Fd(1,i1  ,i2,1) ;     y2 = Fd(1,i1  ,i2+1,1)
   y3 = Fd(1,i1+1,i2,1) ;     y4 = Fd(1,i1+1,i2+1,1)

   CALL interp2D(X1s,X2s,i1,i2,y1,y2,y3,y4,fractdisl)
 
   !Scaling factor for deformation accommodated by anisotropic phase
   fractdisl = fractdisl * fractdislrock(rocktype(m))

   END SUBROUTINE disldiff2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rhopt(m,mtk,mpgpa)

   USE comvar
   USE fegrid
   USE omp_lib

   IMPLICIT NONE
  
   DOUBLE PRECISION mtk,mpa,mpgpa,mpb,ee,n,R0,R1,R2,R3,y1,y2,y3,y4,y5,y6,y7,y8 
   INTEGER m,n1,n2,i1,i2,i3,yy,db

!                          
!                          
!                 2----4   
!       +Y        |    |   
!       |         |    |  
!       |         |    | 
!       |         1----3
!       |  
!       ----- +X
 
   ! 2D model
   IF(dimensions == 2) THEN

   CALL upperleft2D(mx1(m),mx2(m),i1,i2)
  
   !!! Temperature
   y1 = Tk(1,i1,i2,1) ;       y2 = Tk(1,i1,i2+1,1)
   y3 = Tk(1,i1+1,i2,1) ;     y4 = Tk(1,i1+1,i2+1,1)

   CALL interp2D(mx1(m),mx2(m),i1,i2,y1,y2,y3,y4,mtk)

   !!! Pressure    
   y1 = Pa(1,i1,i2,1) ;       y2 = Pa(1,i1,i2+1,1)
   y3 = Pa(1,i1+1,i2,1) ;     y4 = Pa(1,i1+1,i2+1,1)

   CALL interp2D(mx1(m),mx2(m),i1,i2,y1,y2,y3,y4,mpa)

   ! 3D model, finite element grid
   ELSE IF(feactive) THEN

   CALL fe_scalar(fetk,mx1(m),mx2(m),mx3(m),mYY(m),mtk)
   CALL fe_scalar(fepa,mx1(m),mx2(m),mx3(m),mYY(m),mpa)

   ! 3D model
   ELSE

   yy = mYY(m)

   CALL upperleft(mx1(m),mx2(m),mx3(m),i1,i2,i3)

   !!! Temperature
   y1 = Tk(yy,i1,i2,i3) ;       y2 = Tk(yy,i1+1,i2,i3)
   y3 = Tk(yy,i1+1,i2,i3+1) ;   y4 = Tk(yy,i1,i2,i3+1)
   y5 = Tk(yy,i1,i2+1,i3) ;     y6 = Tk(yy,i1+1,i2+1,i3)
   y7 = Tk(yy,i1+1,i2+1,i3+1) ; y8 = Tk(yy,i1,i2+1,i3+1)

   CALL interp(mx1(m),mx2(m),mx3(m),i1,i2,i3,y1,y2,y3,y4,y5,y6,y7,y8,mtk)

   !!! Pressure    
   y1 = Pa(yy,i1,i2,i3) ;       y2 = Pa(yy,i1+1,i2,i3)
   y3 = Pa(yy,i1+1,i2,i3+1) ;   y4 = Pa(yy,i1,i2,i3+1)
   y5 = Pa(yy,i1,i2+1,i3) ;     y6 = Pa(yy,i1+1,i2+1,i3)
   y7 = Pa(yy,i1+1,i2+1,i3+1) ; y8 = Pa(yy,i1,i2+1,i3+1)

   CALL interp(mx1(m),mx2(m),mx3(m),i1,i2,i3,y1,y2,y3,y4,y5,y6,y7,y8,mpa)

   END IF

   IF(mtk<300.0d0) mtk=300.0d0
   IF(mpa<1.0d5) mpa=1.0d5

   ! Transform pressure in GPa
   mpgpa = mpa / 1.0d9

   !!! Density

   ! Transform pressure from Pascal to bar
   mpb = mpa / 1.0d5

   ! ABCD-4Cell Number 
   ee = (mtk-tkmin)/tkstp
   IF(ee < 0) ee=0
   IF(ee > REAL(tknum)) ee=REAL(tknum)
   n=(mpb-pbmin)/pbstp 
   IF(n < 0) n=0
   IF(n > REAL(pbnum)) n=REAL(pbnum)
   n1=FLOOR(ee) + 1
   IF(n1 < 1) n1=1
   IF(n1 > tknum-1) n1=tknum-1
   n2=FLOOR(n)+1
   IF(n2 < 1) n2=1
   IF(n2 > pbnum-1) n2=pbnum-1
   ! Calc normalized distances 
   ee=(ee-REAL(n1-1))
   n=(n-REAL(n2-1))

   ! Choose database
   db = mdb(m)

   ! Ro values
   ! 0 2
   ! 1 3 
   R0=td_rho(db,n1  ,n2  )
   R1=td_rho(db,n1  ,n2+1)
   R2=td_rho(db,n1+1,n2  )
   R3=td_rho(db,n1+1,n2+1)
   
   rho(m)=((R0*(1.0-n)+R1*n)*(1.0-ee)+(R2*(1.0-n)+R3*n)*ee)

   END SUBROUTINE rhopt           

