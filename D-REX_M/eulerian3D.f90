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
!!! subroutine UPPERLEFT, calculation of upper left node                   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE upperleft(x10,x20,x30,i1,i2,i3)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   DOUBLE PRECISION :: x10,x20,x30

   INTEGER :: i1,i2,i3 

   !First guess for regular grids, then the same search as for irregular grids
   i1 = MAX(1,MIN(nx1-1,INT(MAX(-1d0,MIN(DBLE(nx1),(x10-x1min)/x1stp)))+1))
   i2 = MAX(1,MIN(nx2-1,INT(MAX(-1d0,MIN(DBLE(nx2),(x20-x2min)/x2stp)))+1))
   i3 = MAX(1,MIN(nx3-1,INT(MAX(-1d0,MIN(DBLE(nx3),(x30-x3min)/x3stp)))+1))

   DO WHILE (i1 > 1 .AND. X1(MAX(i1,1)) >= x10) ; i1 = i1-1 ; ENDDO
   DO WHILE (X1(i1+1) .LT. x10 .AND. i1 .LT. nx1-1) ; i1 = i1+1 ; ENDDO

   DO WHILE (i2 > 1 .AND. X2(MAX(i2,1)) >= x20) ; i2 = i2-1 ; ENDDO
   DO WHILE (X2(i2+1) .LT. x20 .AND. i2 .LT. nx2-1) ; i2 = i2+1 ; ENDDO
      
   DO WHILE (i3 > 1 .AND. X3(MAX(i3,1)) >= x30) ; i3 = i3-1 ; ENDDO
   DO WHILE (X3(i3+1) .LT. x30 .AND. i3 .LT. nx3-1) ; i3 = i3+1 ; ENDDO
                 
   RETURN

   END SUBROUTINE upperleft

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine VELOCITYCALC, calculation of velocity at a given point      !!!
!!! by interpolation method given in Numerical Recipies, Press et al., p96 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE velocitycalc(X1s,X2s,X3s,U1s,U2s,U3s,i1s,i2s,i3s,yy)

   USE comvar
   USE fegrid
   USE omp_lib

   IMPLICIT NONE

   DOUBLE PRECISION :: X1s,X2s,X3s
   ! x and y coordinates of the point on the streamline

   DOUBLE PRECISION :: U1s,U2s,U3s
   ! interpolated velocity at the point

   DOUBLE PRECISION :: u(3,2,2,2),v(3),g(3,3),w(3,2),h(3)
   ! staggered grid: velocity at the nodes and at the point, derivatives and distances (not used here), weights

   INTEGER :: i1s,i2s,i3s,i,j,k,ix(2),iy(2),iz(2),jx(2),jy(2),jz(2),yy
   ! indices of the UP-LEFT grid point closest to the extrapolation point

   DOUBLE PRECISION :: y1,y2,y3,y4,y5,y6,y7,y8
   ! dummies for interpolation

!	             8----7
!	            /    /|
!	           /    / |
!	          5----6  |
!       +Y	  |  4-|--3
!	|  +Z     | /  | /
!	|  /      |/   |/
!	| /       1----2
!	|/ 
!	----- +X

   !Finite element grid
   IF(feactive) THEN
      CALL fe_velocity(X1s,X2s,X3s,yy,U1s,U2s,U3s)
      RETURN
   END IF

   IF(basicstag == 1) THEN

   !Vx
   y1 = Ui(yy,1,i1s,i2s,i3s) ; y2 = Ui(yy,1,i1s+1,i2s,i3s)
   y3 = Ui(yy,1,i1s+1,i2s,i3s+1) ; y4 = Ui(yy,1,i1s,i2s,i3s+1)
   y5 = Ui(yy,1,i1s,i2s+1,i3s) ; y6 = Ui(yy,1,i1s+1,i2s+1,i3s)
   y7 = Ui(yy,1,i1s+1,i2s+1,i3s+1) ; y8 = Ui(yy,1,i1s,i2s+1,i3s+1)

   CALL interp(X1s,X2s,X3s,i1s,i2s,i3s,y1,y2,y3,y4,y5,y6,y7,y8,U1s)

   !Vy
   y1 = Ui(yy,2,i1s,i2s,i3s) ; y2 = Ui(yy,2,i1s+1,i2s,i3s)
   y3 = Ui(yy,2,i1s+1,i2s,i3s+1) ; y4 = Ui(yy,2,i1s,i2s,i3s+1)
   y5 = Ui(yy,2,i1s,i2s+1,i3s) ; y6 = Ui(yy,2,i1s+1,i2s+1,i3s)
   y7 = Ui(yy,2,i1s+1,i2s+1,i3s+1) ; y8 = Ui(yy,2,i1s,i2s+1,i3s+1)

   CALL interp(X1s,X2s,X3s,i1s,i2s,i3s,y1,y2,y3,y4,y5,y6,y7,y8,U2s)

   !Vz
   y1 = Ui(yy,3,i1s,i2s,i3s) ; y2 = Ui(yy,3,i1s+1,i2s,i3s)
   y3 = Ui(yy,3,i1s+1,i2s,i3s+1) ; y4 = Ui(yy,3,i1s,i2s,i3s+1)
   y5 = Ui(yy,3,i1s,i2s+1,i3s) ; y6 = Ui(yy,3,i1s+1,i2s+1,i3s)
   y7 = Ui(yy,3,i1s+1,i2s+1,i3s+1) ; y8 = Ui(yy,3,i1s,i2s+1,i3s+1)

   CALL interp(X1s,X2s,X3s,i1s,i2s,i3s,y1,y2,y3,y4,y5,y6,y7,y8,U3s)

   ELSE

   !Nodes shifted by half a cell: Vx along Y,Z ; Vy along X,Z ; Vz along X,Y
   CALL halfnodes(X1s,i1s,X1,dX1,nx1,x1periodic,ix,w(1,1),h(1))
   CALL halfnodes(X2s,i2s,X2,dX2,nx2,x2periodic,iy,w(2,1),h(2))
   CALL halfnodes(X3s,i3s,X3,dX3,nx3,x3periodic,iz,w(3,1),h(3))

   !Basic nodes
   jx = (/ i1s,i1s+1 /) ; w(1,2) = MIN(1d0,MAX(0d0,(X1s-X1(i1s))/dX1(i1s)))
   jy = (/ i2s,i2s+1 /) ; w(2,2) = MIN(1d0,MAX(0d0,(X2s-X2(i2s))/dX2(i2s)))
   jz = (/ i3s,i3s+1 /) ; w(3,2) = MIN(1d0,MAX(0d0,(X3s-X3(i3s))/dX3(i3s)))

   DO k = 1, 2 ; DO j = 1, 2 ; DO i = 1, 2
      u(1,i,j,k) = Ui(yy,1,jx(i),iy(j),iz(k))
      u(2,i,j,k) = Ui(yy,2,ix(i),jy(j),iz(k))
      u(3,i,j,k) = Ui(yy,3,ix(i),iy(j),jz(k))
   END DO ; END DO ; END DO

   CALL trilinear(1,u(1,:,:,:),w(1,2),w(2,1),w(3,1),v(1),g(1,:))
   CALL trilinear(1,u(2,:,:,:),w(1,1),w(2,2),w(3,1),v(2),g(2,:))
   CALL trilinear(1,u(3,:,:,:),w(1,1),w(2,1),w(3,2),v(3),g(3,:))

   U1s = v(1) ; U2s = v(2) ; U3s = v(3)

   END IF

   RETURN

   END SUBROUTINE velocitycalc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine interp, bilinear interpolation of a function                !!!
!!! following the method given in Numerical Recipies, Press et al., p96    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE interp(X1s,X2s,X3s,i1s,i2s,i3s,y1,y2,y3,y4,y5,y6,y7,y8,res)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   DOUBLE PRECISION :: X1s,X2s,X3s
   ! x and y coordinates of the point on the streamline

   DOUBLE PRECISION :: res
   ! result of the interpolation at the point

   INTEGER :: i1s,i2s,i3s
   ! indices of the UP-LEFT grid point closest to the considered point

   DOUBLE PRECISION :: y1,y2,y3,y4,y5,y6,y7,y8,xx,yy,zz
   ! dummies for interpolation (numerical recipies, p96)

!	             8----7
!	            /    /|
!	           /    / |
!	          5----6  |
!       +Y	  |  4-|--3
!	|  +Z     | /  | /
!	|  /      |/   |/
!	| /       1----2
!	|/ 
!	----- +X

   xx = (X1s-X1(i1s))/(X1(i1s+1)-X1(i1s))
   yy = (X2s-X2(i2s))/(X2(i2s+1)-X2(i2s))
   zz = (X3s-X3(i3s))/(X3(i3s+1)-X3(i3s))

   if(xx < 0) xx = 0; if(xx > 1.0d0) xx = 1.0d0
   if(yy < 0) yy = 0; if(yy > 1.0d0) yy = 1.0d0
   if(zz < 0) zz = 0; if(zz > 1.0d0) zz = 1.0d0

   res = (1d0-xx)*(1d0-yy)*(1d0-zz)*y1 &
              +xx*(1d0-yy)*(1d0-zz)*y2 &
                    +xx*(1d0-yy)*zz*y3 &
              +(1d0-xx)*(1d0-yy)*zz*y4 &
              +(1d0-xx)*yy*(1d0-zz)*y5 &
                    +xx*yy*(1d0-zz)*y6 &
                          +xx*yy*zz*y7 &
                    +(1d0-xx)*yy*zz*y8

   RETURN

   END SUBROUTINE interp

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine TRILINEAR, trilinear interpolation of nv functions and of   !!!
!!! their derivatives (per cell) from the values at the 8 nodes of a cell  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PURE SUBROUTINE trilinear(nv,u,xx,yy,zz,v,g)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: nv

   DOUBLE PRECISION, INTENT(IN) :: u(nv,2,2,2),xx,yy,zz
   ! values at the nodes along X, Y, Z ; position in the cell (0-1)

   DOUBLE PRECISION, INTENT(OUT) :: v(nv),g(nv,3)

   DOUBLE PRECISION :: dx(nv,2,2),ux(nv,2,2),dy(nv,2),uxy(nv,2)

   !Along X
   dx  = u(:,2,:,:) - u(:,1,:,:)
   ux  = u(:,1,:,:) + xx*dx

   !Along Y
   dy  = ux(:,2,:) - ux(:,1,:)
   uxy = ux(:,1,:) + yy*dy

   !Along Z
   g(:,1) = (1d0-zz)*((1d0-yy)*dx(:,1,1)+yy*dx(:,2,1)) + zz*((1d0-yy)*dx(:,1,2)+yy*dx(:,2,2))
   g(:,2) = (1d0-zz)*dy(:,1) + zz*dy(:,2)
   g(:,3) = uxy(:,2) - uxy(:,1)

   v = uxy(:,1) + zz*g(:,3)

   RETURN

   END SUBROUTINE trilinear

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine GRADIENTCALC, velocity gradient tensor at a given point     !!!
!!! It is the derivative of the velocity interpolated by velocitycalc from !!!
!!! the 8 nodes of the cell that contains the point                        !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE gradientcalc(tid,X1s,X2s,X3s,i1,i2,i3,yy)

   USE comvar
   USE fegrid
   USE omp_lib

   IMPLICIT NONE

   DOUBLE PRECISION :: X1s,X2s,X3s
   ! x and y coordinates of the point on the streamline

   INTEGER :: i1,i2,i3,i,j,k,ix(2),iy(2),iz(2),yy
   ! indices of the UPPER-LEFT grid point closest to the considered point, nodes of the staggered grid

   DOUBLE PRECISION :: xx,yyy,zz,w1,w2,w3,h(3),hs(3),u(3,2,2,2),v(3),g(3,3),gs(3,3),q(3,3)
   ! weights, velocity at the nodes and at the point, gradient, rotation matrix from spherical to cartesian components

   DOUBLE PRECISION :: r,sinl,cosl,sinc,cosc,divc,dtr

   DOUBLE PRECISION, DIMENSION(3,3) :: ee
   ! dummy for reference strain rate calculation

   INTEGER :: tid
   ! number of rotations for the Jacobi
   DOUBLE PRECISION, DIMENSION(3) :: evals
   DOUBLE PRECISION, DIMENSION(3,3) :: evects
   ! eigen values and vectors in jacobi

   l(tid,:,:) = 0d0 ; e(tid,:,:) = 0d0

   !Finite element grid
   IF(feactive) THEN

   CALL fe_gradient(X1s,X2s,X3s,yy,g,divc)

   ELSE

   !Size of the cell, position in the cell (0-1)
   h = (/ dX1(i1),dX2(i2),dX3(i3) /)
   xx  = MIN(1d0,MAX(0d0,(X1s-X1(i1))/h(1)))
   yyy = MIN(1d0,MAX(0d0,(X2s-X2(i2))/h(2)))
   zz  = MIN(1d0,MAX(0d0,(X3s-X3(i3))/h(3)))

   IF(basicstag == 1) THEN

   DO k = 1, 2 ; DO j = 1, 2 ; DO i = 1, 2
      u(1,i,j,k) = Ui(yy,1,i1+i-1,i2+j-1,i3+k-1)
      u(2,i,j,k) = Ui(yy,2,i1+i-1,i2+j-1,i3+k-1)
      u(3,i,j,k) = Ui(yy,3,i1+i-1,i2+j-1,i3+k-1)
   END DO ; END DO ; END DO

   CALL trilinear(3,u,xx,yyy,zz,v,g)

   DO i = 1, 3 ; g(:,i) = g(:,i)/h(i) ; END DO

   !Divergence at the center of the cell
   divc = (SUM(u(1,2,:,:))-SUM(u(1,1,:,:)))/4d0/h(1) + (SUM(u(2,:,2,:))-SUM(u(2,:,1,:)))/4d0/h(2)                       &
   &    + (SUM(u(3,:,:,2))-SUM(u(3,:,:,1)))/4d0/h(3)
   IF(cartspher == 2) divc = divc + SUM(u(2,:,:,:))/2d0/(X2(i2)+X2(i2+1)) + SUM(u(3,:,:,:))/8d0/TAN((X3(i3)+X3(i3+1))/2d0)

   ELSE

   !Nodes shifted by half a cell: Vx along Y,Z ; Vy along X,Z ; Vz along X,Y
   CALL halfnodes(X1s,i1,X1,dX1,nx1,x1periodic,ix,w1,hs(1))
   CALL halfnodes(X2s,i2,X2,dX2,nx2,x2periodic,iy,w2,hs(2))
   CALL halfnodes(X3s,i3,X3,dX3,nx3,x3periodic,iz,w3,hs(3))

   DO k = 1, 2 ; DO j = 1, 2 ; DO i = 1, 2
      u(1,i,j,k) = Ui(yy,1,i1+i-1,iy(j),iz(k))
      u(2,i,j,k) = Ui(yy,2,ix(i),i2+j-1,iz(k))
      u(3,i,j,k) = Ui(yy,3,ix(i),iy(j),i3+k-1)
   END DO ; END DO ; END DO

   CALL trilinear(1,u(1,:,:,:),xx,w2,w3,v(1),g(1,:))
   CALL trilinear(1,u(2,:,:,:),w1,yyy,w3,v(2),g(2,:))
   CALL trilinear(1,u(3,:,:,:),w1,w2,zz,v(3),g(3,:))

   !Distance between the nodes: cell size along the direction of the component, distance between the centers along the others
   DO i = 1, 3 ; DO j = 1, 3
      IF(i == j) THEN ; g(i,j) = g(i,j)/h(j) ; ELSE ; g(i,j) = g(i,j)/hs(j) ; END IF
   END DO ; END DO

   !Divergence at the center of the cell
   divc = (Ui(yy,1,i1+1,i2,i3)-Ui(yy,1,i1,i2,i3))/h(1) + (Ui(yy,2,i1,i2+1,i3)-Ui(yy,2,i1,i2,i3))/h(2)                   &
   &    + (Ui(yy,3,i1,i2,i3+1)-Ui(yy,3,i1,i2,i3))/h(3)

   END IF

   !Spherical coordinates: V = R*sin(Theta)*v(1)*ePhi + v(2)*eR + R*v(3)*eTheta, with v(1),v(3) in rad/s and v(2) in m/s
   IF(cartspher == 2) THEN

      r = X2s
      sinl = sin(X1s) ; cosl = cos(X1s)
      sinc = sin(X3s) ; cosc = cos(X3s)

      !Components ePhi,eR,eTheta of (dV/dPhi)/(R*sin(Theta))
      gs(1,1) = g(1,1) + v(2)/r + v(3)*cosc/sinc
      gs(2,1) = g(2,1)/(r*sinc) - v(1)*sinc
      gs(3,1) = g(3,1)/sinc - v(1)*cosc
      !Components ePhi,eR,eTheta of dV/dR
      gs(1,2) = sinc*(r*g(1,2) + v(1))
      gs(2,2) = g(2,2)
      gs(3,2) = r*g(3,2) + v(3)
      !Components ePhi,eR,eTheta of (dV/dTheta)/R
      gs(1,3) = sinc*g(1,3) + v(1)*cosc
      gs(2,3) = g(2,3)/r - v(3)
      gs(3,3) = g(3,3) + v(2)/r

      !Now in cartesian coordinates: the columns of q are ePhi,eR,eTheta
      q(1,1) =-sinl ; q(1,2) = sinc*cosl ; q(1,3) = cosc*cosl
      q(2,1) = cosl ; q(2,2) = sinc*sinl ; q(2,3) = cosc*sinl
      q(3,1) = 0d0  ; q(3,2) = cosc      ; q(3,3) =-sinc

      !Yang grid: cartesian axes of the Yin grid, x_n = -x_e, y_n = z_e, z_n = y_e
      IF(yy == 2) THEN
         q(1,:) = -q(1,:)
         evals = q(2,:) ; q(2,:) = q(3,:) ; q(3,:) = evals
      END IF

      g = MATMUL(q,MATMUL(gs,TRANSPOSE(q)))

   END IF

   END IF

   !The interpolated velocity does not conserve the volume in each point of the cell: use the divergence at its center
   !(0 with ODFTEX, that requires incompressibility)
   IF(texmod > 0) divc = 0d0
   dtr = (g(1,1)+g(2,2)+g(3,3)-divc)/3d0
   g(1,1) = g(1,1) - dtr
   g(2,2) = g(2,2) - dtr
   g(3,3) = g(3,3) - dtr

   l(tid,:,:) = g

!!! strain rate tensor
   e(tid,1,1) = l(tid,1,1) ; e(tid,3,3) = l(tid,3,3) ; e(tid,2,2) = l(tid,2,2)
   e(tid,3,1) = (l(tid,1,3)+l(tid,3,1))/2d0 ; e(tid,1,3) = e(tid,3,1)
   e(tid,1,2) = (l(tid,2,1)+l(tid,1,2))/2d0 ; e(tid,2,1) = e(tid,1,2)
   e(tid,2,3) = (l(tid,3,2)+l(tid,2,3))/2d0 ; e(tid,3,2) = e(tid,2,3)

!! reference strain rate
   ee = e(tid,:,:)
   if(isnan(ee(1,1))) print *,'Velocity gradient is NaN',i1,i2,i3,tid,X1s,X2s,X3s,l(tid,:,:)

   CALL DSYEVQ3(ee,evects,evals)
   epsnot(tid) = MAXVAL(ABS(evals))

   RETURN
   
   END SUBROUTINE gradientcalc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine MIDPOINT, middle of the path of an aggregate during a       !!!
!!! cycle. The velocity gradient changes along the path: its value at the  !!!
!!! middle is a much better mean than the value at the start, and it needs !!!
!!! only one more interpolation of the velocity (2nd order Runge-Kutta)    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE midpoint(X1s,X2s,X3s,yy,dtc,X1m,X2m,X3m)

   USE comvar

   IMPLICIT NONE

   DOUBLE PRECISION, INTENT(IN) :: X1s,X2s,X3s,dtc
   ! position at the start of the cycle, duration of the cycle (> 0)

   DOUBLE PRECISION, INTENT(OUT) :: X1m,X2m,X3m
   ! position at the middle of the cycle

   INTEGER, INTENT(IN) :: yy
   ! grid of the aggregate (1 = Yin, 2 = Yang)

   INTEGER :: i1,i2,i3
   DOUBLE PRECISION :: U1s,U2s,U3s

   !Step 1: velocity at the start of the cycle
   CALL upperleft(X1s,X2s,X3s,i1,i2,i3)
   CALL velocitycalc(X1s,X2s,X3s,U1s,U2s,U3s,i1,i2,i3,yy)

   !Step 2: move the point with this velocity for half of the cycle
   X1m = X1s + 0.5d0*dtc*U1s
   X2m = X2s + 0.5d0*dtc*U2s
   X3m = X3s + 0.5d0*dtc*U3s

   !Step 3: if the point is out of the domain, enter from the other side (periodic boundary) or stay on the boundary
   IF(x2periodic > 0) THEN
      IF(X2m < x2min) X2m = x2max + X2m - x2min
      IF(X2m > x2max) X2m = x2min + X2m - x2max
   ELSE
      X2m = MIN(x2max,MAX(x2min,X2m))
   END IF

   !The Yin and Yang grids overlap, and an aggregate changes grid before it reaches the last cell: during half of a cycle it
   !is always inside its grid
   IF(yinyang == 2) RETURN

   IF(x1periodic > 0) THEN
      IF(X1m < x1min) X1m = x1max + X1m - x1min
      IF(X1m > x1max) X1m = x1min + X1m - x1max
   ELSE
      X1m = MIN(x1max,MAX(x1min,X1m))
   END IF

   IF(x3periodic > 0) THEN
      IF(X3m < x3min) X3m = x3max + X3m - x3min
      IF(X3m > x3max) X3m = x3min + X3m - x3max
   ELSE
      X3m = MIN(x3max,MAX(x3min,X3m))
   END IF

   END SUBROUTINE midpoint

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine PATHLINE - Calculation of tracers pathlines                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE advection(m)

   USE comvar 
   USE omp_lib

   IMPLICIT NONE

   INTEGER :: m,i1,i2,i3,yy
   ! indices of the closest upper-left grid point

   DOUBLE PRECISION :: X1i,X2i,X3i,U1i,U2i,U3i,lr,cr
   ! intermediate velocity components on the streamline

   DOUBLE PRECISION :: kx1,kx2,kx3,kx4,dx
   DOUBLE PRECISION :: ky1,ky2,ky3,ky4,dy
   DOUBLE PRECISION :: kz1,kz2,kz3,kz4,dz
   ! RGK intermediate for streamlines calculation 
   X1i = mx1(m) ; X2i = mx2(m) ; X3i = mx3(m)

   yy = mYY(m)
   CALL upperleft(X1i,X2i,X3i,i1,i2,i3)
   CALL velocitycalc(X1i,X2i,X3i,U1i,U2i,U3i,i1,i2,i3,yy)

   kx1 = U1i*dt ; ky1 = U2i*dt ; kz1 = U3i*dt

   X1i = mx1(m) + 0.5d0*kx1
   X2i = mx2(m) + 0.5d0*ky1
   X3i = mx3(m) + 0.5d0*kz1

!!! Check if marker position out of domain 
   IF(yinyang == 1) THEN
      
   !!! Check for periodicity along x1
   IF(x1periodic > 0) THEN
      IF(X1i < x1min) X1i = x1max + X1i - x1min
      IF(X1i > x1max) X1i = x1min + X1i - x1max
   ELSE
      !IF(X1i < x1min) X1i = x1min ; IF (X1i > x1max) X1i = x1max
   END IF
   !!! Check for periodicity along x2
   IF(x2periodic > 0) THEN
      IF(X2i < x2min) X2i = x2max + X2i - x2min
      IF(X2i > x2max) X2i = x2min + X2i - x2max
   ELSE
      !IF(X2i < x2min) X2i = x2min ; IF (X2i > x2max) X2i = x2max
   END IF
   !!! Check for periodicity along x3
   IF(x3periodic > 0) THEN
      IF(X3i < x3min) X3i = x3max + X3i - x3min
      IF(X3i > x3max) X3i = x3min + X3i - x3max
   ELSE
      !IF(X3i < x3min) X3i = x3min ; IF (X3i > x3max) X3i = x3max
   END IF

   END IF

!!! find the UPPER-LEFT grid point closest to the point of calculation
      
   CALL upperleft(X1i,X2i,X3i,i1,i2,i3)
   CALL velocitycalc(X1i,X2i,X3i,U1i,U2i,U3i,i1,i2,i3,yy)

   kx2 = U1i*dt ; ky2 = U2i*dt ; kz2 = U3i*dt

   X1i = mx1(m) + 0.5d0*kx2
   X2i = mx2(m) + 0.5d0*ky2
   X3i = mx3(m) + 0.5d0*kz2

!!! Check if marker position out of domain 
   IF(yinyang == 1) THEN
      
   !!! Check for periodicity along x1
   IF(x1periodic > 0) THEN
      IF(X1i < x1min) X1i = x1max + X1i - x1min
      IF(X1i > x1max) X1i = x1min + X1i - x1max
   ELSE
      !IF(X1i < x1min) X1i = x1min ; IF (X1i > x1max) X1i = x1max
   END IF
   !!! Check for periodicity along x2
   IF(x2periodic > 0) THEN
      IF(X2i < x2min) X2i = x2max + X2i - x2min
      IF(X2i > x2max) X2i = x2min + X2i - x2max
   ELSE
      !IF(X2i < x2min) X2i = x2min ; IF (X2i > x2max) X2i = x2max
   END IF
   !!! Check for periodicity along x3
   IF(x3periodic > 0) THEN
      IF(X3i < x3min) X3i = x3max + X3i - x3min
      IF(X3i > x3max) X3i = x3min + X3i - x3max
   ELSE
      !IF(X3i < x3min) X3i = x3min ; IF (X3i > x3max) X3i = x3max
   END IF

   END IF

!!! find the UPPER-LEFT grid point closest to the point of calculation
      
   CALL upperleft(X1i,X2i,X3i,i1,i2,i3)
   CALL velocitycalc(X1i,X2i,X3i,U1i,U2i,U3i,i1,i2,i3,yy)

   kx3 = U1i*dt ; ky3 = U2i*dt ; kz3 = U3i*dt

   X1i = mx1(m) + kx3
   X2i = mx2(m) + ky3
   X3i = mx3(m) + kz3

!!! Check if marker position out of domain 
   IF(yinyang == 1) THEN
      
   !!! Check for periodicity along x1
   IF(x1periodic > 0) THEN
      IF(X1i < x1min) X1i = x1max + X1i - x1min
      IF(X1i > x1max) X1i = x1min + X1i - x1max
   ELSE
      !IF(X1i < x1min) X1i = x1min ; IF (X1i > x1max) X1i = x1max
   END IF
   !!! Check for periodicity along x2
   IF(x2periodic > 0) THEN
      IF(X2i < x2min) X2i = x2max + X2i - x2min
      IF(X2i > x2max) X2i = x2min + X2i - x2max
   ELSE
      !IF(X2i < x2min) X2i = x2min ; IF (X2i > x2max) X2i = x2max
   END IF
   !!! Check for periodicity along x3
   IF(x3periodic > 0) THEN
      IF(X3i < x3min) X3i = x3max + X3i - x3min
      IF(X3i > x3max) X3i = x3min + X3i - x3max
   ELSE
      !IF(X3i < x3min) X3i = x3min ; IF (X3i > x3max) X3i = x3max
   END IF

   END IF

!!! find the UPPER-LEFT grid point closest to the point of calculation
      
   CALL upperleft(X1i,X2i,X3i,i1,i2,i3)
   CALL velocitycalc(X1i,X2i,X3i,U1i,U2i,U3i,i1,i2,i3,yy)

   kx4 = U1i*dt ; ky4 = U2i*dt ; kz4 = U3i*dt

   dx = (kx1/2d0+kx2+kx3+kx4/2d0)/3d0
   dy = (ky1/2d0+ky2+ky3+ky4/2d0)/3d0
   dz = (kz1/2d0+kz2+kz3+kz4/2d0)/3d0

   !Orthogonal motion of external aggregates (but not for YY grid)
   IF(yinyang == 1) THEN

      IF(rocktype(m) < 10) THEN
         IF(x1periodic .EQ. 0 .AND. (mx1(m)+dx < x1min .OR. mx1(m)+dx > x1max)) THEN
            dy = 0
            dz = 0
         ELSE IF(x2periodic .EQ. 0 .AND. (mx2(m)+dy < x2min .OR. mx2(m)+dy > x2max)) THEN
            dx = 0
            dz = 0
         ELSE IF(x3periodic .EQ. 0 .AND. (mx3(m)+dz < x3min .OR. mx3(m)+dz > x3max)) THEN
            dx = 0
            dy = 0
         END IF
      END IF
      IF(rocktype(m) > 10) THEN
         IF(mx1(m) < x1min .OR. mx1(m) > x1max) THEN
            dy = 0
            dz = 0
         ELSE IF(mx2(m) < x2min .OR. mx2(m) > x2max) THEN
            dx = 0
            dz = 0
         ELSE IF(mx3(m) < x3min .OR. mx3(m) > x3max) THEN
            dx = 0
            dy = 0
         END IF
      END IF

   END IF

   mx1(m) = mx1(m) + dx
   mx2(m) = mx2(m) + dy
   mx3(m) = mx3(m) + dz
    
   !if(isnan(mx3(m))) print *,'ADVECTION ',m,mx1(m),mx2(m),mx3(m),dz,mx3(m)-dz
   !Change rocktype to compute (< 10 ) or not ( > 10) the LPO and FSE for aggregates that, respectively, enter or leave the domain
   IF(rocktype(m) < 10) THEN

      !!! Check if particle moved to other grid
      IF(yinyang == 2) THEN

         IF(mx1(m) < X1(2) .OR. mx1(m) > X1(nx1-1) .OR. mx3(m) < X3(2) .OR. mx3(m) > X3(nx3-1)) THEN
            CALL yin2yang(mx1(m),mx3(m),lr,cr)
            mx1(m) = lr 
            mx3(m) = cr 
            yy = mYY(m)
            IF(yy == 1) THEN
               mYY(m) = 2
            ELSE
               mYY(m) = 1
            END IF
         END IF

      ELSE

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

         !!! Check for periodicity along x3
         IF(x3periodic > 0) THEN
            IF(mx3(m) < x3min) mx3(m) = x3max + mx3(m) - x3min
            IF(mx3(m) > x3max) mx3(m) = x3min + mx3(m) - x3max
         ELSE
            IF(mx3(m) < x3min .OR. mx3(m) > x3max) rocktype(m) = rocktype(m) + 10
         END IF

      END IF

   ELSE IF(rocktype(m) > 10 .AND. rocktype(m) < 100 .AND. mx1(m) > x1min .AND.            &
   &       mx1(m) < x1max .AND. mx2(m) > x2min .AND. mx2(m) < x2max .AND. mx3(m) > x3min .AND. mx3(m) < x3max) THEN 

      rocktype(m) = rocktype(m) - 10

   END IF

   RETURN

   END SUBROUTINE advection

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE disldiff(m,X1s,X2s,X3s,i1,i2,i3,fractdisl)

   USE comvar
   USE fegrid
   USE omp_lib

   IMPLICIT NONE
  
   DOUBLE PRECISION X1s,X2s,X3s,fractdisl,y1,y2,y3,y4,y5,y6,y7,y8 
   ! X1s,X2s,X3s: point where the fraction is computed, in the cell i1,i2,i3
   INTEGER m,i1,i2,i3,yy

   yy = mYY(m)

   IF(feactive) THEN

   CALL fe_scalar(fefd,X1s,X2s,X3s,yy,fractdisl)

   ELSE

   y1 = Fd(yy,i1,i2,i3) ;       y2 = Fd(yy,i1+1,i2,i3)
   y3 = Fd(yy,i1+1,i2,i3+1) ;   y4 = Fd(yy,i1,i2,i3+1)
   y5 = Fd(yy,i1,i2+1,i3) ;     y6 = Fd(yy,i1+1,i2+1,i3)
   y7 = Fd(yy,i1+1,i2+1,i3+1) ; y8 = Fd(yy,i1,i2+1,i3+1)

   CALL interp(X1s,X2s,X3s,i1,i2,i3,y1,y2,y3,y4,y5,y6,y7,y8,fractdisl)

   END IF
 
   !Scaling factor for deformation accommodated by anisotropic phase
   fractdisl = fractdisl * fractdislrock(rocktype(m))

   END SUBROUTINE disldiff

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
