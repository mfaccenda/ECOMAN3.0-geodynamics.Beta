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
!!! module EULERIAN: velocity, velocity gradient, temperature, pressure    !!!
!!! and density at any point of the Eulerian grid (2D and 3D regular grids,!!!
!!! finite element grid)                                                   !!!
!!!                                                                        !!!
!!! CELL: the fields at a point come from the nodes of the cell that       !!!
!!! contains it: nodes k and k+1 (along X2) of 4 columns of nodes. In 2D   !!!
!!! only columns 1 and 2 exist                                             !!!
!!!                                                                        !!!
!!!      4-------3                                                         !!!
!!!      |       |        +X3                                              !!!
!!!      |       |         |                                               !!!
!!!      1-------2         ----- +X1                                       !!!
!!!                                                                        !!!
!!! A variable of type celltype keeps the last cell and the fields at its  !!!
!!! nodes: they are read again from the memory of the files (timeinterp)   !!!
!!! only when the cell or the time change. Each aggregate has two cells,   !!!
!!! for the ends and the middle of its path during a cycle. When they are  !!!
!!! the same cell, the fields are copied from the other one (near)         !!!
!!!                                                                        !!!
!!! ORDER OF THE CALLS                                                     !!!
!!! 1) grid_setup (once)                                                   !!!
!!! 2) velocity, gradient (for each aggregate and cycle). Both call        !!!
!!!    find_cell                                                           !!!
!!! 3) rhopt: temperature, pressure and density                            !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE eulerian

   USE comvar
   USE fegrid
   USE timeinterp

   IMPLICIT NONE

   TYPE celltype
      INTEGER :: id = -1                   ! number of the fields (cyc%id) of the values u (-1 = none)
      INTEGER :: yy = 1                    ! grid (1 = Yin, 2 = Yang)
      INTEGER :: i(3) = 1                  ! position of the cell along X1, X2, X3 (finite elements: element, layer, not used)
      INTEGER :: ih(3) = 0                 ! staggered grid: first shifted node along each axis
      DOUBLE PRECISION :: s(4,3) = 0d0     ! position of the point in the cell, from 0 to 1, along each axis, for V1,V2,V3,Fd
      DOUBLE PRECISION :: r(4,3) = 0d0     ! 1/distance between the nodes along each axis, for V1,V2,V3,Fd
      DOUBLE PRECISION :: u(4,2,4) = 0d0   ! V1,V2,V3,Fd at the nodes: (field,k or k+1,column)
      DOUBLE PRECISION :: sc(4) = 0d0      ! finite elements: sine and cosine of the longitude and of the colatitude
   END TYPE celltype

   INTEGER, PRIVATE :: nc(3),ncol
   ! number of cells along each axis, number of columns of nodes of a cell

   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE, PRIVATE :: xn,rdx
   ! coordinates of the nodes and 1/size of the cells along each axis: xn(node,axis)

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE, PRIVATE :: cotc
   ! cotangent of the colatitude at the center of the cells

   CONTAINS

   !!! Coordinates of the grid, in the same arrays for the three axes
   SUBROUTINE grid_setup

   INTEGER :: n

   nc = (/ nx1-1,nx2-1,MAX(1,nx3-1) /)
   ncol = 4 ; IF(dimensions == 2) ncol = 2
   n = MAX(nx1,nx2,nx3)
   ALLOCATE(xn(n,3),rdx(n,3),cotc(nc(3)))
   xn = 0d0 ; rdx = 0d0 ; cotc = 0d0
   xn(1:nx1,1) = X1 ; rdx(1:nc(1),1) = 1d0/dX1
   xn(1:nx2,2) = X2 ; rdx(1:nc(2),2) = 1d0/dX2
   IF(dimensions == 3) THEN
      xn(1:nx3,3) = X3 ; rdx(1:nc(3),3) = 1d0/dX3
      IF(cartspher == 2) cotc = 1d0/TAN(0.5d0*(X3(1:nc(3)) + X3(2:nx3)))
   END IF

   END SUBROUTINE grid_setup

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FIND_CELL, cell c that contains the point x of the grid yy, !!!
!!! position of the point in the cell, and fields at its nodes during      !!!
!!! cycle ic. The search starts from the last cell. near = the other cell  !!!
!!! of this aggregate                                                      !!!
!!!                                                                        !!!
!!! Points out of the grid: position 0 or 1, i.e., the fields are those of !!!
!!! the closest point of the boundary                                      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE find_cell(ic,x,yy,c,near)

   INTEGER, INTENT(IN) :: ic,yy
   DOUBLE PRECISION, INTENT(IN) :: x(3)
   TYPE(celltype), INTENT(INOUT) :: c
   TYPE(celltype), INTENT(IN) :: near

   INTEGER :: a,i,j,q,k
   DOUBLE PRECISION :: s,sf(3)
   LOGICAL :: new

   new = c%id /= cyc(ic)%id

!!! Step 1: finite element grid (the same for the Yin and Yang aggregates)
   IF(feactive) THEN
      q = c%i(1) ; k = c%i(2)
      CALL fe_find(x,yy,q,k,sf,c%sc)
      DO a = 1, 3 ; c%s(:,a) = sf(a) ; END DO
      IF(.NOT. new .AND. q == c%i(1) .AND. k == c%i(2)) RETURN
      c%i = (/ q,k,1 /) ; c%id = cyc(ic)%id
      CALL cell_fields(ic,4,k,feq(:,q),c%u)
      RETURN
   END IF

!!! Step 2: regular grids. Cell with X(i) < x <= X(i+1) along each axis, and position s in the cell
   DO a = 1, dimensions
      i = c%i(a)
      DO WHILE (x(a) <= xn(i,a) .AND. i > 1) ; i = i-1 ; END DO
      DO WHILE (x(a) > xn(i+1,a) .AND. i < nc(a)) ; i = i+1 ; END DO
      IF(i /= c%i(a)) THEN ; c%i(a) = i ; new = .TRUE. ; END IF
      s = MIN(1d0,MAX(0d0,(x(a)-xn(i,a))*rdx(i,a)))
      c%s(:,a) = s ; c%r(:,a) = rdx(i,a)
   END DO
   IF(yy /= c%yy) THEN ; c%yy = yy ; new = .TRUE. ; END IF

   IF(basicstag == 2) THEN
      CALL staggered_cell(ic,x,c,new)
      RETURN
   END IF

!!! Step 3: fields at the nodes. j = column 1
   IF(.NOT. new) RETURN
   c%id = cyc(ic)%id
   IF(near%id == c%id .AND. near%yy == yy .AND. ALL(near%i == c%i)) THEN
      c%u = near%u
      RETURN
   END IF
   j = c%i(1) + (c%i(3)-1)*nx1 + (yy-1)*nx1*nx3
   CALL cell_fields(ic,ncol,c%i(2),(/ j,j+1,j+1+nx1,j+nx1 /),c%u)

   END SUBROUTINE find_cell

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine STAGGERED_CELL, staggered grid: the nodes of each component !!!
!!! of the velocity are shifted by half a cell along the other axes, i.e., !!!
!!! V1 is at the center of the faces normal to X1, etc. For each component !!!
!!! the cell is the one made of its own nodes                              !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE staggered_cell(ic,x,c,new)

   INTEGER, INTENT(IN) :: ic
   DOUBLE PRECISION, INTENT(IN) :: x(3)
   TYPE(celltype), INTENT(INOUT) :: c
   LOGICAL, INTENT(INOUT) :: new

   INTEGER, PARAMETER :: i1(4) = (/ 1,2,2,1 /), i3(4) = (/ 1,1,2,2 /) ! nodes along X1 and X3 of the 4 columns
   INTEGER :: a,b,i,k(2),n(2,3,2),j,l
   DOUBLE PRECISION :: w,h

   !Step 1: along each axis, basic nodes n(:,a,1) and shifted nodes n(:,a,2) on the two sides of the point. Fd and the
   !component of the velocity parallel to the axis are in the basic nodes, the other two components in the shifted ones
   n = 1
   DO a = 1, dimensions
      i = c%i(a)
      IF(a == 1) CALL halfnodes(x(1),i,X1,dX1,nx1,x1periodic,k,w,h)
      IF(a == 2) CALL halfnodes(x(2),i,X2,dX2,nx2,x2periodic,k,w,h)
      IF(a == 3) CALL halfnodes(x(3),i,X3,dX3,nx3,x3periodic,k,w,h)
      n(:,a,1) = (/ i,i+1 /) ; n(:,a,2) = k
      IF(k(1) /= c%ih(a)) THEN ; c%ih(a) = k(1) ; new = .TRUE. ; END IF
      DO b = 1, 3
         IF(b /= a) THEN ; c%s(b,a) = w ; c%r(b,a) = 1d0/h ; END IF
      END DO
   END DO
   IF(.NOT. new) RETURN
   c%id = cyc(ic)%id

   !Step 2: fields at these nodes
   DO l = 1, ncol
      DO b = 1, 4
         IF(b == 3 .AND. dimensions == 2) CYCLE
         j = n(i1(l),1,MERGE(1,2,b == 1 .OR. b == 4)) + (n(i3(l),3,MERGE(1,2,b >= 3))-1)*nx1
         DO a = 1, 2
            c%u(b,a,l) = node_field(ic,b,n(a,2,MERGE(1,2,b == 2 .OR. b == 4)),j)
         END DO
      END DO
   END DO
   c%u(4,:,:) = MIN(1d0,MAX(0d0,c%u(4,:,:)))

   END SUBROUTINE staggered_cell

   !!! Component b of the velocity (4 = Fd) during cycle ic at node k of column j
   DOUBLE PRECISION FUNCTION node_field(ic,b,k,j)
   INTEGER, INTENT(IN) :: ic,b,k,j
   INTEGER :: i
   node_field = 0d0
   DO i = 1, cyc(ic)%n
      node_field = node_field + cyc(ic)%w(i)*vel%f(b,k,j,cyc(ic)%kv(i))
   END DO
   END FUNCTION node_field

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine HALFNODES, nodes of the staggered grid (at the center of    !!!
!!! the cells) on the two sides of a point, weight of the second one and   !!!
!!! distance between them                                                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE halfnodes(xs,i,x,dx,nx,xperiodic,k,w,h)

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

   END SUBROUTINE halfnodes

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine VELOCITY, velocity v at the point x of the grid yy during   !!!
!!! cycle ic: bilinear (2D) or trilinear (3D) interpolation from the nodes !!!
!!! of the cell. In polar and spherical coordinates the components along   !!!
!!! longitude and colatitude are in rad/s                                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE velocity(ic,x,yy,c,near,v)

   INTEGER, INTENT(IN) :: ic,yy
   DOUBLE PRECISION, INTENT(IN) :: x(3)
   TYPE(celltype), INTENT(INOUT) :: c
   TYPE(celltype), INTENT(IN) :: near
   DOUBLE PRECISION, INTENT(OUT) :: v(3)

   DOUBLE PRECISION :: a1,b1,b2,b(4)
   INTEGER :: i

   CALL find_cell(ic,x,yy,c,near)

   !Along X2 in columns 1 and 2 (b1,b2), and then along X1. The loops are also on Fd, not needed here, because 4 numbers are
   !computed together
!$omp simd private(b1,b2)
   DO i = 1, 4
      b1 = c%u(i,1,1) + c%s(i,2)*(c%u(i,2,1)-c%u(i,1,1))
      b2 = c%u(i,1,2) + c%s(i,2)*(c%u(i,2,2)-c%u(i,1,2))
      b(i) = b1 + c%s(i,1)*(b2-b1)
   END DO
   !The same in columns 4 and 3, and then along X3
   IF(ncol == 4) THEN
!$omp simd private(b1,b2)
      DO i = 1, 4
         b1 = c%u(i,1,4) + c%s(i,2)*(c%u(i,2,4)-c%u(i,1,4))
         b2 = c%u(i,1,3) + c%s(i,2)*(c%u(i,2,3)-c%u(i,1,3))
         b(i) = b(i) + c%s(i,3)*(b1 + c%s(i,1)*(b2-b1) - b(i))
      END DO
   END IF
   v = b(1:3)

   IF(.NOT. feactive) RETURN

   !Finite elements: from cartesian components to longitude, radius and colatitude. Cartesian axes of the Yang grid:
   !x_e = -x_n, y_e = z_n, z_e = y_n
   IF(yy == 2) b(1:3) = (/ -v(1),v(3),v(2) /)
   a1 = b(1)*c%sc(2) + b(2)*c%sc(1)
   v(1) = (-b(1)*c%sc(1) + b(2)*c%sc(2))/(x(2)*c%sc(3))
   v(2) = a1*c%sc(3) + b(3)*c%sc(4)
   v(3) = (a1*c%sc(4) - b(3)*c%sc(3))/x(2)

   END SUBROUTINE velocity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine GRADIENT, velocity gradient l (cartesian components) and    !!!
!!! fraction of dislocation creep fd at the point x of the grid yy during  !!!
!!! cycle ic. It is the derivative of the velocity interpolated by the     !!!
!!! subroutine velocity                                                    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE gradient(ic,x,yy,c,near,l,fd)

   INTEGER, INTENT(IN) :: ic,yy
   DOUBLE PRECISION, INTENT(IN) :: x(3)
   TYPE(celltype), INTENT(INOUT) :: c
   TYPE(celltype), INTENT(IN) :: near
   DOUBLE PRECISION, INTENT(OUT) :: l(3,3),fd

   DOUBLE PRECISION :: a1,a2,a3,b1,b4,c1,c4,d1,d4,e1,e2,e3,e4,f1,f4
   DOUBLE PRECISION :: v(4),g(4,3),q(3,3),gc(3,3),r,divc,dtr,sinl,cosl,sinc,cosc
   INTEGER :: i

   CALL find_cell(ic,x,yy,c,near)

!!! Step 1: fields at the point (v) and their derivatives along the three axes (g)
!$omp simd private(a1,a2,a3,b1,b4,c1,c4,d1,d4,e1,e2,e3,e4,f1,f4)
   DO i = 1, 4
      a1 = c%s(i,1) ; a2 = c%s(i,2) ; a3 = c%s(i,3)
      !Difference along X2 in each column, and values in columns 1 and 4 at the height of the point
      e1 = c%u(i,2,1)-c%u(i,1,1) ; e2 = c%u(i,2,2)-c%u(i,1,2)
      e4 = c%u(i,2,4)-c%u(i,1,4) ; e3 = c%u(i,2,3)-c%u(i,1,3)
      c1 = c%u(i,1,1) + a2*e1 ; c4 = c%u(i,1,4) + a2*e4
      !Difference along X1, between columns 1-2 (d1) and 4-3 (d4), and values between them (b1,b4)
      d1 = c%u(i,1,2) + a2*e2 - c1 ; d4 = c%u(i,1,3) + a2*e3 - c4
      b1 = c1 + a1*d1 ; b4 = c4 + a1*d4
      f1 = e1 + a1*(e2-e1) ; f4 = e4 + a1*(e3-e4)
      !Along X3
      v(i) = b1 + a3*(b4-b1)
      g(i,1) = c%r(i,1)*(d1 + a3*(d4-d1))
      g(i,2) = c%r(i,2)*(f1 + a3*(f4-f1))
      g(i,3) = c%r(i,3)*(b4-b1)
   END DO
   fd = v(4)

   IF(feactive) THEN

!!! Step 2: finite elements. Gradient from the shape functions, and divergence at the center of the element
      CALL fe_shape(c%i(1),c%i(2),c%s(1,(/1,3/)),c%s(1,2),c%u,l)
      CALL fe_shape(c%i(1),c%i(2),(/ 0.5d0,0.5d0 /),0.5d0,c%u,gc)
      divc = gc(1,1) + gc(2,2) + gc(3,3)

   ELSE

!!! Step 3: regular grids. Divergence at the center of the cell
      divc = divergence(c)
      l = g(1:3,1:3)

      IF(cartspher == 2) THEN

!!! Step 4: polar and spherical coordinates: V = R*sin(Theta)*v(1)*ePhi + v(2)*eR + R*v(3)*eTheta, with v(1),v(3) in rad/s and
!!! v(2) in m/s. The polar grid is the plane with colatitude Theta = 90 degrees
         r = x(2)
         sinl = SIN(x(1)) ; cosl = COS(x(1))
         sinc = 1d0 ; cosc = 0d0
         IF(dimensions == 3) THEN ; sinc = SIN(x(3)) ; cosc = COS(x(3)) ; END IF

         !Components ePhi,eR,eTheta of (dV/dPhi)/(R*sin(Theta))
         gc(1,1) = g(1,1) + v(2)/r + v(3)*cosc/sinc
         gc(2,1) = g(2,1)/(r*sinc) - v(1)*sinc
         gc(3,1) = g(3,1)/sinc - v(1)*cosc
         !Components ePhi,eR,eTheta of dV/dR
         gc(1,2) = sinc*(r*g(1,2) + v(1))
         gc(2,2) = g(2,2)
         gc(3,2) = r*g(3,2) + v(3)
         !Components ePhi,eR,eTheta of (dV/dTheta)/R
         gc(1,3) = sinc*g(1,3) + v(1)*cosc
         gc(2,3) = g(2,3)/r - v(3)
         gc(3,3) = g(3,3) + v(2)/r
         IF(dimensions == 2) gc(3,3) = 0d0

         !Now in cartesian coordinates: the columns of q are ePhi,eR,eTheta
         q(1,1) =-sinl ; q(1,2) = sinc*cosl ; q(1,3) = cosc*cosl
         q(2,1) = cosl ; q(2,2) = sinc*sinl ; q(2,3) = cosc*sinl
         q(3,1) = 0d0  ; q(3,2) = cosc      ; q(3,3) =-sinc

         !Yang grid: cartesian axes of the Yin grid, x_n = -x_e, y_n = z_e, z_n = y_e
         IF(yy == 2) THEN
            q(1,:) = -q(1,:)
            v(1:3) = q(2,:) ; q(2,:) = q(3,:) ; q(3,:) = v(1:3)
         END IF

         l = MATMUL(q,MATMUL(gc,TRANSPOSE(q)))

      END IF

   END IF

!!! Step 5: the interpolated velocity does not conserve the volume in each point of the cell: use the divergence at its center
!!! (0 with ODFTEX, that requires incompressibility)
   IF(texmod > 0) divc = 0d0
   dtr = (l(1,1)+l(2,2)+l(3,3)-divc)/dimensions
   l(1,1) = l(1,1) - dtr
   l(2,2) = l(2,2) - dtr
   IF(dimensions == 3) l(3,3) = l(3,3) - dtr

   END SUBROUTINE gradient

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! function DIVERGENCE, divergence of the velocity at the center of cell c!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PURE DOUBLE PRECISION FUNCTION divergence(c)

   TYPE(celltype), INTENT(IN) :: c

   INTEGER, PARAMETER :: col(2,2) = RESHAPE((/ 1,2,4,3 /),(/2,2/)) ! column at the first or second node along X1 and X3
   INTEGER :: k(3),a
   DOUBLE PRECISION :: d(3)

   IF(basicstag == 1) THEN

      !Mean of the differences between the 4 (2 in 2D) couples of nodes along each axis
      d(1) = SUM(c%u(1,:,2)) - SUM(c%u(1,:,1)) + SUM(c%u(1,:,3)) - SUM(c%u(1,:,4))
      d(2) = SUM(c%u(2,2,:)) - SUM(c%u(2,1,:))
      d(3) = SUM(c%u(3,:,4)) - SUM(c%u(3,:,1)) + SUM(c%u(3,:,3)) - SUM(c%u(3,:,2))
      divergence = (d(1)*c%r(1,1) + d(2)*c%r(2,2) + d(3)*c%r(3,3))/ncol

      !Polar and spherical coordinates
      IF(cartspher == 2) THEN
         divergence = divergence + SUM(c%u(2,:,:))/2d0/(X2(c%i(2))+X2(c%i(2)+1))
         IF(dimensions == 3) divergence = divergence + SUM(c%u(3,:,:))/8d0*cotc(c%i(3))
      END IF

   ELSE

      !Staggered grid: velocity normal to the faces of the cell. k = which of the two shifted nodes is in this cell
      k = 1
      DO a = 1, dimensions ; IF(c%ih(a) /= c%i(a)) k(a) = 2 ; END DO
      d(1) = c%u(1,k(2),col(2,k(3))) - c%u(1,k(2),col(1,k(3)))
      d(2) = c%u(2,2,col(k(1),k(3))) - c%u(2,1,col(k(1),k(3)))
      d(3) = c%u(3,k(2),col(k(1),2)) - c%u(3,k(2),col(k(1),1))
      divergence = d(1)*c%r(1,1) + d(2)*c%r(2,2) + d(3)*c%r(3,3)

   END IF

   END FUNCTION divergence

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine RHOPT, temperature tk (K), pressure pgpa (GPa) and density  !!!
!!! rhom (kg/m^3) at the point x of the grid yy during cycle ic (0 = time  !!!
!!! of the output). db = thermodynamic database ; i = cell where the search!!!
!!! starts                                                                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rhopt(ic,x,yy,db,i,tk,pgpa,rhom)

   INTEGER, INTENT(IN) :: ic,yy,db
   DOUBLE PRECISION, INTENT(IN) :: x(3)
   INTEGER, INTENT(INOUT) :: i(3)
   DOUBLE PRECISION, INTENT(OUT) :: tk,pgpa,rhom

   INTEGER :: a,j,l,n1,n2
   DOUBLE PRECISION :: s(3),sc(4),u(2,2,4),w(4),tp(2),ee,n

!!! Step 1: cell that contains the point, temperature and pressure at its nodes
   s = 0d0
   IF(feactive) THEN
      CALL fe_find(x,yy,i(1),i(2),s,sc)
      CALL cell_tp(ic,4,i(2),feq(:,i(1)),u)
   ELSE
      DO a = 1, dimensions
         i(a) = MAX(1,i(a))
         DO WHILE (x(a) <= xn(i(a),a) .AND. i(a) > 1) ; i(a) = i(a)-1 ; END DO
         DO WHILE (x(a) > xn(i(a)+1,a) .AND. i(a) < nc(a)) ; i(a) = i(a)+1 ; END DO
         s(a) = MIN(1d0,MAX(0d0,(x(a)-xn(i(a),a))*rdx(i(a),a)))
      END DO
      j = i(1) + (MAX(1,i(3))-1)*nx1 + (yy-1)*nx1*nx3
      CALL cell_tp(ic,ncol,i(2),(/ j,j+1,j+1+nx1,j+nx1 /),u)
   END IF

!!! Step 2: interpolation at the point
   w = (/ (1d0-s(1))*(1d0-s(3)),s(1)*(1d0-s(3)),s(1)*s(3),(1d0-s(1))*s(3) /)
   tp = 0d0
   DO l = 1, ncol
      tp = tp + w(l)*((1d0-s(2))*u(:,1,l) + s(2)*u(:,2,l))
   END DO
   tk = MAX(300d0,tp(1))
   tp(2) = MAX(1d5,tp(2))
   pgpa = tp(2)/1d9

!!! Step 3: density from the thermodynamic database, for the temperature tk (K) and the pressure in bar
   ee = MIN(DBLE(tknum),MAX(0d0,(tk-tkmin)/tkstp))
   n  = MIN(DBLE(pbnum),MAX(0d0,(tp(2)/1d5-pbmin)/pbstp))
   n1 = MIN(tknum-1,INT(ee)+1)
   n2 = MIN(pbnum-1,INT(n)+1)
   ee = ee - (n1-1)
   n  = n - (n2-1)
   rhom = (td_rho(db,n1  ,n2)*(1d0-n) + td_rho(db,n1  ,n2+1)*n)*(1d0-ee) &
        + (td_rho(db,n1+1,n2)*(1d0-n) + td_rho(db,n1+1,n2+1)*n)*ee

   END SUBROUTINE rhopt

   END MODULE eulerian
