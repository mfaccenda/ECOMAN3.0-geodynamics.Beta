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
!!! module FEGRID: Eulerian grid made of columns of hexahedral finite      !!!
!!! elements with linear shape functions, e.g., the caps of CitcomS.       !!!
!!!                                                                        !!!
!!! The nodes are given by their longitude and colatitude (n1 x n2 nodes   !!!
!!! for each cap, in any position) and by the radii, equal for all of the  !!!
!!! columns. Velocity and velocity gradient of the aggregates come from    !!!
!!! the 8 nodes of their element, without interpolation to another grid.   !!!
!!!                                                                        !!!
!!! The aggregates still use longitude, radius and colatitude of the       !!!
!!! Yin-Yang grids. Here everything is in cartesian components of the Yin  !!!
!!! grid                                                                   !!!
!!!                                                                        !!!
!!! ELEMENT: 4 columns of nodes (1-4) between the radii k and k+1. The     !!!
!!! local coordinates s(1),s(2) and z go from 0 to 1 inside the element:   !!!
!!!                                                                        !!!
!!!      4-------3        s(1): from side 1-4 to side 2-3                  !!!
!!!      |       |        s(2): from side 1-2 to side 4-3                  !!!
!!!      |       |        z:    from the radius k to the radius k+1        !!!
!!!      1-------2                                                         !!!
!!!                                                                        !!!
!!! The shape functions, i.e., the weights of the 4 columns, are           !!!
!!!    w1 = (1-s1)*(1-s2) ; w2 = s1*(1-s2) ; w3 = s1*s2 ; w4 = (1-s1)*s2   !!!
!!!                                                                        !!!
!!! ORDER OF THE CALLS                                                     !!!
!!! 1) fe_init (once): read the nodes, find the neighbours of each element !!!
!!!    and make a table with the element at each longitude and colatitude  !!!
!!! 2) fe_load (each vtp file): read the fields and compute the timestep   !!!
!!! 3) for each aggregate, fe_velocity, fe_gradient and fe_scalar. They    !!!
!!!    call fe_find, that finds the element: it reads a first guess in the !!!
!!!    table, and then fe_walk goes from an element to the next one until  !!!
!!!    it finds the one that contains the aggregate                        !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE fegrid

   IMPLICIT NONE

   LOGICAL :: feactive = .FALSE.
   ! .TRUE. when the vtp files contain Grid/lon, Grid/colat, Grid/R and Grid/dims

   INTEGER :: fenr,fenh,fenq
   ! number of radii, columns of nodes (n1 x n2 x number of caps), columns of elements

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: fer,fehmin
   ! radii in ascending order, shortest side (in radians) of the elements next to each column of nodes

   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: fen
   ! directions of the columns of nodes, fen(3,fenh)

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: felon,fecol
   ! longitude and colatitude (radians) of the columns of nodes

   INTEGER, DIMENSION(:,:), ALLOCATABLE :: feq,feb
   ! the 4 columns of nodes of each element, and the elements beyond its sides (first coordinate < 0, > 1, second < 0, > 1)

   REAL(4), DIMENSION(:,:,:), ALLOCATABLE :: fev
   ! velocity (m/s) in cartesian components, fev(3,fenr,fenh)

   REAL(4), DIMENSION(:,:), ALLOCATABLE :: fetk,fepa,fefd
   ! temperature, pressure, fraction of dislocation creep

   INTEGER, PARAMETER :: ntab1 = 1440, ntab2 = 720
   INTEGER, DIMENSION(:,:), ALLOCATABLE :: fetab
   ! element at the center of 0.25 x 0.25 degrees bins, where the search starts

   CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FE_INIT, read the nodes and build the elements              !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fe_init(filename,rankMPI)

   USE hdf5

   IMPLICIT NONE

   CHARACTER (len=*), INTENT(IN) :: filename
   INTEGER, INTENT(IN) :: rankMPI

   INTEGER, PARAMETER :: ns1(4) = (/ 1,2,1,4 /), ns2(4) = (/ 4,3,2,3 /)
   ! columns of nodes at the ends of the 4 sides

   INTEGER :: i,j,c,k,n,n1,n2,nc,q,nb,error
   INTEGER(HID_T) :: file_id
   INTEGER, DIMENSION(1:1) :: dims1D
   INTEGER, DIMENSION(:,:), ALLOCATABLE :: bq
   DOUBLE PRECISION :: dims(4),h,p(3),s(2),lon,col,pi
   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: bm

   !Step 1: this grid is active only if the file contains Grid/lon
   CALL H5open_f (error)
   CALL H5Fopen_f(filename, H5F_ACC_RDONLY_F, file_id, error)
   CALL H5Lexists_f(file_id, 'Grid', feactive, error)
   IF(feactive) CALL H5Lexists_f(file_id, 'Grid/lon', feactive, error)

   IF(.NOT. feactive) THEN
      CALL H5Fclose_f(file_id, error)
      CALL H5close_f(error)
      RETURN
   END IF

   !Step 2: number of radii, of nodes along the two sides of a cap (n1,n2) and of caps (nc), then radii and position of the
   !columns of nodes
   dims1D = 4
   CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,dims,'Grid/dims',0)
   fenr = NINT(dims(1)) ; n1 = NINT(dims(2)) ; n2 = NINT(dims(3)) ; nc = NINT(dims(4))
   fenh = n1*n2*nc
   fenq = (n1-1)*(n2-1)*nc

   ALLOCATE(fer(fenr),felon(fenh),fecol(fenh),fen(3,fenh),fehmin(fenh),feq(4,fenq),feb(4,fenq),fetab(ntab1,ntab2))

   dims1D = fenr
   CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,fer,'Grid/R',0)
   dims1D = fenh
   CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,felon,'Grid/lon',0)
   CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,fecol,'Grid/colat',0)

   CALL H5Fclose_f(file_id, error)
   CALL H5close_f(error)

   DO k = 1, fenr-1
      IF(.NOT. (fer(k+1) > fer(k))) THEN ; print *,'Grid/R must be in ascending order' ; stop ; END IF
   END DO

   !Step 3: direction (unit vector) of each column of nodes
   fen(1,:) = SIN(fecol)*COS(felon)
   fen(2,:) = SIN(fecol)*SIN(felon)
   fen(3,:) = COS(fecol)

   !Step 4: columns of nodes of each element (feq) and its neighbours in the same cap (feb), from the order of the nodes.
   !0 = side at the boundary of the cap
   DO c = 1, nc ; DO j = 1, n2-1 ; DO i = 1, n1-1
      q = i + (j-1)*(n1-1) + (c-1)*(n1-1)*(n2-1)
      n = i + (j-1)*n1 + (c-1)*n1*n2
      feq(:,q) = (/ n,n+1,n+1+n1,n+n1 /)
      feb(:,q) = (/ q-1,q+1,q-(n1-1),q+(n1-1) /)
      IF(i == 1)    feb(1,q) = 0
      IF(i == n1-1) feb(2,q) = 0
      IF(j == 1)    feb(3,q) = 0
      IF(j == n2-1) feb(4,q) = 0
   END DO ; END DO ; END DO

   !Step 5: shortest side of the elements next to each column of nodes, needed by the timestep
   fehmin = 1d30
   DO q = 1, fenq ; DO k = 1, 4
      i = feq(ns1(k),q) ; j = feq(ns2(k),q)
      h = SQRT(SUM((fen(:,i)-fen(:,j))**2))
      fehmin(i) = MIN(fehmin(i),h)
      fehmin(j) = MIN(fehmin(j),h)
   END DO ; END DO

   !Step 6: neighbours in the other caps. Two elements are neighbours if the centers of their sides (bm) are at the same
   !position. In this way no information is needed about the position and the orientation of the caps
   nb = COUNT(feb == 0)
   ALLOCATE(bq(2,nb),bm(3,nb))
   nb = 0
   DO q = 1, fenq ; DO k = 1, 4
      IF(feb(k,q) == 0) THEN
         nb = nb + 1
         bq(:,nb) = (/ k,q /)
         bm(:,nb) = (fen(:,feq(ns1(k),q)) + fen(:,feq(ns2(k),q)))/2d0
      END IF
   END DO ; END DO
   DO i = 1, nb
      IF(feb(bq(1,i),bq(2,i)) > 0) CYCLE
      DO j = i+1, nb
         IF(ABS(bm(1,i)-bm(1,j)) < 1d-5 .AND. ABS(bm(2,i)-bm(2,j)) < 1d-5 .AND. ABS(bm(3,i)-bm(3,j)) < 1d-5) THEN
            feb(bq(1,i),bq(2,i)) = bq(2,j)
            feb(bq(1,j),bq(2,j)) = bq(2,i)
            EXIT
         END IF
      END DO
   END DO

   !Step 7: table fetab with the element at the center of each bin of 0.25 x 0.25 degrees. The element of the first bin is
   !the one with the closest center (loop over all of them). The others are found starting from the element of the previous
   !bin: the bins are visited from west to east and then from east to west, so that two consecutive bins are always close
   pi = ACOS(-1d0)
   q = 1
   DO j = 1, ntab2 ; DO i = 1, ntab1
      lon = -pi + (i-0.5d0)*2d0*pi/ntab1
      IF(MOD(j,2) == 0) lon = -lon
      col = (j-0.5d0)*pi/ntab2
      p = (/ SIN(col)*COS(lon),SIN(col)*SIN(lon),COS(col) /)
      IF(i == 1 .AND. j == 1) THEN
         h = -2d0
         DO k = 1, fenq
            IF(SUM(p*(fen(:,feq(1,k))+fen(:,feq(3,k)))) > h) THEN
               h = SUM(p*(fen(:,feq(1,k))+fen(:,feq(3,k)))) ; q = k
            END IF
         END DO
      END IF
      CALL fe_walk(p,q,s)
      k = i ; IF(MOD(j,2) == 0) k = ntab1+1-i
      fetab(k,j) = q
   END DO ; END DO

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,i0,a,i0,a,i0,a)') ' Finite element grid: ',nc,' caps of ',n1,' x ',n2,' columns of nodes'
      write(*,'(a,i0,a,1f8.2,a,1f8.2,a)') ' ',fenr,' radii with spacing between ',MINVAL(fer(2:fenr)-fer(1:fenr-1))/1d3,' and ', &
      &                                   MAXVAL(fer(2:fenr)-fer(1:fenr-1))/1d3,' km'
      write(*,'(a,1f7.3,a,1f7.3,a)') ' shortest sides of the elements between ',MINVAL(fehmin)*180d0/pi,' and ',MAXVAL(fehmin)*180d0/pi,' degrees'
      IF(COUNT(feb == 0) > 0) write(*,'(a,i0)') ' Sides at the boundary of the grid: ',COUNT(feb == 0)
      write(*,*)
   endif

   DEALLOCATE(bq,bm)

   END SUBROUTINE fe_init

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FE_WALK, element that contains the direction p and local    !!!
!!! coordinates s (0-1), going from an element to the next one. q is the   !!!
!!! first guess in input, and the element found in output                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fe_walk(p,q,s)

   IMPLICIT NONE

   DOUBLE PRECISION, INTENT(IN) :: p(3)
   INTEGER, INTENT(INOUT) :: q
   DOUBLE PRECISION, INTENT(OUT) :: s(2)

   DOUBLE PRECISION :: e1(3),e2(3),a(4),b(4),f1,f2,a1,a2,b1,b2,d,ds1,ds2,out(4)
   INTEGER :: i,it,move,k

   !Step 1: two directions e1,e2 normal to p. The position of p in this plane is (0,0)
   IF(ABS(p(3)) < 0.9d0) THEN
      d = 1d0/SQRT(p(1)**2+p(2)**2)
      e1 = (/ -p(2)*d,p(1)*d,0d0 /)
   ELSE
      d = 1d0/SQRT(p(2)**2+p(3)**2)
      e1 = (/ 0d0,-p(3)*d,p(2)*d /)
   END IF
   e2 = (/ p(2)*e1(3)-p(3)*e1(2), p(3)*e1(1)-p(1)*e1(3), p(1)*e1(2)-p(2)*e1(1) /)

   DO move = 1, 2000

      !Step 2: project the 4 nodes of the element on this plane, coordinates (a,b)
      DO i = 1, 4
         k = feq(i,q)
         a(i) = fen(1,k)*e1(1) + fen(2,k)*e1(2) + fen(3,k)*e1(3)
         b(i) = fen(1,k)*e2(1) + fen(2,k)*e2(2) + fen(3,k)*e2(3)
      END DO

      !Step 3: find s so that the position (f1,f2) interpolated from the 4 nodes is (0,0), with Newton iterations starting
      !from the center of the element. a1,b1 and a2,b2 are the derivatives of the position along s(1) and s(2)
      s = 0.5d0
      DO it = 1, 10
         a1 = (1d0-s(2))*(a(2)-a(1)) + s(2)*(a(3)-a(4))
         b1 = (1d0-s(2))*(b(2)-b(1)) + s(2)*(b(3)-b(4))
         a2 = (1d0-s(1))*(a(4)-a(1)) + s(1)*(a(3)-a(2))
         b2 = (1d0-s(1))*(b(4)-b(1)) + s(1)*(b(3)-b(2))
         f1 = (1d0-s(2))*a(1) + s(2)*a(4) + s(1)*a1
         f2 = (1d0-s(2))*b(1) + s(2)*b(4) + s(1)*b1
         d = a1*b2 - a2*b1
         ds1 = (a2*f2 - b2*f1)/d
         ds2 = (b1*f1 - a1*f2)/d
         s(1) = s(1) + ds1
         s(2) = s(2) + ds2
         IF(ABS(ds1)+ABS(ds2) < 1d-9 .OR. ABS(s(1)-0.5d0) > 5d0 .OR. ABS(s(2)-0.5d0) > 5d0) EXIT
      END DO

      !Step 4: if s(1) and s(2) are between 0 and 1 the element is found. Otherwise go to the element beyond the side that is
      !exceeded most, or beyond the second one if that side is at the boundary of the grid, and start again from step 2
      out = (/ -s(1),s(1)-1d0,-s(2),s(2)-1d0 /)
      k = MAXLOC(out,1)
      IF(out(k) < 1d-7) EXIT
      IF(feb(k,q) == 0) THEN
         out(k) = -1d0 ; k = MAXLOC(out,1)
         IF(out(k) < 1d-7) EXIT
         IF(feb(k,q) == 0) EXIT
      END IF
      q = feb(k,q)

   END DO

   !Points out of a regional grid: closest point of the element
   s = MIN(1d0,MAX(0d0,s))

   END SUBROUTINE fe_walk

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FE_FIND, element and local coordinates of an aggregate      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fe_find(X1s,X2s,X3s,yy,q,k,s,z)

   IMPLICIT NONE

   DOUBLE PRECISION, INTENT(IN) :: X1s,X2s,X3s
   ! longitude, radius and colatitude in the grid yy (1 = Yin, 2 = Yang)
   INTEGER, INTENT(IN) :: yy
   INTEGER, INTENT(OUT) :: q,k
   ! column of elements, layer
   DOUBLE PRECISION, INTENT(OUT) :: s(2),z
   ! local coordinates (0-1) along the two sides of the element and along the radius

   DOUBLE PRECISION, PARAMETER :: pi = 3.141592653589793238462643383279d0
   DOUBLE PRECISION :: p(3)
   INTEGER :: i,j,k2

   !Step 1: direction of the aggregate. The cartesian axes of the Yang grid are different from those of the Yin grid
   p = (/ SIN(X3s)*COS(X1s),SIN(X3s)*SIN(X1s),COS(X3s) /)
   IF(yy == 2) p = (/ -p(1),p(3),p(2) /)

   !Step 2: column of elements. First guess from the table, then the exact one
   i = MIN(ntab1,INT((ATAN2(p(2),p(1))+pi)/(2d0*pi)*ntab1)+1)
   j = MIN(ntab2,INT(ACOS(MAX(-1d0,MIN(1d0,p(3))))/pi*ntab2)+1)
   q = fetab(i,j)
   CALL fe_walk(p,q,s)

   !Step 3: layer that contains the radius (bisection), and position inside it
   k = 1 ; k2 = fenr
   DO WHILE (k2-k > 1)
      i = (k+k2)/2
      IF(fer(i) <= X2s) THEN ; k = i ; ELSE ; k2 = i ; END IF
   END DO
   z = MIN(1d0,MAX(0d0,(X2s-fer(k))/(fer(k+1)-fer(k))))

   END SUBROUTINE fe_find

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FE_SCALAR, interpolation of a scalar field                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fe_scalar(f,X1s,X2s,X3s,yy,res)

   IMPLICIT NONE

   REAL(4), INTENT(IN) :: f(fenr,fenh)
   DOUBLE PRECISION, INTENT(IN) :: X1s,X2s,X3s
   INTEGER, INTENT(IN) :: yy
   DOUBLE PRECISION, INTENT(OUT) :: res

   DOUBLE PRECISION :: s(2),z,w(4)
   INTEGER :: q,k,i,n

   !Element that contains the aggregate, and weights of its 4 columns of nodes
   CALL fe_find(X1s,X2s,X3s,yy,q,k,s,z)
   w = (/ (1d0-s(1))*(1d0-s(2)),s(1)*(1d0-s(2)),s(1)*s(2),(1d0-s(1))*s(2) /)

   res = 0d0
   DO i = 1, 4
      n = feq(i,q)
      res = res + w(i)*((1d0-z)*f(k,n) + z*f(k+1,n))
   END DO

   END SUBROUTINE fe_scalar

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FE_VELOCITY, velocity of an aggregate: longitude and        !!!
!!! colatitude in rad/s, radius in m/s, in the grid yy                     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fe_velocity(X1s,X2s,X3s,yy,U1s,U2s,U3s)

   IMPLICIT NONE

   DOUBLE PRECISION, INTENT(IN) :: X1s,X2s,X3s
   INTEGER, INTENT(IN) :: yy
   DOUBLE PRECISION, INTENT(OUT) :: U1s,U2s,U3s

   DOUBLE PRECISION :: s(2),z,w(4),v(3),sinl,cosl,sinc,cosc
   INTEGER :: q,k,i,n

   !Step 1: element that contains the aggregate, and weights of its 4 columns of nodes
   CALL fe_find(X1s,X2s,X3s,yy,q,k,s,z)
   w = (/ (1d0-s(1))*(1d0-s(2)),s(1)*(1d0-s(2)),s(1)*s(2),(1d0-s(1))*s(2) /)

   !Step 2: velocity interpolated from the 8 nodes, in cartesian components
   v = 0d0
   DO i = 1, 4
      n = feq(i,q)
      v = v + w(i)*((1d0-z)*fev(:,k,n) + z*fev(:,k+1,n))
   END DO

   !Step 3: cartesian axes of the Yang grid: x_e = -x_n, y_e = z_n, z_e = y_n
   IF(yy == 2) v = (/ -v(1),v(3),v(2) /)

   sinl = SIN(X1s) ; cosl = COS(X1s)
   sinc = SIN(X3s) ; cosc = COS(X3s)

   !Step 4: components along longitude, radius and colatitude. The first and the last one are divided by the distance from
   !the axis and by the radius, to have rad/s
   U1s = (-v(1)*sinl + v(2)*cosl)/(X2s*sinc)
   U2s = (v(1)*cosl + v(2)*sinl)*sinc + v(3)*cosc
   U3s = ((v(1)*cosl + v(2)*sinl)*cosc - v(3)*sinc)/X2s

   END SUBROUTINE fe_velocity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FE_GRADIENT, velocity gradient of an aggregate and          !!!
!!! divergence at the center of its element                                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fe_gradient(X1s,X2s,X3s,yy,g,divc)

   IMPLICIT NONE

   DOUBLE PRECISION, INTENT(IN) :: X1s,X2s,X3s
   INTEGER, INTENT(IN) :: yy
   DOUBLE PRECISION, INTENT(OUT) :: g(3,3),divc

   DOUBLE PRECISION :: s(2),z,sc(2),gc(3,3)
   INTEGER :: q,k

   !Step 1: velocity gradient at the position of the aggregate
   CALL fe_find(X1s,X2s,X3s,yy,q,k,s,z)
   CALL fe_shape(q,k,s,z,g)

   !Step 2: divergence of the whole element. gradientcalc uses it to correct the trace of g, because the interpolated
   !velocity does not conserve the volume in each point
   sc = 0.5d0
   CALL fe_shape(q,k,sc,0.5d0,gc)
   divc = gc(1,1) + gc(2,2) + gc(3,3)

   END SUBROUTINE fe_gradient

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FE_SHAPE, velocity gradient from the derivatives of the     !!!
!!! linear shape functions: g = dV/ds * (dX/ds)^-1                         !!!
!!! The derivatives of the velocity (dv) and of the position (dx) along    !!!
!!! the local coordinates s(1), s(2), z are easy to compute. The chain     !!!
!!! rule gives then the derivatives of the velocity along x, y, z          !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fe_shape(q,k,s,z,g)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: q,k
   DOUBLE PRECISION, INTENT(IN) :: s(2),z
   DOUBLE PRECISION, INTENT(OUT) :: g(3,3)

   DOUBLE PRECISION :: w(4),w1(4),w2(4),dv(3,3),dx(3,3),c1(3),c2(3),c3(3),v1(3),v2(3),vz(3),r,det
   INTEGER :: i,j,n

   !Step 1: shape functions w and their derivatives along s(1) (w1) and s(2) (w2)
   w  = (/ (1d0-s(1))*(1d0-s(2)),s(1)*(1d0-s(2)),s(1)*s(2),(1d0-s(1))*s(2) /)
   w1 = (/ -(1d0-s(2)),1d0-s(2),s(2),-s(2) /)
   w2 = (/ -(1d0-s(1)),-s(1),s(1),1d0-s(1) /)

   !Step 2: derivatives of velocity and position. Here fen are directions, i.e., positions on a sphere of radius 1
   dv = 0d0 ; dx = 0d0
   DO i = 1, 4
      n = feq(i,q)
      v1 = fev(:,k,n) ; v2 = fev(:,k+1,n)
      vz = (1d0-z)*v1 + z*v2
      dv(:,1) = dv(:,1) + w1(i)*vz
      dv(:,2) = dv(:,2) + w2(i)*vz
      dv(:,3) = dv(:,3) + w(i)*(v2-v1)
      dx(:,1) = dx(:,1) + w1(i)*fen(:,n)
      dx(:,2) = dx(:,2) + w2(i)*fen(:,n)
      dx(:,3) = dx(:,3) + w(i)*fen(:,n)
   END DO

   !Step 3: position at the radius r of the aggregate, in m
   r = (1d0-z)*fer(k) + z*fer(k+1)
   dx(:,1) = dx(:,1)*r
   dx(:,2) = dx(:,2)*r
   dx(:,3) = dx(:,3)*(fer(k+1)-fer(k))

   !Step 4: inverse of dX/ds: its rows are c1, c2 and c3 divided by the determinant det
   c1 = (/ dx(2,2)*dx(3,3)-dx(3,2)*dx(2,3), dx(3,2)*dx(1,3)-dx(1,2)*dx(3,3), dx(1,2)*dx(2,3)-dx(2,2)*dx(1,3) /)
   c2 = (/ dx(2,3)*dx(3,1)-dx(3,3)*dx(2,1), dx(3,3)*dx(1,1)-dx(1,3)*dx(3,1), dx(1,3)*dx(2,1)-dx(2,3)*dx(1,1) /)
   c3 = (/ dx(2,1)*dx(3,2)-dx(3,1)*dx(2,2), dx(3,1)*dx(1,2)-dx(1,1)*dx(3,2), dx(1,1)*dx(2,2)-dx(2,1)*dx(1,2) /)
   det = SUM(dx(:,1)*c1)

   !Step 5: g(i,j) = dVi/dxj
   DO j = 1, 3
      g(:,j) = (dv(:,1)*c1(j) + dv(:,2)*c2(j) + dv(:,3)*c3(j))/det
   END DO

   END SUBROUTINE fe_shape

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine FE_LOAD, read the fields and compute the advection timestep !!!
!!! loadmode = 0: velocity ; 1: temperature and pressure ; 2: all          !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fe_load(file_id,loadmode,ptmod,fractdislmod,dt)

   USE hdf5

   IMPLICIT NONE

   INTEGER(HID_T), INTENT(IN) :: file_id
   INTEGER, INTENT(IN) :: loadmode,ptmod,fractdislmod
   DOUBLE PRECISION, INTENT(INOUT) :: dt

   INTEGER :: c,i,k,n,error
   INTEGER, DIMENSION(0:300) :: ndt
   INTEGER, DIMENSION(1:1) :: dims1D
   DOUBLE PRECISION :: ax(3)
   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: f
   LOGICAL :: found

   dims1D = fenr*fenh
   ALLOCATE(f(fenr,fenh))

   IF(loadmode .NE. 1) THEN

      IF(.NOT. ALLOCATED(fev)) ALLOCATE(fev(3,fenr,fenh))
      fev = 0e0

      !Step 1: velocity in cartesian components, as sum of its components along longitude, radius and colatitude (c = 1,2,3)
      !multiplied by their directions (ax)
      DO c = 1, 3
         IF(c == 1) CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,f,'Nodes/V1',0)
         IF(c == 2) CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,f,'Nodes/V2',0)
         IF(c == 3) CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,f,'Nodes/V3',0)
         !$omp parallel do schedule(static) private(k,ax)
         DO n = 1, fenh
            IF(c == 1) ax = (/ -SIN(felon(n)),COS(felon(n)),0d0 /)
            IF(c == 2) ax = fen(:,n)
            IF(c == 3) ax = (/ COS(fecol(n))*COS(felon(n)),COS(fecol(n))*SIN(felon(n)),-SIN(fecol(n)) /)
            DO k = 1, fenr
               fev(:,k,n) = REAL(fev(:,k,n) + f(k,n)*ax,4)
            END DO
         END DO
         !$omp end parallel do
      END DO

      !Step 2: timestep, at most half of the shortest side of the elements next to each node
      dt = 1d30
      !$omp parallel do schedule(static) private(k) reduction(min:dt)
      DO n = 1, fenh
         DO k = 1, fenr
            dt = MIN(dt,fe_dtnode(k,n))
         END DO
      END DO
      !$omp end parallel do

      !Step 3: very high velocities at a few nodes (less than 1 in 5000) do not limit the timestep: up to 2 elements are
      !crossed there. Count how many nodes need each timestep between dt and 4*dt, then take the largest timestep that
      !satisfies all the nodes except those few
      ndt = 0 !Number of nodes that require a timestep of (1+i/100)*dt
      !$omp parallel do schedule(static) private(i,k) reduction(+:ndt)
      DO n = 1, fenh
         DO k = 1, fenr
            i = INT(MIN(300d0,(fe_dtnode(k,n)/dt-1d0)*100d0))
            ndt(i) = ndt(i) + 1
         END DO
      END DO
      !$omp end parallel do
      k = 0
      DO i = 0, 299
         k = k + ndt(i)
         IF(k > fenr*fenh/5000) EXIT
      END DO
      dt = dt*(1d0 + i/100d0)

   END IF

   !Step 4: temperature and pressure (Nodes/P or Nodes/Pr)
   IF(ptmod > 0 .AND. loadmode > 0) THEN
      IF(.NOT. ALLOCATED(fetk)) ALLOCATE(fetk(fenr,fenh),fepa(fenr,fenh))
      CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,f,'Nodes/Tk',0)
      fetk = REAL(MAX(0d0,f),4)
      CALL H5Lexists_f(file_id, 'Nodes/P', found, error)
      IF(found) CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,f,'Nodes/P',0)
      IF(.NOT. found) CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,f,'Nodes/Pr',0)
      fepa = REAL(MAX(0d0,f),4)
   END IF

   !Step 5: fraction of deformation accommodated by dislocation creep
   IF(fractdislmod > 0 .AND. loadmode > 1) THEN
      IF(.NOT. ALLOCATED(fefd)) ALLOCATE(fefd(fenr,fenh))
      CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,f,'Nodes/Fd',0)
      fefd = REAL(f,4)
      IF(MINVAL(f) < 0d0 .OR. MAXVAL(f) > 1d0) print *,'Fraction of disl. creep < 0 or > 1: min, max = ',MINVAL(f),MAXVAL(f)
   END IF

   DEALLOCATE(f)

   END SUBROUTINE fe_load

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! function FE_DTNODE, time to cross half of the shortest side of the     !!!
!!! elements next to a node                                                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   DOUBLE PRECISION FUNCTION fe_dtnode(k,n)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: k,n
   DOUBLE PRECISION :: vr,vh,h

   !Radial (vr) and horizontal (vh) velocity, and thinnest layer next to the node (h)
   vr = SUM(fev(:,k,n)*fen(:,n))
   vh = SQRT(MAX(0d0,SUM(DBLE(fev(:,k,n))**2)-vr**2))
   h = MIN(fer(MIN(k,fenr-1)+1)-fer(MIN(k,fenr-1)),fer(MAX(k-1,1)+1)-fer(MAX(k-1,1)))

   fe_dtnode = 1d30
   IF(vr /= 0d0) fe_dtnode = MIN(fe_dtnode,h/2d0/ABS(vr))
   IF(vh > 0d0) fe_dtnode = MIN(fe_dtnode,fehmin(n)*fer(k)/2d0/vh)

   END FUNCTION fe_dtnode

   END MODULE fegrid
