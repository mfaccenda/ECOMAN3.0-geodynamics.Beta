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

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Comparison with global tomography models (icosahedral grid)            !!!
!!!                                                                        !!!
!!! tomomod = 1: filter the fields of the Eulerian grid selected with      !!!
!!! dvpvsmod (dVp and dVs), radialmod and azimod, with the same units      !!!
!!! tomomod = 2: filter dVs (velocity selected with tomodvsmodel), radial  !!!
!!! and azimuthal anisotropy, and compare them with a tomography model     !!!
!!!                                                                        !!!
!!! At each depth, S-wave anomaly, radial and azimuthal anisotropy are     !!!
!!! filtered by keeping the spherical harmonic degrees up to tomolmax.     !!!
!!! Scalars: ordinary harmonics. Azimuthal anisotropy (2 psi terms):       !!!
!!! generalized harmonics, so that the result does not depend on the local !!!
!!! reference frame and there are no problems at the poles.                !!!
!!!                                                                        !!!
!!! The azimuthal anisotropy is stored as a complex number, with modulus = !!!
!!! amplitude and phase = 2 * angle (from East to North) of the fast       !!!
!!! direction. Directions at 180 degrees have then the same number, and the!!!
!!! numbers can be summed and averaged                                     !!!
!!!                                                                        !!!
!!! Steps of the subroutine tomography:                                    !!!
!!! 1) load the tomography model (tomomod = 2)                             !!!
!!! 2) depths and maximum degree allowed by the grid                       !!!
!!! 3) average of this model along the radius, around each depth           !!!
!!! 4) dVs, radial and azimuthal anisotropy of this model at each depth    !!!
!!! 5) the same for the tomography model, interpolated on the same nodes   !!!
!!! 6) filter both models by spherical harmonic degree                     !!!
!!! 7) correlation, amplitudes and angles between the two models (.txt)    !!!
!!! 8) save the filtered models for Paraview (.h5 and .xmf)                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE tomomodule

   IMPLICIT NONE

   INTEGER, PARAMETER :: ntab = 100000 !! intervals of the tables of the filters, in cos(distance)
   INTEGER :: nt !! nodes of the tomography model
   INTEGER :: nlont,nlatt,ndept !! dimensions of the regular grid (NetCDF files)
   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: lont,latt,dept
   ! coordinates of the regular grid (degrees, km), or depths of the text file
   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: xt
   ! unit vectors of the nodes of the text file

   CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Local East and North unit vectors                                      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PURE SUBROUTINE localframe(x,e,n)

   DOUBLE PRECISION, INTENT(IN) :: x(3)
   DOUBLE PRECISION, INTENT(OUT) :: e(3),n(3)
   DOUBLE PRECISION :: lon

   !East from the longitude ; North = x * East (vector product)
   lon = atan2(x(2),x(1))
   e = (/-sin(lon),cos(lon),0d0/)
   n = (/x(2)*e(3)-x(3)*e(2), x(3)*e(1)-x(1)*e(3), x(1)*e(2)-x(2)*e(1)/)

   END SUBROUTINE localframe

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Factor for the 2 psi terms carried from xj to xi along the great circle!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PURE FUNCTION carry(xi,ei,ni,xj,ej,nj) RESULT(f)

   DOUBLE PRECISION, INTENT(IN) :: xi(3),ei(3),ni(3),xj(3),ej(3),nj(3)
   DOUBLE PRECISION :: a,b,c,d,re,im,r
   COMPLEX(8) :: f

   !The direction of the great circle is a+ib in xj and c+id in xi, with respect to the local East and North. Along the great
   !circle a direction keeps a constant angle with it: from xj to xi its phase changes by the angle between a+ib and c+id
   a =  xi(1)*ej(1)+xi(2)*ej(2)+xi(3)*ej(3)
   b =  xi(1)*nj(1)+xi(2)*nj(2)+xi(3)*nj(3)
   c = -xj(1)*ei(1)-xj(2)*ei(2)-xj(3)*ei(3)
   d = -xj(1)*ni(1)-xj(2)*ni(2)-xj(3)*ni(3)
   !re + i*im = (c+id)*conjugate(a+ib). f is its square, with modulus 1: the phase of the 2 psi terms changes by 2 * angle
   re = c*a + d*b
   im = d*a - c*b
   r  = re*re + im*im
   !Same point, or opposite points: no change
   IF(r > 1d-26) THEN
      f = CMPLX((re*re-im*im)/r,2d0*re*im/r,8)
   ELSE
      f = (1d0,0d0)
   END IF

   END FUNCTION carry

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Area of the unit sphere around each node of the icosahedral grid       !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE nodearea(w)

   USE icogrid

   INTEGER :: t
   DOUBLE PRECISION :: w(nsico),a(3),b(3),c(3),v

   w = 0d0
   DO t=1,ntico
      a = xico(:,trico(1,t)) ; b = xico(:,trico(2,t)) ; c = xico(:,trico(3,t))
      !Area of the spherical triangle = solid angle, from the triple product of its nodes. One third to each node
      v = a(1)*(b(2)*c(3)-b(3)*c(2)) + a(2)*(b(3)*c(1)-b(1)*c(3)) + a(3)*(b(1)*c(2)-b(2)*c(1))
      v = 2d0*atan2(ABS(v),1d0+DOT_PRODUCT(a,b)+DOT_PRODUCT(b,c)+DOT_PRODUCT(c,a))/3d0
      w(trico(:,t)) = w(trico(:,t)) + v
   END DO

   END SUBROUTINE nodearea

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Keep the degrees up to lmax of ns scalar and ng 2 psi fields           !!!
!!!                                                                        !!!
!!! field(x) = sum over the nodes of K(distance)*area*field, where         !!!
!!! K = sum_l (2l+1)/(4 pi) d^l_ss, s = 0 for scalars, s = 2 for 2 psi     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE degreefilter(lmax,ns,ng,S,G)

   USE icogrid

   INTEGER, INTENT(IN) :: lmax,ns,ng
   DOUBLE PRECISION, INTENT(INOUT) :: S(ns,nsico)
   COMPLEX(8), INTENT(INOUT) :: G(ng,nsico)
   INTEGER :: i,j,k,l
   DOUBLE PRECISION :: m,t,p0,p1,p2,k0,k2,a,b,c,d,pi
   DOUBLE PRECISION :: S1(ns)
   COMPLEX(8) :: G1(ng),f
   DOUBLE PRECISION, ALLOCATABLE :: tab0(:),tab2(:),w(:),e(:,:),n(:,:),Sw(:,:)
   COMPLEX(8), ALLOCATABLE :: Gw(:,:)

   pi = acos(-1d0)
   ALLOCATE(tab0(0:ntab+1),tab2(0:ntab+1),w(nsico),e(3,nsico),n(3,nsico),Sw(ns,nsico),Gw(ng,nsico))

   !Step 1: tables of the filters. The kernels depend only on m = cosine of the distance between two nodes, and are computed
   !once for ntab+1 values of m, with the recurrence relations of the polynomials
   !$omp parallel do schedule(static) private(i,j,l,m,p0,p1,p2,a,b,c,d)
   DO i=0,ntab
      m = -1d0 + 2d0*i/ntab
      !Scalars: d^l_00 = Legendre polynomials P_l(m)
      p0 = 1d0 ; p1 = m
      tab0(i) = 1d0
      DO l=1,lmax
         tab0(i) = tab0(i) + (2*l+1)*p1
         p2 = ((2*l+1)*m*p1 - l*p0)/(l+1) ; p0 = p1 ; p1 = p2
      END DO
      !2 psi terms, from the degree 2: d^l_22 = ((1+m)/2)^2 P_(l-2)^(0,4)(m), with P Jacobi polynomials
      p0 = 1d0 ; p1 = 3d0*m - 2d0
      tab2(i) = 0d0
      IF(lmax >= 2) tab2(i) = 5d0
      DO l=3,lmax
         tab2(i) = tab2(i) + (2*l+1)*p1
         j = l-1 !degree of the next polynomial
         a = 2d0*j*(j+4)*(2*j+2)
         b = (2*j+3)*(DBLE(2*j+4)*(2*j+2)*m - 16d0)
         c = 2d0*(j-1)*(j+3)*(2*j+4)
         p2 = (b*p1 - c*p0)/a ; p0 = p1 ; p1 = p2
      END DO
      tab2(i) = tab2(i)*((1d0+m)/2d0)**2
   END DO
   !$omp end parallel do
   tab0 = tab0/(4d0*pi) ; tab2 = tab2/(4d0*pi)
   tab0(ntab+1) = tab0(ntab) ; tab2(ntab+1) = tab2(ntab)

   !Step 2: local frames, and fields multiplied by the area of the nodes
   CALL nodearea(w)
   DO i=1,nsico
      CALL localframe(xico(:,i),e(:,i),n(:,i))
      Sw(:,i) = S(:,i)*w(i)
      Gw(:,i) = G(:,i)*w(i)
   END DO

   !Step 3: the filtered value at node i is the sum over all the nodes j
   !$omp parallel do schedule(static) private(i,j,k,m,t,k0,k2,f,S1,G1)
   DO i=1,nsico
      S1 = 0d0 ; G1 = 0d0
      DO j=1,nsico
         m = xico(1,i)*xico(1,j) + xico(2,i)*xico(2,j) + xico(3,i)*xico(3,j)
         !Linear interpolation in the tables
         t = (MAX(-1d0,MIN(1d0,m)) + 1d0)*0.5d0*ntab
         k = INT(t) ; t = t - k
         k0 = tab0(k) + t*(tab0(k+1)-tab0(k))
         S1 = S1 + k0*Sw(:,j)
         IF(ng > 0) THEN
            k2 = tab2(k) + t*(tab2(k+1)-tab2(k))
            !The value of node j is first carried to the local frame of node i
            f = k2*carry(xico(:,i),e(:,i),n(:,i),xico(:,j),e(:,j),n(:,j))
            G1 = G1 + f*Gw(:,j)
         END IF
      END DO
      S(:,i) = S1
      G(:,i) = G1
   END DO
   !$omp end parallel do

   DEALLOCATE(tab0,tab2,w,e,n,Sw,Gw)

   END SUBROUTINE degreefilter

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! NetCDF-4 files (EMC) are HDF5 files: read a variable                   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE readnc(file_id,name,rank,buf,ok)

   USE hdf5

   INTEGER(HID_T), INTENT(IN) :: file_id
   CHARACTER(LEN=*), INTENT(IN) :: name
   INTEGER, INTENT(IN) :: rank
   DOUBLE PRECISION, ALLOCATABLE, INTENT(OUT) :: buf(:)
   LOGICAL, INTENT(OUT) :: ok
   INTEGER(HID_T) :: dset,space
   INTEGER(HSIZE_T) :: dims(8),maxdims(8)
   INTEGER :: error,r

   ok = .FALSE.
   !ok = .FALSE. when the variable is missing, or has a different number of dimensions, or cannot be read
   CALL H5Lexists_f(file_id,TRIM(name),ok,error)
   IF(.NOT. ok) RETURN
   CALL H5Dopen_f(file_id,TRIM(name),dset,error)
   CALL H5Dget_space_f(dset,space,error)
   CALL H5Sget_simple_extent_ndims_f(space,r,error)
   dims = 1
   ok = r == rank
   IF(ok) THEN
      CALL H5Sget_simple_extent_dims_f(space,dims(1:r),maxdims(1:r),error)
      ALLOCATE(buf(PRODUCT(dims(1:r))))
      CALL H5Dread_f(dset,H5T_NATIVE_DOUBLE,buf,dims(1:r),error)
      ok = error == 0
      IF(.NOT. ok) WRITE(*,'(a)') ' The HDF5 library cannot read this variable: it may have been built without gzip (zlib)'
   END IF
   CALL H5Sclose_f(space,error)
   CALL H5Dclose_f(dset,error)

   END SUBROUTINE readnc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Load the variables of the tomography model: tomo(nodes,depths,4)       !!!
!!! 1 = S-wave velocity, 2 = radial anisotropy, 3 = amplitude and          !!!
!!! 4 = direction of the azimuthal anisotropy. have = present or not       !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE loadtomo(tomo,have,ok)

   USE comvar, ONLY : tomofile,tomovs,tomoxi,tomoazi,tomophi,deg2rad
   USE hdf5

   DOUBLE PRECISION, ALLOCATABLE, INTENT(OUT) :: tomo(:,:,:)
   LOGICAL, INTENT(OUT) :: have(4),ok
   CHARACTER(200) :: names(4)
   CHARACTER(1000) :: line
   INTEGER :: i,j,k,n,ier,error,col(4),nobj,otype
   INTEGER(HID_T) :: file_id
   LOGICAL :: ishdf,ok1
   DOUBLE PRECISION :: v(50),z0,m
   DOUBLE PRECISION, ALLOCATABLE :: buf(:),tab(:,:)

   !Step 1: variables to be loaded. 'none' in the input file = not present
   names = (/tomovs,tomoxi,tomoazi,tomophi/)
   DO i=1,4
      have(i) = TRIM(names(i)) /= 'none'
   END DO
   !Both amplitude and direction are needed
   have(3:4) = have(3) .AND. have(4)
   ok = .FALSE.

   INQUIRE(file=TRIM(tomofile),exist=ok1)
   IF(.NOT. ok1) THEN
      WRITE(*,'(a,a)') ' WARNING : tomofile not found: ',TRIM(tomofile)
      RETURN
   END IF
   
   !Step 2: format of the file, NetCDF-4 (HDF5) or text. The error messages of HDF5 are switched off for this test
   CALL H5open_f(error)
   CALL H5Eset_auto_f(0,error)
   CALL H5Fis_hdf5_f(TRIM(tomofile),ishdf,error)
   CALL H5Eset_auto_f(1,error)

   IF(ishdf) THEN

      !Step 3a: NetCDF-4 file, with a regular grid in longitude, latitude and depth
      CALL H5Fopen_f(TRIM(tomofile),H5F_ACC_RDONLY_F,file_id,error)
      CALL readnc(file_id,'longitude',1,lont,ok1)
      IF(ok1) CALL readnc(file_id,'latitude',1,latt,ok1)
      IF(ok1) CALL readnc(file_id,'depth',1,dept,ok1)
      IF(.NOT. ok1) THEN
         WRITE(*,'(a)') ' WARNING : tomofile must contain longitude, latitude and depth'
         CALL H5Fclose_f(file_id,error)
         RETURN
      END IF
      nlont = SIZE(lont) ; nlatt = SIZE(latt) ; ndept = SIZE(dept)
      nt = nlont*nlatt
      !Check that the grid covers the whole Earth
      IF(nlont < 4 .OR. nlatt < 4) THEN
         WRITE(*,'(a)') ' WARNING : tomofile is not a global model'
         CALL H5Fclose_f(file_id,error)
         RETURN
      END IF
      IF(lont(nlont)-lont(1)+lont(2)-lont(1) < 359.9d0 .OR. ABS(latt(nlatt)-latt(1)) < 160d0) THEN
         WRITE(*,'(a)') ' WARNING : tomofile is not a global model'
         CALL H5Fclose_f(file_id,error)
         RETURN
      END IF

      ALLOCATE(tomo(nt,ndept,4))
      tomo = 0d0
      DO i=1,4
         IF(.NOT. have(i)) CYCLE
         !If a variable cannot be read, write the names of those present in the file
         CALL readnc(file_id,TRIM(names(i)),3,buf,ok1)
         IF(ok1) ok1 = SIZE(buf) == nt*ndept
         IF(.NOT. ok1) THEN
            WRITE(*,'(3a)',advance='no') ' WARNING : cannot read ',TRIM(names(i)),' in tomofile. Variables:'
            CALL h5gn_members_f(file_id,'/',nobj,error)
            DO j=0,nobj-1
               CALL h5gget_obj_info_idx_f(file_id,'/',j,line,otype,error)
               WRITE(*,'(1x,a)',advance='no') TRIM(line)
            END DO
            WRITE(*,*)
            CALL H5Fclose_f(file_id,error)
            RETURN
         END IF
         tomo(:,:,i) = RESHAPE(buf,(/nt,ndept/))
         DEALLOCATE(buf)
      END DO
      CALL H5Fclose_f(file_id,error)

   ELSE

      !Step 3b: text file: depth, longitude, latitude and other columns. The names are the numbers of the columns
      col = 0
      DO i=1,4
         IF(.NOT. have(i)) CYCLE
         READ(names(i),*,IOSTAT=ier) col(i)
         IF(ier /= 0 .OR. col(i) < 4 .OR. col(i) > 50) THEN
            WRITE(*,'(a)') ' WARNING : tomofile is a text file: tomovs, tomoxi, tomoazi, tomophi must be column numbers (from 4) or none'
            RETURN
         END IF
      END DO
      !Count the lines with data. Comments (#) and empty lines are skipped
      n = 0
      OPEN(21,file=TRIM(tomofile),status='old')
      DO
         READ(21,'(a)',IOSTAT=ier) line
         IF(ier /= 0) EXIT
         IF(INDEX(ADJUSTL(line),'#') /= 1 .AND. LEN_TRIM(line) > 0) n = n + 1
      END DO
      REWIND(21)
      !Read depth, longitude, latitude and the 4 variables
      ALLOCATE(tab(7,n))
      tab = 0d0
      j = 0
      DO WHILE(j < n)
         READ(21,'(a)') line
         IF(INDEX(ADJUSTL(line),'#') == 1 .OR. LEN_TRIM(line) == 0) CYCLE
         READ(line,*,IOSTAT=ier) v(1:MAX(3,MAXVAL(col)))
         IF(ier /= 0) THEN
            WRITE(*,'(2a)') ' WARNING : cannot read this line of tomofile: ',TRIM(line)
            CLOSE(21)
            RETURN
         END IF
         j = j + 1
         tab(1:3,j) = v(1:3)
         DO i=1,4
            IF(have(i)) tab(3+i,j) = v(col(i))
         END DO
      END DO
      CLOSE(21)
      !nt = lines with the first depth. The same nodes must be present at all depths
      z0 = tab(1,1)
      nt = 1
      DO WHILE(nt < n)
         IF(tab(1,nt+1) /= z0) EXIT
         nt = nt + 1
      END DO
      ndept = n/nt
      ok1 = ndept*nt == n
      IF(ok1) THEN
         DO k=2,ndept
            IF(ANY(ABS(tab(2:3,(k-1)*nt+1:k*nt)-tab(2:3,1:nt)) > 1d-3)) ok1 = .FALSE.
         END DO
      END IF
      IF(.NOT. ok1 .OR. nt < 100) THEN
         WRITE(*,'(a)') ' WARNING : tomofile must be ordered by depth, with the same nodes at all depths'
         RETURN
      END IF
      !nlont = 0: the nodes are not on a regular grid (see locatetomo)
      nlont = 0
      ALLOCATE(tomo(nt,ndept,4),dept(ndept),xt(3,nt))
      DO k=1,ndept
         dept(k) = tab(1,(k-1)*nt+1)
         DO i=1,4
            tomo(:,k,i) = tab(3+i,(k-1)*nt+1:k*nt)
         END DO
      END DO
      DO i=1,nt
         xt(1,i) = cos(tab(3,i)*deg2rad)*cos(tab(2,i)*deg2rad)
         xt(2,i) = cos(tab(3,i)*deg2rad)*sin(tab(2,i)*deg2rad)
         xt(3,i) = sin(tab(3,i)*deg2rad)
      END DO

   END IF

   IF(ANY(dept(2:ndept) < dept(1:ndept-1))) THEN
      WRITE(*,'(a)') ' WARNING : the depths of tomofile must be increasing'
      RETURN
   END IF

   !Step 4: missing values (99999, NaN): average of the same depth (0 for the azimuthal anisotropy)
   n = 0
   DO i=1,4
      IF(.NOT. have(i)) CYCLE
      DO k=1,ndept
         j = COUNT(ABS(tomo(:,k,i)) < 9d4)
         IF(j == nt) CYCLE
         n = MAX(n,nt-j)
         m = 0d0
         IF(i < 3 .AND. j > 0) m = SUM(tomo(:,k,i),mask=ABS(tomo(:,k,i)) < 9d4)/j
         WHERE(.NOT. ABS(tomo(:,k,i)) < 9d4) tomo(:,k,i) = m
      END DO
   END DO
   IF(n > 0) WRITE(*,'(a,i0,a,i0,a)') ' WARNING : tomofile has missing values (at most ',n,' of ',nt,' nodes at a depth), set to the average'

   ok = .TRUE.

   END SUBROUTINE loadtomo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Nodes of the tomography model around x and weights (linear interp.)    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE locatetomo(x,nod,w,xn)

   DOUBLE PRECISION, INTENT(IN) :: x(3)
   INTEGER, INTENT(OUT) :: nod(4)
   DOUBLE PRECISION, INTENT(OUT) :: w(4),xn(3,4)
   INTEGER :: i,j,i1,j1,k
   DOUBLE PRECISION :: lon,lat,a,b,d,r,dmax(3),lo(4),la(4)

   IF(nlont > 0) THEN

      !Regular grid: the 4 nodes of the cell that contains x. Beyond the last latitudes: value of the last latitude
      r = acos(-1d0)/180d0
      lon = atan2(x(2),x(1))/r ; lat = asin(MAX(-1d0,MIN(1d0,x(3))))/r
      lon = lont(1) + MODULO(lon-lont(1),360d0)
      !Cell along the longitude, i-i1, and position a inside it (0-1). The last cell closes the circle
      i = nlont
      DO WHILE(i > 1 .AND. lont(i) > lon)
         i = i - 1
      END DO
      i1 = i + 1 ; d = 0d0
      IF(i == nlont) THEN
         i1 = 1 ; d = 360d0
      END IF
      a = 0d0
      IF(lont(i1)+d-lont(i) > 1d-6) a = (lon-lont(i))/(lont(i1)+d-lont(i))
      !Cell along the latitude, j-j1, and position b. The latitudes can increase or decrease
      lat = MAX(MIN(latt(1),latt(nlatt)),MIN(MAX(latt(1),latt(nlatt)),lat))
      DO j=1,nlatt-2
         IF((lat-latt(j))*(lat-latt(j+1)) <= 0d0) EXIT
      END DO
      j1 = j + 1
      b = (lat-latt(j))/(latt(j1)-latt(j))
      !Nodes, weights and unit vectors of the nodes
      nod = (/i+(j-1)*nlont, i1+(j-1)*nlont, i+(j1-1)*nlont, i1+(j1-1)*nlont/)
      w = (/(1d0-a)*(1d0-b), a*(1d0-b), (1d0-a)*b, a*b/)
      lo = (/lont(i),lont(i1),lont(i),lont(i1)/)*r
      la = (/latt(j),latt(j),latt(j1),latt(j1)/)*r
      DO k=1,4
         xn(:,k) = (/cos(la(k))*cos(lo(k)),cos(la(k))*sin(lo(k)),sin(la(k))/)
      END DO

   ELSE

      !Scattered nodes: the three nearest ones
      dmax = -2d0 ; nod = 1
      DO i=1,nt
         d = x(1)*xt(1,i) + x(2)*xt(2,i) + x(3)*xt(3,i)
         IF(d <= dmax(3)) CYCLE
         IF(d > dmax(1)) THEN
            dmax(2:3) = dmax(1:2) ; nod(2:3) = nod(1:2) ; dmax(1) = d ; nod(1) = i
         ELSE IF(d > dmax(2)) THEN
            dmax(3) = dmax(2) ; nod(3) = nod(2) ; dmax(2) = d ; nod(2) = i
         ELSE
            dmax(3) = d ; nod(3) = i
         END IF
      END DO
      !Weights = barycentric coordinates in the spherical triangle of the 3 nodes. Outside of it the negative ones are set to 0
      xn = xt(:,nod)
      w(1) = triple(x,xn(:,2),xn(:,3))
      w(2) = triple(xn(:,1),x,xn(:,3))
      w(3) = triple(xn(:,1),xn(:,2),x)
      w(4) = 0d0
      d = triple(xn(:,1),xn(:,2),xn(:,3))
      IF(ABS(d) > 1d-12) w = MAX(0d0,w/d)
      IF(ABS(d) <= 1d-12 .OR. SUM(w) <= 0d0) w = (/1d0,0d0,0d0,0d0/)
      w = w/SUM(w)

   END IF

   CONTAINS

      !Triple product a.(b x c)
      PURE FUNCTION triple(a,b,c) RESULT(v)
      DOUBLE PRECISION, INTENT(IN) :: a(3),b(3),c(3)
      DOUBLE PRECISION :: v
      v = a(1)*(b(2)*c(3)-b(3)*c(2)) + a(2)*(b(3)*c(1)-b(1)*c(3)) + a(3)*(b(1)*c(2)-b(2)*c(1))
      END FUNCTION triple

   END SUBROUTINE locatetomo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Filter the model, and the tomography model if tomomod = 2, compare them!!!
!!! and save the results                                                   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE tomography(dt_str5,output_dir,dVp,dVs,E_chi)

   USE comvar, ONLY : tomomod,tomolmax,tomondep,tomodep,tomodvsmodel,velname,tomofile,Savn,Rhon,X2,nx21,nstepx2,n2last,i2last, &
                      deg2rad,timesum,vpvsmod,dvpvsmod,radialmod,azimod,fsen,ln_fse_min
   USE voigt21
   USE icogrid
   USE hdf5

   CHARACTER(LEN=*), INTENT(IN) :: dt_str5,output_dir
   !Fields of the Eulerian grid, allocated only if they are selected with dvpvsmod and radialmod
   DOUBLE PRECISION, ALLOCATABLE, INTENT(IN) :: dVp(:),dVs(:),E_chi(:)
   INTEGER :: i,j,k,l,n,nd,m,k1,k2,gi,ns,ng,nz,error,nod(4),dum(2),iv
   DOUBLE PRECISION :: rsurf,pi4,a,b,wz,Lp,Np,mean,meant,ang,wmin,z,dz1,dz2,w4(4),xn(3,4),ei(3),ni(3),ej(3),nj(3)
   DOUBLE PRECISION, ALLOCATABLE :: w(:),dep(:),lay(:,:),S(:,:),xyz(:,:),vec(:,:),dav(:)
   DOUBLE PRECISION, ALLOCATABLE :: tomo(:,:,:),res(:,:),xim(:,:)
   COMPLEX(8), ALLOCATABLE :: G(:,:),Gt(:)
   INTEGER, ALLOCATABLE :: con(:,:)
   LOGICAL :: have(4),ok
   LOGICAL :: leul,sel(3) !! leul = filter the fields of the Eulerian grid; sel = fields of this model: 1 = dVs, 2 = radial, 3 = azimuthal anisotropy
   CHARACTER(9) :: str(11)
   CHARACTER(500) :: fname
   CHARACTER(12), PARAMETER :: who(2) = (/'            ',' tomography '/)
   INTEGER(HID_T) :: file_id
   COMPLEX(8) :: f

   WRITE(*,'(a)') ' Filter the model by spherical harmonic degree, as in tomography models'
   WRITE(*,*)

   !Step 1: load the tomography model. nz = number of models: 1 = only this one, 2 = also the tomography
   n = nsico
   pi4 = 4d0*acos(-1d0)
   leul = tomomod == 1
   sel = .TRUE.
   IF(leul) THEN
      sel = (/ALLOCATED(dVs),ALLOCATED(E_chi),azimod > 0/)
      IF(.NOT. ANY(sel)) THEN
         WRITE(*,'(a)') ' WARNING : nothing to filter. Set vpvsmod and dvpvsmod, radialmod or azimod > 0'
         RETURN
      END IF
   END IF
   have = .FALSE.
   nz = 1
   IF(tomomod == 2) THEN
      CALL loadtomo(tomo,have,ok)
      IF(.NOT. ok) THEN
         WRITE(*,'(a)') ' WARNING : no comparison with tomofile. Only this model is filtered'
         have = .FALSE.
      ELSE
         nz = 2
      END IF
   END IF

   !Step 2: depths and maximum degree
   !Radius of the surface. Non-dimensional models: scaled to 6371 km
   rsurf = 6371d3
   IF(n2last < 1d5) rsurf = i2last

   !Depths inside the grid and inside the tomography model
   ALLOCATE(dep(tomondep))
   nd = 0
   DO i=1,tomondep
      z = rsurf*(1d0 - tomodep(i)/6371d0)
      ok = z >= X2(1) - 1d-6*rsurf .AND. z <= X2(nx21) + 1d-6*rsurf
      IF(nz == 2) ok = ok .AND. tomodep(i) >= dept(1) .AND. tomodep(i) <= dept(ndept)
      IF(.NOT. ok) THEN
         WRITE(*,'(a,f8.1,a)') ' WARNING : depth ',tomodep(i),' km is outside the grid or the tomography model. Skipped'
         CYCLE
      END IF
      nd = nd + 1
      dep(nd) = tomodep(i)
   END DO
   IF(nd == 0) RETURN

   !Horizontal resolution of the grid: at least 2 nodes in half wavelength
   l = tomolmax
   i = INT(pi4/4d0/(1.22d0*angico/nico)/2d0)
   IF(l > i) THEN
      WRITE(*,'(a,i0)') ' WARNING : tomolmax is too large for the node spacing. Set tomolmax = ',i
      l = i
   END IF

   !Scalars: 2 for each depth and model. 2 psi terms: 1 for each depth and model
   !Order in S and G: depths of this model, then depths of the tomography model. S(2k-1) = dVs, S(2k) = radial anisotropy
   !After them, dVp of this model (only if leul)
   !w = area of the nodes, with sum = 1: SUM(w*field) is the average on the sphere
   ns = 2*nd*nz ; ng = nd*nz
   IF(leul .AND. sel(1)) ns = ns + nd
   ALLOCATE(w(n),lay(nx21,nd),S(ns,n),G(ng,n),Gt(4),xim(nd,2),dav(nx21))
   CALL nodearea(w)
   w = w/SUM(w)
   S = 0d0 ; G = 0d0

   !Step 3: average of the model along the radius: weights decreasing linearly to 0 at the next depths
   DO k=1,nd
      dz1 = 0d0 ; dz2 = 0d0
      IF(k > 1)  dz1 = dep(k) - dep(k-1)
      IF(k < nd) dz2 = dep(k+1) - dep(k)
      IF(k == 1)  dz1 = dz2
      IF(k == nd) dz2 = dz1
      !At least the distance between the nodes, to have always a linear interpolation
      wmin = nstepx2/rsurf*6371d0
      dz1 = MAX(dz1,wmin) ; dz2 = MAX(dz2,wmin)
      DO j=1,nx21
         z = 6371d0*(1d0 - X2(j)/rsurf) - dep(k)
         IF(z < 0d0) lay(j,k) = MAX(0d0,1d0 + z/dz1)
         IF(z >= 0d0) lay(j,k) = MAX(0d0,1d0 - z/dz2)
      END DO
      lay(:,k) = lay(:,k)/SUM(lay(:,k))
   END DO

   !Step 4: model: S-wave velocity (m/s), N/L, G/L. Longitude -> 1, latitude -> 2, radius -> 3
   IF(leul) THEN
   !Fields of the Eulerian grid: dVp and dVs (%), radial anisotropy as in radialmod.
   !Azimuthal anisotropy only in the nodes that are sufficiently deformed, as in the azianis files
   !$omp parallel do schedule(static) private(i,j,k,gi,Lp,wz)
   DO i=1,n
      DO j=1,nx21
         IF(ALL(lay(j,:) == 0d0)) CYCLE
         gi = i + (j-1)*n
         Lp = 0.5d0*(Savn(v44,gi)+Savn(v55,gi))
         DO k=1,nd
            wz = lay(j,k)
            IF(sel(1)) S(2*k-1,i)  = S(2*k-1,i)  + wz*dVs(gi)
            IF(sel(1)) S(2*nd+k,i) = S(2*nd+k,i) + wz*dVp(gi)
            IF(sel(2)) S(2*k,i)    = S(2*k,i)    + wz*E_chi(gi)
            IF(sel(3) .AND. fsen(gi) >= ln_fse_min) &
               G(k,i) = G(k,i) + wz*100d0/Lp*CMPLX(0.5d0*(Savn(v55,gi)-Savn(v44,gi)),Savn(v45,gi),8)
         END DO
      END DO
   END DO
   !$omp end parallel do
   ELSE
   !dav = average S-wave velocity at each depth
   dav = 0d0
   DO j=1,nx21
      DO i=1,n
         gi = i + (j-1)*n
         dav(j) = dav(j) + w(i)*vsnode(gi)
      END DO
   END DO
   !$omp parallel do schedule(static) private(i,j,k,gi,Lp,Np,wz,a)
   DO i=1,n
      DO j=1,nx21
         IF(ALL(lay(j,:) == 0d0)) CYCLE
         gi = i + (j-1)*n
         !Moduli of the radially anisotropic medium with vertical symmetry axis (average over all the azimuths):
         !L = density*Vsv**2 ; N = density*Vsh**2
         Lp = 0.5d0*(Savn(v44,gi)+Savn(v55,gi))
         Np = 0.125d0*(Savn(v11,gi)+Savn(v22,gi)) - 0.25d0*Savn(v12,gi) + 0.5d0*Savn(v66,gi)
         a  = 100d0*(vsnode(gi)/dav(j) - 1d0)
         DO k=1,nd
            wz = lay(j,k)
            S(2*k-1,i) = S(2*k-1,i) + wz*a
            S(2*k,i)   = S(2*k,i)   + wz*100d0*(Np/Lp - 1d0)
            !Percentage of Vsv, peak to peak. Phase = 2 * angle from East
            !(real part Gc = (C55-C44)/2, imaginary part Gs = C45)
            G(k,i) = G(k,i) + wz*100d0/Lp*CMPLX(0.5d0*(Savn(v55,gi)-Savn(v44,gi)),Savn(v45,gi),8)
         END DO
      END DO
   END DO
   !$omp end parallel do
   END IF

   !Step 5: tomography model on the nodes of the icosahedral grid: linear interpolation
   IF(nz == 2) THEN
      !Azimuthal anisotropy: from amplitude and direction (degrees from North toward East) to a complex number
      !$omp parallel do schedule(static) private(i,j,k,k1,k2,m,iv,a,b,nod,w4,xn,ei,ni,ej,nj,f)
      DO i=1,n
         !Nodes of the tomography model around this node, and their weights
         CALL locatetomo(xico(:,i),nod,w4,xn)
         CALL localframe(xico(:,i),ei,ni)
         DO k=1,nd
            !Depths k1 and k2 of the tomography model above and below, and position b between them
            k1 = 1
            DO WHILE(k1 < ndept-1 .AND. dept(k1+1) < dep(k))
               k1 = k1 + 1
            END DO
            k2 = MIN(k1+1,ndept)
            b = 0d0
            IF(dept(k2) > dept(k1)) b = (dep(k)-dept(k1))/(dept(k2)-dept(k1))
            !Sum over the 4 nodes: S-wave velocity and radial anisotropy, then azimuthal anisotropy carried to this node
            DO m=1,4
               IF(w4(m) == 0d0) CYCLE
               DO iv=1,2
                  S(2*(nd+k)-2+iv,i) = S(2*(nd+k)-2+iv,i) + w4(m)*((1d0-b)*tomo(nod(m),k1,iv) + b*tomo(nod(m),k2,iv))
               END DO
               IF(have(3)) THEN
                  CALL localframe(xn(:,m),ej,nj)
                  f = carry(xico(:,i),ei,ni,xn(:,m),ej,nj)
                  a = 2d0*deg2rad
                  G(nd+k,i) = G(nd+k,i) + w4(m)*f*( &
                     (1d0-b)*tomo(nod(m),k1,3)*EXP(CMPLX(0d0,a*(90d0-tomo(nod(m),k1,4)),8)) + &
                          b *tomo(nod(m),k2,3)*EXP(CMPLX(0d0,a*(90d0-tomo(nod(m),k2,4)),8)))
               END IF
            END DO
         END DO
      END DO
      !$omp end parallel do
      !Velocities to anomalies (%), radial anisotropy to 100*(Vsh^2/Vsv^2 - 1). The type of the variable is understood from its
      !minimum: > 2 = velocity (km/s), 0.3-2 = ratio Vsh^2/Vsv^2, otherwise already in %
      DO k=nd+1,2*nd
         IF(have(2)) THEN
            a = MINVAL(S(2*k,:))
            !Vsh is given: needs also the absolute Vsv (tomodvsmodel = 3)
            IF(a > 2d0) THEN
               IF(have(1) .AND. tomodvsmodel == 3 .AND. MINVAL(S(2*k-1,:)) > 2d0) THEN
                  S(2*k,:) = 100d0*((S(2*k,:)/S(2*k-1,:))**2 - 1d0)
               ELSE
                  IF(k == nd+1) WRITE(*,'(a)') ' WARNING : tomoxi is a velocity (Vsh): tomovs must be the absolute Vsv. Not compared'
                  S(2*k,:) = 0d0 ; have(2) = .FALSE.
               END IF
            ELSE IF(a > 0.3d0) THEN
               S(2*k,:) = 100d0*(S(2*k,:) - 1d0)
            END IF
         END IF
         IF(have(1)) THEN
            IF(MINVAL(S(2*k-1,:)) > 2d0) THEN
               a = SUM(w*S(2*k-1,:))
               S(2*k-1,:) = 100d0*(S(2*k-1,:)/a - 1d0)
            END IF
         END IF
      END DO
      DEALLOCATE(tomo)
      IF(ALLOCATED(lont)) DEALLOCATE(lont,latt)
      IF(ALLOCATED(xt)) DEALLOCATE(xt)
      DEALLOCATE(dept)
   END IF

   !Step 6: filter all the fields together
   CALL degreefilter(l,ns,ng,S,G)

   !Anomalies with respect to the average of each depth. xim = average radial anisotropy
   DO m=1,nz
      DO k=1,nd
         i = 2*((m-1)*nd+k)
         !dvpvsmod = 2: anomalies with respect to a vertical profile, so their average is not 0
         IF(.NOT. (leul .AND. dvpvsmod == 2)) S(i-1,:) = S(i-1,:) - SUM(w*S(i-1,:))
         xim(k,m) = SUM(w*S(i,:))
      END DO
   END DO

   IF(leul .AND. sel(1) .AND. dvpvsmod /= 2) THEN
      DO k=1,nd
         S(2*nd+k,:) = S(2*nd+k,:) - SUM(w*S(2*nd+k,:))
      END DO
   END IF

   !Step 7: statistics, in the text file (j = 1) and on the screen (j = 2)
   fname = TRIM(output_dir)//'tomo'//dt_str5//'.txt'
   OPEN(21,file=fname,status='replace')
   IF(leul) THEN
      WRITE(21,'(a)') '# Fields of the Eulerian grid selected with dvpvsmod, radialmod and azimod, in the same units'
      IF(sel(1)) WRITE(21,'(2a)') '# dVs: ',TRIM(velname(MERGE(dvpvsmod,vpvsmod,dvpvsmod > 2)))
      IF(sel(2)) WRITE(21,'(2a)') '# xi: ',TRIM(MERGE('Vsh^2/Vsv^2        ','100*(Vsh/Vsv - 1)  ',radialmod == 1))
      IF(sel(3)) WRITE(21,'(a)')  '# azi: azimuthal anisotropy of Vsv, peak to peak (%)'
      WRITE(21,'(a)') '# rms at each depth (xi: without the average) and average of xi'
      DO j=1,2
         i = 21 ; IF(j == 2) i = 6
         WRITE(i,'(a,i0,a,i0,a)') '# Spherical harmonic degrees up to ',l,' (half wavelength ',NINT(pi4/4d0*6371d0/l),' km)'
         WRITE(i,'(a)') '#   depth  rms_dVp  rms_dVs   rms_xi  rms_azi   xi_ave'
      END DO
      DO k=1,nd
         str = '       - '
         IF(sel(1)) WRITE(str(1),'(f9.2)') rms(S(2*nd+k,:))
         IF(sel(1)) WRITE(str(2),'(f9.2)') rms(S(2*k-1,:))
         IF(sel(2)) WRITE(str(3),'(f9.3)') rms(S(2*k,:)-xim(k,1))
         IF(sel(3)) WRITE(str(4),'(f9.2)') SQRT(SUM(w*ABS(G(k,:))**2))
         IF(sel(2)) WRITE(str(5),'(f9.3)') xim(k,1)
         DO j=1,2
            i = 21 ; IF(j == 2) i = 6
            WRITE(i,'(f9.1,5a)') dep(k),str(1:5)
         END DO
      END DO
   ELSE
   DO j=1,2
      i = 21 ; IF(j == 2) i = 6
      IF(j == 1) THEN
         IF(nz == 1) WRITE(21,'(a)')  '# Tomography model: none'
         IF(nz == 2) WRITE(21,'(2a)') '# Tomography model: ',TRIM(tomofile)
         WRITE(21,'(a,a,a)') '# dVs: ',TRIM(velname(tomodvsmodel)),', relative to the average at each depth. xi = Vsh^2/Vsv^2 - 1. azi = azimuthal anisotropy of Vsv, peak to peak'
         WRITE(21,'(a)')    '# corr = correlation (xi: without the average); angle = mean angle between fast directions (deg),'
         WRITE(21,'(a)')    '# weighted by the amplitude of the tomography model (45 = random); rms and averages in %'
      END IF
      WRITE(i,'(a,i0,a,i0,a)') '# Spherical harmonic degrees up to ',l,' (half wavelength ',NINT(pi4/4d0*6371d0/l),' km)'
      WRITE(i,'(a)') '#   depth corr_dVs  corr_xi corr_azi    angle  rms_dVs   rms_xi  rms_azi   xi_ave | tomography: rms_dVs   rms_xi  rms_azi   xi_ave'
   END DO
   ALLOCATE(res(n,1))
   DO k=1,nd
      str = '       - '
      WRITE(str(5),'(f9.2)') rms(S(2*k-1,:))
      WRITE(str(6),'(f9.2)') rms(S(2*k,:)-xim(k,1))
      WRITE(str(7),'(f9.2)') SQRT(SUM(w*ABS(G(k,:))**2))
      WRITE(str(8),'(f9.2)') xim(k,1)
      IF(nz == 2) THEN
         m = nd + k
         IF(have(1)) THEN
            !Correlation = average of the product / product of the rms
            WRITE(str(1),'(f9.2)') SUM(w*S(2*k-1,:)*S(2*m-1,:))/(rms(S(2*k-1,:))*rms(S(2*m-1,:)))
            WRITE(str(9),'(f9.2)') rms(S(2*m-1,:))
         END IF
         IF(have(2)) THEN
            WRITE(str(2),'(f9.2)') SUM(w*(S(2*k,:)-xim(k,1))*(S(2*m,:)-xim(k,2)))/(rms(S(2*k,:)-xim(k,1))*rms(S(2*m,:)-xim(k,2)))
            WRITE(str(10),'(f9.2)') rms(S(2*m,:)-xim(k,2))
         END IF
         IF(have(3)) THEN
            !Azimuthal anisotropy: the real part of the product is the product of the amplitudes * cos(2*angle between them)
            a = SUM(w*DBLE(G(k,:)*CONJG(G(m,:))))/SQRT(SUM(w*ABS(G(k,:))**2)*SUM(w*ABS(G(m,:))**2))
            WRITE(str(3),'(f9.2)') a
            WRITE(str(4),'(f9.1)') SUM(w*ABS(G(m,:))*angle(G(k,:),G(m,:)))/SUM(w*ABS(G(m,:)))
            WRITE(str(11),'(f9.2)') SQRT(SUM(w*ABS(G(m,:))**2))
         END IF
      END IF
      DO j=1,2
         i = 21 ; IF(j == 2) i = 6
         WRITE(i,'(f9.1,8a,a,3a,a)',advance='no') dep(k),str(1:8),' |            ',str(9:11)
         IF(have(2)) THEN
            WRITE(i,'(f9.2)') xim(k,2)
         ELSE
            WRITE(i,'(a)') '       - '
         END IF
      END DO
   END DO
   DEALLOCATE(res)
   END IF
   CLOSE(21)
   WRITE(*,*)

   !Step 8: save the filtered fields on spheres at all depths: use the filter Threshold with Depth in Paraview to plot one of them
   ALLOCATE(con(3,ntico*nd),xyz(3,n*nd),vec(3,n*nd))
   DO k=1,nd
      con(:,(k-1)*ntico+1:k*ntico) = trico + (k-1)*n - 1
      xyz(:,(k-1)*n+1:k*n) = xico*rsurf*(1d0-dep(k)/6371d0)
   END DO
   fname = TRIM(output_dir)//'tomo'//dt_str5//'.h5'
   CALL H5open_f(error)
   !Grid in the HDF5 file, and description of the file for Paraview (.xmf)
   CALL H5Fcreate_f(fname,H5F_ACC_TRUNC_F,file_id,error)
   dum = (/3,ntico*nd/)
   CALL save_connectivity(file_id,dum,con,'connectivity')
   dum = (/3,n*nd/)
   CALL save_single(2,file_id,dum,xyz,'vertices')
   OPEN(19,file=TRIM(output_dir)//'XDMF.tomo'//dt_str5//'.xmf',status='replace')
   WRITE(19,'(a)') '<?xml version="1.0" ?>'
   WRITE(19,'(a)') '<Xdmf xmlns:xi="http://www.w3.org/2001/XInclude" Version="2.0">'
   WRITE(19,'(a)') ' <Domain>'
   WRITE(19,'(a)') '   <Grid Name="Filtered models" >'
   WRITE(19,'(a,1PE12.4,a)') '      <Time Value="',timesum,'" />'
   WRITE(19,'(a,i0,a)') '      <Topology Type="Triangle" NumberOfElements="',ntico*nd,'">'
   WRITE(19,'(a,i0,3a)') '         <DataItem Format="HDF" DataType="Int" Dimensions="',ntico*nd,' 3">tomo',dt_str5,'.h5:/connectivity</DataItem>'
   WRITE(19,'(a)') '      </Topology>'
   WRITE(19,'(a)') '      <Geometry Type="XYZ">'
   WRITE(19,'(a,i0,3a)') '         <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',n*nd,' 3">tomo',dt_str5,'.h5:/vertices</DataItem>'
   WRITE(19,'(a)') '      </Geometry>'

   DO k=1,nd
      !(k-1)*n+1:k*n = nodes of the depth k
      vec(1,(k-1)*n+1:k*n) = dep(k)
   END DO
   CALL savefield('Depth',1)
   IF(leul .AND. sel(1)) THEN
      DO k=1,nd
         vec(1,(k-1)*n+1:k*n) = S(2*nd+k,:)
      END DO
      CALL savefield('dVp',1)
   END IF
   DO m=1,nz
      IF(MERGE(sel(1),have(1),m == 1)) THEN
         DO k=1,nd
            vec(1,(k-1)*n+1:k*n) = S(2*((m-1)*nd+k)-1,:)
         END DO
         CALL savefield('dVs'//TRIM(who(m)),1)
      END IF
      IF(MERGE(sel(2),have(2),m == 1)) THEN
         DO k=1,nd
            vec(1,(k-1)*n+1:k*n) = S(2*((m-1)*nd+k),:)
         END DO
         CALL savefield('Radial Anisotropy'//TRIM(who(m)),1)
      END IF
      IF(MERGE(sel(3),have(3),m == 1)) THEN
         DO k=1,nd
            DO i=1,n
               CALL localframe(xico(:,i),ei,ni)
               !From the complex number to a vector: length = amplitude, angle from East = phase/2
               f = G((m-1)*nd+k,i)
               a = 0.5d0*atan2(AIMAG(f),DBLE(f))
               vec(:,(k-1)*n+i) = ABS(f)*(cos(a)*ei + sin(a)*ni)
            END DO
         END DO
         CALL savefield('Azimuthal Anisotropy'//TRIM(who(m)),3)
      END IF
   END DO
   IF(have(3)) THEN
      DO k=1,nd
         vec(1,(k-1)*n+1:k*n) = angle(G(k,:),G(nd+k,:))
      END DO
      CALL savefield('Angle between fast directions',1)
   END IF

   WRITE(19,'(a)') '   </Grid>'
   WRITE(19,'(a)') ' </Domain>'
   WRITE(19,'(a)') '</Xdmf>'
   CLOSE(19)
   CALL H5Fclose_f(file_id,error)
   CALL H5close_f(error)

   DEALLOCATE(w,lay,S,G,Gt,xim,dav,dep,con,xyz,vec)

   CONTAINS

      !S-wave velocity of a node of the grid: Vsv (tomodvsmodel = 3), Vsh (4) or Voigt average (5)
      PURE FUNCTION vsnode(gi) RESULT(v)
      INTEGER, INTENT(IN) :: gi
      DOUBLE PRECISION :: v,n
      !L and N: S-wave moduli for Vsv and Vsh
      v = 0.5d0*(Savn(v44,gi)+Savn(v55,gi))
      n = 0.125d0*(Savn(v11,gi)+Savn(v22,gi)) - 0.25d0*Savn(v12,gi) + 0.5d0*Savn(v66,gi)
      IF(tomodvsmodel == 4) v = n
      IF(tomodvsmodel == 5) v = (2d0*v + n)/3d0
      v = SQRT(v*1d9/Rhon(gi))
      END FUNCTION vsnode

      !Root mean square on the sphere
      PURE FUNCTION rms(v) RESULT(r)
      DOUBLE PRECISION, INTENT(IN) :: v(:)
      DOUBLE PRECISION :: r
      r = SQRT(SUM(w*v**2))
      END FUNCTION rms

      !Angle between two fast directions (0-90 degrees) = half of the difference of phase
      ELEMENTAL FUNCTION angle(g1,g2) RESULT(r)
      COMPLEX(8), INTENT(IN) :: g1,g2
      DOUBLE PRECISION :: r
      COMPLEX(8) :: h
      h = g1*CONJG(g2)
      r = 0.5d0*ABS(atan2(AIMAG(h),DBLE(h)))*180d0/acos(-1d0)
      END FUNCTION angle

      !Save vec in the HDF5 file and describe it in the .xmf file. nc = number of components
      SUBROUTINE savefield(name,nc)
      CHARACTER(LEN=*), INTENT(IN) :: name
      INTEGER, INTENT(IN) :: nc
      CHARACTER(LEN(name)) :: dset
      INTEGER :: ii,d2(2)
      !No blanks in the names of the datasets
      dset = name
      DO ii=1,LEN(name)
         IF(dset(ii:ii) == ' ') dset(ii:ii) = '_'
      END DO
      IF(nc == 1) THEN
         d2(1) = n*nd
         CALL save_single(1,file_id,d2(1:1),vec(1,:),dset)
         WRITE(19,'(3a)') '      <Attribute Type="Scalar" Center="Node" Name="',name,'">'
         WRITE(19,'(a,i0,5a)') '         <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',n*nd,' 1">tomo',dt_str5,'.h5:/',dset,'</DataItem>'
      ELSE
         d2 = (/3,n*nd/)
         CALL save_single(2,file_id,d2,vec,dset)
         WRITE(19,'(3a)') '      <Attribute Type="Vector" Center="Node" Name="',name,'">'
         WRITE(19,'(a,i0,5a)') '         <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',n*nd,' 3">tomo',dt_str5,'.h5:/',dset,'</DataItem>'
      END IF
      WRITE(19,'(a)') '      </Attribute>'
      END SUBROUTINE savefield

   END SUBROUTINE tomography

   END MODULE tomomodule
