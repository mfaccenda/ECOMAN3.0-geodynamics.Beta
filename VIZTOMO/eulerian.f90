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

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine eulerian_output, saving Vp,Vs,dVp,dVs,radial & azimuthal anisi, etc. !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE eulerian_output(dt_str5,cijkl_dir,output_dir)

USE comvar
USE voigt21
USE icogrid
USE tomomodule, ONLY : tomography
USE hdf5   

IMPLICIT NONE

INTEGER :: i,j,k,i1,i2,i3,m,m1,gi,giref,gijk,ijk,x,y,z,t,yyy
INTEGER :: yc,zc,dum_int(3),azinum,flag,nxin(5),ncn
DOUBLE PRECISION, DIMENSION (3) :: n1,n2,n3,phi_a   
DOUBLE PRECISION, DIMENSION (3,3) :: acs
DOUBLE PRECISION, DIMENSION (3,3,3,3) :: cijkl
DOUBLE PRECISION :: PwaveMod,SwaveMod,Nparam,Lparam,Gc,Gs,G3D,phi,lr,cr,sfact
DOUBLE PRECISION :: perca,percanis,perchexa,perctetra,percortho,percmono,perctri
DOUBLE PRECISION :: xx,yy,zz,phi1,theta,phi2,azi(3)
DOUBLE PRECISION :: Vp01,Vp02,Vs01,Vs02,ro1,ro2,reflPP,reflSS,reflPS
DOUBLE PRECISION :: Pcritangle,x1sc,x3sc
DOUBLE PRECISION :: a,b,c,d,E1,F,G1,H,D1,p,k1,k2,j1,j2
!Buffers
INTEGER, DIMENSION(:), ALLOCATABLE :: idx
INTEGER, DIMENSION(:,:), ALLOCATABLE :: connectivity 
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: dVp,dVs,Vp,Vs,E_chi,G,Vpref,Vsref,Rhoref,Rhon0,fsen0,depth
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Rpp,Rps,Tpp,Tps,ERpp,ERps,ETpp,ETps
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: vertices,azimuthal,xyz,TIaxis 
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Savref

!PSI 
INTEGER :: ii2,ii3,num_nodes_in_longitude, num_nodes_in_latitude, num_nodes_in_radial,tf_density_normalized
DOUBLE PRECISION :: model_radius_km, long_origin_deg, lat_origin_deg, rotation_from_north_deg
DOUBLE PRECISION :: dlon_deg, dlat_deg, delevation_km
DOUBLE PRECISION :: midlon,midlat,middepth,X1s,X2s,X3s
DOUBLE PRECISION, DIMENSION (6,6) :: C6,Savn0
!Weights of the nodes in the averages at each depth
DOUBLE PRECISION :: wtot
DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: wref
!Lines of the text files
INTEGER :: n
CHARACTER (260), DIMENSION(:), ALLOCATABLE :: line1
CHARACTER (350), DIMENSION(:), ALLOCATABLE :: line2

CHARACTER (500) :: filename,filenamexmf
CHARACTER (len=*) :: cijkl_dir,output_dir
CHARACTER (len(trim(cijkl_dir))) :: str1
CHARACTER (len(trim(output_dir))) :: str2
CHARACTER (5) :: dt_str5
INTEGER(HID_T)  :: file_id, group_id, dataspace_id, dataset_id, attr_id, dcpl,memtype ! Handles
INTEGER     ::   error  ! Error flag
   
str1=trim(cijkl_dir)
str2=trim(output_dir)

!Global models: a single icosahedral grid instead of the Yin-Yang grids.
!nx11 = number of nodes on the sphere, nx31 = 1
nxin = (/nx11,nx31,nx1ref,nx3ref,nx21/)
icomod = 0
IF(yinyang == 2 .AND. icofact > 0d0) icomod = 1
IF(icomod == 1) THEN
   yinyang = 1
   !Nodes along the radius: not closer than the aggregates
   i = INT((n2last-n2first)/mx2stp + 1d-6) + 1
   IF(nx21 > MAX(2,i)) THEN
      nx21 = MAX(2,i)
      WRITE(*,"(a,i0)") ' Radial node spacing smaller than that of the aggregates: nx21 reduced to ',nx21
      WRITE(*,*)
   END IF
   IF(reflectmod /= 0 .OR. specfem3Dmod > 0 .OR. psitomomod > 0) THEN
      WRITE(*,"(a)") ' WARNING : reflectmod, specfem3Dmod and psitomomod are not available for the icosahedral grid. Set to 0'
      reflectmod = 0 ; specfem3Dmod = 0 ; psitomomod = 0
   END IF
END IF

yyy=yinyang

IF(nx11 < 2) nx11 = 2 
IF(nx21 < 2) nx21 = 2 
IF(dimensions == 3 .AND. nx31 < 2) nx31 = 2 

! Define velocity model grid where to interpolate Sav and rho
! The grid spacing should be >= to initial aggregate spacing set in DREX
nstepx1=(n1last-n1first)/(nx11 - 1)
nstepx2=(n2last-n2first)/(nx21 - 1)
nstepx3=(n3last-n3first)/(nx31 - 1)
    
nodenum=nx11*nx21*nx31
cellnum=(nx11-1)*(nx21-1)*(nx31-1)
!Check for the 3rd dimension in 2D models
IF(dimensions == 2 .AND. replicateZmod == 0) THEN
   nx31 = 1 ; nx3ref = 1
   nstepx3 = 0d0
   n3first = pi/2.0 !Set 2D model on the equatorial plane
   nodenum=nx11*nx21*nx31
   cellnum=(nx11-1)*(nx21-1)
END IF
IF(dimensions == 2 .AND. replicateZmod > 0 .AND. nx31 == 1) THEN
   print *,'ReplicateZmod active, but nx31 is 1. Increase nx31'
   stop
END IF

IF(icomod == 1) THEN
   !Horizontal spacing of the nodes >= icofact * spacing of the aggregates in all the grid
   CALL buildico(MAX(1,INT(angico*n2first/(icofact*MAX(mx1stp,mx3stp)) + 1d-6)))
   !Node nearest to the reference profile
   phi = n1first + (nx1ref-1)*nstepx1 ; theta = n3first + (nx3ref-1)*nstepx3
   nx1ref = MAXLOC(sin(theta)*cos(phi)*xico(1,:) + sin(theta)*sin(phi)*xico(2,:) + cos(theta)*xico(3,:),1)
   nx3ref = 1
   nx11 = nsico ; nx31 = 1
   nodenum = nx11*nx21
   cellnum = ntico*(nx21-1)
END IF

IF(nodenum > 16777216) write(*,"(a,i10,a)"),' WARNING : nodenum = ',nodenum,' > 2^24 = 16777216. There is an issue with Paraview reading grids with such a large number of nodes from HDF5 files. Decrease the grid resolution' 

!Allocate arrays
ALLOCATE(Savn(21,nodenum*yyy),Rhon(nodenum*yyy),fsen(nodenum*yyy))
ALLOCATE(X1(nx11),X2(nx21),X3(MERGE(nx11,nx31,icomod == 1)))

!Grid coordinates
IF(icomod == 1) THEN
   X1 = atan2(xico(2,:),xico(1,:))
   X3 = acos(MAX(-1d0,MIN(1d0,xico(3,:))))
ELSE
   DO i=1,nx11
      X1(i)=n1first + (i-1)*nstepx1
   END DO
   n1last = X1(nx11)
   DO i=1,nx31
      X3(i)=n3first + (i-1)*nstepx3
   END DO
   n3last = X3(nx31)
END IF

DO i=1,nx21
   X2(i)=n2first + (i-1)*nstepx2
END DO
n2last = X2(nx21)

!Check Eulerian grid if compatible with DREX_S model
IF(cartspher == 1 .AND. nstepx1 < mx1stp)  WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : nstepx1 = ',nstepx1,' < mx1stp = ',mx1stp,'. Decrease nx11'
IF(cartspher == 2 .AND. icomod == 0 .AND. nstepx1*X2(1)*sin(MINVAL(X3)) < mx1stp)  WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : nstepx1 = ',nstepx1*X2(1)*sin(MINVAL(X3)),' < mx1stp = ',mx1stp,'. Decrease nx11'
IF(nstepx2 < mx2stp) WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : nstepx2 = ',nstepx2,' < mx2stp = ',mx2stp,'. Decrease nx21'
IF(reflectmod /= -1 .AND. n1first < i1first*0.9999 .AND. icomod == 0) WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : n1first = ',n1first,' < i1first = ',i1first,'. Set n1first >= i1first'
IF(reflectmod /=  1 .AND. n1last  > i1last*1.0001 .AND. icomod == 0) WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : n1last  = ',n1last ,' > i1last  = ',i1last ,'. Set n1last  >= i1last '
IF(n2first < i2first*0.9999) WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : n2first = ',n2first,' < i2first = ',i2first,'. Set n2first >= i2first'
IF(n2last  > i2last*1.0001 ) WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : n2last  = ',n2last ,' > i2last  = ',i2last ,'. Set n2last  >= i2last '

IF(dimensions == 3 .AND. icomod == 0) THEN
   IF(cartspher == 1 .AND. nstepx3 < mx3stp*0.9999)  WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : nstepx3 = ',nstepx3,' < mx3stp = ',mx3stp,'. Decrease nx31'
   IF(cartspher == 2 .AND. nstepx3*X2(1) < mx3stp*0.9999)  WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : nstepx3 = ',nstepx3*X2(1),' < mx3stp = ',mx3stp,'. Decrease nx31'
   IF(reflectmod /= -3 .AND. n3first < i3first*0.9999) WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : n3first = ',n3first,' < i3first = ',i3first,'. Set n3first >= i3first'
   IF(reflectmod /=  3 .AND. n3last  > i3last*1.0001 ) WRITE(*,"(a,f12.4,a,f12.4,a)"),' WARNING : n3last  = ',n3last ,' > i3last  = ',i3last ,'. Set n3last  >= i3last '
   IF(reflectmod /=  0 .AND. yinyang == 2) THEN 
      WRITE(*,"(a)"),' WARNING : YIN-YANG grid ACTIVE!. Set reflectmod = 0'
      reflectmod = 0
   END IF
END IF

!Print grid infos
if(cartspher==1) then
   write(*,'(a,i0,a,i0,a,i0)',advance='no') ' Tomographic grid with number of nodes: X = ',nx11,', Y = ',nx21,', Z = ',nx31
   write(*,'(a,i0)') ', Number of cells = ',cellnum 
   print *
   write(*,'(a)') ' Domain size is:'
   write(*,'(a,f12.4,a,f12.4,a)') ' X min = ',n1first/1d3,'; X max = ',n1last/1d3,' (km)'
   write(*,'(a,f12.4,a,f12.4,a)') ' Y min = ',n2first/1d3,'; Y max = ',n2last/1d3,' (km)'
   write(*,'(a,f12.4,a,f12.4,a)') ' Z min = ',n3first/1d3,'; Z max = ',n3last/1d3,' (km)'
   print *
end if
if(icomod==1) then
   write(*,'(a,i0,a,i0)',advance='no') ' Icosahedral grid with number of nodes: Sphere = ',nx11,', Depth = ',nx21
   write(*,'(a,i0)') ', Number of cells = ',cellnum 
   print *
   write(*,'(a,f8.3,a,f8.3,a)') ' Horizontal spacing: ',angico/nico/deg2rad,' (min) to ',1.22d0*angico/nico/deg2rad,' (max) degrees'
   write(*,'(a,1PE11.4,a,1PE11.4)') ' Minimum spacing at the bottom of the grid = ',angico/nico*n2first,'; aggregates = ',MAX(mx1stp,mx3stp)
   write(*,'(a,1PE11.4,a,1PE11.4)') ' Radial spacing = ',nstepx2,'; aggregates = ',mx2stp
   write(*,'(a,f10.2,a,f10.2,a)') ' Radius min = ',n2first/1d3,    '; Radius max = ',n2last/1d3,' (km)'
   print *
else if(cartspher==2) then
   write(*,'(a,i0,a,i0,a,i0)',advance='no') ' Tomographic grid with number of nodes: Long = ',nx11,', Depth = ',nx21,', Colat = ',nx31
   write(*,'(a,i0)') ', Number of cells = ',cellnum 
   print *
   write(*,'(a)') ' Domain size is:'
   write(*,'(a,f10.2,a,f10.2,a)') ' Long   min = ',n1first/deg2rad,'; Long   max = ',n1last/deg2rad,' (deg)'
   write(*,'(a,f10.2,a,f10.2,a)') ' Radius min = ',n2first/1d3,    '; Radius max = ',n2last/1d3,' (km)'
   write(*,'(a,f10.2,a,f10.2,a)') ' Colat  min = ',n3first/deg2rad,'; Colat  max = ',n3last/deg2rad,' (deg)'
   print *

   if(yinyang==2) then
      print *,'YIN-YANG grids ACTIVE!' 
      print *
   end if

end if

!Rotate elastic tensors in local/radial reference frame       
IF(cartspher == 2) THEN

   !$omp parallel & 
   !$omp shared(Sav,mx1,mx3,mYY) &
   !$omp private(m,phi1,theta,phi2,acs,lr,cr) &    
   !$omp firstprivate(pi,marknum)
   !$omp do schedule(guided,8)
   DO m = 1,marknum

      !phi2 : rotate toward -Y axis
      !theta: rotate toward Z axis (negative rotation around the X-axis
      !as it is anticlock-wise when looking toward +X direction)
      !(Phi -> X; Theta -> -Y; Radial -> Z)
      !
      !       Z (R)    
      !         |   
      !         |  / -X 
      !         | /
      ! -Y______|/______ Y 
      ! (Theta) /
      !        /   
      !       /   
      !      / X (Phi)   
      !
      phi1 = 0d0 ; theta = -mx3(m) ; phi2 = -mx1(m) - pi*0.5d0
      IF(mYY(m) == 2) THEN
         CALL yin2yang(mx1(m),mx3(m),lr,cr)
         theta = -cr ; phi2 = -lr - pi*0.5d0
      END IF

      !Transform Euler angles into direction cosine matrix
      !Extrinsic rotations in this order : phi2 -> theta -> phi1
      CALL rotmatrixZXZ(phi1,theta,phi2,acs)

      !Rotate with respect to local reference frame
      CALL rot21(Sav(:,m),acs)

   END DO
   !$omp end do
   !$omp end parallel

END IF


!!! Interpolate aggregates elastic tensor to the tomographic model grid by (bi-/tri-)linear interpolation
IF(icomod == 1) THEN
   CALL mark2ico
ELSE
   CALL mark2node
END IF

!The aggregates are not used anymore: free memory for the grid
DEALLOCATE(mx1,mx2,mx3,mYY,rho,ln_fse,Sav)

x=1
y=nx11
z=nx11*nx21
yc=nx11-1
zc=(nx11-1)*(nx21-1)

!Replicate along Z (Colat) direction
IF(dimensions == 2 .AND. replicateZmod > 0 .AND. nx31 > 1) THEN

   ALLOCATE(Sav0(21,z),Rhon0(z),fsen0(z))

   !Save 2D reference plane
   DO i2=1,nx21
   DO i1=1,nx11
      gi   = i1 + (i2-1)*y 
      Rhon0(gi) = Rhon(gi)
      fsen0(gi) = fsen(gi)
      Sav0(:,gi) = Savn(:,gi)
   END DO;END DO

   !$omp parallel & 
   !$omp shared(Savn,Rhon,fsen,Sav0,Rhon0,fsen0,X3) &
   !$omp private(i1,i2,i3,gi,gijk,phi1,theta,phi2,acs) &    
   !$omp firstprivate(cartspher,pi,x,y,z,nx11,nx21,nx31,i1first,i1last,i3first,i3last)
   !$omp do schedule(guided,8)
   DO i2=1,nx21
   DO i1=1,nx11
      gi   = i1 + (i2-1)*y 
      DO i3=1,nx31

         gijk = i1 + (i2-1)*y + (i3-1)*z

         Rhon(gijk) = Rhon0(gi)
         fsen(gijk) = fsen0(gi)
         Savn(:,gijk) = Sav0(:,gi)

      END DO
   END DO;END DO
   !$omp end do
   !$omp end parallel
  
   DEALLOCATE(Sav0,Rhon0,fsen0)

END IF
!END Replicate along Z (Colat) direction

!!! Reflect aggregates
IF(reflectmod /= 0) THEN

   acs = 0d0 
   acs(1,1) = 1d0; acs(2,2) = 1d0; acs(3,3) = 1d0 
   IF(ABS(reflectmod) == 1) acs(1,1) =-1 !Reflect with respect to plane normal to x1
   !Reflect with respect to plane normal to x3
   !In spherical coordinates change acs(2,2) because tensors are rotated in local coordinates
   IF(ABS(reflectmod) == 3 .AND. cartspher == 1) acs(3,3) =-1
   IF(ABS(reflectmod) == 3 .AND. cartspher == 2) acs(2,2) =-1

   !$omp parallel & 
   !$omp shared(Savn,Rhon,fsen,X1,X3) &
   !$omp private(i1,i2,i3,gi,gijk,flag) &    
   !$omp firstprivate(reflectmod,acs,x,y,z,nx11,nx21,nx31,i1first,i1last,i3first,i3last)
   !$omp do collapse(2) schedule(guided)
   DO i3=1,nx31
   DO i2=1,nx21
   DO i1=1,nx11

      flag = 0
      IF      (reflectmod ==-1 .AND. X1(i1) < i1first) THEN
         gi   = i1 + (i2-1)*y + (i3-1)*z 
         gijk = nx11 - (i1-1) + (i2-1)*y + (i3-1)*z
         flag = 1
      ELSE IF (reflectmod == 1 .AND. X1(i1) < i1last ) THEN
         gijk = i1 + (i2-1)*y + (i3-1)*z 
         gi   = nx11 - (i1-1) + (i2-1)*y + (i3-1)*z
         flag = 1
      ELSE IF (reflectmod ==-3 .AND. X3(i3) < i3first) THEN
         gi   = i1 + (i2-1)*y + (i3-1)*z 
         gijk = i1 + (i2-1)*y + (nx31-i3)*z
         flag = 1
      ELSE IF (reflectmod == 3 .AND. X3(i3) < i3last ) THEN
         gijk = i1 + (i2-1)*y + (i3-1)*z 
         gi   = i1 + (i2-1)*y + (nx31-i3)*z
         flag = 1
      END IF          
 
      IF(flag /=0 ) THEN
         Rhon(gi) = Rhon(gijk)
         fsen(gi) = fsen(gijk)
         !Mirror elastic tensor
         Savn(:,gi) = Savn(:,gijk)
         CALL rot21(Savn(:,gi),acs)
      END IF

   END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

END IF
!END Reflect aggregates

!Weights of the nodes in the averages at each depth.
!Yin-Yang grids: area of the node, 0 for the nodes of the Yang grid falling in the Yin grid domain
ALLOCATE(wref(nx11,nx31,yinyang))
wref = 1d0
IF(yinyang == 2) THEN
   DO i3=1,nx31
   DO i1=1,nx11
      wref(i1,i3,:) = sin(X3(i3))
      CALL yin2yang(X1(i1),X3(i3),lr,cr)
      IF(lr>X1(1) .AND. lr<X1(nx11) .AND. cr>X3(1) .AND. cr<X3(nx31)) wref(i1,i3,2) = 0d0
   END DO
   END DO
END IF

!Find the average density and elastic tensor at each depth
ALLOCATE(Rhoref(nx21),Vpref(nx21),Vsref(nx21),Savref(21,nx21))

!$omp parallel do schedule(static) private(yyy,i1,i2,i3,gi,wtot,PwaveMod,SwaveMod)
DO i2=1,nx21
   Rhoref(i2)=0d0
   Savref(:,i2)=0d0
   wtot=0d0
   DO yyy=1,yinyang
   DO i1=1,nx11
   DO i3=1,nx31
      gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z
      IF(Rhon(gi) > 0) THEN
         Rhoref(i2)= Rhoref(i2) + Rhon(gi)*wref(i1,i3,yyy)
         Savref(:,i2)= Savref(:,i2) + Savn(:,gi)*wref(i1,i3,yyy)
         wtot=wtot+wref(i1,i3,yyy)
      END IF
   END DO
   END DO
   END DO
   Rhoref(i2)=Rhoref(i2)/wtot
   Savref(:,i2)=Savref(:,i2)/wtot

   PwaveMod = 0d0; SwaveMod = 0d0
   !Set isotropic elastic tensor
   CALL PSwavemod(Savref(:,i2),Pwavemod,Swavemod)
   Vpref(i2) = sqrt(PwaveMod*1.0d9/Rhoref(i2))
   Vsref(i2) = sqrt(SwaveMod*1.0d9/Rhoref(i2))

END DO
!$omp end parallel do

!Fill empty nodes
!$omp parallel & 
!$omp shared(Savn,Rhon,Savref,Rhoref) &
!$omp private(yyy,i1,i2,i3,gi,PwaveMod,SwaveMod) &    
!$omp firstprivate(x,y,z,nx11,nx21,nx31)
!$omp do collapse(3) schedule(guided)
DO yyy=1,yinyang
DO i3=1,nx31
DO i2=1,nx21
DO i1=1,nx11

   gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z

   IF(Rhon(gi) == 0) THEN     

      Rhon(gi) = Rhoref(i2)

      !Set isotropic elastic tensor
      PwaveMod = Vpref(i2)**2.0*Rhoref(i2)*1.0d-9 !GPa
      SwaveMod = Vsref(i2)**2.0*Rhoref(i2)*1.0d-9 !GPa
      CALL iso21(PwaveMod,SwaveMod,Savn(:,gi))

   END IF
   
END DO;END DO;END DO;END DO
!$omp end do
!$omp end parallel

!END Fill empty nodes

IF(specfem3Dmod > 0) THEN

   print *,' Save input file for specfem3D globe'
   print *,''
   
   !Depth must be 0 at the surface and increasing upward
   ALLOCATE(depth(nx21))
   DO i2=1,nx21
      depth(i2) = n2last - X2(i2)
   END DO

   ! Save D-REX_M model interpolated to the VIZTOMO grid
   filenamexmf = str2//'cij_model.xyz'

   OPEN(20,file=filenamexmf,status='replace')
   WRITE(20,'(a)') '#    NX      NY      NZ'
   WRITE(20,'(3i)'),nx11,nx31,nx21
   WRITE(20,'(a)') '#    Lon'
   WRITE(20,'(3000f17.7)'),X1
   WRITE(20,'(a)') '#    Lat'
   WRITE(20,'(3000f17.7)'),X3
   WRITE(20,'(a)') '#    Depth'
   WRITE(20,'(3000f17.7)'),depth
   WRITE(20,'(a)') '#    RHO          C11          C12          C13          C14          C15          C16          C22          C23          C24          C25          C26          C33          C34          C35          C36          C44          C45          C46          C55          C56          C66'

   !Lines are prepared in parallel, one depth level at a time
   ALLOCATE(line1(nx11*nx31))

   DO yyy=1,yinyang
   DO i2=1,nx21
   !$omp parallel do collapse(2) schedule(static) private(i1,i3,gi,n,phi1,theta,phi2,acs,C6,Savn0)
   DO i3=1,nx31
   DO i1=1,nx11

      gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z
      n  = i1 + (i3-1)*nx11

      !phi1 = rotate around Z axis by pi/2
      !Phi -> Y, Theta -> X, Radial -> Z
      !
      !       Z (R)    
      !         |   
      !         |  / -X 
      !         | /
      ! -Y______|/______ Y (Phi)
      !         /
      !        /   
      !       /   
      !      / X (Theta) 
      !
      phi2 = 0d0; theta = 0d0; phi1 = +pi*0.5d0  

      !Transform Euler angles into direction cosine matrix
      CALL rotmatrixZXZ(phi1,theta,phi2,acs)

      CALL unpack21(Savn(:,gi),C6)
      CALL rotvoigt(C6,acs,Savn0)

      !In specfem3D_globe, X is east (long), Y is North (colat) and Z is radial distance positive upward
      !As a consequence, need to swap Y and Z axes
      WRITE(line1(n),'(1f8.1,21f12.3)') Rhon(gi),&
      Savn0(1,1),Savn0(1,2),Savn0(1,3),Savn0(1,4),Savn0(1,5),Savn0(1,6),&
                 Savn0(2,2),Savn0(2,3),Savn0(2,4),Savn0(2,5),Savn0(2,6),&
                            Savn0(3,3),Savn0(3,4),Savn0(3,5),Savn0(3,6),&
                                       Savn0(4,4),Savn0(4,5),Savn0(4,6),&
                                                  Savn0(5,5),Savn0(5,6),&
                                                             Savn0(6,6)  

   END DO;END DO
   !$omp end parallel do
   WRITE(20,'(a)') line1
   END DO;END DO

   DEALLOCATE(line1)

   CLOSE(20)

   DEALLOCATE(depth)

END IF

IF(psitomomod > 0) THEN

   print *,' Save input file for PSI'            
   print *,''
   
   ! Create a new file using default properties.
   filename = str2//'psitomo'//dt_str5//'.dat'
  
   OPEN(unit = 10, access = "sequential", action = "write", &
        status = "replace", file = filename, form = "formatted") 
   
   num_nodes_in_longitude = nx11 
   num_nodes_in_radial = nx21
   num_nodes_in_latitude = nx31 
   tf_density_normalized = 0
   rotation_from_north_deg = 0.0d0

   !Cartesian coordinates
   if(cartspher == 1) then
      long_origin_deg = 0.0d0                              
      model_radius_km = 6371d0 !Earth's radius                 
      lat_origin_deg  = 0.0d0 
      midlon  = (n1last + n1first)/2.0d0
      midlat   = (n3last + n3first)/2.0d0
      middepth = 6371d3 - (n2last + n2first)/2.0d0
      dlon_deg = (n1last - n1first)/2.0d0/middepth*rad2deg
      dlat_deg = (n3last - n3first)/2.0d0/middepth*rad2deg
      delevation_km = (n2last - n2first)/1.0d3
   !Spherical coordinates
   else
      long_origin_deg = (n1first + n1last)/2.0d0*rad2deg 
      model_radius_km = 6371d0 !Earth's radius                 
      lat_origin_deg  = 90.0d0 - (n3first + n3last)/2.0d0*rad2deg  
      dlon_deg = (n1last - n1first)/2.0d0*rad2deg
      dlat_deg = (n3last - n3first)/2.0d0*rad2deg
      delevation_km = (n2last - n2first)/1.0d3
   end if

   !Headers
   write(10,'(*(e12.5, ", "))') model_radius_km, long_origin_deg, lat_origin_deg, rotation_from_north_deg 
   write(10,'(*(g0, ", "))') num_nodes_in_longitude, num_nodes_in_latitude, num_nodes_in_radial        
   write(10,'(*(e12.5, ", "))') dlon_deg, dlat_deg, delevation_km
   write(10,'(*(g0, ", "))') tf_density_normalized
   !Coordinates, elastic moduli, density
   !DO yyy=1,yinyang
   yyy = 1 ! not active for global seismology
   !Lines are prepared in parallel, one depth level at a time
   ALLOCATE(line2(nx11*nx31))

   DO i2=1,nx21
   !$omp parallel do collapse(2) schedule(static) private(i1,i3,ii2,ii3,gi,n,phi1,theta,phi2,acs,Savn0,X1s,X2s,X3s)
   DO i3=1,nx31
   DO i1=1,nx11

      n   = i1 + (i3-1)*nx11
      ii2 = i2
      ii3 = i3
      if(cartspher==1) ii2 = nx21 - i2 + 1 !ordered from bottom to the surface
      if(cartspher==2) ii3 = nx31 - i3 + 1 !ordered form south to north (i.e., along latitude)

      gi = nodenum*(yyy-1) + i1 + (ii2-1)*y + (ii3-1)*z
      
      CALL unpack21(Savn(:,gi),Savn0)

      !Cartesian coordinates
      if(cartspher == 1) then
         X1s = (X1(i1) - midlon)/middepth
         X3s = (X3(ii3) - midlat)/middepth
         !Rotate the elastic tensor ito local coordinates assuming it is at the equator (phi = 0°, lat = °0)          
         !Rotate around the X-axis by 90° to swap x2 and x3 axes
         ! x1 -> X; x2 -> Z; x3 -> -Y
         phi1 = 0.0d0; theta = -pi/2.0d0; phi2 = 0d0             

         !Transform Euler angles into direction cosine matrix
         CALL rotmatrixZXZ(phi1,theta,phi2,acs)

         CALL rotvoigt(Savn0,acs,Savn0)

         X1s = X1s*rad2deg 
         X2s =-X2(ii2)/1d3 
         X3s = X3s*rad2deg 

      else

         X1s = X1(i1)*rad2deg 
         X2s = X2(ii2)/1d3 - model_radius_km
         X3s = 90.0d0 - X3(ii3)*rad2deg 

      end if

      if(tf_density_normalized .EQ. 0) then

      write(line2(n),'(*(e12.5, ", "))') X1s,X3s,X2s,&
      Savn0(1,1),Savn0(1,2),Savn0(1,3),Savn0(1,4),Savn0(1,5),Savn0(1,6),&
                 Savn0(2,2),Savn0(2,3),Savn0(2,4),Savn0(2,5),Savn0(2,6),&
                            Savn0(3,3),Savn0(3,4),Savn0(3,5),Savn0(3,6),&
                                       Savn0(4,4),Savn0(4,5),Savn0(4,6),&
                                                  Savn0(5,5),Savn0(5,6),&
                                                             Savn0(6,6),&
                                                                  Rhon(gi)  

      else

      Savn0 = Savn0*1.0d9/Rhon(gi)

      write(line2(n),'(*(e12.5, ", "))') X1s,X3s,X2s,&
      Savn0(1,1),Savn0(1,2),Savn0(1,3),Savn0(1,4),Savn0(1,5),Savn0(1,6),&
                 Savn0(2,2),Savn0(2,3),Savn0(2,4),Savn0(2,5),Savn0(2,6),&
                            Savn0(3,3),Savn0(3,4),Savn0(3,5),Savn0(3,6),&
                                       Savn0(4,4),Savn0(4,5),Savn0(4,6),&
                                                  Savn0(5,5),Savn0(5,6),&
                                                             Savn0(6,6)  

      end if
         
   END DO;END DO
   !$omp end parallel do
   if(tf_density_normalized .EQ. 0) write(10,'(a)') line2
   if(tf_density_normalized .NE. 0) write(10,'(a)') line2(:)(1:336)
   END DO

   DEALLOCATE(line2)

   CLOSE(10)

END IF

!!! Calculate Vp and Vs
IF(vpvsmod > 0 ) THEN
      
   ALLOCATE(Vp(nodenum*yinyang),Vs(nodenum*yinyang))

   Vp = 0d0 ; Vs = 0d0 

   IF(dvpvsmod > 0) THEN
      ALLOCATE(dVp(nodenum*yinyang),dVs(nodenum*yinyang))
      dVp = 0d0 ; dVs = 0d0
   END IF
   
   !$omp parallel & 
   !$omp shared(Savn,Rhon,fsen,Vp,Vs,dVs,X1,X3) &
   !$omp private(yyy,i1,i2,i3,gi,PwaveMod,SwaveMod) &    
   !$omp firstprivate(vpvsmod,dvpvsmod,pi,ln_fse_min,x,y,z,nx11,nx21,nx31)
   !$omp do collapse(3) schedule(guided)
   DO yyy=1,yinyang
   DO i3=1,nx31
   DO i2=1,nx21
   DO i1=1,nx11

      gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z
      
      IF(Rhon(gi) > 0) THEN     
     
         IF(vpvsmod == 2 .AND. fsen(gi) >= ln_fse_min) THEN
     
            !Calculate Vp,Vs for a given direction
            CALL SLOWNESS(gi,PwaveMod,SwaveMod)

         END IF

         IF(vpvsmod /= 2 .OR. fsen(gi) < ln_fse_min) THEN
     
            PwaveMod = 0d0; SwaveMod = 0d0 
            !Isotropic Vp,Vs, useful to see only thermal anomalies
            !Calculate isotropic Vp and Vs by finding isotropic part of the elastic tensor
            CALL PSwavemod(Savn(:,gi),Pwavemod,Swavemod)

            !Vsv, Vsh or their Voigt average. Vp is isotropic
            IF(vpvsmod > 2 .AND. fsen(gi) >= ln_fse_min) SwaveMod = SVSHmod(vpvsmod,cartspher,Savn(:,gi))
     
         END IF
     
         Vp(gi) = (PwaveMod*1e+9/Rhon(gi))**0.5d0
         Vs(gi) = (SwaveMod*1e+9/Rhon(gi))**0.5d0

         !Velocity used for dVs: Vs, or the one selected with dvpvsmod = 3, 4, 5
         IF(dvpvsmod > 0) dVs(gi) = Vs(gi)
         IF(dvpvsmod > 2) THEN
            CALL PSwavemod(Savn(:,gi),Pwavemod,Swavemod)
            IF(fsen(gi) >= ln_fse_min) SwaveMod = SVSHmod(dvpvsmod,cartspher,Savn(:,gi))
            dVs(gi) = (SwaveMod*1e+9/Rhon(gi))**0.5d0
         END IF

      END IF
   
   END DO;END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

   !Calculate dVp and dVs
   IF(dvpvsmod > 0) THEN

   !Find the average Vp and Vs velocities at each depth
   !This is needed again if vpvsmod = 2 and Vp,Vs are not isotropic

   !$omp parallel do schedule(static) private(yyy,i1,i2,i3,gi,wtot)
   DO i2=1,nx21
      Vpref(i2)=0d0
      Vsref(i2)=0d0
      wtot=0d0
      DO yyy=1,yinyang
      DO i1=1,nx11
      DO i3=1,nx31
         gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z
         IF(Rhon(gi) > 0) THEN
            Vpref(i2)= Vpref(i2) + Vp(gi)*wref(i1,i3,yyy)
            Vsref(i2)= Vsref(i2) + dVs(gi)*wref(i1,i3,yyy)
            wtot=wtot+wref(i1,i3,yyy)
         END IF
      END DO
      END DO
      END DO
      Vpref(i2)=Vpref(i2)/wtot
      Vsref(i2)=Vsref(i2)/wtot
   END DO
   !$omp end parallel do

   !$omp parallel & 
   !$omp shared(Savn,Rhon,fsen,Vp,Vs,dVp,dVs,Vpref,Vsref,Rhoref,X1,X3) &
   !$omp private(yyy,i1,i2,i3,gi,giref) &    
   !$omp firstprivate(dvpvsmod,nx1ref,nx3ref,x,y,z,nx11,nx21,nx31)
   !$omp do collapse(3) schedule(guided)
   DO yyy=1,yinyang
   DO i3=1,nx31
   DO i2=1,nx21
   DO i1=1,nx11

      gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z
      giref = nx1ref + (i2-1)*y + (nx3ref-1)*z

      IF(Rhon(gi) > 0) THEN     
     
         !Compare with velocities from reference vertical profile
         IF(dvpvsmod == 2) THEN
            dVs(gi) = 0d0
            IF(Vp(gi) > 0 .AND. Vp(giref) > 0) dVp(gi) = (Vp(gi) - Vp(giref))/Vp(giref)*100d0
            IF(Vs(gi) > 0 .AND. Vs(giref) > 0) dVs(gi) = (Vs(gi) - Vs(giref))/Vs(giref)*100d0
         !Compare with mean velocities at given depth
         ELSE
            IF(Vp(gi) > 0 .AND. Vpref(i2) > 0) dVp(gi) = (Vp(gi) - Vpref(i2))/Vpref(i2)*100d0
            IF(dVs(gi) > 0 .AND. Vsref(i2) > 0) dVs(gi) = (dVs(gi) - Vsref(i2))/Vsref(i2)*100d0
         END IF

      !If empty, assign reference values 
      ELSE

         dVp(gi) = 0d0
         dVs(gi) = 0d0

      END IF
   
   END DO;END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

   !DEALLOCATE(Vpref,Vsref)

   END IF
   !End dvpvsmod

END IF
!End vpvsmod

DEALLOCATE(Rhoref,Savref,Vpref,Vsref,wref)

IF(zoeppritzmod .NE. 0) THEN
   
   ALLOCATE(Rpp(nodenum*yinyang),Rps(nodenum*yinyang),Tpp(nodenum*yinyang),Tps(nodenum*yinyang))
   ALLOCATE(ERpp(nodenum*yinyang),ERps(nodenum*yinyang),ETpp(nodenum*yinyang),ETps(nodenum*yinyang))

   Rpp = 0d0 ; Rps = 0d0 ; Tpp = 0d0 ; Tps = 0d0  
   ERpp = 0d0 ; ERps = 0d0 ; ETpp = 0d0 ; ETps = 0d0
   
   !$omp parallel & 
   !$omp shared(Savn,Rhon,fsen,Rpp,Rps,Tpp,Tps,ERpp,ERps,ETpp,ETps) &
   !$omp private(yyy,i1,i2,i3,gi,PwaveMod,SwaveMod,ro1,ro2,Vp01,Vp02,Vs01,Vs02,Pcritangle,p,k1,k2,j1,j2,a,b,c,d,E1,F,G1,H,D1) &    
   !$omp firstprivate(zoeppritzmod,ln_fse_min,x,y,z,nx11,nx21,nx31,Incangle)
   !$omp do collapse(3) schedule(guided)
   DO yyy=1,yinyang
   DO i3=1,nx31
   DO i2=1,nx21
   DO i1=1,nx11

      gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z
    
      !Set number of nodes to move along vertical direction 
      IF(Rhon(gi) > 0) THEN     
     
         PwaveMod = 0d0; SwaveMod = 0d0 ; ro1 = 0d0 ; ro2 = 0d0
         Vp01 = 0d0 ; Vs01 = 0d0 ; Vp02 = 0d0 ; Vs02 = 0d0
         !Set axis of vertical direction 
         if(i2 > 1 .and. Rhon(gi) > 0d0 .and. Rhon(gi-y) > 0d0) then

            !Calculate Vp, Vs
            if(zoeppritzmod == 2 .AND. fsen(gi) >= ln_fse_min) then
               CALL SLOWNESS(gi-y,PwaveMod,SwaveMod)
            end if
            if(zoeppritzmod == 1 .OR. fsen(gi) < ln_fse_min) then
               CALL PSwavemod(Savn(:,gi-y),Pwavemod,Swavemod)
            end if

            Vp01 = (PwaveMod*1e+9/Rhon(gi-y))**0.5d0
            Vs01 = (SwaveMod*1e+9/Rhon(gi-y))**0.5d0
            ro1 = Rhon(gi-y)

            !Calculate Vp, Vs
            if(zoeppritzmod == 2 .AND. fsen(gi) >= ln_fse_min) then
               CALL SLOWNESS(gi,PwaveMod,SwaveMod)
            end if
            if(zoeppritzmod == 1 .OR. fsen(gi) < ln_fse_min) then
               CALL PSwavemod(Savn(:,gi),Pwavemod,Swavemod)
            end if

            Vp02 = (PwaveMod*1e+9/Rhon(gi))**0.5d0
            Vs02 = (SwaveMod*1e+9/Rhon(gi))**0.5d0
            ro2 = Rhon(gi)

            !Zoeppritz's equation
            !Exact solution from Aki and Richards, Quantitative seismology, 2002,pp. 144-145
            !Valid till critical angle of P wave
            Pcritangle = asin(Vp01/Vp02)
            if(Pcritangle .le. Incangle) then
               print *,'Imposed incidence angle higher than P critical angle'
               print *,Vp01,Vp02,Pcritangle/deg2rad,Incangle/deg2rad
               stop
            end if

            !Ray parameter from Snell's law
            p=sin(Incangle)/Vp01;
            !k1 = reflected P wave incidence angle
            k1=asin(p*Vp01);
            !k2 = transmitted P wave incidence angle
            k2=asin(p*Vp02);
            !j1 = reflected S wave incidence angle
            j1=asin(p*Vs01);
            !j2 = transmitted S wave incidence angle
            j2=asin(p*Vs02);
  
            a=ro2*(1d0-2d0*(Vs02*p)**2d0)-ro1*(1d0-2d0*(Vs01*p)**2d0);! = (ro2-ro1) -p^2*d = ro2 - c = b - ro1 
            b=ro2*(1d0-2d0*(Vs02*p)**2d0)+2d0*ro1*(Vs01*p)**2d0; ! = ro2 -p^2*d
            c=ro1*(1d0-2d0*(Vs01*p)**2d0)+2d0*ro2*(Vs02*p)**2d0; ! = ro1 +p^2*d
            d=2d0*(ro2*Vs02**2d0-ro1*Vs01**2);! = 2*(mu2-mu1) = 2*dmu
            E1=b*cos(k1)/Vp01+c*cos(k2)/Vp02;
            F=b*cos(j1)/Vs01+c*cos(j2)/Vs02;
            G1=a-d*cos(k1)/Vp01*cos(j2)/Vs02;
            H=a-d*cos(k2)/Vp02*cos(j1)/Vs01;
            D1=E1*F+G1*H*p**2d0;
            !Reflected P
            Rpp(gi)=((b*cos(k1)/Vp01-c*cos(k2)/Vp02)*F-(a+d*cos(k1)/Vp01*cos(j2)/Vs02)*H*p**2d0)/D1;
            !Reflected S
            Rps(gi)=-2d0*cos(k1)/Vp01*(a*b+c*d*cos(k2)/Vp02*cos(j2)/Vs02)*p*Vp01/Vs01/D1;
            !Transmitted P
            Tpp(gi)=2d0*ro1*cos(k1)/Vp01*F*Vp01/(Vp02*D1);
            !Transmitted S
            Tps(gi)=2d0*ro1*cos(k1)/Vp01*H*p*Vp01/(Vs02*D1)
   
            !!! Compute energy fluxex normalized with respect to
            !!! energy flux of the incident P-wave (eg. 5.42) 
            ERpp(gi)=ro1*Vp01*cos(k1)*Rpp(gi)**2d0/(ro1*Vp01*cos(k1))
            ERps(gi)=ro1*Vs01*cos(j1)*Rps(gi)**2d0/(ro1*Vp01*cos(k1))
            ETpp(gi)=ro2*Vp02*cos(k2)*Tpp(gi)**2d0/(ro1*Vp01*cos(k1))
            ETps(gi)=ro2*Vs02*cos(j2)*Tps(gi)**2d0/(ro1*Vp01*cos(k1))
            !Energy(gi)=(ERpp(gi)+ERps(gi)+ETpp(gi)+ETps(gi)) ! Sum of normalized energies must be 1.0

         END IF

      END IF

   END DO;END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

   !Make the first row = second row
   DO yyy=1,yinyang
   DO i3=1,nx31
   DO i1=1,nx11

      gi = nodenum*(yyy-1) + i1 + (i3-1)*z

      Rpp(gi) = Rpp(gi+y)
      Rps(gi) = Rps(gi+y)
      Tpp(gi) = Tpp(gi+y)
      Tps(gi) = Tps(gi+y)
      ERpp(gi) = ERpp(gi+y)
      ERps(gi) = ERps(gi+y)
      ETpp(gi) = ETpp(gi+y)
      ETps(gi) = ETps(gi+y)

   END DO;END DO;END DO

END IF
!End zoeppritzmod

IF(radialmod .NE. 0) THEN
      
   ALLOCATE(E_chi(nodenum*yinyang))

   !Isotropic value
   E_chi = 1d0
   IF(radialmod > 1) E_chi = 0d0
   
   !$omp parallel & 
   !$omp shared(Savn,Rhon,fsen,E_chi) &
   !$omp private(yyy,i1,i2,i3,gi,Nparam,Lparam) &    
   !$omp firstprivate(radialmod,ln_fse_min,x,y,z,nx11,nx21,nx31)
   !$omp do collapse(3) schedule(guided)
   DO yyy=1,yinyang
   DO i3=1,nx31
   DO i2=1,nx21
   DO i1=1,nx11

      gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z
      
      IF(Rhon(gi) > 0 .AND. fsen(gi) >= ln_fse_min) THEN     
     
         IF(cartspher == 1) THEN
                Nparam = 1D0/8D0*(Savn(v11,gi)+Savn(v33,gi))-0.25D0*Savn(v13,gi)+0.5D0*Savn(v55,gi)
                Lparam = 0.5D0*(Savn(v44,gi)+Savn(v66,gi))
         ELSE
                Nparam = 1D0/8D0*(Savn(v11,gi)+Savn(v22,gi))-0.25D0*Savn(v12,gi)+0.5D0*Savn(v66,gi)
                Lparam = 0.5D0*(Savn(v44,gi)+Savn(v55,gi))
         END IF
         
         IF(radialmod > 1) THEN

            E_chi(gi) = 100d0*((Nparam/Lparam)**0.5d0 - 1d0)

         ELSE

            E_chi(gi) = Nparam/Lparam

            IF(E_chi(gi) < 0) THEN
               print *,'Negative radial anisotropy : ',i1,i2,i3,E_chi(gi),Nparam,Lparam,Savn(v11,gi),Savn(v33,gi),Savn(v13,gi),Savn(v44,gi),Savn(v55,gi),Savn(v66,gi)
               stop
            END IF

         END IF

      END IF
   
   END DO;END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

END IF
!End radialmod

IF(azimod .NE. 0) THEN
      
   !!! 2D
   IF(dimensions == 2) THEN

   ALLOCATE(G(nodenum))

   G = 0d0

   !$omp parallel & 
   !$omp shared(Savn,Rhon,fsen,G) &
   !$omp private(i1,i2,i3,gi,Gc,Gs,Lparam) &    
   !$omp firstprivate(azimod,ln_fse_min,x,y,z,nx11,nx21,nx31)
   !$omp do collapse(2) schedule(guided)
   DO i3=1,nx31
   DO i2=1,nx21
   DO i1=1,nx11

      gi = i1 + (i2-1)*y + (i3-1)*z
      
      IF(Rhon(gi) > 0 .AND. fsen(gi) >= ln_fse_min) THEN     
     
         IF(azimod == 1) THEN

            IF(cartspher == 1) THEN
               Gc = 0.5D0*(Savn(v66,gi)-Savn(v44,gi))
               Gs = Savn(v46,gi)
               Lparam = 0.5D0*(Savn(v44,gi)+Savn(v66,gi))
            ELSE 
               Gc = 0.5D0*(Savn(v55,gi)-Savn(v44,gi))
               Gs = Savn(v45,gi)
               Lparam = 0.5D0*(Savn(v44,gi)+Savn(v55,gi))
            END IF

            !Peak-to-peak variation of Vsv with azimuth (%)
            G(gi) = 100d0*(Gc**2 + Gs**2)**0.5d0/Lparam

         ELSE

            IF(cartspher == 1) G(gi) = 100d0*((Savn(v66,gi)/Savn(v44,gi))**0.5 - 1d0)
            IF(cartspher == 2) G(gi) = 100d0*((Savn(v55,gi)/Savn(v44,gi))**0.5 - 1d0)

         END IF

      END IF
   
   END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

   !!! 3D
   ELSE
   
   !Select the nodes
   ALLOCATE(idx(nodenum*yinyang+1))

   idx = 0
   azinum = 0
   DO yyy=1,yinyang
   DO i3=1,nx31
   DO i2=1,nx21
   DO i1=1,nx11

      gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z

      IF(Rhon(gi) > 0 .AND. fsen(gi) >= ln_fse_min) THEN

         !Remove nodes of Yang grid falling in Yin grid domain
         IF(yyy == 2) THEN
            CALL yin2yang(X1(i1),X3(i3),lr,cr)
            IF(lr>X1(1) .AND. lr<X1(nx11) .AND. cr>X3(1) .AND. cr<X3(nx31)) CYCLE
         END IF

         azinum = azinum + 1
         idx(azinum) = gi

      END IF

   END DO;END DO;END DO;END DO

   !Add scale
   ALLOCATE(azimuthal(3,azinum+1),TIaxis(3,azinum+1))

   azimuthal = 0d0 ; TIaxis = 0d0

   !$omp parallel do schedule(guided) &
   !$omp private(n,gi,yyy,i1,i3,lr,cr,C6,perca,phi_a,percanis,perchexa,perctetra,percortho,percmono,perctri) &
   !$omp private(Gc,Gs,Lparam,G3D,phi,phi1,theta,phi2,acs,azi,j,k)
   DO n=1,azinum

         gi  = idx(n)
         yyy = (gi-1)/nodenum + 1
         i1  = MOD(gi-1,y) + 1
         i3  = MOD(gi-1,nodenum)/z + 1
         IF(icomod == 1) i3 = i1

         IF(yyy == 2) CALL yin2yang(X1(i1),X3(i3),lr,cr)

         !Find TI axis as most unique axis (see Browayes et al., 2004, GJI)
         CALL unpack21(Savn(:,gi),C6)
         CALL DECSYM(C6,1,perca,phi_a,gi,percanis,perchexa,perctetra,percortho,percmono,perctri)
         TIaxis(:,n) = perca*phi_a

         IF(cartspher == 1) THEN
            Gc = 0.5D0*(Savn(v66,gi)-Savn(v44,gi))
            Gs = Savn(v46,gi)
            Lparam = 0.5D0*(Savn(v44,gi)+Savn(v66,gi))
         ELSE
            Gc = 0.5D0*(Savn(v55,gi)-Savn(v44,gi))
            Gs = Savn(v45,gi)
            Lparam = 0.5D0*(Savn(v44,gi)+Savn(v55,gi))
         END IF

         !Peak-to-peak variation of Vsv with azimuth (%), as in the tomo files
         G3D  = 100d0*(Gc**2 + Gs**2)**0.5d0/Lparam

         phi =  atan2(Gs,Gc)*0.5D0
         !Set angle from 0 to 180 degrees
         if(phi > pi) phi = phi - pi
         if(phi < 0) phi = phi + pi
         !Find horizontal length of the vector
         IF(cartspher == 1) THEN
            azimuthal(1,n) = cos(phi)*G3D
            azimuthal(2,n) = 0d0
            azimuthal(3,n) = sin(phi)*G3D
         ELSE
            azimuthal(1,n) = cos(phi)*G3D
            azimuthal(2,n) = sin(phi)*G3D
            azimuthal(3,n) = 0d0

            !This rotation is inverse to the one applied to the Lagrangian
            !particles (line 227) 
            phi1 = X1(i1) + pi*0.5d0; theta = X3(i3) ; phi2 = 0d0
            IF(yyy == 2) THEN
               phi1 = lr + pi*0.5d0 ; theta = cr
            END IF

            CALL rotmatrixZXZ(phi1,theta,phi2,acs)

            azi(:) = azimuthal(:,n)
            azimuthal(:,n) = 0d0
            DO j=1,3; DO k=1,3
               azimuthal(j,n) = azimuthal(j,n) + acs(j,k)*azi(k)
            END DO; END DO

            azi(:) = TIaxis(:,n)
            TIaxis(:,n) = 0d0
            DO j=1,3; DO k=1,3
               TIaxis(j,n) = TIaxis(j,n) + acs(j,k)*azi(k)
            END DO; END DO

         END IF

   END DO
   !$omp end parallel do

   !Add scale
   azinum = azinum + 1

   END IF
   
END IF
!End azimod

!Filter the global model as in tomography models: the fields calculated above (tomomod = 1),
!or those of tomodvsmodel, radial and azimuthal anisotropy to compare with tomofile (tomomod = 2)
IF(tomomod > 0) THEN
   IF(icomod == 1) THEN
      CALL tomography(dt_str5,str2,dVp,dVs,E_chi)
   ELSE
      WRITE(*,"(a)") ' WARNING : tomomod is only available for global models with the icosahedral grid (icofact >= 1)'
   END IF
END IF

     
!!! Write infos in hdf5 format
IF(vpvsmod > 0 .OR. zoeppritzmod > 0 .OR. radialmod > 0 .OR. azimod > 0) THEN

   ! Create a new file using default properties.
   filename = str2//'eulerian'//dt_str5//'.h5'
  
   !Initialize FORTRAN interface.
   CALL H5open_f (error)

   CALL H5Fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, error)

   !Make grid
   !3D grid 
   IF(dimensions == 3 .OR. (replicateZmod > 0 .AND. nx31 > 1)) THEN

   !Hexahedra, or prisms for the icosahedral grid
   ncn = 8
   IF(icomod == 1) ncn = 6
   ALLOCATE(vertices(3,nodenum),connectivity(ncn,cellnum))

   !$omp parallel & 
   !$omp shared(vertices,X1,X2,X3) &
   !$omp private(i1,i2,i3,gi,k) &    
   !$omp firstprivate(cartspher,x,y,z,nx11,nx21,nx31)
   !$omp do collapse(2) schedule(guided)
   DO i3=1,nx31
   DO i2=1,nx21
   DO i1=1,nx11

      gi = i1 + (i2-1)*y + (i3-1)*z

      IF(cartspher == 1) THEN
         vertices(1,gi)=X1(i1);
         vertices(2,gi)=X2(i2);
         vertices(3,gi)=X3(i3);
      ELSE IF(cartspher == 2) THEN
         k = i3
         IF(icomod == 1) k = i1
         vertices(1,gi)=X2(i2)*sin(X3(k))*cos(X1(i1))
         vertices(2,gi)=X2(i2)*sin(X3(k))*sin(X1(i1))
         vertices(3,gi)=X2(i2)*cos(X3(k))
      END IF

   END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

   !Cells' connectivity     
   IF(icomod == 1) THEN

      !$omp parallel do schedule(static) private(i1,i2,gi)
      DO i2=1,nx21-1 ; DO i1=1,ntico
         gi = i1 + (i2-1)*ntico
         connectivity(1:3,gi) = trico(:,i1) - 1 + (i2-1)*y
         connectivity(4:6,gi) = trico(:,i1) - 1 + i2*y
      END DO ; END DO
      !$omp end parallel do

   ELSE

   !$omp parallel & 
   !$omp shared(connectivity) &
   !$omp private(i1,i2,i3,gi) &    
   !$omp firstprivate(x,y,z,yc,zc,nx11,nx21,nx31)
   !$omp do collapse(2) schedule(guided)
   DO i3=1,nx31-1
   DO i2=1,nx21-1
   DO i1=1,nx11-1

      gi = i1 + (i2-1)*yc + (i3-1)*zc
      connectivity(1,gi)=(i1-1)+(i2-1)*y+(i3-1)*z;
      connectivity(2,gi)=connectivity(1,gi)+1;
      connectivity(3,gi)=connectivity(1,gi)+y+1;
      connectivity(4,gi)=connectivity(1,gi)+y;
      connectivity(5,gi)=connectivity(1,gi)+z;
      connectivity(6,gi)=connectivity(1,gi)+z+1;
      connectivity(7,gi)=connectivity(1,gi)+z+y+1;
      connectivity(8,gi)=connectivity(1,gi)+z+y;

   END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

   END IF

   dum_int(1)=3
   dum_int(2)=nodenum
   CALL save_single(2,file_id,dum_int(1:2),vertices,'vertices')
   dum_int(1)=ncn
   dum_int(2)=cellnum
   CALL save_connectivity(file_id,dum_int(1:2),connectivity,'connectivity')

   !2D grid
   ELSE

   ALLOCATE(vertices(2,nodenum),connectivity(4,cellnum))
   DO i2=1,nx21
   DO i1=1,nx11

      gi = i1 + (i2-1)*y
      
      IF(cartspher == 1) THEN
         vertices(1,gi)=X1(i1);
         vertices(2,gi)=X2(i2);
      ELSE IF(cartspher == 2) THEN
         xx = cos(X1(i1))
         yy = sin(X1(i1))
         vertices(1,gi)=X2(i2)*xx;
         vertices(2,gi)=X2(i2)*yy;
      END IF

   END DO;END DO
   
   !Cells' connectivity     
   DO i2=1,nx21-1
   DO i1=1,nx11-1

      gi = i1 + (i2-1)*yc
      connectivity(1,gi)=(i1-1)+(i2-1)*nx11
      connectivity(2,gi)=connectivity(1,gi)+1;
      connectivity(3,gi)=connectivity(1,gi)+nx11+1;
      connectivity(4,gi)=connectivity(1,gi)+nx11;
   
   END DO;END DO

   dum_int(1)=2
   dum_int(2)=nodenum
   CALL save_single(2,file_id,dum_int(1:2),vertices,'vertices')
   dum_int(1)=4
   dum_int(2)=cellnum
   CALL save_connectivity(file_id,dum_int(1:2),connectivity,'connectivity')

   END IF
   !End make grid
        
   IF(vpvsmod > 0) THEN

      print *
      IF(vpvsmod == 1) print *,'Save isotropic seismic velocities and anomalies'
      IF(vpvsmod == 3) print *,'Save isotropic Vp and Vsv, and anomalies'
      IF(vpvsmod == 4) print *,'Save isotropic Vp and Vsh, and anomalies'
      IF(vpvsmod == 5) print *,'Save isotropic Vp and Voigt average Vs = ((2*Vsv^2 + Vsh^2)/3)^0.5, and anomalies'
      IF(dvpvsmod == 3) print *,'dVs is the anomaly of Vsv'
      IF(dvpvsmod == 4) print *,'dVs is the anomaly of Vsh'
      IF(dvpvsmod == 5) print *,'dVs is the anomaly of the Voigt average Vs'
      IF(vpvsmod == 2) THEN
         write(*,'(a)') ' Save seismic velocities and anomalies along direction with angular distances from:'
         write(*,'(a,1f6.2,a,1f6.2,a,1f6.2,a)') ' axis 1 =',cosx1,' (deg) , axis 2 = ',cosx2,' (deg), axis 3 = ',cosx3,' (deg)'
      END IF
      print *

      CALL loadsave_double(0,1,file_id,nx11,H5T_NATIVE_DOUBLE, X1,'X1',1) ! x axis
      CALL loadsave_double(0,1,file_id,nx21,H5T_NATIVE_DOUBLE, X2,'X2',1) ! y axis
      CALL loadsave_double(0,1,file_id,MERGE(nx11,nx31,icomod == 1),H5T_NATIVE_DOUBLE, X3,'X3',1) ! z axis
      CALL save_single(1,file_id,nodenum,Rhon(1:nodenum),'Rho')
      CALL save_single(1,file_id,nodenum,Vp(1:nodenum),'Vp')
      CALL save_single(1,file_id,nodenum,Vs(1:nodenum),'Vs')
      IF(yinyang /= 2) DEALLOCATE(Vp,Vs)
      IF(dvpvsmod > 0) THEN
         CALL save_single(1,file_id,nodenum,dVp(1:nodenum),'dVp')
         CALL save_single(1,file_id,nodenum,dVs(1:nodenum),'dVs')
         IF(yinyang /= 2) DEALLOCATE(dVp,dVs)
      END IF

      !dum_int(1)=6
      !dum_int(2)=6
      !dum_int(3)=nodenum
      !CALL save_single(3,file_id,dum_int(1:3),Savn,'Sav')

   END IF

   IF(zoeppritzmod > 0) THEN
      write(*,"(a,f4.1,a)"),' Save reflected/transmitted P-S energy with incidence angle = ',Incangle/deg2rad, '(deg)'
      print *,''
      !CALL save_single(1,file_id,nodenum,Rpp,'Rpp')
      !CALL save_single(1,file_id,nodenum,Rpp,'Rps')
      !CALL save_single(1,file_id,nodenum,Rpp,'Tpp')
      !CALL save_single(1,file_id,nodenum,Rpp,'Tps')
      CALL save_single(1,file_id,nodenum,ERpp(1:nodenum),'ERpp')
      CALL save_single(1,file_id,nodenum,ERps(1:nodenum),'ERps')
      CALL save_single(1,file_id,nodenum,ETpp(1:nodenum),'ETpp')
      CALL save_single(1,file_id,nodenum,ETps(1:nodenum),'ETps')
      IF(yinyang /= 2) DEALLOCATE(Rpp,Rps,Tpp,Tps,ERpp,ERps,ETpp,ETps)
   END IF

   IF(radialmod > 0) THEN
      print *,'Save radial anisotropy'
      print *,''
      CALL save_single(1,file_id,nodenum,E_chi(1:nodenum),'RadialAnisotropy')
      IF(yinyang /= 2) DEALLOCATE(E_chi)
   END IF

   IF(azimod > 0 .AND. dimensions == 2) THEN

      print *,'Save azimuthal anisotropy (peak-to-peak variation of Vsv, %)'
      print *,''
      CALL save_single(1,file_id,nodenum,G,'AzimuthalAnisotropy')
      DEALLOCATE(G)

   END IF

   IF(yinyang /= 2) DEALLOCATE(vertices,connectivity)

   !Terminate access to the file.
   CALL H5Fclose_f(file_id, error)

   CALL H5close_f(error)
  
END IF
!END  Write infos in hdf5 format

!Make xmf file for visualization in Paraview
IF(vpvsmod > 0 .OR. zoeppritzmod > 0 .OR. radialmod > 0 .OR. (dimensions == 2 .AND. azimod > 0)) THEN
   
   filenamexmf = str2//'XDMF.eulerian'//dt_str5//'.xmf'

   OPEN(19,file=filenamexmf,status='replace')
   WRITE(19,'(a)') '<?xml version="1.0" ?>'
   WRITE(19,'(a)') '<Xdmf xmlns:xi="http://www.w3.org/2001/XInclude" Version="2.0">'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') ' <Domain>'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '   <Grid Name="Eulerian Grid" >'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a,1PE12.4,a)') '      <Time Value="',timesum,'" />'
   WRITE(19,'(a)') ' '

   !3D grid 
   IF(dimensions == 3 .OR. (dimensions == 2 .AND. replicateZmod > 0 .AND. nx31 > 1)) THEN

   IF(icomod == 1) THEN
   WRITE(19,'(a,i0,a)') '         <Topology Type="Wedge" NumberOfElements="',cellnum,'">'
   WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" DataType="Int"  Dimensions="',cellnum,' 6">eulerian',dt_str5,'.h5:/connectivity</DataItem>'
   ELSE
   WRITE(19,'(a,i0,a)') '         <Topology Type="Hexahedron" NumberOfElements="',cellnum,'">'
   WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" DataType="Int"  Dimensions="',cellnum,' 8">eulerian',dt_str5,'.h5:/connectivity</DataItem>'
   END IF
   WRITE(19,'(a)') '         </Topology>'

   WRITE(19,'(a)') '         <Geometry Type="XYZ">'
   WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 3">eulerian',dt_str5,'.h5:/vertices </DataItem>'
   WRITE(19,'(a)') '         </Geometry>'
   WRITE(19,'(a)') ' '

   !2D grid
   ELSE
   
   WRITE(19,'(a,i0,a)') '         <Topology Type="Quadrilateral" NumberOfElements="',cellnum,'">' 
   WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" DataType="Int"  Dimensions="',cellnum,' 4">eulerian',dt_str5,'.h5:/connectivity</DataItem>'
   WRITE(19,'(a)') '         </Topology>'

   WRITE(19,'(a)') '         <Geometry Type="XY">'
   WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 2">eulerian',dt_str5,'.h5:/vertices </DataItem>'
   WRITE(19,'(a)') '         </Geometry>'
   WRITE(19,'(a)') ' '
   
   END IF

   IF(vpvsmod > 0) THEN
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Rho">'
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/Rho</DataItem>'
      WRITE(19,'(a)') '            </DataItem>'
      WRITE(19,'(a)') '         </Attribute>'
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Vp">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/Vp</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Vs">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/Vs</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
     
      IF(dvpvsmod > 0 ) THEN

      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="dVp">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/dVp</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="dVs">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/dVs</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '

      END IF

   END IF
   
   IF(radialmod > 0) THEN
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Radial Anisotropy">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/RadialAnisotropy</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
   END IF
   
   IF(dimensions == 2 .AND. azimod > 0) THEN
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Azimuthal Anisotropy">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/AzimuthalAnisotropy</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
   END IF
   
   IF(zoeppritzmod > 0) THEN
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="ERpp">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/ERpp</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="ERps">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/ERps</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="ETpp">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/ETpp</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="ETps">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerian',dt_str5,'.h5:/ETps</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
   END IF

   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '   </Grid>'
   WRITE(19,'(a)') ' '

   IF(yinyang == 2) THEN

   WRITE(19,'(a)') '   <Grid Name="Eulerian Grid" >'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a,1PE12.4,a)') '      <Time Value="',timesum,'" />'
   WRITE(19,'(a)') ' '

   WRITE(19,'(a,i0,a)') '         <Topology Type="Hexahedron" NumberOfElements="',cellnum,'">'
   WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" DataType="Int"  Dimensions="',cellnum,' 8">eulerianY',dt_str5,'.h5:/connectivity</DataItem>'
   WRITE(19,'(a)') '         </Topology>'

   WRITE(19,'(a)') '         <Geometry Type="XYZ">'
   WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 3">eulerianY',dt_str5,'.h5:/vertices </DataItem>'
   WRITE(19,'(a)') '         </Geometry>'
   WRITE(19,'(a)') ' '

   IF(vpvsmod > 0) THEN
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Rho">'
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/Rho</DataItem>'
      WRITE(19,'(a)') '            </DataItem>'
      WRITE(19,'(a)') '         </Attribute>'
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Vp">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/Vp</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Vs">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/Vs</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
     
      IF(dvpvsmod > 0 ) THEN

      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="dVp">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/dVp</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="dVs">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/dVs</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '

      END IF

   END IF
   
   IF(radialmod > 0) THEN
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="Radial Anisotropy">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/RadialAnisotropy</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
   END IF
   
   IF(zoeppritzmod > 0) THEN
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="ERpp">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/ERpp</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="ERps">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/ERps</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="ETpp">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/ETpp</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
      WRITE(19,'(a)') ' '
      WRITE(19,'(a)') '         <Attribute Type="Scalar" Center="Node" Name="ETps">' 
      WRITE(19,'(a,i0,a)') '            <DataItem ItemType="HyperSlab" Dimensions="',nodenum,' 1">'
      WRITE(19,'(a,i0,a)') '            <DataItem Dimensions="3 2" Format="XML"> 0 0 1 1 ',nodenum,' 1 </DataItem>'
      WRITE(19,'(a,i0,a,a,a)') '            <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',nodenum,' 1">eulerianY',dt_str5,'.h5:/ETps</DataItem>'
      WRITE(19,'(a)') '            </DataItem>' 
      WRITE(19,'(a)') '         </Attribute>' 
   END IF

   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '   </Grid>'
   WRITE(19,'(a)') ' '

   END IF

   WRITE(19,'(a)') ' </Domain>'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '</Xdmf>'

   CLOSE(19)

END IF
!END Make xmf file for visualization in Paraview


!Save data of YANG grid    
IF(yinyang == 2) THEN

IF(vpvsmod > 0 .OR. zoeppritzmod > 0 .OR. radialmod > 0 .OR. azimod > 0) THEN

   ! Create a new file using default properties.
   filename = str2//'eulerianY'//dt_str5//'.h5'
  
   !Initialize FORTRAN interface.
   CALL H5open_f (error)

   CALL H5Fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, error)

   !Make grid
   !3D grid 

   !$omp parallel & 
   !$omp shared(vertices) &
   !$omp private(i1,yy) &    
   !$omp firstprivate(nodenum)
   !$omp do schedule(guided,8)
   DO i1=1,nodenum

      vertices(1,i1) = -vertices(1,i1)
      yy = vertices(2,i1)
      vertices(2,i1) = vertices(3,i1)
      vertices(3,i1) = yy

   END DO
   !$omp end do
   !$omp end parallel

   !Cells' connectivity     
   !$omp parallel & 
   !$omp shared(connectivity) &
   !$omp private(i1,i2,i3,gi) &    
   !$omp firstprivate(x,y,z,yc,zc,nx11,nx21,nx31)
   !$omp do collapse(2) schedule(guided)
   DO i3=1,nx31-1
   DO i2=1,nx21-1
   DO i1=1,nx11-1

      gi = i1 + (i2-1)*yc + (i3-1)*zc
      connectivity(1,gi)=(i1-1)+(i2-1)*y+(i3-1)*z;
      connectivity(2,gi)=connectivity(1,gi)+1;
      connectivity(3,gi)=connectivity(1,gi)+y+1;
      connectivity(4,gi)=connectivity(1,gi)+y;
      connectivity(5,gi)=connectivity(1,gi)+z;
      connectivity(6,gi)=connectivity(1,gi)+z+1;
      connectivity(7,gi)=connectivity(1,gi)+z+y+1;
      connectivity(8,gi)=connectivity(1,gi)+z+y;

   END DO;END DO;END DO
   !$omp end do
   !$omp end parallel

   dum_int(1)=3
   dum_int(2)=nodenum
   CALL save_single(2,file_id,dum_int(1:2),vertices,'vertices')
   dum_int(1)=8
   dum_int(2)=cellnum
   CALL save_connectivity(file_id,dum_int(1:2),connectivity,'connectivity')

   !End make grid
        
   i1 = nodenum + 1
   i2 = nodenum*yinyang

   IF(vpvsmod > 0) THEN

      CALL save_single(1,file_id,nodenum,Rhon(i1:i2),'Rho')
      CALL save_single(1,file_id,nodenum,Vp(i1:i2),'Vp')
      CALL save_single(1,file_id,nodenum,Vs(i1:i2),'Vs')
      DEALLOCATE(Vp,Vs)
      IF(dvpvsmod > 0) THEN
         CALL save_single(1,file_id,nodenum,dVp(i1:i2),'dVp')
         CALL save_single(1,file_id,nodenum,dVs(i1:i2),'dVs')
         DEALLOCATE(dVp,dVs)
      END IF

      !dum_int(1)=6
      !dum_int(2)=6
      !dum_int(3)=nodenum
      !CALL save_single(3,file_id,dum_int(1:3),Savn,'Sav')

   END IF

   IF(zoeppritzmod > 0) THEN
      !CALL save_single(1,file_id,nodenum,Rpp(i1:i2),'Rpp')
      !CALL save_single(1,file_id,nodenum,Rpp(i1:i2),'Rps')
      !CALL save_single(1,file_id,nodenum,Rpp(i1:i2),'Tpp')
      !CALL save_single(1,file_id,nodenum,Rpp(i1:i2),'Tps')
      CALL save_single(1,file_id,nodenum,ERpp(i1:i2),'ERpp')
      CALL save_single(1,file_id,nodenum,ERps(i1:i2),'ERps')
      CALL save_single(1,file_id,nodenum,ETpp(i1:i2),'ETpp')
      CALL save_single(1,file_id,nodenum,ETps(i1:i2),'ETps')
      DEALLOCATE(Rpp,Rps,Tpp,Tps,ERpp,ERps,ETpp,ETps)
   END IF

   IF(radialmod > 0) THEN
      CALL save_single(1,file_id,nodenum,E_chi(i1:i2),'RadialAnisotropy')
      DEALLOCATE(E_chi)
   END IF

   DEALLOCATE(vertices,connectivity)

   !Terminate access to the file.
   CALL H5Fclose_f(file_id, error)

   CALL H5close_f(error)
  
END IF

END IF

!End save data of YANG grid

IF(dimensions == 3 .AND. azimod > 0) THEN

   IF(azinum == 0) THEN

      print *,'No azimuthal anisotropy for 3D model'
      GOTO 10

   END IF


   print *,'Save azimuthal anisotropy (peak-to-peak variation of Vsv, %)'
   print *,''
   filename = str2//'azianis'//dt_str5//'.h5'
   !Initialize FORTRAN interface.
   CALL H5open_f (error)

   ! Create a new file using default properties.
   CALL H5Fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, error)

   !Save grid
   ALLOCATE(xyz(3,azinum))
   DO k=1,azinum-1

      gi  = idx(k)
      yyy = (gi-1)/nodenum + 1
      i1  = MOD(gi-1,y) + 1
      i2  = MOD(gi-1,z)/y + 1
      i3  = MOD(gi-1,nodenum)/z + 1
      IF(icomod == 1) i3 = i1

      IF(cartspher == 1) THEN
         xyz(1,k) = X1(i1)
         xyz(2,k) = X2(i2)
         xyz(3,k) = X3(i3)
      ELSE IF(cartspher == 2) THEN
         IF(yyy == 1) THEN
            xyz(1,k)=X2(i2)*sin(X3(i3))*cos(X1(i1))
            xyz(2,k)=X2(i2)*sin(X3(i3))*sin(X1(i1))
            xyz(3,k)=X2(i2)*cos(X3(i3))
         ELSE
            CALL yin2yang(X1(i1),X3(i3),lr,cr)
            xyz(1,k)=X2(i2)*sin(cr)*cos(lr)
            xyz(2,k)=X2(i2)*sin(cr)*sin(lr)
            xyz(3,k)=X2(i2)*cos(cr)
         END IF
      END IF

   END DO

   !Set scale: 1%
   G3D = 1.0
   phi = 0.0 !parallel to x1 axis
   azimuthal(1,azinum) = cos(phi)*G3D
   azimuthal(2,azinum) = sin(phi)*G3D
   azimuthal(3,azinum) = 0d0

   !Rotate toward the Z axis in spherical coordinates
   IF(cartspher == 2) THEN

      phi = pi/2d0 !parallel to x2 axis

      !Position of the scale vector in radians
      x1sc = aziscalex1*deg2rad
      x3sc = aziscalex3*deg2rad

      !Rotate first around Y by theta, then around Z by phi      
      phi1 = x1sc ; theta = x3sc ; phi2 = 0d0
      CALL rotmatrixZYZ(phi1,theta,phi2,acs)

      azi(:) = azimuthal(:,azinum)
      azimuthal(:,azinum) = 0d0
      DO j=1,3; DO k=1,3
         azimuthal(j,azinum) = azimuthal(j,azinum) + acs(j,k)*azi(k)
      END DO; END DO

   END IF

   k = azinum
   IF(cartspher == 1) THEN
      xyz(1,k) = aziscalex1
      xyz(2,k) = aziscalex2
      xyz(3,k) = aziscalex3
   ELSE IF(cartspher == 2) THEN
      xyz(1,k)=aziscalex2*sin(x3sc)*cos(x1sc)
      xyz(2,k)=aziscalex2*sin(x3sc)*sin(x1sc)
      xyz(3,k)=aziscalex2*cos(x3sc)
   END IF
   dum_int(1)=3
   dum_int(2)=azinum
   CALL save_single(2,file_id,dum_int(1:2),xyz,'xyz')
   CALL save_single(2,file_id,dum_int(1:2),azimuthal,'Azimuthal Anisotropy')
   DEALLOCATE(azimuthal,xyz,idx)

   print *,'Save TIaxis orientation'
   print * 
   CALL save_single(2,file_id,dum_int(1:2),TIaxis,'TIaxis')
   DEALLOCATE(TIaxis)

   !Terminate access to the file.
   CALL H5Fclose_f(file_id, error)

   CALL H5close_f(error)
  
   filenamexmf = str2//'XDMF.azianis'//dt_str5//'.xmf'

   OPEN(19,file=filenamexmf,status='replace')
   WRITE(19,'(a)') '<?xml version="1.0" ?>'
   WRITE(19,'(a)') '<Xdmf xmlns:xi="http://www.w3.org/2001/XInclude" Version="2.0">'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') ' <Domain>'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '   <Grid Name="materialSwarm" >'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a,1PE12.4,a)') '      <Time Value="',timesum,'" />'
   WRITE(19,*) ' '
   WRITE(19,'(a,i0,a)') '          <Topology Type="POLYVERTEX" NodesPerElement="',azinum,'"> </Topology>'
   WRITE(19,'(a)') '          <Geometry Type="XYZ">'
   WRITE(19,'(a,i0,a,a,a)') '             <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',azinum,' 3">azianis',dt_str5,'.h5:/xyz </DataItem>'
   WRITE(19,'(a)') '          </Geometry>'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '          <Attribute Type="Vector" Center="Node" Name="Azimuthal Anisotropy">'
   WRITE(19,'(a,i0,a,a,a)') '             <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',azinum,' 3">azianis',dt_str5,'.h5:/Azimuthal Anisotropy</DataItem>'
   WRITE(19,'(a)') '          </Attribute>'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '          <Attribute Type="Vector" Center="Node" Name="TI axis">'
   WRITE(19,'(a,i0,a,a,a)') '             <DataItem Format="HDF" NumberType="Float" Precision="4" Dimensions="',azinum,' 3">azianis',dt_str5,'.h5:/TIaxis</DataItem>'
   WRITE(19,'(a)') '          </Attribute>'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '   </Grid>'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') ' </Domain>'
   WRITE(19,'(a)') ' '
   WRITE(19,'(a)') '</Xdmf>'

   CLOSE(19)
 
10 END IF

DEALLOCATE(Savn,Rhon,fsen,X1,X2,X3)
IF(icomod == 1) DEALLOCATE(xico,trico,nodico)

!Values of the input file, for the next file
nx11 = nxin(1) ; nx31 = nxin(2) ; nx1ref = nxin(3) ; nx3ref = nxin(4) ; nx21 = nxin(5)

END SUBROUTINE eulerian_output 

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine upperleft, upper left node of the cell that contains a point !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE upperleft(X,nx,step,x0,i)

   !Upper left node: smallest i such that X(i+1) >= x0, between 1 and nx-1.
   !The first guess is exact for a regular grid, except for rounding errors

   IMPLICIT NONE

   INTEGER :: nx,i
   DOUBLE PRECISION :: X(nx),step,x0

   i = MAX(1,MIN(nx-1,INT(MAX(0d0,MIN((x0-X(1))/step,DBLE(nx)))) + 1))

   DO WHILE (i > 1)
      IF(X(i) < x0) EXIT
      i = i - 1
   END DO
   DO WHILE (i < nx-1)
      IF(X(i+1) >= x0) EXIT
      i = i + 1
   END DO

   END SUBROUTINE upperleft

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine mark2node, (bi-/tri-)linear interpolation of the aggregates !!!
!!! properties to the nodes of the tomographic grid                        !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE mark2node

   USE comvar
   USE voigt21
   USE omp_lib

   IMPLICIT NONE

   INTEGER :: i1,i2,i3,i,j,k,m,n,gi,gj,gijk,x,y,z,yyy,yyn,yy,nnode
   INTEGER :: nz3,nrow,nent,col2,col3,ir,nempty,nwarn
   INTEGER :: shift(8)
   ! position of the nodes of a cell with respect to the first one

   INTEGER, DIMENSION(:), ALLOCATABLE :: irowa,icell,first,list
   ! irowa = row of cells along axis 1 that contains the aggregate (0 = outside of the grid)
   ! icell = first node of the cell that contains the aggregate
   ! list  = aggregates sorted by row; first = position of the first one of each row

   DOUBLE PRECISION :: xx,zz,w(8),w1,w2,w3,w4,lr,rr,cr,lr1,cr1
   DOUBLE PRECISION, DIMENSION (:), ALLOCATABLE :: wt
   DOUBLE PRECISION, DIMENSION (:,:), ALLOCATABLE :: xyz
   ! normalised distances from the first node of the cell

!	                   
!	                   
!	                   
!	          3----4   
!       +Y	  |    |   
!	|         |    |  
!	|         |    | 
!	|         1----2
!	|  
!	----- +X

x=1
y=nx11
z=nx11*nx21

nnode = 4 ; nz3 = 1
IF(dimensions == 3) THEN
   nnode = 8 ; nz3 = nx31-1
END IF

shift = (/0,x,y,x+y,z,x+z,y+z,x+y+z/)

!Rows of cells along axis 1
nrow = (nx21-1)*nz3*yinyang

!In Yin-Yang grids, aggregates can contribute to both grids 
nent = marknum*yinyang

ALLOCATE(irowa(nent),icell(nent),xyz(3,nent),first(nrow+1),list(nent))

!!! Find the cell that contains each aggregate
!$omp parallel do schedule(static) private(m,n,yyn,yyy,lr,rr,cr,lr1,cr1,i1,i2,i3)
DO m = 1,marknum

   DO yyn = 1,yinyang
      irowa(m + (yyn-1)*marknum) = 0
   END DO

   lr = mx1(m) ; rr = mx2(m) ; cr = mx3(m)

   IF(Sav(v11,m) <= 0d0) CYCLE
   IF(lr < n1first .OR. lr > n1last) CYCLE
   IF(rr < n2first .OR. rr > n2last) CYCLE
   IF(dimensions == 3) THEN
      IF(Sav(v11,m) >= 1d4) CYCLE
      IF(cr < n3first .OR. cr > n3last) CYCLE
   END IF

   DO yyn = 1,yinyang

      yyy = mYY(m)

      !Check if possible to interpolate to the other grid
      IF(yyn == 2) THEN
         CALL yin2yang(lr,cr,lr1,cr1)
         IF(lr1 < n1first .OR. lr1 > n1last) CYCLE
         IF(cr1 < n3first .OR. cr1 > n3last) CYCLE
         lr = lr1 ; cr = cr1
         yyy = 3 - yyy
      END IF

      n = m + (yyn-1)*marknum

      !Find nearest upper left node
      CALL upperleft(X1,nx11,nstepx1,lr,i1)
      CALL upperleft(X2,nx21,nstepx2,rr,i2)
      i3 = 1
      xyz(1,n) = MAX(0d0,MIN(1d0,(lr-X1(i1))/(X1(i1+1)-X1(i1))))
      xyz(2,n) = MAX(0d0,MIN(1d0,(rr-X2(i2))/(X2(i2+1)-X2(i2))))
      xyz(3,n) = 0d0
      IF(dimensions == 3) THEN
         CALL upperleft(X3,nx31,nstepx3,cr,i3)
         xyz(3,n) = MAX(0d0,MIN(1d0,(cr-X3(i3))/(X3(i3+1)-X3(i3))))
      END IF

      icell(n) = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z
      irowa(n) = i2 + (i3-1)*(nx21-1) + (yyy-1)*(nx21-1)*nz3

   END DO

END DO
!$omp end parallel do

!!! Sort the aggregates by row (counting sort)
first = 0
DO n = 1,nent
   IF(irowa(n) > 0) first(irowa(n)+1) = first(irowa(n)+1) + 1
END DO
first(1) = 1
DO i = 2,nrow+1
   first(i) = first(i) + first(i-1)
END DO
DO n = 1,nent
   IF(irowa(n) > 0) THEN
      list(first(irowa(n))) = n
      first(irowa(n)) = first(irowa(n)) + 1
   END IF
END DO
DO i = nrow+1,2,-1
   first(i) = first(i-1)
END DO
first(1) = 1

DEALLOCATE(irowa)

!!! Interpolate to the nodes
!Rows processed at the same time never share a node: they differ by at least
!two cells along axis 2 or 3. The result does not depend on the number of threads
ALLOCATE(wt(nodenum*yinyang))

!$omp parallel private(i,n,m,yyy,i2,i3,ir,gi,gj,j,k,w,col2,col3)

!$omp do schedule(static)
DO gi = 1,nodenum*yinyang
   Savn(:,gi) = 0d0 ; Rhon(gi) = 0d0 ; fsen(gi) = 0d0 ; wt(gi) = 0d0
END DO
!$omp end do

DO col3 = 1,2 ; DO col2 = 1,2

   !$omp do collapse(3) schedule(dynamic)
   DO yyy = 1,yinyang
   DO i3 = col3,nz3,2
   DO i2 = col2,nx21-1,2

      ir = i2 + (i3-1)*(nx21-1) + (yyy-1)*(nx21-1)*nz3

      DO i = first(ir),first(ir+1)-1

         n  = list(i)
         m  = n
         IF(m > marknum) m = m - marknum
         gi = icell(n)

         w(1) = (1d0-xyz(1,n))*(1d0-xyz(2,n))
         w(2) =      xyz(1,n) *(1d0-xyz(2,n))
         w(3) = (1d0-xyz(1,n))*     xyz(2,n)
         w(4) =      xyz(1,n) *     xyz(2,n)
         IF(nnode == 8) THEN
            w(5:8) = w(1:4)*xyz(3,n)
            w(1:4) = w(1:4)*(1d0-xyz(3,n))
         END IF

         DO j = 1,nnode
            gj = gi + shift(j)
            !$omp simd
            DO k = 1,21
               Savn(k,gj) = Savn(k,gj) + Sav(k,m)*w(j)
            END DO
            Rhon(gj) = Rhon(gj) + rho(m)*w(j)
            fsen(gj) = fsen(gj) + ln_fse(m)*w(j)
            wt(gj)   = wt(gj)   + w(j)
         END DO

      END DO

   END DO ; END DO ; END DO
   !$omp end do

END DO ; END DO

!$omp end parallel

DEALLOCATE(icell,xyz,first,list)

!!! Normalization
nempty = 0 ; nwarn = 0
!$omp parallel do schedule(static) reduction(+:nempty,nwarn)
DO gi = 1,nodenum*yinyang
   IF(wt(gi) > 0d0) THEN
      Savn(:,gi) = Savn(:,gi)/wt(gi)
      Rhon(gi) = Rhon(gi)/wt(gi)
      fsen(gi) = fsen(gi)/wt(gi)
      IF(Savn(v11,gi) > 1500d0 .OR. Rhon(gi) < 100d0) nwarn = nwarn + 1
   ELSE
      nempty = nempty + 1
   END IF
END DO
!$omp end parallel do

IF(nempty > 0 .AND. reflectmod == 0) THEN
   write(*,'(a,i0,a,i0)') ' Empty nodes: ',nempty,' of ',nodenum*yinyang
   write(*,*)
END IF
IF(nwarn > 0 .AND. dimensions == 3) THEN
   write(*,'(a,i0)') ' WARNING: nodes with C11 > 1500 GPa or density < 100 kg/m3: ',nwarn
   write(*,*)
END IF

DEALLOCATE(wt)

!!! Boundary nodes of Yin-Yang grid: interpolated from the other grid
IF(yinyang > 1) THEN

DO yyy = 1,yinyang

   yy = 3 - yyy

   !$omp parallel do collapse(2) schedule(static) &
   !$omp private(i1,i2,i3,i,k,gi,gijk,lr,cr,xx,zz,w1,w2,w3,w4)
   DO i3 = 1,nx31
   DO i2 = 1,nx21
   DO i1 = 1,nx11
    
      IF(i1 == 1 .OR. i1 == nx11 .OR. i3 == 1 .OR. i3 == nx31) THEN

      gi = nodenum*(yyy-1) + i1 + (i2-1)*y + (i3-1)*z

      CALL yin2yang(X1(i1),X3(i3),lr,cr)
     
      !Find nearest upper left node
      CALL upperleft(X1,nx11,nstepx1,lr,i)
      CALL upperleft(X3,nx31,nstepx3,cr,k)

      xx = (lr-X1(i))/(X1(i+1)-X1(i))
      if(lr >= X1(nx11)) xx = 1d0
      if(xx > 1d0 .or. xx < 0d0) then
      print *,'X',xx,lr,X1(i),X1(i+1)-X1(i)
      stop
      end if

      zz = (cr-X3(k))/(X3(k+1)-X3(k))
      if(cr >= X3(nx31)) zz = 1d0
      if(zz > 1d0 .or. zz < 0d0) then
      print *,'Z',zz,cr,X3(k),X3(k+1)-X3(k)
      stop
      end if
      
      gijk = nodenum*(yy-1) + i + (i2-1)*y + (k-1)*z

      !Weights
      w1 = (1d0-xx)*(1d0-zz)
      w2 =      xx *(1d0-zz)
      w3 = (1d0-xx)* zz 
      w4 =      xx * zz 

      Savn(:,gi) = Savn(:,gijk  )*w1 + Savn(:,gijk+x  )*w2 + &
                   Savn(:,gijk+z)*w3 + Savn(:,gijk+x+z)*w4     
      Rhon(  gi) = Rhon(  gijk  )*w1 + Rhon(  gijk+x  )*w2 + &
                   Rhon(  gijk+z)*w3 + Rhon(  gijk+x+z)*w4     
      fsen(  gi) = fsen(  gijk  )*w1 + fsen(  gijk+x  )*w2 + &
                   fsen(  gijk+z)*w3 + fsen(  gijk+x+z)*w4     

      END IF

   END DO ; END DO ; END DO
   !$omp end parallel do

END DO

END IF
!End Boundary nodes of Yin-Yang grid

END SUBROUTINE mark2node

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine mark2ico, as mark2node for the icosahedral grid: linear     !!!
!!! interpolation in the 6 nodes of the prism that contains the aggregate  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE mark2ico

USE comvar
USE voigt21
USE icogrid

IMPLICIT NONE

INTEGER :: i,j,k,ii,m,gi,col,nempty,nwarn
INTEGER, DIMENSION(:), ALLOCATABLE :: ilay,first,list
! ilay = layer of cells that contains the aggregate (0 = outside of the grid)
! list = aggregates sorted by layer; first = position of the first one of each layer
INTEGER, DIMENSION(:,:), ALLOCATABLE :: nod
DOUBLE PRECISION :: lr,cr,lr1,cr1,wr
DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: wt
DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: w
! nodes of the triangle and weights; w(4) = normalised radial distance

ALLOCATE(ilay(marknum),nod(3,marknum),w(4,marknum),first(nx21),list(marknum),wt(nodenum))

!!! Find the cell that contains each aggregate
!$omp parallel do schedule(static) private(m,lr,cr,lr1,cr1,i)
DO m = 1,marknum

   ilay(m) = 0
   IF(Sav(v11,m) <= 0d0 .OR. Sav(v11,m) >= 1d4) CYCLE
   IF(mx2(m) < n2first .OR. mx2(m) > n2last) CYCLE

   lr = mx1(m) ; cr = mx3(m)
   IF(mYY(m) == 2) THEN
      CALL yin2yang(lr,cr,lr1,cr1)
      lr = lr1 ; cr = cr1
   END IF

   CALL locateico((/sin(cr)*cos(lr),sin(cr)*sin(lr),cos(cr)/),nod(:,m),w(1:3,m))
   CALL upperleft(X2,nx21,nstepx2,mx2(m),i)
   w(4,m) = MAX(0d0,MIN(1d0,(mx2(m)-X2(i))/(X2(i+1)-X2(i))))
   ilay(m) = i

END DO
!$omp end parallel do

!!! Sort the aggregates by layer (counting sort)
first = 0
DO m = 1,marknum
   IF(ilay(m) > 0) first(ilay(m)+1) = first(ilay(m)+1) + 1
END DO
first(1) = 1
DO i = 2,nx21
   first(i) = first(i) + first(i-1)
END DO
DO m = 1,marknum
   IF(ilay(m) > 0) THEN
      list(first(ilay(m))) = m
      first(ilay(m)) = first(ilay(m)) + 1
   END IF
END DO
DO i = nx21,2,-1
   first(i) = first(i-1)
END DO
first(1) = 1

!!! Interpolate to the nodes
!Layers processed at the same time never share a node.
!The result does not depend on the number of threads
!$omp parallel private(i,j,k,ii,m,gi,wr)

!$omp do schedule(static)
DO gi = 1,nodenum
   Savn(:,gi) = 0d0 ; Rhon(gi) = 0d0 ; fsen(gi) = 0d0 ; wt(gi) = 0d0
END DO
!$omp end do

DO col = 1,2
   !$omp do schedule(dynamic)
   DO i = col,nx21-1,2
      DO ii = first(i),first(i+1)-1
         m = list(ii)
         DO j = 1,6
            IF(j <= 3) THEN
               gi = nod(j,m) + (i-1)*nx11
               wr = w(j,m)*(1d0-w(4,m))
            ELSE
               gi = nod(j-3,m) + i*nx11
               wr = w(j-3,m)*w(4,m)
            END IF
            !$omp simd
            DO k = 1,21
               Savn(k,gi) = Savn(k,gi) + Sav(k,m)*wr
            END DO
            Rhon(gi) = Rhon(gi) + rho(m)*wr
            fsen(gi) = fsen(gi) + ln_fse(m)*wr
            wt(gi)   = wt(gi)   + wr
         END DO
      END DO
   END DO
   !$omp end do
END DO

!$omp end parallel

!!! Normalization
nempty = 0 ; nwarn = 0
!$omp parallel do schedule(static) reduction(+:nempty,nwarn)
DO gi = 1,nodenum
   IF(wt(gi) > 0d0) THEN
      Savn(:,gi) = Savn(:,gi)/wt(gi)
      Rhon(gi) = Rhon(gi)/wt(gi)
      fsen(gi) = fsen(gi)/wt(gi)
      IF(Savn(v11,gi) > 1500d0 .OR. Rhon(gi) < 100d0) nwarn = nwarn + 1
   ELSE
      nempty = nempty + 1
   END IF
END DO
!$omp end parallel do

IF(nempty > 0) THEN
   write(*,'(a,i0,a,i0)') ' Empty nodes: ',nempty,' of ',nodenum
   write(*,*)
END IF
IF(nwarn > 0) THEN
   write(*,'(a,i0)') ' WARNING: nodes with C11 > 1500 GPa or density < 100 kg/m3: ',nwarn
   write(*,*)
END IF

DEALLOCATE(ilay,nod,w,first,list,wt)

END SUBROUTINE mark2ico

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! P- and S-wave moduli along the direction of the incoming wave (qhat)   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE SLOWNESS(gi,PwaveMod,SwaveMod)
   
USE comvar
USE voigt21

IMPLICIT NONE
  
INTEGER :: ti(1),gi,j
DOUBLE PRECISION :: PwaveMod,SwaveMod
DOUBLE PRECISION, DIMENSION(3) :: evals,evals0 
DOUBLE PRECISION, DIMENSION(3,3) :: mtens,evects0

!Christoffel tensor
CALL christoffel(Savn(:,gi),qhat,mtens)

!Find 3 wave moduli
CALL DSYEVQ3(mtens,evects0,evals0)

!Sort from smallest to biggest
DO j = 1,3
   ti = MINLOC(evals0)
   evals(j) = evals0(ti(1))
   evals0(ti(1))= 1d60
END DO

PwaveMod = evals(3)
SwaveMod = evals(2)
!SwaveMod = 0.5d0*(evals(2) + evals(1))

RETURN

END SUBROUTINE SLOWNESS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
