 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------
 !! ---------------------------------------------------------------------------
 !!
 !!    Copyright (c) 2018-2026, Università di Padova, Manuele Faccenda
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
!!! Loading hdf5 files                                                     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !loadmode = 0 --> load velocity field
   !loadmode = 1 --> load P-T fields
   !loadmode = 2 --> load all fields
   SUBROUTINE load(loadmode,t,input_dir)

   USE comvar
   USE fegrid
   use omp_lib
   USE hdf5   

   IMPLICIT NONE

   !M3E!!!!!!!!!!!!
   include 'mpif.h'
   !M3E!!!!!!!!!!!!

   INTEGER :: i1,i2,i3,i4,t,yy,loadmode
   CHARACTER (5) :: dt_str5
   CHARACTER (500) :: filename,str
   CHARACTER (len=*) :: input_dir
   CHARACTER (len(trim(input_dir))) :: str1  
   DOUBLE PRECISION :: datadb(2),lr,cr,vxx,vzz,koef1,koef2,ttime,rem
   DOUBLE PRECISION :: h1,h2,h3 !size of the smallest cell next to the node
   DOUBLE PRECISION ,DIMENSION(:), ALLOCATABLE :: V1,V2,V3,Fd0,Tk0,Pa0
   INTEGER(HID_T)  :: file_id !Handles
   INTEGER     ::   error  ! Error flag
   LOGICAL     ::   found

   INTEGER, DIMENSION(1:1) :: dims1D ! to avoid warning (rank mismatch) during compilation

   !M3E!!!!!!!!!!!!!!!!!!!!!
   integer :: errMPI,rankMPI
   !M3E!!!!!!!!!!!!!!!!!!!!!

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Get MPI info
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   rankMPI = rankMPI + 1
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if (rankMPI .eq. 1 ) then
      OPEN(19,file='cycle.txt',status='replace')
      write(19,"(a)")  'VTP file number'
      write(19,'(i4)') t
      write(19,"(a)")  'Cycle'
      CLOSE(19)
   endif

   str1=trim(input_dir)
   write(dt_str5,'(i5.5)') t
   str='vtp'//dt_str5//'.h5'

   if (rankMPI .eq. 1 ) then
      write(*,"(a)") '--------------------------------------------------------'
      write(*,*)
      write(*,'(a,a)') ' LOAD FILE ',trim(str)
      write(*,*)
   endif

   filename = str1//str

!!! Load input files in hdf5 format

   !Initialize FORTRAN interface.

   CALL H5open_f (error)

   !Time-dependent flow: time of the previous file. It does not depend on the order in which the files are loaded
   dims1D = 2
   IF(t > Tinit) THEN
      write(dt_str5,'(i5.5)') t-Tstep
      CALL H5Fopen_f(str1//'vtp'//dt_str5//'.h5', H5F_ACC_RDONLY_F, file_id, error)
      CALL loadsave_double(1,1,file_id,dims1D,H5T_NATIVE_DOUBLE,datadb,'Time',0)
      CALL H5Fclose_f(file_id, error)
      timesum0 = datadb(2)
   END IF

   ! Open a new file using default properties.

   CALL H5Fopen_f(filename, H5F_ACC_RDONLY_F, file_id, error)

   !Load input parameters
   CALL loadsave_double(1,1,file_id,dims1D,H5T_NATIVE_DOUBLE,datadb,'Time',0)
   dt0=datadb(1)
   timesum=datadb(2)

   !The flow of a file is used from the time of the previous file to the time of the file.
   !For the first file, this interval is given by the first value of 'Time'
   IF(t > Tinit) dt0 = timesum - timesum0
   IF(Tinit < Tend .AND. .NOT. dt0 > 0d0) THEN
      if ( rankMPI .eq. 1 ) print *,'Time interval of ',trim(str),' not positive: check the attribute Time = ',datadb ; stop
   END IF

   !Finite element grid
   IF(feactive) THEN
      CALL fe_load(file_id,loadmode,ptmod,fractdislmod,dt)
      CALL H5Fclose_f(file_id, error)
      CALL H5close_f(error)
      IF(loadmode == 1) RETURN
      GOTO 10
   END IF
 
   !Load velocity field
   yy = yinyang
   IF(loadmode .NE. 1) THEN
      ALLOCATE(V1(nodenum*yy),V2(nodenum*yy))
      dims1D = nodenum*yy
      CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,V1,'Nodes/V1',0)!Vx/VPhi
      CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,V2,'Nodes/V2',0)!Vy/Vradial
      IF(dimensions == 3) THEN
         ALLOCATE(V3(nodenum*yy))
         CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,V3,'Nodes/V3',0)!Vz/Vcolat 
      END IF
   END IF

   !Load temperature and pressure
   IF(ptmod > 0 .AND. loadmode > 0) THEN 
      ALLOCATE(Tk0(nodenum*yy),Pa0(nodenum*yy)) 
      CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,Tk0,'Nodes/Tk',0)
      CALL H5Lexists_f(file_id, 'Nodes/P', found, error)
      IF(found) CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,Pa0,'Nodes/P',0)
      IF(.NOT. found) CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,Pa0,'Nodes/Pr',0)
   END IF

   !Load fraction of deformation accommodated by dislocation creep
   IF(fractdislmod > 0 .AND. loadmode > 1) THEN 
      ALLOCATE(Fd0(nodenum*yy))
      CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,Fd0,'Nodes/Fd',0)
   END IF

   !Terminate access to the file.
   CALL H5Fclose_f(file_id, error)

   !Close FORTRAN interface.
   CALL H5close_f(error)
!!! End Load input files in hdf5 format

!!! Load V,T,P,Fd fields into 4-D and 5-D arrays
   DO yy = 1, yinyang

   !$omp parallel do & 
   !$omp schedule(static) &
   !$omp shared(V1,V2,V3,Ui,Tk0,Tk,Pa0,Pa,Fd0,Fd) &
   !$omp private(i1,i2,i3,i4) &    
   !$omp firstprivate(nx1,nx2,nx3,nodenum,yy,dimensions,ptmod,fractdislmod,loadmode)
   DO i3 = 1, nx3
      DO i2 = 1, nx2
         DO i1 = 1, nx1
         
         !Global index
         i4 = nodenum*(yy-1) + i2 + (i1-1)*nx2 + (i3-1)*nx1*nx2

         IF(loadmode .NE. 1) THEN
            Ui(yy,1,i1,i2,i3)=V1(i4)
            Ui(yy,2,i1,i2,i3)=V2(i4)
            IF(dimensions == 3) Ui(yy,3,i1,i2,i3)=V3(i4)
         END IF

         IF(ptmod > 0 .AND. loadmode > 0) THEN
            if(Tk0(i4) < 0.0) Tk0(i4) = 0.0
            Tk(yy,i1,i2,i3) = Tk0(i4)
            if(Pa0(i4) < 0.0) Pa0(i4) = 0.0
            Pa(yy,i1,i2,i3) = Pa0(i4)
         END IF

         IF(fractdislmod > 0 .AND. loadmode > 1) THEN
            !sII = Fd0(i4)
            !if(sII>=1d6) Fd(yy,i1,i2,i3) = 1d0
            !if(sII< 1d6) Fd(yy,i1,i2,i3) = 0d0
            Fd(yy,i1,i2,i3) = Fd0(i4)
         END IF

         END DO
      END DO
   END DO
   !$omp end parallel do

   END DO
!!! End Load V,T,P,Fd fields into 4-D and 5-D arrays

   !Check the fraction of dislocation creep (differences < 1e-6 are rounding errors of the interpolation)
   IF(rankMPI .eq. 1 .AND. fractdislmod > 0 .AND. loadmode > 1) THEN
      IF(MINVAL(Fd0) < -1d-6 .OR. MAXVAL(Fd0) > 1d0+1d-6) THEN
         write(*,"(a,i12,a,2es12.4)") ' WARNING: fraction of disl. creep < 0 or > 1 at ', &
            COUNT(Fd0 < -1d-6 .OR. Fd0 > 1d0+1d-6),' nodes. Min, max = ',MINVAL(Fd0),MAXVAL(Fd0)
         write(*,*)
      END IF
   END IF

   IF(loadmode .NE. 1) THEN
      DEALLOCATE(V1,V2)
      IF(dimensions == 3) DEALLOCATE(V3)
   END IF
   IF(ptmod > 0 .AND. loadmode > 0) DEALLOCATE(Tk0,Pa0)
   IF(fractdislmod > 0 .AND. loadmode > 1) DEALLOCATE(Fd0)

   !Return after loading initial P-T fields only to setup initial rocktype
   IF(loadmode == 1) RETURN

   IF(basicstag == 2 .AND. cartspher == 2) THEN
      print *,'Staggered grid not available yet for spherical coordinates' ; stop
   END IF

!!! 2D model
   IF(dimensions == 2) THEN

!!! Convert Vlong from m/s to rad/s for advection
   IF(cartspher == 2) THEN

      DO i2 = 1, nx2    
         DO i1 = 1, nx1   
            !VPhi(rad/s) = VPhi(m/s)/R
            IF(Ui(1,1,i1,i2,1) .NE. 0) Ui(1,1,i1,i2,1)=Ui(1,1,i1,i2,1)/X2(i2)               
         END DO
      END DO

   END IF
!!! End Convert Vlong from m/s to rad/s for advection

!!! Check advection timestep 
   dt = 1d30
   DO i2 = 1, nx2    
      h2 = MIN(dX2(MAX(i2-1,1)),dX2(MIN(i2,nx2-1)))
      DO i1 = 1, nx1   
         h1 = MIN(dX1(MAX(i1-1,1)),dX1(MIN(i1,nx1-1)))
         if(Ui(1,1,i1,i2,1)/= 0 .AND. dt > ABS(h1/2/Ui(1,1,i1,i2,1))) dt = ABS(h1/2/Ui(1,1,i1,i2,1)) 
         if(Ui(1,2,i1,i2,1)/= 0 .AND. dt > ABS(h2/2/Ui(1,2,i1,i2,1))) dt = ABS(h2/2/Ui(1,2,i1,i2,1)) 
      END DO
   END DO
!!! End Check advection timestep 

   END IF

!!! END 2D model

!!! 3D model
   IF(dimensions == 3) THEN

   IF(cartspher == 2) THEN

      DO yy = 1, yinyang

!!! Convert Vcolat and Vphi of Yang grid from Yin to Yang grid coordinate system    
         IF(yy == 2) THEN

            !$omp parallel do & 
            !$omp schedule(static) &
            !$omp shared(X1,X3,Ui) &
            !$omp private(i1,i2,i3,lr,cr,vxx,vzz,koef1,koef2) &    
            !$omp firstprivate(nx1,nx2,nx3,yy)
            DO i3 = 1, nx3    
               DO i2 = 1, nx2    
                  DO i1 = 1, nx1   
                     CALL yin2yang(X1(i1),X3(i3),lr,cr)
                     koef1 = -sin(X1(i1))*sin(lr)
                     koef2 =  cos(lr)/sin(X3(i3))
                     if(isnan(koef2) .OR. cos(X1(i1)) == 0d0 .OR. ABS(sin(cr))<1.0d-10) koef2 = 0d0
                     vxx = Ui(yy,1,i1,i2,i3)
                     vzz = Ui(yy,3,i1,i2,i3)
                     Ui(yy,1,i1,i2,i3) = koef1*vxx + koef2*vzz
                     Ui(yy,3,i1,i2,i3) = koef1*vzz - koef2*vxx
                  END DO
               END DO
            END DO
            !$omp end parallel do

         END IF
!!! End Convert Vcolat and Vphi of Yang grid from Yin to Yang grid coordinate system    

!!! Convert Vcolat and Vphi from m/s to rad/s for advection
         !$omp parallel do & 
         !$omp schedule(static) &
         !$omp shared(X1,X2,X3,Ui) &
         !$omp private(i1,i2,i3,lr,cr) &    
         !$omp firstprivate(nx1,nx2,nx3,yy,pi)
         DO i3 = 1, nx3    
            DO i2 = 1, nx2    
               DO i1 = 1, nx1   
                  !Vcolat(rad/s) = Vcolat(m/s)/R
                  IF(Ui(yy,3,i1,i2,i3) /= 0) Ui(yy,3,i1,i2,i3)=Ui(yy,3,i1,i2,i3)/X2(i2)               
                  !Vphi(rad/s) = Vphi(m/s)/R/sin(theta)
                  IF(Ui(yy,1,i1,i2,i3) /= 0 .AND. X3(i3) /= 0 .AND. X3(i3) /= pi) THEN
                     Ui(yy,1,i1,i2,i3)=Ui(yy,1,i1,i2,i3)/X2(i2)/sin(X3(i3))
                  ENDIF
               END DO
            END DO
         END DO
         !$omp end parallel do
!!! End Convert Vcolat and Vphi from m/s to rad/s for advection

      END DO

   END IF

!!! Check advection timestep 
   dt = 1d30
   
   DO yy = 1, yinyang
      DO i3 = 1, nx3    
         h3 = MIN(dX3(MAX(i3-1,1)),dX3(MIN(i3,nx3-1)))
         DO i2 = 1, nx2    
            h2 = MIN(dX2(MAX(i2-1,1)),dX2(MIN(i2,nx2-1)))
            DO i1 = 1, nx1   
               h1 = MIN(dX1(MAX(i1-1,1)),dX1(MIN(i1,nx1-1)))
               if(Ui(yy,1,i1,i2,i3)/= 0 .AND. dt > ABS(h1/2/Ui(yy,1,i1,i2,i3))) dt = ABS(h1/2/Ui(yy,1,i1,i2,i3)) 
               if(Ui(yy,2,i1,i2,i3)/= 0 .AND. dt > ABS(h2/2/Ui(yy,2,i1,i2,i3))) dt = ABS(h2/2/Ui(yy,2,i1,i2,i3)) 
               if(Ui(yy,3,i1,i2,i3)/= 0 .AND. dt > ABS(h3/2/Ui(yy,3,i1,i2,i3))) dt = ABS(h3/2/Ui(yy,3,i1,i2,i3)) 
            END DO
         END DO
      END DO
   END DO
!!! End Check advection timestep 

   END IF
!!! END 3D model

!!! Compute true timestep and number of cycles for the current velocity field

10 IF(Tinit <  Tend) ttime = dt0     
   IF(Tinit == Tend) ttime = timemax

   numdt = FLOOR(ttime/dt)
   rem =MOD(ttime,dt)
   IF(rem > 0) THEN
      numdt = numdt + 1
      dt = ttime /REAL(numdt)
   END IF

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,1es13.6)') ' TOTAL TIMESTEP     = ',ttime
      write(*,*)
      write(*,'(a,1es13.6,a,i13)') ' ADVECTION TIMESTEP = ',dt,', NUMBER OF CYCLES = ',numdt
      write(*,*)
   endif

!!! End Compute true timestep and number of cycles for the current velocity field

   RETURN

   END SUBROUTINE load

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine load_grid, coordinates of the nodes of the Eulerian grid    !!!
!!! The datasets Nodes/gx, gy, gz (or Grid/X1, X2, X3) are used only if    !!!
!!! the spacing is variable                                                !!!
!!! Only their relative spacing is used: units and origin can differ from  !!!
!!! those of the input file, which defines the limits of the grid          !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE load_grid(t,input_dir)

   USE comvar
   USE fegrid
   USE hdf5

   IMPLICIT NONE

   !M3E!!!!!!!!!!!!
   include 'mpif.h'
   !M3E!!!!!!!!!!!!

   INTEGER, INTENT(IN) :: t
   CHARACTER (len=*), INTENT(IN) :: input_dir
   CHARACTER (5) :: dt_str5
   INTEGER(HID_T) :: file_id
   INTEGER :: error,errMPI,rankMPI

   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)

   write(dt_str5,'(i5.5)') t

   CALL H5open_f (error)
   CALL H5Fopen_f(trim(input_dir)//'vtp'//dt_str5//'.h5', H5F_ACC_RDONLY_F, file_id, error)

   CALL load_axis('gx','X1',nx1,x1min,x1max,x1stp,X1,dX1)
   CALL load_axis('gy','X2',nx2,x2min,x2max,x2stp,X2,dX2)
   IF(dimensions == 3) CALL load_axis('gz','X3',nx3,x3min,x3max,x3stp,X3,dX3)

   CALL H5Fclose_f(file_id, error)
   CALL H5close_f(error)

   !Finite element grid (see fegrid.f90)
   IF(dimensions == 3 .AND. cartspher == 2) CALL fe_init(trim(input_dir)//'vtp'//dt_str5//'.h5',rankMPI+1)

   CONTAINS

      SUBROUTINE load_axis(name1,name2,nx,xmin,xmax,xstp,X,dX)

      CHARACTER (len=2), INTENT(IN) :: name1,name2
      INTEGER, INTENT(IN) :: nx
      DOUBLE PRECISION, INTENT(IN) :: xmin,xmax,xstp
      DOUBLE PRECISION, INTENT(INOUT) :: X(nx),dX(nx-1)

      INTEGER :: i
      INTEGER(HID_T) :: dataset_id,dataspace_id
      INTEGER(HSIZE_T) :: npoints
      INTEGER, DIMENSION(1:1) :: dims1D
      DOUBLE PRECISION :: g(nx)
      CHARACTER (len=8) :: path
      LOGICAL :: found

      path = 'Nodes/'//name1
      CALL H5Lexists_f(file_id, path, found, error)
      IF(.NOT. found) THEN
         path = 'Grid/'//name2
         CALL H5Lexists_f(file_id, 'Grid', found, error)
         IF(found) CALL H5Lexists_f(file_id, trim(path), found, error)
      END IF
      IF(.NOT. found) RETURN

      CALL H5Dopen_f(file_id, trim(path), dataset_id, error)
      CALL H5Dget_space_f(dataset_id, dataspace_id, error)
      CALL H5Sget_simple_extent_npoints_f(dataspace_id, npoints, error)
      CALL H5Sclose_f(dataspace_id, error)
      CALL H5Dclose_f(dataset_id, error)
      IF(npoints /= nx) RETURN

      dims1D = nx
      CALL loadsave_double(0,1,file_id,dims1D,H5T_NATIVE_DOUBLE,g,trim(path),0)

      !Limits of the input file
      g = xmin + (g-g(1))/(g(nx)-g(1))*(xmax-xmin)

      !Regular grid
      IF(MAXVAL(ABS(g-X)) < 1d-3*xstp) RETURN

      DO i = 1, nx-1
         IF(.NOT. (g(i+1) > g(i))) THEN
            print *,'Coordinates of the nodes not in increasing order in ',path ; stop
         END IF
      END DO

      X = g
      X(1) = xmin ; X(nx) = xmax
      dX = X(2:nx) - X(1:nx-1)

      !Maximum displacement in 2 bytes = 2 average cells for each cycle, of at most half a cell
      IF(MAXVAL(dX) > 3.9d0*xstp) trajmode0 = 0

      if ( rankMPI .eq. 0 ) then
         write(*,'(a,a,a,1es12.4,a,1es12.4)') ' Variable grid spacing from ',path,' : min ',MINVAL(dX),' , max ',MAXVAL(dX)
         write(*,*)
      endif

      END SUBROUTINE load_axis

   END SUBROUTINE load_grid

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine yin2yang, find coordinates in other spherical grid          !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE yin2yang(lr,cr,lr1,cr1)            

   USE comvar

   IMPLICIT NONE

   DOUBLE PRECISION :: lr,cr,lr1,cr1,sinl,cosl,sinc,cosc,cosmc

   sinl=sin(lr);
   cosl=cos(lr);
   sinc=sin(cr);
   cosc=cos(cr);
   cosmc=sinl*sinc;
   if(cosmc<-1.0) cosmc=-1.0;
   if(cosmc> 1.0) cosmc= 1.0;
   ! n = Yin; e = Yang
   lr1=atan2(cosc,-sinc*cosl);
   cr1=acos(cosmc) 

   END SUBROUTINE yin2yang

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine yin2yang, find coordinates in other spherical grid          !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine anisotropy, calculte hexagonal symmetry axis and Cijkl tensor!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   subroutine stifftenzsave_mpi(t,output_dir,ncyc2)


   use comvar
   use omp_lib
   use hdf5    

   !M3E!!!!!!!!!!!!!!
   use class_DistGrid
   !M3E!!!!!!!!!!!!!!

   implicit none

   ! Input variables
   integer,           intent(in) :: t
   character (len=*), intent(in) :: output_dir
   integer,           intent(in) :: ncyc2

   ! Local variables
   double precision                              :: wtime0,wtime
   character (500)                               :: filename
   character (len(trim(output_dir)))             :: str1
   character (5)                                 :: dt_str5
   integer                                       :: m,j,m1
   double precision, dimension(:),   allocatable :: mtk,mpgpa
   double precision, dimension(:,:), allocatable :: Xsave
   double precision                              :: Sav1(6,6)
   integer                                       :: dum_int(3)
   double precision                              :: dum_db(3)
   integer                        :: rankMPI,sizeMPI,errMPI
   integer                        :: marknum00
   integer                        :: mrkdist,mrkdump1,mrkdump2
   integer                        :: del1,del2
   integer,           allocatable :: alldel(:,:),off1(:),off2(:)
   integer                        :: allmarknumsav
   integer                        :: errH5
   integer(hid_t)                 :: plistH5,fileH5,groupH5
   integer                        :: dims(3),offs(3)
   integer,           allocatable :: rkscr1(:),rkscr2(:)
   integer,           allocatable :: scrI1(:)
   real(kind=double), allocatable :: scrR11(:),scrR12(:),scrR13(:)
   real(kind=double), allocatable :: scrR2(:,:)
   real(kind=double), allocatable :: scrR3(:,:,:)

   ! Get MPI info
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   call MPI_COMM_SIZE(MPI_COMM_WORLD,sizeMPI,errMPI)
   rankMPI = rankMPI + 1

   ! Calculate Anisotropy 
   if (rankMPI .eq. 1) then
      write(*,*)
      write(*,"(a)") '+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+'
      write(*,"(a)") '+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+'
      write(*,*)
      write(*,'(a,i0,a)') ' CALCULATE ELASTIC TENSOR AND SAVE OUTPUT AFTER ',ncyc2,' CYCLES'
   endif

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime0 = MPI_Wtime() 
   wtime = wtime0

   IF(fsemod == 0) THEN

      ALLOCATE(Xsave(21,marknum))
      ALLOCATE(mtk(marknum),mpgpa(marknum))
      mtk = 300.0d0 ; mpgpa = 1.0d5

      !$omp parallel do & 
      !$omp schedule(dynamic,16) &
      !$omp shared(mtk,mpgpa,Xsave,rocktype) &
      !$omp private(m,Sav1) &    
      !$omp firstprivate(marknum,ptmod)
      DO m = 1 , marknum

         Sav1 = 0d0

         IF(rocktype(m) > 0 .AND. rocktype(m) < 10) then

            !!! P-T conditions and rho
            IF(ptmod > 0) CALL rhopt(m,mtk(m),mpgpa(m))

            ! Cijkl tensor (using Voigt-Reuss average)
            CALL tensorscalc(m,mtk(m),mpgpa(m),Sav1)

         END IF

         ! Save elastic tensor: only 21 elastic moduli
         Xsave(:,m) = (/ Sav1(1,1),Sav1(2,2),Sav1(3,3),Sav1(2,3),Sav1(1,3),Sav1(1,2),Sav1(4,4), &
                         Sav1(5,5),Sav1(6,6),Sav1(1,4),Sav1(2,5),Sav1(3,6),Sav1(3,4),Sav1(1,5), &
                         Sav1(2,6),Sav1(2,4),Sav1(3,5),Sav1(1,6),Sav1(5,6),Sav1(4,6),Sav1(4,5) /)

      END DO
      !$omp end parallel do

   END IF

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime = MPI_Wtime() - wtime0 

   if (rankMPI .eq. 1) then
      write(*,*)
      write(*,'(a,1f10.2,a)') ' CALCULATE ELASTIC TENSOR OK! (',wtime,' sec)'
      write(*,*)
   endif

   ! Get number of marknum without yinyang
   marknum00 = marknum
   if ( yinyang .eq. 2 ) marknum00 = marknum / 2

   ! Get number of distributed markers
   mrkdist = ptnmrk(rankMPI+1) - ptnmrk(rankMPI)

   ! Rocktype communications
   allocate(rkscr1(mrkdist))
   call DistMrkValI(1,1,rocktype(1:marknum00),rkscr1)
   if ( yinyang .eq. 2 ) then
      allocate(rkscr2(mrkdist))
      call DistMrkValI(1,1,rocktype(marknum00+1:marknum),rkscr2)
   endif 

   ! Compute deleted markers (i.e., with rocktype >= 100)
   mrkdump1 = 0
   do m = 1,mrkdist
      if( rkscr1(m) .lt. 100 ) then
         mrkdump1 = mrkdump1 + 1
      end if
   end do
   del1 = mrkdist - mrkdump1

   mrkdump2 = 0
   del2 = 0
   if ( yinyang .eq. 2 ) then
      do m = 1,mrkdist
         if( rkscr2(m) .lt. 100 ) then
            mrkdump2 = mrkdump2 + 1
         end if
      end do
      del2 = mrkdist - mrkdump2
   endif

   ! Communicate deleted markers
   allocate(alldel(2,sizeMPI))
   dum_int(1) = del1
   dum_int(2) = del2
   call MPI_Allgather(dum_int,2,MPI_INTEGER,alldel,2,MPI_INTEGER,MPI_COMM_WORLD,errMPI)

   ! Compute printing offsets

   ! Allocate offset scratches
   allocate(off1(sizeMPI+1),off2(sizeMPI+2))

   ! Initialization
   do m = 1,sizeMPI+1
      off1(m) = ptnmrk(m)
      off2(m) = ptnmrk(m) + ptnmrk(sizeMPI+1) - 1
   end do

   ! Remove deleted markers
   del1 = 0
   do m = 2,sizeMPI+1
      del1 = del1 + alldel(1,m-1)
      off1(m) = off1(m) - del1
   end do
   del2 = 0
   do m = 2,sizeMPI+1
      del2 = del2 + alldel(2,m-1)
      off2(m) = off2(m) - del1 - del2 
   end do

   allmarknumsav = off1(sizeMPI+1) - 1
   if ( yinyang .eq. 2 ) allmarknumsav = off2(sizeMPI+1) - 1 

   if ( rankMPI .eq. 1 ) then
      write(*,*)
      write(*,'(a,i0)') ' NUMBER OF AGGREGATES:       ',allmarknumsav+del1+del2
      write(*,'(a,i0)') ' NUMBER OF AGGREGATES SAVED: ',allmarknumsav
   endif

   ! Delete communication scratch
   deallocate(alldel)

   ! Get filename
   str1=trim(output_dir)
   write(dt_str5,'(i5.5)') t  
   filename=str1//'Cijkl'//dt_str5//'.h5'

   ! Write infos in hdf5 format
   if (rankMPI .eq. 1 ) then
      write(*,*)
      write(*,"(a)",ADVANCE='no') ' SAVE DATA TO ',trim(filename)
      write(*,*)
   endif

   ! Initialize FORTRAN interface
   call h5open_f(errH5);

   ! Setup file access property list with parallel I/O access
   call h5pcreate_f(H5P_FILE_ACCESS_F,plistH5,errH5);
   call h5pset_fapl_mpio_f(plistH5,MPI_COMM_WORLD,MPI_INFO_NULL,errH5);

   ! Create the file collectively
   call h5fcreate_f(filename,H5F_ACC_TRUNC_F,fileH5,errH5,access_prp=plistH5);
   call h5pclose_f(plistH5,errH5);

   ! Run input parameters
   dims(1) = 3
   dum_int(1) = dimensions
   dum_int(2) = cartspher
   dum_int(3) = basicstag
   call SaveAttributeMPI_integer(fileH5,'CoordinateSystem',1,dims,dum_int)
   dum_int(1) = x1periodic
   dum_int(2) = x2periodic
   dum_int(3) = x3periodic
   call SaveAttributeMPI_integer(fileH5,'Periodic',1,dims,dum_int)
   dims(1) = 2
   dum_db(1) = dt
   dum_db(2) = timesum

   call SaveAttributeMPI_double(fileH5,'Time',1,dims,dum_db)

   ! Eulerian Nodes
   call H5gcreate_f(fileH5,"/Nodes",groupH5,errH5)

   ! Dimensions
   dims(1) = 3
   dum_int(1) = nx1
   dum_int(2) = nx2
   dum_int(3) = nx3
   call SaveAttributeMPI_integer(groupH5,'nxyz',1,dims,dum_int)

   ! Coordinates
   dims(1) = nx1
   offs(1) = 0
   call SaveDatasetMPI_double(.true.,groupH5,'gx',1,dims,nx1,offs,X1)
   dims(1) = nx2
   call SaveDatasetMPI_double(.true.,groupH5,'gy',1,dims,nx2,offs,X2)
   dims(1) = nx3
   call SaveDatasetMPI_double(.true.,groupH5,'gz',1,dims,nx3,offs,X3)

   ! Close eulerian group
   call H5gclose_f(groupH5,errH5)

   ! Lagrangian nodes
   call H5Gcreate_f(fileH5,"/Particles",groupH5,errH5)

   ! Dimensions
   dims(1) = 1
   offs(1) = 0
   dum_int(1) = allmarknumsav 
   call SaveAttributeMPI_integer(groupH5,'marknum',1,dims,dum_int)
   dims(1) = 3
   dum_db(1) = CompDom%mx1stp
   dum_db(2) = CompDom%mx2stp
   dum_db(3) = CompDom%mx3stp
   call SaveDatasetMPI_double(.true.,groupH5,'mxstp',1,dims,3,offs,dum_db)
   dum_db(1) = CompDom%mx1min
   dum_db(2) = CompDom%mx2min
   dum_db(3) = CompDom%mx3min
   call SaveDatasetMPI_double(.true.,groupH5,'mxmin',1,dims,3,offs,dum_db)
   dum_db(1) = CompDom%mx1max
   dum_db(2) = CompDom%mx2max
   dum_db(3) = CompDom%mx3max
   call SaveDatasetMPI_double(.true.,groupH5,'mxmax',1,dims,3,offs,dum_db)

   ! Rocktype
   allocate(scrI1(mrkdist))
   m1 = 0
   do m = 1,mrkdist
      if(rkscr1(m) < 100) then
         m1 = m1 + 1
         scrI1(m1) = rkscr1(m) 
      endif 
   end do
   dims(1) = off1(rankMPI+1) - off1(rankMPI)
   offs(1) = off1(rankMPI) - 1
   call SaveDatasetMPI_integer(.true.,groupH5,'rocktype',1,dims,allmarknumsav,offs,scrI1)

   if(yinyang == 2) then

      m1 = 0
      do m = 1,mrkdist
         if(rkscr2(m) < 100) then
            m1 = m1 + 1
            scrI1(m1) = rkscr2(m) 
         endif 
      end do
      dims(1) = off2(rankMPI+1) - off2(rankMPI)
      offs(1) = off2(rankMPI) - 1
      call SaveDatasetMPI_integer(.false.,groupH5,'rocktype',1,dims,allmarknumsav,offs,scrI1)

   endif

   deallocate(scrI1)

   ! yinyang
   if(yinyang == 2) then

      allocate(scrI1(mrkdist))

      call DistMrkValI(1,1,mYY(1:marknum00),scrI1)
      m1 = 0
      do m = 1,mrkdist
         if(rkscr1(m) < 100) then
            m1 = m1 + 1
            scrI1(m1) = scrI1(m)
         endif 
      end do
      dims(1) = off1(rankMPI+1) - off1(rankMPI)
      offs(1) = off1(rankMPI) - 1
      call SaveDatasetMPI_integer(.true.,groupH5,'mYY',1,dims,allmarknumsav,offs,scrI1)

      call DistMrkValI(1,1,mYY(marknum00+1:marknum),scrI1)
      m1 = 0
      do m = 1,mrkdist
         if(rkscr2(m) < 100) then
            m1 = m1 + 1
            scrI1(m1) = scrI1(m)
         endif 
      end do
      dims(1) = off2(rankMPI+1) - off2(rankMPI)
      offs(1) = off2(rankMPI) - 1
      call SaveDatasetMPI_integer(.false.,groupH5,'mYY',1,dims,allmarknumsav,offs,scrI1)

      deallocate(scrI1)

   endif

   ! Coordinates
   allocate(scrR11(mrkdist),scrR12(mrkdist),scrR13(mrkdist))
   call DistMrkValR(1,1,mx1(1:marknum00),scrR11)
   call DistMrkValR(1,1,mx2(1:marknum00),scrR12)
   call DistMrkValR(1,1,mx3(1:marknum00),scrR13)
   m1 = 0
   do m = 1,mrkdist
      if(rkscr1(m) < 100) then
         m1 = m1 + 1
         scrR11(m1) = scrR11(m)
         scrR12(m1) = scrR12(m)
         scrR13(m1) = scrR13(m)
      endif 
   end do
   dims(1) = off1(rankMPI+1) - off1(rankMPI)
   offs(1) = off1(rankMPI) - 1
   call SaveDatasetMPI_double(.true.,groupH5,'mx1',1,dims,allmarknumsav,offs,scrR11)
   call SaveDatasetMPI_double(.true.,groupH5,'mx2',1,dims,allmarknumsav,offs,scrR12)
   call SaveDatasetMPI_double(.true.,groupH5,'mx3',1,dims,allmarknumsav,offs,scrR13)
 
   if(yinyang == 2) then

      call DistMrkValR(1,1,mx1(marknum00+1:marknum),scrR11)
      call DistMrkValR(1,1,mx2(marknum00+1:marknum),scrR12)
      call DistMrkValR(1,1,mx3(marknum00+1:marknum),scrR13)
      m1 = 0
      do m = 1,mrkdist
         if(rkscr2(m) < 100) then
            m1 = m1 + 1
            scrR11(m1) = scrR11(m)
            scrR12(m1) = scrR12(m)
            scrR13(m1) = scrR13(m)
         endif 
      end do
      dims(1) = off2(rankMPI+1) - off2(rankMPI)
      offs(1) = off2(rankMPI) - 1
      call SaveDatasetMPI_double(.false.,groupH5,'mx1',1,dims,allmarknumsav,offs,scrR11)
      call SaveDatasetMPI_double(.false.,groupH5,'mx2',1,dims,allmarknumsav,offs,scrR12)
      call SaveDatasetMPI_double(.false.,groupH5,'mx3',1,dims,allmarknumsav,offs,scrR13)

   endif

   deallocate(scrR11,scrR12,scrR13)

   ! FSE
   allocate(scrR3(3,3,mrkdist))
   call DistMrkValR(3,3,Fij(1:3,1:3,1:marknum00),scrR3)
   m1 = 0
   do m = 1,mrkdist
      if(rkscr1(m) < 100) then
         m1 = m1 + 1
         do j = 1,3
            scrR3(1,j,m1) = scrR3(1,j,m)
            scrR3(2,j,m1) = scrR3(2,j,m)
            scrR3(3,j,m1) = scrR3(3,j,m)
         end do
      endif 
   end do
   dims(1) = 3 
   dims(2) = 3 
   dims(3) = off1(rankMPI+1) - off1(rankMPI)
   offs(1) = 0 
   offs(2) = 0 
   offs(3) = off1(rankMPI) - 1
   call SaveDatasetMPI_double(.true.,groupH5,'fse',3,dims,allmarknumsav,offs,scrR3)
 
   if(yinyang == 2) then

      call DistMrkValR(3,3,Fij(1:3,1:3,marknum00+1:marknum),scrR3)
      m1 = 0
      do m = 1,mrkdist
         if(rkscr2(m) < 100) then
            m1 = m1 + 1
            do j = 1,3
               scrR3(1,j,m1) = scrR3(1,j,m)
               scrR3(2,j,m1) = scrR3(2,j,m)
               scrR3(3,j,m1) = scrR3(3,j,m)
            end do
         endif 
      end do
      dims(1) = 3
      dims(2) = 3
      dims(3) = off2(rankMPI+1) - off2(rankMPI)
      offs(1) = 0
      offs(2) = 0
      offs(3) = off2(rankMPI) - 1
      call SaveDatasetMPI_double(.false.,groupH5,'fse',3,dims,allmarknumsav,offs,scrR3)

   endif

   deallocate(scrR3)

   ! Rho / T / P / Sav
   IF(fsemod == 0) THEN

      ! Rho (kg/m^3)
      allocate(scrR11(mrkdist))
      call DistMrkValR(1,1,rho(1:marknum00),scrR11)
      m1 = 0
      do m = 1,mrkdist
         if(rkscr1(m) < 100) then
            m1 = m1 + 1
            scrR11(m1) = scrR11(m)
         endif 
      end do
      dims(1) = off1(rankMPI+1) - off1(rankMPI)
      offs(1) = off1(rankMPI) - 1
      call SaveDatasetMPI_double(.true.,groupH5,'rho',1,dims,allmarknumsav,offs,scrR11)
      if(yinyang == 2) then
         call DistMrkValR(1,1,rho(marknum00+1:marknum),scrR11)
         m1 = 0
         do m = 1,mrkdist
            if(rkscr2(m) < 100) then
               m1 = m1 + 1
               scrR11(m1) = scrR11(m)
            endif 
         end do
         dims(1) = off2(rankMPI+1) - off2(rankMPI)
         offs(1) = off2(rankMPI) - 1
         call SaveDatasetMPI_double(.false.,groupH5,'rho',1,dims,allmarknumsav,offs,scrR11)
      endif
      deallocate(scrR11)

      if(ptmod > 0) then

         ! T(K) / P(GPa)
         allocate(scrR11(mrkdist),scrR12(mrkdist))

         call DistMrkValR(1,1,mtk(1:marknum00),  scrR11)
         call DistMrkValR(1,1,mpgpa(1:marknum00),scrR12)
         m1 = 0
         do m = 1,mrkdist
            if(rkscr1(m) < 100) then
               m1 = m1 + 1
               scrR11(m1) = scrR11(m)
               scrR12(m1) = scrR12(m)
            endif 
         end do
         dims(1) = off1(rankMPI+1) - off1(rankMPI)
         offs(1) = off1(rankMPI) - 1
         call SaveDatasetMPI_double(.true.,groupH5,'mtk',  1,dims,allmarknumsav,offs,scrR11)
         call SaveDatasetMPI_double(.true.,groupH5,'mpgpa',1,dims,allmarknumsav,offs,scrR12)
  
         if(yinyang == 2) then

            call DistMrkValR(1,1,mtk(marknum00+1:marknum),  scrR11)
            call DistMrkValR(1,1,mpgpa(marknum00+1:marknum),scrR12)
            m1 = 0
            do m = 1,mrkdist
               if(rkscr2(m) < 100) then
                  m1 = m1 + 1
                  scrR11(m1) = scrR11(m)
                  scrR12(m1) = scrR12(m)
               endif 
            end do
            dims(1) = off2(rankMPI+1) - off2(rankMPI)
            offs(1) = off2(rankMPI) - 1
            call SaveDatasetMPI_double(.false.,groupH5,'mtk',  1,dims,allmarknumsav,offs,scrR11)
            call SaveDatasetMPI_double(.false.,groupH5,'mpgpa',1,dims,allmarknumsav,offs,scrR12)

         endif
      
         deallocate(scrR11,scrR12)

      endif

      ! Sav(GPa)
      allocate(scrR2(21,mrkdist))

      call DistMrkValR(1,21,Xsave(1:21,1:marknum00),scrR2)
      m1 = 0
      do m = 1,mrkdist
         if(rkscr1(m) < 100) then
            m1 = m1 + 1
            do j = 1,21
               scrR2(j,m1) = scrR2(j,m)
            end do
         endif 
      end do
      dims(1) = 21 
      dims(2) = off1(rankMPI+1) - off1(rankMPI)
      offs(1) = 0
      offs(2) = off1(rankMPI) - 1
      call SaveDatasetMPI_double(.true.,groupH5,'Sav',2,dims,allmarknumsav,offs,scrR2)
  
      if(yinyang == 2) then

         call DistMrkValR(1,21,Xsave(1:21,marknum00+1:marknum),scrR2)
         m1 = 0
         do m = 1,mrkdist
            if(rkscr2(m) < 100) then
               m1 = m1 + 1
               do j = 1,21
                  scrR2(j,m1) = scrR2(j,m)
               end do
            endif 
         end do
         dims(1) = 21 
         dims(2) = off2(rankMPI+1) - off2(rankMPI)
         offs(1) = 0 
         offs(2) = off2(rankMPI) - 1
         call SaveDatasetMPI_double(.false.,groupH5,'Sav',2,dims,allmarknumsav,offs,scrR2)

      endif

      deallocate(scrR2)

      DEALLOCATE(mtk,mpgpa)
      DEALLOCATE(Xsave)

   end if

   ! Close lagrangian group
   call h5gclose_f(groupH5,errH5);

   ! Close file
   call h5fclose_f(fileH5,errH5);

   ! Close FORTRAN interface
   call h5close_f(errH5);

   ! Remove communications scratches (rocktype)
   deallocate(rkscr1)
   if ( yinyang .eq. 2 ) deallocate(rkscr2)

   ! Remove offset scratches
   deallocate(off1,off2)

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime = MPI_Wtime() - wtime0

   if (rankMPI .eq. 1) then
      write(*,*)
      write(*,'(a,1f10.2,a)') ' CALCULATE ELASTIC TENSOR AND SAVE OUTPUT OK! (',wtime,' sec)'
      write(*,*)
      write(*,"(a)") '+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+'
      write(*,"(a)") '+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+-+'
      write(*,*)
   endif

   end subroutine stifftenzsave_mpi

!M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Load/Save dataset, format double precision                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   subroutine SaveAttributeMPI_double(fileH5,dsetname,rank,dims,buffer)

   use class_precision
   use hdf5

   implicit none

   ! Input variables
   integer(hid_t),    intent(in) :: fileH5
   character(len=*),  intent(in) :: dsetname
   integer,           intent(in) :: rank
   integer,           intent(in) :: dims(rank)
   real(kind=double), intent(in) :: buffer(*)

   ! Local variables
   integer           :: i
   integer           :: errH5
   integer(hsize_t)  :: dimsH5(rank)
   integer(hid_t)    :: filespaceH5,dsetH5

   ! Retrieve total dimensions
   do i = 1,rank
      dimsH5(i) = dims(i)
   end do

   ! Create the data space for the dataset
   call h5screate_simple_f(rank,dimsH5,filespaceH5,errH5)

   ! Create the dataset with default properties
   call h5acreate_f(fileH5,dsetname,H5T_NATIVE_DOUBLE,filespaceH5,dsetH5,errH5)
   call h5sclose_f(filespaceH5,errH5)

   ! Write the dataset collectively
   call h5awrite_f(dsetH5,H5T_NATIVE_DOUBLE,buffer,dimsH5,errH5)

   ! Close resources
   call h5aclose_f(dsetH5,errH5)

   end subroutine SaveAttributeMPI_double

!M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   subroutine SaveAttributeMPI_integer(fileH5,dsetname,rank,dims,buffer)

   use hdf5

   implicit none

   ! Input variables
   integer(hid_t),   intent(in) :: fileH5
   character(len=*), intent(in) :: dsetname
   integer,          intent(in) :: rank
   integer,          intent(in) :: dims(rank)
   integer,          intent(in) :: buffer(*)

   ! Local variables
   integer           :: i
   integer           :: errH5
   integer(hsize_t)  :: dimsH5(rank)
   integer(hid_t)    :: filespaceH5,dsetH5

   ! Retrieve total dimensions
   do i = 1,rank
      dimsH5(i) = dims(i)
   end do

   ! Create the data space for the dataset
   call h5screate_simple_f(rank,dimsH5,filespaceH5,errH5)

   ! Create the dataset with default properties
   call h5acreate_f(fileH5,dsetname,H5T_NATIVE_INTEGER,filespaceH5,dsetH5,errH5)
   call h5sclose_f(filespaceH5,errH5)

   ! Write the dataset collectively
   call h5awrite_f(dsetH5,H5T_NATIVE_INTEGER,buffer,dimsH5,errH5)

   ! Close resources
   call h5aclose_f(dsetH5,errH5)

   end subroutine SaveAttributeMPI_integer

!M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   subroutine SaveDatasetMPI_double(create,fileH5,dsetname,rank,dims,totdim,offset,buffer)

   use class_precision
   use hdf5

   implicit none

   ! Input variables
   logical,           intent(in) :: create
   integer(hid_t),    intent(in) :: fileH5
   character(len=*),  intent(in) :: dsetname
   integer,           intent(in) :: rank
   integer,           intent(in) :: dims(rank)
   integer,           intent(in) :: totdim
   integer,           intent(in) :: offset(rank)
   real(kind=double), intent(in) :: buffer(*)

   ! Local variables
   integer           :: i
   integer           :: errH5
   integer(hsize_t)  :: dimsH5(rank)
   integer(hid_t)    :: filespaceH5,dsetH5,memspaceH5,plistH5
   integer(hssize_t) :: offsetH5(rank)

   ! Retrieve total dimensions
   do i = 1,rank-1
      dimsH5(i) = dims(i)
   end do
   dimsH5(rank) = totdim

   if (create) then

      ! Create the data space for the dataset
      call h5screate_simple_f(rank,dimsH5,filespaceH5,errH5)

      ! Create the dataset with default properties
      call h5dcreate_f(fileH5,dsetname,H5T_NATIVE_DOUBLE,filespaceH5,dsetH5,errH5)
      call h5sclose_f(filespaceH5,errH5)

   else

      ! Open dataset with default properties
      call h5dopen_f(fileH5,dsetname,dsetH5,errH5)

   endif

   ! Retrieve local dimensions
   dimsH5(rank) = dims(rank) 

   ! Create memspace
   CALL h5screate_simple_f(rank,dimsH5,memspaceH5,errH5)

   ! Retrieve local offset
   do i = 1,rank
      offsetH5(i) = offset(i)
   end do

   ! Select hyperslab in the file
   call h5dget_space_f(dsetH5,filespaceH5,errH5)
   call h5sselect_hyperslab_f(filespaceH5,H5S_SELECT_SET_F,offsetH5,dimsH5,errH5)

   ! Create property list for collective dataset write
   call h5pcreate_f(H5P_DATASET_XFER_F,plistH5,errH5) 
   !call h5pset_dxpl_mpio_f(plistH5,H5FD_MPIO_INDEPENDENT_F,errH5)
   call h5pset_dxpl_mpio_f(plistH5,H5FD_MPIO_COLLECTIVE_F,errH5)
 
   ! Retrieve total dimensions
   dimsH5(rank) = totdim 
  
   ! Write the dataset collectively
   call h5dwrite_f(dsetH5,H5T_NATIVE_DOUBLE,buffer,dimsH5,errH5,                          &
   &               file_space_id=filespaceH5,mem_space_id=memspaceH5,xfer_prp=plistH5)

   ! Close resources
   call h5sclose_f(filespaceH5,errH5)
   call h5sclose_f(memspaceH5,errH5)
   call h5dclose_f(dsetH5,errH5)
   call h5pclose_f(plistH5,errH5)

   end subroutine SaveDatasetMPI_double

!M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   subroutine SaveDatasetMPI_integer(create,fileH5,dsetname,rank,dims,totdim,offset,buffer)

   use hdf5

   implicit none

   ! Input variables
   logical,          intent(in) :: create
   integer(hid_t),   intent(in) :: fileH5
   character(len=*), intent(in) :: dsetname
   integer,          intent(in) :: rank
   integer,          intent(in) :: dims(rank)
   integer,          intent(in) :: totdim
   integer,          intent(in) :: offset(rank)
   integer,          intent(in) :: buffer(*)

   ! Local variables
   integer           :: i
   integer           :: errH5
   integer(hsize_t)  :: dimsH5(rank)
   integer(hid_t)    :: filespaceH5,dsetH5,memspaceH5,plistH5
   integer(hssize_t) :: offsetH5(rank)

   ! Retrieve total dimensions
   do i = 1,rank-1
      dimsH5(i) = dims(i)
   end do
   dimsH5(rank) = totdim

   if (create) then

      ! Create the data space for the dataset
      call h5screate_simple_f(rank,dimsH5,filespaceH5,errH5)

      ! Create the dataset with default properties
      call h5dcreate_f(fileH5,dsetname,H5T_NATIVE_INTEGER,filespaceH5,dsetH5,errH5)
      call h5sclose_f(filespaceH5,errH5)

   else

      ! Open dataset with default properties
      call h5dopen_f(fileH5,dsetname,dsetH5,errH5)

   endif

   ! Retrieve local dimensions
   dimsH5(rank) = dims(rank) 

   ! Create memspace
   CALL h5screate_simple_f(rank,dimsH5,memspaceH5,errH5)

   ! Retrieve local offset
   do i = 1,rank
      offsetH5(i) = offset(i)
   end do

   ! Select hyperslab in the file
   call h5dget_space_f(dsetH5,filespaceH5,errH5)
   call h5sselect_hyperslab_f(filespaceH5,H5S_SELECT_SET_F,offsetH5,dimsH5,errH5)

   ! Create property list for collective dataset write
   call h5pcreate_f(H5P_DATASET_XFER_F,plistH5,errH5) 
   !call h5pset_dxpl_mpio_f(plistH5,H5FD_MPIO_INDEPENDENT_F,errH5)
   call h5pset_dxpl_mpio_f(plistH5,H5FD_MPIO_COLLECTIVE_F,errH5)
 
   ! Retrieve total dimensions
   dimsH5(rank) = totdim 
  
   ! Write the dataset collectively
   call h5dwrite_f(dsetH5,H5T_NATIVE_INTEGER,buffer,dimsH5,errH5,                         &
   &               file_space_id=filespaceH5,mem_space_id=memspaceH5,xfer_prp=plistH5)

   ! Close resources
   call h5sclose_f(filespaceH5,errH5)
   call h5sclose_f(memspaceH5,errH5)
   call h5dclose_f(dsetH5,errH5)
   call h5pclose_f(plistH5,errH5)

   end subroutine SaveDatasetMPI_integer

!M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
