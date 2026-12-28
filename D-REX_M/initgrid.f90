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
!!! subroutine INIT0, initialization of variables, arrays and parameters   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE init0(input_dir,output_dir)

   USE comvar
   USE timeinterp
   USE pathline
   USE fabstore
   USE odfstore
   USE hdf5
   USE omp_lib

   !M3E!!!!!!!!!!!!!!
   use class_DistGrid
   !M3E!!!!!!!!!!!!!!

   IMPLICIT NONE

   INTEGER :: i1,i2,i3,i,j,gi,j1,j2,m,ptnum,yy,marknum00,tdmax,db ! loop counters

   ! memory (bytes) of the results for each aggregate, and of the fabrics that must be saved if the run is divided in parts
   DOUBLE PRECISION :: memmark,mfab,lr,cr

   TYPE(pathtype) :: p

   EXTERNAL :: orient_sum

   ! matrixes of initial random eulerian angles
   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Rhodum,Vpdum,Vsdum

   ! input and output directories
   CHARACTER (len=500) :: input_dir,output_dir

   CHARACTER(500) :: str

   INTEGER(HID_T)  :: file_id, group_id !Handles
   INTEGER     ::   error  ! Error flag

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   real(kind=double) :: DistTime
   integer           :: errMPI,rankMPI,sizeMPI
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Get MPI info
   call MPI_COMM_SIZE(MPI_COMM_WORLD,sizeMPI,errMPI)
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   rankMPI = rankMPI + 1
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !$omp parallel    
   nt = OMP_GET_NUM_THREADS()
   !$omp end parallel

   if ( rankMPI .eq. 1 ) then
      print *,' '
      write(*,'(a,i0)') ' Number of threads = ',nt
      print *,' '
   endif

   pi = 3.141592653589793238462643383279d0
   deg2rad = pi/180.0d0

   tau = 1d60

   !Read input file infos
   CALL read_input_file(input_dir,output_dir)

   !Scale coordinates 
   IF(cartspher>1) THEN

      !Set min/max grid coordinates for Yin-Yang grids
      IF(yinyang == 2) THEN
         x1stp = 270d0/REAL(nx1-1-2)
         x3stp =  90d0/REAL(nx3-1-2)
         x1min = -135d0 - x1stp; x1max = 135d0 + x1stp
         x3min =   45d0 - x3stp; x3max = 135d0 + x3stp
         !mx1min = x1min; mx1max = x1max
         !mx3min = x3min; mx3max = x3max
      END IF

      ! Convert longitude/colatitude to radians
      x1min     = x1min*deg2rad;     x1max     = x1max*deg2rad
      mx1min    = mx1min*deg2rad;    mx1max    = mx1max*deg2rad
      mx1minfab = mx1minfab*deg2rad; mx1maxfab = mx1maxfab*deg2rad
      x3min     = x3min*deg2rad;     x3max     = x3max*deg2rad
      mx3min    = mx3min*deg2rad;    mx3max    = mx3max*deg2rad
      mx3minfab = mx3minfab*deg2rad; mx3maxfab = mx3maxfab*deg2rad
   END IF

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   DistTime = MPI_Wtime()

   call DistGrid(nproc1,nproc2,nproc3,                                                    &
   &             dimensions,cartspher,                                                    &
   &             x1min,x1max,nx1,x1periodic,                                              &
   &             x2min,x2max,nx2,x2periodic,                                              &
   &             x3min,x3max,nx3,x3periodic,                                              &
   &             mx1min,mx1max,mx1stp,                                                    &
   &             mx2min,mx2max,mx2stp,                                                    &
   &             mx3min,mx3max,mx3stp)

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   DistTime = MPI_Wtime() - DistTime

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,f10.5,a)') ' M3E | TIME DISTGRID : ',DistTime,' s'
      write(*,*)
   endif 
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if ( rankMPI .eq. 1 ) then
      write(*,"(a)") '********************************************************'
      write(*,"(a)") '********************************************************'
      write(*,*)
      write(*,'(a)') ' INITIALIZE EULERIAN GRID, AGGREGATES, ETC.'     
      write(*,*)
   endif 

   !Check if domain is defined correctly
   IF(x1max < x1min) THEN ; print *,' Wrong Eulerian domain because x1max < x1min '; stop; END IF
   IF(x2max < x2min) THEN ; print *,' Wrong Eulerian domain because x2max < x2min '; stop; END IF
   IF(x3max < x3min) THEN ; print *,' Wrong Eulerian domain because x3max < x3min '; stop; END IF
   IF(mx1max < mx1min) THEN ; print *,' Wrong Lagrangian domain because mx1max < mx1min '; stop; END IF
   IF(mx2max < mx2min) THEN ; print *,' Wrong Lagrangian domain because mx2max < mx2min '; stop; END IF
   IF(mx3max < mx3min) THEN ; print *,' Wrong Lagrangian domain because mx3max < mx3min '; stop; END IF
   IF(mx1min < x1min) THEN ; print *,' Markers defined outside the domain because mx1min < x1min '; stop; END IF
   IF(mx2min < x2min) THEN ; print *,' Markers defined outside the domain because mx2min < x2min '; stop; END IF
   IF(mx3min < x3min) THEN ; print *,' Markers defined outside the domain because mx3min < x3min '; stop; END IF
   IF(mx1max > x1max) THEN ; print *,' Markers defined outside the domain because mx1max > x1max '; stop; END IF
   IF(mx2max > x2max) THEN ; print *,' Markers defined outside the domain because mx2max > x2max '; stop; END IF
   IF(mx3max > x3max) THEN ; print *,' Markers defined outside the domain because mx3max > x3max '; stop; END IF

   IF(cartspher==2) THEN
      IF(x1max <  0d0) THEN; print *,'Wrong Eulerian domain because Longitude  <    0'; stop; END IF
      IF(x1max > 2*pi) THEN; print *,'Wrong Eulerian domain because Longitude  > 2*pi'; stop; END IF
!     IF(mx1max <  0d0) THEN; print *,'Wrong Lagrangian domain because Longitude  <    0'; stop; END IF ! wrong error
      IF(mx1max > 2*pi) THEN; print *,'Wrong Lagrangian domain because Longitude  > 2*pi'; stop; END IF
      IF(x3max <  0d0) THEN; print *,'Wrong Eulerian domain because Colatitude  <    0'; stop; END IF
      IF(x3max > pi) THEN; print *,'Wrong Eulerian domain because Colatitude  > pi'; stop; END IF
!     IF(mx3max <  0d0) THEN; print *,'Wrong Lagrangian domain because Colatitude  <    0'; stop; END IF ! wrong error
      IF(mx3max > pi) THEN; print *,'Wrong Lagrangian domain because Colatitude  > pi'; stop; END IF
   END IF

   IF(fossilfabric > 0) THEN
      IF(mx1maxfab < mx1minfab) THEN ; print *,' Wrong fossil fabric domain because mx1maxfab < mx1minfab '; stop; END IF
      IF(mx2maxfab < mx2minfab) THEN ; print *,' Wrong fossil fabric domain because mx2maxfab < mx2minfab '; stop; END IF
      IF(mx3maxfab < mx3minfab) THEN ; print *,' Wrong fossil fabric domain because mx3maxfab < mx3minfab '; stop; END IF
      IF(mx1minfab < x1min) THEN ; print *,' Fossil fabric defined outside the domain because mx1minfab < x1min '; stop; END IF
      IF(mx2minfab < x2min) THEN ; print *,' Fossil fabric defined outside the domain because mx2minfab < x2min '; stop; END IF
      IF(mx3minfab < x3min) THEN ; print *,' Fossil fabric defined outside the domain because mx3minfab < x3min '; stop; END IF
      IF(mx1maxfab > x1max) THEN ; print *,' Fossil fabric defined outside the domain because mx1maxfab > x1max '; stop; END IF
      IF(mx2maxfab > x2max) THEN ; print *,' Fossil fabric defined outside the domain because mx2maxfab > x2max '; stop; END IF
      IF(mx3maxfab > x3max) THEN ; print *,' Fossil fabric defined outside the domain because mx3maxfab > x3max '; stop; END IF
   END IF

   !Check if LPO parameters are defined correctly
   DO i=1,5

      IF(Xol(i) < 0 .OR. Xol(i) > 100d0) THEN
         print *,'Wrong volume fraction of main phase for rocktype ',i,', it should be >= 0 and <= 1 '
         stop
      END IF 
      IF(chi(i) < 0 .OR. chi(i) > 1d0) THEN
         print *,'Wrong GBS volume threshold for rocktype ',i,', it should be >= 0 and <= 1 '
         stop
      END IF
      IF(fractdislrock(i) < 0 .OR. fractdislrock(i) > 1d0) THEN
         print *,'Wrong fraction of deformation accommodated by dislocation creep for rocktype ',i,', it should be >= 0 and <= 1 '
         stop
      END IF   
      IF(single_crystal_elastic_db(i,1) < 1 .OR.  single_crystal_elastic_db(i,1) > 20) THEN
         print *,'Wrong single crystal elastic tensor for main phase for rocktype ',i,', it should be > 0 and < 20'
         stop
      END IF   
      IF(single_crystal_elastic_db(i,2) < 1 .OR.  single_crystal_elastic_db(i,2) > 20) THEN
         print *,'Wrong single crystal elastic tensor for minor phase for rocktype ',i,', it should be > 0 and < 20'
         stop
      END IF   
      IF(stressexp(i) < 0) THEN ; print *,'Negative power-law exponent for rocktype ',i,', it should be >= 1'; stop; END IF   
      IF(Mob(i) < 0)       THEN ; print *,'Negative Mob parameter for rocktype ',i,', it should be > 0'; stop; END IF   
      IF(lambda(i) < 0)    THEN ; print *,'Negative lambda parameter for rocktype ',i,', it should be > 0'; stop; END IF    
      DO j=1,12
         IF(tau(i,j) < 1)  THEN ; print *,'nCRSS < 1 for rocktype ',i, ', it should be >= 1'; stop; END IF 
      END DO

   END DO
  
   !Create ouput directory
   if ( rankMPI .eq. 1) then 
      str='mkdir '//trim(output_dir)
      CALL SYSTEM(str)
   endif

!!! initial size
   size = size3**3

!!! Xol given as a percentage
   Xol = Xol/1d2

!!! Initialization of the Eulerian grid
   yy = yinyang
   IF(dimensions == 2) nx3 = 1
   nodenum = nx1*nx2*nx3

   ALLOCATE(X1(nx1),X2(nx2),X3(nx3))

   x1stp = (x1max-x1min)/dble(nx1-1)
   x2stp = (x2max-x2min)/dble(nx2-1)
   x3stp = 0.d0
   if ( nx3 .gt. 1 ) x3stp = (x3max-x3min)/dble(nx3-1)

   !Define Eulerian grid coordinates
   !X
   X1(1) = x1min
   DO i1 = 2, nx1
      X1(i1) = X1(i1-1) + x1stp     
   END DO   
   X1(nx1) = x1max
   
   !Y
   X2(1) = x2min
   DO i2 = 2, nx2
      X2(i2) = X2(i2-1) + x2stp   
   END DO  
   X2(nx2) = x2max
   
   !Z
   X3(1) = x3min
   DO i3 = 2, nx3
      X3(i3) = X3(i3-1) + x3stp   
   END DO  
   X3(nx3) = x3max

   !Size of the cells
   ALLOCATE(dX1(nx1-1),dX2(nx2-1),dX3(MAX(nx3-1,1)))
   dX1 = x1stp ; dX2 = x2stp ; dX3 = x3stp

   !Grids with variable spacing: use the coordinates saved in the first file
   CALL load_grid(Tinit,input_dir)
   CALL grid_setup

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,i13)') ' OK'
      write(*,*)
   endif

!!! Time interval of each file
   CALL time_files(input_dir)

!!! Initialization of the Lagrangian grid with crystal aggregates

   ! Calculate number of aggregates for array/matrix memory allocation

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)

   marknum = Ranknnmrk

   ! Double number of markers when yinyang grids are active
   if ( cartspher == 2 .and. dimensions == 3 .and. yinyang == 2 ) then
      marknum = marknum * 2
   end if

   !!! Total number of markers
   marknumtot = 0
   call MPI_Allreduce(marknum, marknumtot, 1, MPI_INTEGER, MPI_SUM,  MPI_COMM_WORLD, errMPI)

   if ( rankMPI .eq. 1 ) then
      write(*,*)
      write(*,'(a,i0,a,i0,a)') ' Total number of aggregates = ',marknumtot,', about ',marknumtot/sizeMPI,' for each MPI process'
      write(*,*)
   endif

   ALLOCATE(mx1(marknum),mx2(marknum),mx3(marknum),mYY(marknum),rocktype(marknum),mdb(marknum))
   ALLOCATE(max_strain(marknum),Fij(3,3,marknum),rho(marknum))
   memmark = 8d0*(4 + 9 + 1) + 9d0
   !Temperature, pressure and 21 elastic moduli
   IF(fsemod == 0) THEN
      ALLOCATE(Tsave(marknum),Psave(marknum),Xsave(21,marknum))
      memmark = memmark + 8d0*(2 + 21)
   END IF

!!! Initialize arrays
   !In parallel, so that memory is distributed among the sockets of a node (first touch)
   !$omp parallel do schedule(static)
   DO m = 1, marknum
      mx1(m) = 0d0 ; mx2(m) = 0d0 ; mx3(m) = 0d0
      mYY(m) = 1 ; rocktype(m) = 1
      !Initial thermodynamic database type
      mdb(m) = 1
      rho(m) = 3353d0 ; max_strain(m) = 0d0
      !Initial deformation gradient tensor
      Fij(:,:,m) = id3
      IF(fsemod == 0) THEN ; Tsave(m) = 300d0 ; Psave(m) = 1d5 ; Xsave(:,m) = 0d0 ; END IF
   END DO
   !$omp end parallel do

   !Coordinates of the aggregates of this MPI process (see DistGrid.F90). Those of the Yang grid are the same as in the Yin grid
   marknum00 = Ranknnmrk
   call GetCoord(marknum00,mx1,mx2,mx3)
   DO m = marknum00+1, marknum
      mx1(m) = mx1(m-marknum00)
      mx2(m) = mx2(m-marknum00)
      mx3(m) = mx3(m-marknum00)
      mYY(m) = 2
   END DO

   IF(fsemod == 0) THEN

!!! scaling factor for elastic tensor inversion

   mandel_scale = 1d0

   DO j1=1,6 ; DO j2=1,6
      IF(j1 > 3 .AND. j2 > 3) THEN
         mandel_scale(j1,j2) = 2d0
      ELSE IF(j1 > 3 .OR. j2 > 3) THEN
         mandel_scale(j1,j2) = 2**0.5d0
      END IF
   END DO ; END DO

!!! Loading stiffness tensors (GPa)

   CALL elastic_database(S0,dS0dp,dS0dp2,dS0dt,dS0dpt,dS0dp5,dS0dt5)

!!! Same grain size and initial orientations acs0 (shared_funct/initorient.f90), equal in all MPI processes.
!!! mfab = maximum memory of the fabrics, needed only if they must be saved between two parts of the run

   ALLOCATE(acs0(size,3,3))

   IF(texmod == 0) THEN

!!! D-REX

      CALL init_orientations(drexlpoinitmod,size3,size,acs0,rankMPI-1,sizeMPI,orient_sum)
      CALL MPI_BCAST(acs0,9*size,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,errMPI)

      CALL fab_init(size,acs0)
      CALL fab_setup(size,tau,stressexp,lambda,Mob,chi,Xol)

      mfab = DBLE(marknum)*size*8
      IF(Xol(1) < 1d0) mfab = 2*mfab

   ELSE

!!! ODFTEX: always the evenly spaced set

      CALL init_orientations(1,size3,size,acs0,rankMPI-1,sizeMPI,orient_sum)
      CALL MPI_BCAST(acs0,9*size,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,errMPI)

      CALL odf_init(size,acs0)

      mfab = DBLE(marknum)*odf_words(size)*8

   END IF   

!!! End initializing crystal orientations

!!! Load mantle density database made with PERPLE_X
   IF(ptmod > 0) THEN

      !Maximum number of databases
      tdmax = 1

      !P-T domain grid
      tknum = 85 ; tkmin = 300; tkstp = 50
      pbnum = 1401 ; pbmin = 0d0; pbstp = 1d3
      ptnum = tknum*pbnum

      ALLOCATE(td_rho(tdmax,tknum,pbnum),td_vp(tdmax,tknum,pbnum),td_vs(tdmax,tknum,pbnum))
      ALLOCATE(Rhodum(ptnum),Vpdum(ptnum),Vsdum(ptnum))

      DO db = 1, tdmax

      CALL H5open_f (error)

      IF(db == 1) THEN
         IF(eosmod == 1) CALL H5Fopen_f("../DATABASES/MMA-EoS/dunite.h5", H5F_ACC_RDONLY_F, file_id, error)
         IF(eosmod == 2) CALL H5Fopen_f("../DATABASES/MMA-EoS/hartzburgite.h5", H5F_ACC_RDONLY_F, file_id, error)
         IF(eosmod == 3) CALL H5Fopen_f("../DATABASES/MMA-EoS/pyrolite.h5", H5F_ACC_RDONLY_F, file_id, error)
         IF(eosmod == 4) CALL H5Fopen_f("../DATABASES/MMA-EoS/morb.h5", H5F_ACC_RDONLY_F, file_id, error)
         IF(eosmod == 5) CALL H5Fopen_f("../DATABASES/MMA-EoS/pyroxenite.h5", H5F_ACC_RDONLY_F, file_id, error)
      END IF
      !Add below other databases...
      !IF(db == 2) THEN
      !END IF
      !...

      CALL H5Gopen_f(file_id, "/rock", group_id, error)

      CALL load_database(1,group_id,ptnum,Rhodum,'Rho')
      CALL load_database(1,group_id,ptnum,Vpdum,'Vp')
      CALL load_database(1,group_id,ptnum,Vsdum,'Vs')

      CALL H5Gclose_f(group_id, error)
      CALL H5Fclose_f(file_id, error)
      CALL H5close_f(error)

      DO j = 1 , tknum ; DO i = 1 , pbnum
 
         gi = j + (i-1)*tknum
         td_rho(db,j,i) = Rhodum(gi) !kg/m^3
         td_vp(db,j,i)  = Vpdum(gi)  !km/s
         td_vs(db,j,i)  = Vsdum(gi)  !km/s

      END DO ; END DO

      END DO

      DEALLOCATE(Rhodum,Vpdum,Vsdum)

   END IF

   ELSE

      mfab = 0d0

   END IF
   !end of IF(fsemod == 0) THEN

!!! Memory of the files with velocity, temperature, etc. If they need too much memory, the run is divided in parts. Then load
!!! those needed by the last part, from which the backward advection starts
   CALL time_memory(mfab,36d0*marknum)
   IF(npart > 1) THEN
      ALLOCATE(partx(4,marknum,npart),partrt(2,marknum,npart))
      IF(fsemod == 0 .AND. texmod == 0) CALL fab_keep(marknum)
      IF(fsemod == 0 .AND. texmod > 0) ALLOCATE(odfa(marknum))
   END IF
   CALL load_part(npart,input_dir)

!!! Set initial rocktype
   IF(fsemod == 0) THEN
      DO m = 1, marknum
         p%x = (/ mx1(m),mx2(m),mx3(m) /) ; p%rt = rocktype(m) ; p%yy = mYY(m) ; p%db = mdb(m)
         IF(feactive) p%itp(1) = 0
         CALL rocktypecheck(0,p)
         rocktype(m) = p%rt
      END DO
   END IF

   !Delete markers of YANG grid overlapping with YIN grid
   IF(yy == 2) THEN

     DO m=1,marknum
        IF(mYY(m) == 2) THEN
           CALL yin2yang(mx1(m),mx3(m),lr,cr)
           IF(lr>-pi/2.0 .AND. lr<pi/2.0 .AND. cr>0.25*pi .AND. cr<0.75*pi) rocktype(m)= rocktype(m) + 100
           !IF(lr>X1(3) .AND. lr<X1(nx1-2).AND. cr>X3(3) .AND. cr<X3(nx3-2)) rocktype(m)= rocktype(m) + 100
        END IF
     END DO   

   END IF

   !Fossil fabric imposed at the start (1) or at the end (2) of the run
   IF(fossilfabric > 0) CALL read_fossil_fabric

   !Save the final state of the aggregates (see get_state in D-REX_M.f90)
   IF(npart > 1) THEN
      partx(1,:,npart) = mx1 ; partx(2,:,npart) = mx2 ; partx(3,:,npart) = mx3 ; partx(4,:,npart) = 0d0
      partrt(1,:,npart) = INT(rocktype,2) ; partrt(2,:,npart) = INT(mYY,2)
   END IF

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,f9.3,a)') ' Memory needed for the results of all the aggregates: ',memmark*marknumtot/1d9,' GB'
      write(*,*)
   endif

   if ( rankMPI .eq. 1 ) then
      write(*,"(a)") ' INITIALIZE EULERIAN GRID, AGGREGATES, ETC. OK!'
      write(*,*)
      write(*,"(a)") '********************************************************'
      write(*,"(a)") '********************************************************'
      write(*,*)
   endif

   RETURN

   END SUBROUTINE init0
   
   !!! Sum of the arrays f of all the MPI processes (see init_orientations in shared_funct/initorient.f90)
   SUBROUTINE orient_sum(k,f)

   IMPLICIT NONE

   include 'mpif.h'

   INTEGER, INTENT(IN) :: k
   DOUBLE PRECISION, INTENT(INOUT) :: f(k)
   INTEGER :: errMPI

   call MPI_ALLREDUCE(MPI_IN_PLACE,f,k,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,errMPI)

   END SUBROUTINE orient_sum

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine READ_FOSSIL_FABRIC, fabric and FSE computed with D-REX_S    !!!
!!!                                                                        !!!
!!! subroutine SET_FOSSIL_FABRIC, set them for an aggregate with position x!!!
!!! (grid yy) and rocktype rt, if it is in the region defined in the input !!!
!!! file                                                                   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE read_fossil_fabric

   USE comvar
   USE hdf5    

   IMPLICIT NONE

   !M3E!!!!!!!!!!!!
   include 'mpif.h'
   !M3E!!!!!!!!!!!!

   INTEGER :: nx(3),texmod0,size0
   INTEGER(HID_T)  :: file_id ! Handles
   INTEGER     ::   error  ! Error flag

   !M3E!!!!!!!!!!!!!!!!!!!!!
   integer :: errMPI,rankMPI
   !M3E!!!!!!!!!!!!!!!!!!!!!

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Get MPI info
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   rankMPI = rankMPI + 1
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   if ( rankMPI .eq. 1 ) then
      print *,'Impose preexisting fabric'
      print *
   endif

   ALLOCATE(fosacs1(size,3,3),fosacs2(size,3,3),fosodf1(size),fosodf2(size))

   !!! Read infos from hdf5 file format

   !Initialize FORTRAN interface.

   CALL H5open_f (error)

   !  Open file using default properties.

   CALL H5Fopen_f('../D-REX_S/fossilfabric.h5', H5F_ACC_RDONLY_F, file_id, error)

   CALL loadsave_integer(0,1,file_id,1,H5T_NATIVE_INTEGER,texmod0,'texmod',0)

   IF(texmod .NE. texmod0) THEN
      print *,'Fossil fabric for DREX aggregates computed with ODFTEX in D-REX_S'
      STOP
   END IF
 
   IF(texmod == 0) THEN

      CALL loadsave_integer(0,1,file_id,1,H5T_NATIVE_INTEGER,size0,'size',0)
      IF(size0 /= size) THEN
         print *,'Fossil fabric has different number of crystals'
         STOP
      END IF

      nx(1)=size
      nx(2)=3
      nx(3)=3
      CALL loadsave_double(0,3,file_id,nx(1:3),H5T_NATIVE_DOUBLE,fosacs1,'acs',0)
      CALL loadsave_double(0,1,file_id,nx(1:1),H5T_NATIVE_DOUBLE,fosodf1,'odf',0)
      CALL loadsave_double(0,3,file_id,nx(1:3),H5T_NATIVE_DOUBLE,fosacs2,'acs_ens',0)
      CALL loadsave_double(0,1,file_id,nx(1:1),H5T_NATIVE_DOUBLE,fosodf2,'odf_ens',0)

   END IF

   nx(1)=3
   nx(2)=3
   CALL loadsave_double(0,2,file_id,nx(1:2),H5T_NATIVE_DOUBLE,fosfse,'Fij',0)

   !Terminate access to the file.
   CALL H5Fclose_f(file_id, error)

   !Close FORTRAN interface.
   CALL H5close_f(error)

   END SUBROUTINE read_fossil_fabric

   SUBROUTINE set_fossil_fabric(ag,x,yy,rt)

   USE comvar
   USE deform

   IMPLICIT NONE

   TYPE(aggregate), INTENT(INOUT) :: ag
   DOUBLE PRECISION, INTENT(IN) :: x(3)
   INTEGER, INTENT(IN) :: yy,rt
   DOUBLE PRECISION :: lr,cr

   !Position in the Yin grid
   lr = x(1) ; cr = x(3)
   IF(yy == 2) CALL yin2yang(x(1),x(3),lr,cr)

   IF(lr < mx1minfab .OR. lr > mx1maxfab .OR. x(2) < mx2minfab .OR. x(2) > mx2maxfab .OR. &
      cr < mx3minfab .OR. cr > mx3maxfab) RETURN

   ag%fse = fosfse
   IF(fsemod == 0 .AND. texmod == 0) THEN
      CALL fab_reset(ag%fab)
      CALL fab_set(ag%fab,1,fosacs1,fosodf1)
      IF(rt == 1) CALL fab_set(ag%fab,2,fosacs2,fosodf2)
   END IF

   IF(cartspher == 2) CALL rottensor(ag,lr,cr,rt)

   END SUBROUTINE set_fossil_fabric

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine ROTTENSOR, rotate FSE and fabric from the axes of D-REX_S   !!!
!!! to the position of the aggregate: longitude lr and colatitude cr       !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rottensor(ag,lr,cr,rt)

   USE comvar
   USE deform

   IMPLICIT NONE

   TYPE(aggregate), INTENT(INOUT) :: ag
   DOUBLE PRECISION, INTENT(IN) :: lr,cr
   INTEGER, INTENT(IN) :: rt

   INTEGER :: i
   DOUBLE PRECISION :: phi1,theta,phi2,angle0,angle01
   DOUBLE PRECISION, DIMENSION(3) :: a,b
   DOUBLE PRECISION, DIMENSION(3,3) :: acs1,acs2,r1,r2
   ! eulerian angles

   !In D-REX_S, the vertical direction is axis 2, which coincide with the
   !Y axis in cartesian coordinates, so remove 90° from colatitude 
   phi1 = lr - pi*3.0/2.0 ; theta = cr - pi/2.0 ; phi2 = 0d0

   !Rotate fse with a single rotation 
   !Transform Euler angles into direction cosine matrix
   !Z-X-Z: Euler angles in radians
   acs1(1,1)=COS(phi2)*COS(phi1)-COS(theta)*SIN(phi1)*SIN(phi2)
   acs1(2,1)=COS(phi2)*SIN(phi1)+COS(theta)*COS(phi1)*SIN(phi2)
   acs1(3,1)=SIN(phi2)*SIN(theta)
   
   acs1(1,2)=-SIN(phi2)*COS(phi1)-COS(theta)*SIN(phi1)*COS(phi2)
   acs1(2,2)=-SIN(phi2)*SIN(phi1)+COS(theta)*COS(phi1)*COS(phi2)
   acs1(3,2)=COS(phi2)*SIN(theta)
   
   acs1(1,3)=SIN(theta)*SIN(phi1)
   acs1(2,3)=-SIN(theta)*COS(phi1)
   acs1(3,3)=COS(theta)

   ag%fse = MATMUL(acs1,MATMUL(ag%fse,TRANSPOSE(acs1)))

   !Rotate crystals with 2 separate rotations
   IF(fsemod == 0 .AND. texmod == 0) THEN

   !the minus sign is because we need counter-clockwise rotation
   angle0=-phi1/deg2rad
   angle01=-theta/deg2rad
   !First axis of rotation: z-axis
   a=0d0
   a(3)=1;
   !Second axis of rotation: the new x-axis
   acs2=0d0 
   acs2(1,1)=1
   acs2(2,2)=1
   acs2(3,3)=1
   CALL rot3D(acs2,acs1,a,-angle0)
   b(:)=acs1(:,1)
  
   ! First rotate around the z-axis by long, then around the new x-axis by colat
   CALL rot3D(acs2,r1,a,angle0)
   CALL rot3D(r1,r2,b,angle01)

   DO i=1,2
      IF(i == 2 .AND. rt /= 1) CYCLE
      CALL fab_rotate(size,r2,ag%fab%q(1,1,i))
   END DO

   END IF

   END SUBROUTINE rottensor
