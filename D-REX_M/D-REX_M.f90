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

   PROGRAM DREX_M

   USE comvar
   USE timeinterp
   USE peakmem
   USE omp_lib
   !M3E!!!!!!!!!!!!!!
   use class_DistGrid
   !M3E!!!!!!!!!!!!!!

   IMPLICIT NONE

   CHARACTER (500) :: input_dir,output_dir
   INTEGER :: m,t,ncyc,ncyc1,ncyc2,ndt,nfile !! loop counters
   DOUBLE PRECISION :: wtime,wtime0,wtime1,wtime2,wtimet

   !M3E!!!!!!!!!!!!!!!!!!!!!
   integer :: errMPI,rankMPI
   !M3E!!!!!!!!!!!!!!!!!!!!!

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Initialize MPI
   call MPI_INIT(errMPI)

   ! Get MPI info
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   rankMPI = rankMPI + 1
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime0 = MPI_Wtime() 
   CALL start_memory

   !$omp parallel    
   nt = OMP_GET_NUM_THREADS()
   !$omp end parallel

   if ( rankMPI .eq. 1 ) then
      write(*,*)
      write(*,'(a,i0)') '           NUMBER OF THREADS = ',nt
      write(*,*)
   endif

!!! Read input file and initialization
   CALL init0(input_dir,output_dir)

!!! First advect backward and save position and rocktype
   CALL backwardadvectionmain(input_dir)

!!! Memory needed by the fabrics, now that the path of each aggregate is known
   CALL fabric_memory

!!! Set fossil fabric after backward advection
   IF(fossilfabric == 1) CALL set_fossil_fabric

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! MAIN LOOP: now move forward and compute FSE and LPO !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   if ( rankMPI .eq. 1 ) then
      write(*,"(a)") '********************************************************'
      write(*,"(a)") '********************************************************'
      write(*,*)
      write(*,"(a)") ' STARTING THE MAIN LOOP WITH FORWARD ADVECTION AND LPO CALCULATION'
      write(*,*)
      write(*,'(a,i0)') ' Number of input files to be processed = ',tnum
      write(*,*)
      write(*,"(a)") '--------------------------------------------------------'
      write(*,*)
   endif

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime2 = MPI_Wtime()

   ncyc = 0 ; ncyc1 = 0 ; ncyc2 = 0 ; nfile = 0
   DO t = Tinit , Tend , Tstep 

!!! Load file with velocity,P,T,Fd fields
   CALL load_time(t,input_dir)

!!! Assign rocktype at first cycle 
   IF(1==0 .AND. ncyc == 0) THEN

      DO m = 1, marknum

         IF(rocktype(m) < 10) CALL rocktypecheck(m)
      
      END DO

   END IF

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,i0)') ' CALCULATE LPO FOR FILE NUMBER ',t
      write(*,*)
   endif

   IF(Tinit == Tend) THEN
      timemax = timesum + timemax
   ELSE
      timemax = -1.0
   END IF

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime1 = MPI_Wtime()

   ndt = 0 !Number of sub-timesteps

   nfile = nfile + 1 !Update number of input file since last output file

15 ncyc  = ncyc  + 1 !Update number of cycles since the start of the forward run                       
   ncyc1 = ncyc1 + 1 !Update number of cycles since the start of this input file                        
   ncyc2 = ncyc2 + 1 !Update number of cycles since last output file  

   ndt = ndt + 1

!!! Velocity, temperature, pressure and Fd fields during this cycle (mean over the cycle, see timeinterp.f90)
   CALL set_fields(ndt)

   IF(ncyc1 == 1 .AND. Tinit .NE. Tend) timesum = timesum - dt0 !Start of the time interval of this input file
   timesum = timesum + dt
   IF(ndt == numdt .AND. Tinit == Tend) timesum = timemax

!!! Steady-state flow (works when Tinit = Tend and timemax > 0 in input.dat)
   IF(Tinit == Tend .AND. timesum < timemax) THEN
      if ( rankMPI .eq. 1 ) then
         write(*,'(a,i0,a)') ' Start cycle ',ncyc,', steady-state flow'
         write(*,*)
         write(*,'(a,1es13.6,a,1es13.6,a,1es13.6)') '    Current time = ',timesum,           &
         &                                          ' , Final time = ',timemax,              &
         &                                          ' , Time to end = ',timemax-timesum
         write(*,*)
      endif
   ELSE
      if ( rankMPI .eq. 1 ) then
         write(*,'(a,i0)') ' Start cycle ',ncyc1
         write(*,*)
         write(*,'(a,1es13.6,a,1es13.6)') '    Timestep = ',dt,' Timesum = ',timesum
         write(*,*)
      endif
   END IF

   ! 2D model forward advection + LPO
   IF(dimensions == 2) CALL forwardLPOadvection2D(ncyc)

   ! 3D model forward advection + LPO
   IF(dimensions == 3) CALL forwardLPOadvection3D(ncyc)

   ! Print cycle
   if ( rankMPI .eq. 1 ) then
      OPEN(19,file='cycle.txt',access = 'append')
      write(19,'(i5)') ncyc1
      CLOSE(19)
   endif

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtimet = MPI_Wtime() - wtime1
   if ( rankMPI .eq. 1 ) then
      write(*,'(a,i0,a,i0,a,1f10.2,a)') ' INPUT FILE ',t,', CYCLE ',ncyc1,' OK (',wtimet,' sec)'
      write(*,*)
      write(*,"(a)") '--------------------------------------------------------'
      write(*,*)
   endif
   
!!! Check if advection timestep smaller than timestep input file
   !IF(Tinit < Tend .AND. ndt < numdt) THEN
   IF(ndt < numdt) THEN
      GOTO 15
   END IF

!!! Output: compute elastic tensor and save infos into hdf5 format
   IF( (Tinit == Tend .AND. ncyc2 == OutputStep) .OR. (Tinit .NE. Tend .AND. (nfile == OutputStep .OR. t == Tend)) .OR. timesum == timemax) THEN

!!! Apply the strain increments not yet added to the fabrics
      CALL strain_flush_all

!!! Set fossil fabric after forward advection
      IF(((Tinit .NE. Tend .AND. t == Tend) .OR. timesum == timemax) .AND. fossilfabric == 2) CALL set_fossil_fabric

!!! Temperature and pressure at the time of the output, needed by the elastic tensors
      CALL set_fields_end

      CALL stifftenzsave_mpi(t,output_dir,ncyc2)

      if(Tinit .NE. Tend .AND. nfile == OutputStep) nfile = 0
      if(Tinit == Tend .AND. ncyc2 == OutputStep) ncyc2 = 0

   END IF

!!! Steady-state flow (works when Tinit = Tend and timemax > 0 in input.dat) 
   IF(Tinit == Tend .AND. timesum < timemax) THEN
      GOTO 15
   END IF

   ncyc1 = 0

   END DO

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtimet = MPI_Wtime() - wtime2
   if ( rankMPI .eq. 1 ) then
      write(*,*)
      write(*,'(a,1f10.2,a,i0)') ' END OF FORWARD RUN (',wtimet,' sec), TOTAL NUMBER OF CYCLES: ',ncyc
      write(*,*)
   endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! END OF MAIN LOOP for FSE and LPO calculation               !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime = MPI_Wtime() - wtime0
   if ( rankMPI .eq. 1 ) then
      write(*,"(a)") '********************************************************'
      write(*,"(a)") '********************************************************'
      write(*,*)
      write(*,'(a,1f10.2,a)') ' ELAPSED TIME FOR THE ENTIRE RUN = ',wtime,' sec'
      write(*,*)
   endif

   CALL print_peak_memory

   if ( rankMPI .eq. 1 ) then
      write(*,"(a)") '********************************************************'
      write(*,"(a)") '********************************************************'
      write(*,*)
   endif

   !M3E!!!!!!!!!!!!!!!!!!!!!
   ! Remove DistGrid
   call RmDistGrid
   ! End MPI
   call MPI_FINALIZE(errMPI)
   !M3E!!!!!!!!!!!!!!!!!!!!!

   STOP

   END PROGRAM DREX_M  

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Check if rocktype of aggregates is changing and reset it   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE resetfabric(m)

   USE comvar
   USE fabstore
   USE omp_lib

   IMPLICIT NONE

   INTEGER :: m

   ! Reset aggregate's LPO that experience phase transformation
   IF(texmod == 0) THEN
      IF(fsemod == 0) CALL fab_reset(m)
      !!! Uncomment next line to reset also FSE
      !Fij(:,:,m) = 0d0 ; Fij(1,1,m) = 1d0 ; Fij(2,2,m) = 1d0 ; Fij(3,3,m) = 1d0
   ELSE
      !Fij(:,:,m) = 0d0 ; Fij(1,1,m) = 1d0 ; Fij(2,2,m) = 1d0 ; Fij(3,3,m) = 1d0
   END IF

   RETURN
 
   END SUBROUTINE resetfabric    
   
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Check if rocktype of aggregates is changing and reset it   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE rocktypecheck(m)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   INTEGER :: m
   DOUBLE PRECISION :: mtk,mpgpa

   IF(ptmod == 2) THEN

      CALL rhopt(m,mtk,mpgpa)

      IF(rho(m) > 3000) rocktype(m) = 1
      IF(rho(m) > 3650) rocktype(m) = 2
      IF(rho(m) > 3870) rocktype(m) = 3
      IF(rho(m) > 4150) rocktype(m) = 4
         
      IF(mtk < 300) rocktype(m) = rocktype(m) + 100

      !Brd -> pPv (Oganov and Ono, Nature, 2004)
      IF(rocktype(m) == 4 .AND. mpgpa > 98.7+9.56d-3*mtk) rocktype(m) = 5
      !Brd <- pPv
      IF(rocktype(m) == 5 .AND. mpgpa < 98.7+9.56d-3*mtk) rocktype(m) = 4

   ELSE
         
      ! Assign rocktype
      IF(mx2(m) > minx2(1) .AND. mx2(m) <= maxx2(1)) rocktype(m) = 1 ! Upper mantle (Ol + Ens)
      IF(mx2(m) > minx2(2) .AND. mx2(m) <= maxx2(2)) rocktype(m) = 2 ! Transition Zone (Wd + Grt)
      IF(mx2(m) > minx2(3) .AND. mx2(m) <= maxx2(3)) rocktype(m) = 3 ! Transition Zone (Rw + Grt)
      IF(mx2(m) > minx2(4) .AND. mx2(m) <= maxx2(4)) rocktype(m) = 4 ! Lower mantle (Pv + MgO)

   END IF
   
   RETURN
 
   END SUBROUTINE rocktypecheck
   
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Advect backward in time aggregates
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE backwardadvectionmain(input_dir)

   USE comvar
   USE timeinterp
   USE omp_lib

   IMPLICIT NONE

   !M3E!!!!!!!!!!!!
   include 'mpif.h'
   !M3E!!!!!!!!!!!!

   CHARACTER (500) :: input_dir
   INTEGER :: m,ncyc,ncyc1,ncyc2,t,ndt !! loop counters
   INTEGER :: tid,i1,i2,i3,numstrainmax,numstrainmax_sum
   DOUBLE PRECISION :: wtime0,wtime1,wtime2,timeback,fractdisl,x1m,x2m,x3m
   ! x1m,x2m,x3m: middle of the path of an aggregate during the cycle
   !M3E!!!!!!!!!!!!!!!!!!!!!
   integer :: rankMPI,errMPI
   !M3E!!!!!!!!!!!!!!!!!!!!!

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Get MPI info
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   rankMPI = rankMPI + 1
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ncyc = ncycmax ; ncyc1 = 0 ; ncyc2 = 0
   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime0 = MPI_Wtime()
   timeback = 0d0

   if ( rankMPI .eq. 1 ) then
      write(*,"(a)") '********************************************************'
      write(*,"(a)") '********************************************************'
      write(*,*)
      write(*,'(a,i0)') ' BACKWARD ADVECTION'
      write(*,*)
      write(*,'(a,i0)') ' Number of input files to be processed = ',tnum
      write(*,*)
   endif

   !Reset cumulated strain and time
   max_strain = 0d0

!!! Main loop
   DO t = Tend, Tinit , -Tstep 

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime1 = MPI_Wtime()

!!! Load file with velocity components
   CALL load_time(t,input_dir)

   IF(Tinit == Tend) THEN
      timeback = timesum + timemax
   ELSE
      !Initialize backward time
      IF(t==Tend) timeback=timesum
   END IF

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,1es13.6)') ' Timesum = ',timesum
      write(*,*)
   endif

   ndt = 0

15 ncyc  = ncyc  - 1 !Update number of cycles since the start of the backward run, reversed             
   ncyc1 = ncyc1 + 1 !Update number of cycles since the start of this input file                        
   ncyc2 = ncyc2 + 1 !Update number of cycles since the start of the backward run                       

   ndt = ndt + 1

!!! Velocity, temperature, pressure and Fd fields during this cycle, the same as in the forward run. The backward run
!!! starts from the last cycle of the file
   CALL set_fields(numdt-ndt+1)

   timeback = timeback - dt

   if ( rankMPI .eq. 1 ) then
      if(ncyc < 1) then      
         write(*,'(a,i0,a)') ' ncyc = ',ncyc,' < 1'                   
         stop
      end if
   end if

!!! Steady-state flow (works when Tinit = Tend and timemax > 0 in input.dat)
   IF(Tinit == Tend .AND. timesum < timeback) THEN
      if ( rankMPI .eq. 1 ) then
         write(*,'(a,i0,a)') ' Start cycle ',ncyc-1,', steady-state flow'
         write(*,*)
         write(*,'(a,1es13.6,a,1es13.6,a,1es13.6)') '    Starting time = ',timesum,          &
         &                                          ' , Current time = ',timeback,        &
         &                                          ' , Time to end = ',timeback-timesum
         write(*,*)
      endif
   ELSE
      if ( rankMPI .eq. 1 ) then
         write(*,'(a,i0)') ' Start cycle ',ncyc1
         write(*,*)
         write(*,'(a,1es13.6,a,1es13.6)') '    Timestep = ',dt,' Timesum = ',timeback
         write(*,*)
      endif
   END IF

   ! Print cycle
   if ( rankMPI .eq. 1 ) then
      OPEN(19,file='cycle.txt',access = 'append')
      write(19,'(i5)') ncyc1
      CLOSE(19)
   endif

   dt = -dt !Reverse time for backward advection

   ! 2D model
   IF(dimensions == 2) THEN

!!! Advection of tracers
   !$omp parallel do &
   !$omp schedule(dynamic,16) &
   !$omp shared(mx1,mx2,mx123,mrtYY,mYY,X1,X2,Ui,Tk,Pa,Fij,rocktype,rho,td_rho,max_strain) &
   !$omp private(m) &
   !$omp firstprivate(marknum,dt,size,size3,fabrictransformmod,ptmod,cartspher,Xol,minx2,maxx2,strainmax,ncyc) &
   !$omp firstprivate(nx1,nx2,x1min,x2min,x1max,x2max,x1periodic,x2periodic)
   DO m = 1 , marknum
 
      IF(rocktype(m) < 100) THEN

!!! Advection of tracers

         CALL advection2D(m)

!!! Aggregate transformation

         IF(fabrictransformmod > 0 .AND. rocktype(m)<10) CALL rocktypecheck(m)
 
         CALL save_position(m,ncyc)
         mrtYY(m,ncyc,1) = INT(rocktype(m),1)

      END IF

   END DO
   !$omp end parallel do

   !$omp parallel do & 
   !$omp schedule(dynamic,16) &
   !$omp shared(mx1,mx2,mx123,mrtYY,X1,X2,Ui,Fd,Fij,e,l,epsnot,rocktype,rho,fractdislrock,max_strain) &
   !$omp private(tid,m,i1,i2,x1m,x2m,fractdisl) &    
   !$omp firstprivate(marknum,dt,size,size3,alt,lambda,Xol,Mob,chi,tau,stressexp,strainmax,ncyc) &
   !$omp firstprivate(fsemod,fractdislmod,uppermantlemod,x1min,x2min,x1max,x2max,nx1,nx2)
   DO m = 1 , marknum
 
!!! Compute LPO/FSE only for aggregates in the domain .OR. for upper mantle aggregates only

      IF((uppermantlemod == 0 .AND. rocktype(m) < 10) .OR. (uppermantlemod > 0 .AND. rocktype(m) == 1)) THEN

!!! Step 1: middle of the path of the aggregate during this cycle. After the backward advection the aggregate is at the
!!! start of the cycle, and here dt < 0

         CALL midpoint2D(mx1(m),mx2(m),-dt,x1m,x2m)

!!! Step 2: cell that contains the mid-point (its upper left node)

         CALL upperleft2D(x1m,x2m,i1,i2)

!!! Step 3: velocity gradient tensor at the mid-point, from the velocity at the nodes of the cell

         tid =  OMP_GET_THREAD_NUM()*tpad + 1

         CALL gradientcalc2D(tid,x1m,x2m,i1,i2)
         IF(epsnot(tid) == 0) THEN
             write(*,'(a,i10,2f10.3)') ' No strain rate for marker ',m,mx1(m),mx2(m)
             GOTO 50
         END IF

!!! Step 4: fraction of deformation accomodated by dislocation creep/anisotropic phase at the mid-point

         fractdisl = 1d0
         !Scaling factor for deformation accommodated by dislocation creep
         IF(fractdislmod > 0) CALL disldiff2D(m,x1m,x2m,i1,i2,fractdisl)

!!! Step 5: update cumulative disl. creep strain and check if higher than threshold strain max
      
         max_strain(m) = max_strain(m) - dt*epsnot(tid)*fractdisl
         IF(max_strain(m) >= strainmax) THEN
            rocktype(m) = rocktype(m) + 100
            IF(trajmode == 0) THEN
               mx123(m,1:ncyc,1) = REAL(mx1(m),4)
               mx123(m,1:ncyc,2) = REAL(mx2(m),4)
            END IF
            mrtYY(m,1:ncyc,1) = INT(rocktype(m),1)
         END IF

50    END IF

   END DO
   !$omp end parallel do

   ! 3D model
   ELSE

!!! Advection of tracers
   !$omp parallel do & 
   !$omp schedule(dynamic,16) &
   !$omp shared(mx1,mx2,mx3,mx123,mrtYY,mYY,X1,X2,X3,Ui,Tk,Pa,Fij,rocktype,rho,td_rho,max_strain) &
   !$omp private(m) &    
   !$omp firstprivate(marknum,dt,size,size3,fabrictransformmod,ptmod,cartspher,Xol,minx2,maxx2,strainmax,ncyc) &
   !$omp firstprivate(nx1,nx2,nx3,x1min,x2min,x3min,x1max,x2max,x3max,x1periodic,x2periodic,x3periodic)
   DO m = 1 , marknum
 
      IF(rocktype(m) < 100) THEN

!!! Advection of tracers

         CALL advection(m)

!!! Aggregate transformation
      
         IF(fabrictransformmod > 0 .AND. rocktype(m)<10) CALL rocktypecheck(m)
 
         CALL save_position(m,ncyc)
         mrtYY(m,ncyc,1) = INT(rocktype(m),1)
         IF(yinyang == 2) mrtYY(m,ncyc,2) = INT(mYY(m),1)

      END IF

   END DO
   !$omp end parallel do

   !$omp parallel do & 
   !$omp schedule(dynamic,16) &
   !$omp shared(mx1,mx2,mx3,mx123,mrtYY,mYY,X1,X2,X3,Ui,Fd,epsnot,rocktype,max_strain) &
   !$omp private(tid,m,i1,i2,i3,x1m,x2m,x3m,fractdisl) &    
   !$omp firstprivate(marknum,dt,strainmax,ncyc) &
   !$omp firstprivate(fsemod,fractdislmod,uppermantlemod,x1min,x2min,x3min,x1max,x2max,x3max,nx1,nx2,nx3)
   DO m = 1 , marknum

!!! Compute LPO/FSE only for aggregates in the domain .OR. for upper mantle aggregates only

      IF((uppermantlemod == 0 .AND. rocktype(m) < 10) .OR. (uppermantlemod > 0 .AND. rocktype(m) == 1)) THEN

!!! Step 1: middle of the path of the aggregate during this cycle. After the backward advection the aggregate is at the
!!! start of the cycle, and here dt < 0

         CALL midpoint(mx1(m),mx2(m),mx3(m),mYY(m),-dt,x1m,x2m,x3m)

!!! Step 2: cell that contains the mid-point (its upper left node)

         CALL upperleft(x1m,x2m,x3m,i1,i2,i3)

!!! Step 3: velocity gradient tensor at the mid-point, from the velocity at the nodes of the cell

         tid =  OMP_GET_THREAD_NUM()*tpad + 1

         CALL gradientcalc(tid,x1m,x2m,x3m,i1,i2,i3,mYY(m))
         IF(epsnot(tid) == 0) THEN
             write(*,'(a,i10,3f10.3)') ' No strain rate for marker ',m,mx1(m),mx2(m),mx3(m)
             GOTO 60
         END IF

!!! Step 4: fraction of deformation accomodated by dislocation creep/anisotropic phase at the mid-point

         fractdisl = 1d0
         !Scaling factor for deformation accommodated by dislocation creep
         IF(fractdislmod > 0) CALL disldiff(m,x1m,x2m,x3m,i1,i2,i3,fractdisl)

!!! Step 5: update cumulative disl. creep strain and check if higher than threshold strain max
      
         max_strain(m) = max_strain(m) - dt*epsnot(tid)*fractdisl

!!! Deactivate aggregate that has cumulated enough deformation
         IF(max_strain(m) >= strainmax) THEN
            rocktype(m) = rocktype(m) + 100
            IF(trajmode == 0) THEN
               mx123(m,1:ncyc,1) = REAL(mx1(m),4)
               mx123(m,1:ncyc,2) = REAL(mx2(m),4)
               mx123(m,1:ncyc,3) = REAL(mx3(m),4)
            END IF
            mrtYY(m,1:ncyc,1) = INT(rocktype(m),1)
            IF(yinyang == 2) mrtYY(m,1:ncyc,2) = INT(mYY(m),1)
         END IF

60    END IF

   END DO
   !$omp end parallel do

   END IF

   dt = -dt

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime2 = MPI_Wtime() - wtime1
   if ( rankMPI .eq. 1 ) then
      write(*,'(a,1f8.2,a)') '    Advection ok (',wtime2,' sec)'
      write(*,*)
   endif

!!! Check number of markers with max_strain >= strainmax 
   numstrainmax = 0
   DO m = 1 , marknum
      IF(max_strain(m) >= strainmax) numstrainmax = numstrainmax + 1
   END DO
   call MPI_Allreduce(numstrainmax, numstrainmax_sum, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, errMPI)

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,i0)') '    Total number of aggregates that have reached strainmax = ',numstrainmax_sum
      write(*,*)
   endif

!!! End backward run if all markers have cumulated enough deformation
   IF(numstrainmax_sum == marknumtot) THEN
      Tinit = t
      GOTO 90
   END IF

!!! Advection timestep smaller than timestep input file
   !IF(Tinit < Tend .AND. ndt < numdt) THEN
   IF(ndt < numdt) THEN
      GOTO 15 
   END IF

!!! Steady-state flow (works when Tinit = Tend and timemax > 0 in input.dat)
   !IF(Tinit == Tend .AND. timesum < timeback) THEN
   !   GOTO 15 
   !END IF

   ncyc1 = 0

   END DO
!!! End main loop

90 wtime1 = MPI_Wtime() - wtime0
   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   if (rankMPI .eq. 1 ) then
      if(ncyc2 .NE. ncycmax-1) then
         write(*,'(a,i0,a,i0)') ' ncyc2 = ',ncyc2,' different from ncycmax - 1 =',ncycmax -1                   
         stop
      end if
         
      write(*,"(a)") '--------------------------------------------------------'
      write(*,*)
      write(*,'(a,1f10.2,a)') ' BACKWARD ADVECTION OK! (',wtime1,' sec)'
      write(*,*)
      write(*,'(a,i0)') ' TOTAL NUMBER OF CYCLES: ',ncyc2     
      write(*,*)
      write(*,"(a)") '********************************************************'
      write(*,"(a)") '********************************************************'
      write(*,*)
   endif

   RETURN

   END SUBROUTINE backwardadvectionmain

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Advect forward in time and compute LPO of aggregates
!!!
!!! One cycle of the forward run. The fields are constant during the cycle (see set_fields in timeinterp.f90). For each
!!! aggregate, the velocity gradient and the fraction of dislocation creep are computed at the middle of its path, and
!!! are used to deform the FSE and the fabric for the whole cycle. The path is the one saved during the backward run
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE forwardLPOadvection2D(ncyc)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   !M3E!!!!!!!!!!!!
   include 'mpif.h'
   !M3E!!!!!!!!!!!!

   INTEGER :: i1,i2,m,tid,ncyc,rocktype_old
   DOUBLE PRECISION :: wtime,fractdisl,x1m,x2m
   ! x1m,x2m: middle of the path of an aggregate during the cycle
   !M3E!!!!!!!!!!!!!!!!!!!!!
   integer :: errMPI,rankMPI
   !M3E!!!!!!!!!!!!!!!!!!!!!

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Get MPI info
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   rankMPI = rankMPI + 1
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime = MPI_Wtime()

   !$omp parallel do & 
   !$omp schedule(dynamic,16) &
   !$omp shared(mx1,mx2,mx123,mrtYY,X1,X2,Ui,Fd,Fij,e,l,epsnot) &
   !$omp shared(rocktype,rho,fractdislrock) &
   !$omp private(tid,m,i1,i2,x1m,x2m,fractdisl,rocktype_old) &    
   !$omp firstprivate(marknum,dt,size,size3,alt,lambda,Xol,Mob,chi,tau,stressexp,ncyc) &
   !$omp firstprivate(fsemod,fabrictransformmod,fractdislmod,uppermantlemod,x1min,x2min,x1max,x2max,nx1,nx2)
   DO m = 1 , marknum
 
!!! Compute LPO/FSE only for aggregates in the domain .OR. for upper mantle aggregates only

      IF((uppermantlemod == 0 .AND. rocktype(m) < 10) .OR. (uppermantlemod > 0 .AND. rocktype(m) == 1)) THEN

!!! Step 1: middle of the path of the aggregate during this cycle

         CALL midpoint2D(mx1(m),mx2(m),dt,x1m,x2m)

!!! Step 2: cell that contains the mid-point (its upper left node)

         CALL upperleft2D(x1m,x2m,i1,i2)

!!! Step 3: velocity gradient tensor at the mid-point, from the velocity at the nodes of the cell

         tid =  OMP_GET_THREAD_NUM()*tpad + 1

         CALL gradientcalc2D(tid,x1m,x2m,i1,i2)
         IF(epsnot(tid) == 0) THEN
             write(*,'(a,i10,2f10.3)') ' No strain rate for marker ',m,mx1(m),mx2(m)
             GOTO 50
         END IF

!!! Step 4: fraction of deformation accomodated by dislocation creep/anisotropic phase at the mid-point

         fractdisl = 1d0
         !Scaling factor for deformation accommodated by dislocation creep
         IF(fractdislmod > 0) CALL disldiff2D(m,x1m,x2m,i1,i2,fractdisl)

!!! Step 5: deform the FSE and the fabric with this velocity gradient, constant during the cycle
      
         CALL strain(tid,m,fractdisl)

50    END IF

!!! Step 6: small strain increments are accumulated and not yet applied to the fabric. If the rocktype changes at the end
!!! of this cycle, apply them now with the present rocktype
      IF(INT(mrtYY(m,ncyc+1,1)) /= rocktype(m)) CALL strain_flush(m)

!!! Step 7: position and rocktype at the end of the cycle, saved during the backward run
      CALL next_position(m,ncyc)
      rocktype(m) = INT(mrtYY(m,ncyc+1,1))
!!! Step 8: reset the fabric if the aggregate has changed phase
      IF(fabrictransformmod == 2 .AND. mrtYY(m,ncyc,1) .NE. mrtYY(m,ncyc+1,1)) CALL resetfabric(m)

   END DO
   !$omp end parallel do

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime = MPI_Wtime() - wtime

   if ( rankMPI .eq. 1 ) then
      write(*,'(a,1f8.2,a)') '    LPO calculation ok (',wtime,' sec)'
      write(*,*)
   endif

   RETURN

   END SUBROUTINE forwardLPOadvection2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Advect forward in time and compute LPO of aggregates
!!!
!!! One cycle of the forward run. The fields are constant during the cycle (see set_fields in timeinterp.f90). For each
!!! aggregate, the velocity gradient and the fraction of dislocation creep are computed at the middle of its path, and
!!! are used to deform the FSE and the fabric for the whole cycle. The path is the one saved during the backward run
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE forwardLPOadvection3D(ncyc)

   USE comvar
   USE omp_lib

   IMPLICIT NONE

   !M3E!!!!!!!!!!!!
   include 'mpif.h'
   !M3E!!!!!!!!!!!!

   INTEGER :: i1,i2,i3,m,tid,ncyc,rocktype_old
   DOUBLE PRECISION :: wtime,fractdisl,x1m,x2m,x3m
   ! x1m,x2m,x3m: middle of the path of an aggregate during the cycle
   !M3E!!!!!!!!!!!!!!!!!!!!!
   integer :: errMPI,rankMPI
   !M3E!!!!!!!!!!!!!!!!!!!!!

   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Get MPI info
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   rankMPI = rankMPI + 1
   !M3E!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime = MPI_Wtime()

   !$omp parallel do & 
   !$omp schedule(dynamic,16) &
   !$omp shared(mx1,mx2,mx3,mx123,mrtYY,mYY,X1,X2,X3,Ui,Fd,Fij,e,l,epsnot) &
   !$omp shared(rocktype,rho,fractdislrock) &
   !$omp private(tid,m,i1,i2,i3,x1m,x2m,x3m,fractdisl,rocktype_old) &    
   !$omp firstprivate(marknum,timesum,dt,size,size3,alt,lambda,Xol,Mob,chi,tau,stressexp,ncyc) &
   !$omp firstprivate(fsemod,fabrictransformmod,fractdislmod,uppermantlemod,x1min,x2min,x3min,x1max,x2max,x3max,nx1,nx2,nx3)
   DO m = 1 , marknum

!!! Compute LPO/FSE only for aggregates in the domain .OR. for upper mantle aggregates only

      IF((uppermantlemod == 0 .AND. rocktype(m) < 10) .OR. (uppermantlemod > 0 .AND. rocktype(m) == 1)) THEN

!!! Step 1: middle of the path of the aggregate during this cycle

         CALL midpoint(mx1(m),mx2(m),mx3(m),mYY(m),dt,x1m,x2m,x3m)

!!! Step 2: cell that contains the mid-point (its upper left node)

         CALL upperleft(x1m,x2m,x3m,i1,i2,i3)

!!! Step 3: velocity gradient tensor at the mid-point, from the velocity at the nodes of the cell

         tid =  OMP_GET_THREAD_NUM()*tpad + 1

         CALL gradientcalc(tid,x1m,x2m,x3m,i1,i2,i3,mYY(m))
         IF(epsnot(tid) == 0) THEN
             write(*,'(a,i10,3f10.3)') ' No strain rate for marker ',m,mx1(m),mx2(m),mx3(m)
             GOTO 50
         END IF

!!! Step 4: fraction of deformation accomodated by dislocation creep/anisotropic phase at the mid-point

         fractdisl = 1d0
         !Scaling factor for deformation accommodated by dislocation creep
         IF(fractdislmod > 0) CALL disldiff(m,x1m,x2m,x3m,i1,i2,i3,fractdisl)

!!! Step 5: deform the FSE and the fabric with this velocity gradient, constant during the cycle

         CALL strain(tid,m,fractdisl)

50    END IF

!!! Step 6: small strain increments are accumulated and not yet applied to the fabric. If the rocktype changes at the end
!!! of this cycle, apply them now with the present rocktype
      IF(INT(mrtYY(m,ncyc+1,1)) /= rocktype(m)) CALL strain_flush(m)

!!! Step 7: position and rocktype at the end of the cycle, saved during the backward run
      CALL next_position(m,ncyc)
      IF(yinyang == 2) mYY(m) = INT(mrtYY(m,ncyc+1,2))
      rocktype(m) = INT(mrtYY(m,ncyc+1,1))
!!! Step 8: reset the fabric if the aggregate has changed phase
      IF(fabrictransformmod == 2 .AND. mrtYY(m,ncyc,1) .NE. mrtYY(m,ncyc+1,1)) CALL resetfabric(m)

   END DO
   !$omp end parallel do

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime = MPI_Wtime() - wtime
   if ( rankMPI .eq. 1 ) then
      write(*,'(a,1f8.2,a)') '    LPO calculation ok (',wtime,' sec)'
      write(*,*)
   endif

   RETURN

   END SUBROUTINE forwardLPOadvection3D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Update all fabrics with the accumulated strain increments   !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE strain_flush_all

   USE comvar

   IMPLICIT NONE

   INTEGER :: m

   IF(fsemod > 0 .OR. texmod > 0) RETURN

   !$omp parallel do schedule(dynamic,16) private(m)
   DO m = 1 , marknum
      CALL strain_flush(m)
   END DO
   !$omp end parallel do

   END SUBROUTINE strain_flush_all

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Save the position reached at cycle ncyc of the backward run !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE save_position(m,ncyc)

   USE comvar

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: m,ncyc
   INTEGER :: k
   INTEGER(8) :: i,d,np
   DOUBLE PRECISION :: x(3),stp(3)

   x = (/ mx1(m),mx2(m),mx3(m) /)

   IF(trajmode == 0) THEN
      DO k = 1, dimensions ; mx123(m,ncyc,k) = REAL(x(k),4) ; END DO
      RETURN
   END IF

   stp = (/ x1stp,x2stp,x3stp /)

   DO k = 1, dimensions

      i = NINT(x(k)/stp(k)*16384d0,8)

      IF(ncyc == ncycmax) THEN
         mx123(m,1,k) = REAL(x(k),4)
      ELSE
         d = i - ipos(m,k)
         !Aggregate that crossed a periodic boundary
         IF(ABS(d) > 32767) THEN
            np = 0
            IF(k == 1 .AND. x1periodic > 0) np = (nx1-1)*16384_8
            IF(k == 2 .AND. x2periodic > 0) np = (nx2-1)*16384_8
            IF(k == 3 .AND. x3periodic > 0) np = (nx3-1)*16384_8
            d = d - SIGN(np,d)
            IF(ABS(d) > 32767) THEN
               print *,'Displacement larger than 2 cells for aggregate',m,', set DREX_TRAJ=0'
               STOP 1
            END IF
         END IF
         mdx(m,ncyc,k) = INT(d,2)
      END IF

      ipos(m,k) = i

   END DO

   END SUBROUTINE save_position

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Forward run: move from the position at cycle ncyc to that  !!!
!!! at cycle ncyc+1                                            !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE next_position(m,ncyc)

   USE comvar

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: m,ncyc
   INTEGER :: k
   DOUBLE PRECISION :: x(3),stp(3)

   x = 0d0

   IF(trajmode == 0) THEN

      DO k = 1, dimensions ; x(k) = dble(mx123(m,ncyc+1,k)) ; END DO

   ELSE

      stp = (/ x1stp,x2stp,x3stp /)
      DO k = 1, dimensions
         ipos(m,k) = ipos(m,k) - mdx(m,ncyc,k)
         x(k) = ipos(m,k)*stp(k)/16384d0
      END DO

      !Periodic boundaries (same units, so that the sum of the displacements remains exact)
      IF(x1periodic > 0) CALL wrap(1,x1min,x1max,nx1)
      IF(x2periodic > 0) CALL wrap(2,x2min,x2max,nx2)
      IF(x3periodic > 0 .AND. dimensions == 3) CALL wrap(3,x3min,x3max,nx3)

      !Final position without rounding
      IF(ncyc+1 == ncycmax) THEN
         DO k = 1, dimensions ; x(k) = dble(mx123(m,1,k)) ; END DO
      END IF

   END IF

   mx1(m) = x(1) ; mx2(m) = x(2)
   IF(dimensions == 3) mx3(m) = x(3)

   CONTAINS

      SUBROUTINE wrap(k,xmin,xmax,nx)
      INTEGER, INTENT(IN) :: k,nx
      DOUBLE PRECISION, INTENT(IN) :: xmin,xmax
      IF(x(k) < xmin) ipos(m,k) = ipos(m,k) + (nx-1)*16384_8
      IF(x(k) > xmax) ipos(m,k) = ipos(m,k) - (nx-1)*16384_8
      x(k) = ipos(m,k)*stp(k)/16384d0
      END SUBROUTINE wrap

   END SUBROUTINE next_position

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Maximum memory of the fabrics: only the phases whose fabric !!
!!! is modified along the path of an aggregate are allocated    !!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE fabric_memory

   USE comvar
   USE fabstore

   IMPLICIT NONE

   include 'mpif.h'

   INTEGER :: m,n1,n2,rt1,errMPI,rankMPI
   DOUBLE PRECISION :: loc(3),tot(3),mmax

   IF(fsemod > 0 .OR. texmod > 0) RETURN

   n1 = 0 ; n2 = 0
   !$omp parallel do schedule(static) private(m,rt1) reduction(+:n1,n2)
   DO m = 1 , marknum
      IF(uppermantlemod > 0) THEN
         IF(ANY(mrtYY(m,1:ncycmax-1,1) == 1)) THEN ; n1 = n1 + 1 ; n2 = n2 + 1 ; END IF
      ELSE
         IF(ANY(mrtYY(m,1:ncycmax-1,1) == 1)) n2 = n2 + 1
         IF(ANY(mrtYY(m,1:ncycmax-1,1) < 10 .AND. mrtYY(m,1:ncycmax-1,1) /= 3)) n1 = n1 + 1
      END IF
   END DO
   !$omp end parallel do
   IF(Xol(1) >= 1d0) n2 = 0

   loc = (/ DBLE(n1),DBLE(n2),(DBLE(n1)+DBLE(n2))*fab_words(size)*8d0/1d9 /)
   call MPI_Allreduce(loc,tot,3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,errMPI)
   call MPI_Allreduce(loc(3),mmax,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,errMPI)
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)

   if ( rankMPI .eq. 0 ) then
      write(*,'(a,i0,a,i0)') ' Aggregates with evolving fabric: main phase ',NINT(tot(1)),', minor phase ',NINT(tot(2))
      write(*,'(a,f9.3,a,f9.3,a)') ' Memory needed for the fabrics is at most ',tot(3),' GB, of which ',mmax,' in the largest MPI process'
      write(*,*)
   endif

   END SUBROUTINE fabric_memory
