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
   USE omp_lib
   !M3E!!!!!!!!!!!!!!
   use class_DistGrid
   !M3E!!!!!!!!!!!!!!

   IMPLICIT NONE

   CHARACTER (500) :: input_dir,output_dir
   INTEGER :: n,n1,nact !! file, first file with deformation, number of aggregates that have not reached strainmax
   DOUBLE PRECISION :: wtime,wtime0,wtime1,wtime2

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

   !$omp parallel    
   nt = OMP_GET_NUM_THREADS()
   !$omp end parallel

   if ( rankMPI .eq. 1 ) then
      write(*,*)
      write(*,'(a)') ' D-REX_M, version of the branch optimized: one velocity file at a time'
      write(*,*)
      write(*,'(a,i0)') '           NUMBER OF THREADS = ',nt
      write(*,*)
   endif

!!! Read input file and initialization. The last file is loaded here
   CALL init0(input_dir,output_dir)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! BACKWARD RUN: position and rocktype of the          !!!
!!! aggregates at the end of each file (time-dependent  !!!
!!! models)                                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime1 = MPI_Wtime()

   n1 = 1
   DO n = nfiles, 2, -1
      CALL load_file(n,input_dir)
      CALL backward_file(n,nact)
      !Stop if all the aggregates have already reached strainmax: the previous files have no effect
      IF(nact == 0) THEN
         n1 = n
         EXIT
      END IF
   END DO

   wtime2 = MPI_Wtime() - wtime1
   if ( rankMPI .eq. 1 .and. nfiles > 1 ) then
      write(*,'(a,1f10.2,a)') ' BACKWARD ADVECTION OK! (',wtime2,' sec)'
      write(*,*)
      flush(6)
   endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! MAIN LOOP: FSE and LPO of the aggregates, one file at!!!
!!! a time                                              !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   DO n = n1, nfiles

!!! Fields and cycles of this file
      CALL load_file(n,input_dir)

      IF(n == n1) CALL time_table
      if ( rankMPI .eq. 1 ) then
         write(*,"(a)") '--------------------------------------------------------'
         write(*,*)
         write(*,'(a,i0,a,i0,a)') ' CALCULATE LPO FOR FILE NUMBER ',Tinit+(n-1)*Tstep,' (',ncyc,' cycles)'
         write(*,*)
      endif

!!! Deformation of all the aggregates during the interval of this file, and elastic tensors if there is an output at its end
      CALL compute_file(n,n == n1,fout(n),n == nfiles)

      call MPI_Barrier(MPI_COMM_WORLD,errMPI)
      wtime2 = MPI_Wtime() - wtime1
      if ( rankMPI .eq. 1 ) then
         write(*,'(a,1f10.2,a)') ' LPO OK (',wtime2,' sec since the end of the initialization)'
         write(*,*)
         flush(6)
      endif

!!! The memory of the files is not needed anymore, and the output needs some memory
      IF(n == nfiles) THEN
         CALL peak_memory(.FALSE.)
         CALL free_memory
      END IF

!!! Output: save the aggregates in hdf5 format
      IF(fout(n)) THEN
         dt = cyc(ncyc)%dt
         timesum = ftime(n)
         CALL stifftenzsave_mpi(Tinit+(n-1)*Tstep,output_dir)
      END IF

   END DO

   call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   wtime2 = MPI_Wtime() - wtime1
   if ( rankMPI .eq. 1 ) then
      write(*,*)
      write(*,'(a,1f10.2,a,i0)') ' END OF FORWARD RUN (',wtime2,' sec), TOTAL NUMBER OF CYCLES: ',SUM(fcycles)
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

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine BACKWARD_FILE, path of the aggregates during the interval of!!!
!!! file n. The state at its start is that at the end of file n-1          !!!
!!! nactive = number of aggregates that have not reached strainmax         !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE backward_file(nf,nactive)

   USE comvar
   USE pathline

   IMPLICIT NONE

   include 'mpif.h'

   INTEGER, INTENT(IN) :: nf
   INTEGER, INTENT(OUT) :: nactive
   INTEGER :: errMPI,n

   n = 0
   !$omp parallel reduction(+:n)
   CALL backward_worker(n)
   !$omp end parallel
   call MPI_ALLREDUCE(n,nactive,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,errMPI)

   CONTAINS

      !Each thread has its own variable p
      SUBROUTINE backward_worker(n)

      INTEGER, INTENT(INOUT) :: n

      TYPE(pathtype) :: p
      INTEGER :: m

      !$omp do schedule(dynamic,32)
      DO m = 1, marknum
         CALL get_state(m,nf,p)
         CALL backward_path(p,.FALSE.)
         CALL put_state(m,nf-1,p)
         IF(p%rt < 100) n = n + 1
      END DO
      !$omp end do

      END SUBROUTINE backward_worker

   END SUBROUTINE backward_file

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! State of aggregate m (position, strain until the end of the run,       !!!
!!! rocktype, grid) at the end of the interval of file nf. It is saved with!!!
!!! 18 bytes: the position is in single precision, with an error < 1 m for a!!!
!!! global model. The final position is in double precision                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE get_state(m,nf,p)

   USE comvar
   USE timeinterp, ONLY : nfiles
   USE pathline, ONLY : pathtype

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: m,nf
   TYPE(pathtype), INTENT(INOUT) :: p

   IF(nf < nfiles) THEN
      p%x = filex(1:3,m,nf) ; p%strain = filex(4,m,nf)
      p%rt = filert(1,m,nf) ; p%yy = filert(2,m,nf)
      !The rounding must not move an aggregate out of the domain. The Yin-Yang grids have boundaries only along axis 2
      IF(p%rt < 10) THEN
         p%x(2) = MIN(x2max,MAX(x2min,p%x(2)))
         IF(yinyang == 1) THEN
            p%x(1) = MIN(x1max,MAX(x1min,p%x(1)))
            IF(dimensions == 3) p%x(3) = MIN(x3max,MAX(x3min,p%x(3)))
         END IF
      END IF
   ELSE
      p%x = endx(:,m) ; p%strain = 0d0
      p%rt = endrt(1,m) ; p%yy = endrt(2,m)
   END IF
   p%db = mdb(m)

   END SUBROUTINE get_state

   SUBROUTINE put_state(m,nf,p)

   USE comvar
   USE pathline, ONLY : pathtype

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: m,nf
   TYPE(pathtype), INTENT(IN) :: p

   filex(1:3,m,nf) = REAL(p%x,4) ; filex(4,m,nf) = REAL(p%strain,4)
   filert(1,m,nf) = INT(p%rt,1) ; filert(2,m,nf) = INT(p%yy,1)

   END SUBROUTINE put_state

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine COMPUTE_FILE, deformation of the aggregates during the      !!!
!!! interval of file nf                                                    !!!
!!!                                                                        !!!
!!! Each thread takes an aggregate, computes its path during this interval,!!!
!!! reads its fabric, deforms it for all the cycles, saves it, and then    !!!
!!! takes another aggregate. All the data of an aggregate remain in the    !!!
!!! cache of the processor, and the fabric is read and saved once for each !!!
!!! file, not at each cycle                                                !!!
!!!                                                                        !!!
!!! first, last = .TRUE. for the first and for the last file               !!!
!!! output = .TRUE. if the aggregates are saved at the end of this file    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE compute_file(nf,first,output,last)

   USE comvar
   USE pathline
   USE deform
   USE omp_lib

   IMPLICIT NONE

   include 'mpif.h'

   INTEGER, INTENT(IN) :: nf
   LOGICAL, INTENT(IN) :: first,output,last

   INTEGER :: ndone,nmax,nzero,k,errMPI,rankMPI,tot(3)
   DOUBLE PRECISION :: wtime,wt(2)

   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   wtime = MPI_Wtime()

   ndone = 0 ; nmax = 0 ; nzero = 0 ; k = 0

   !$omp parallel reduction(+:nmax,nzero)
   CALL worker(nmax,nzero)
   !$omp end parallel

   !Aggregates that have reached strainmax, or without strain rate
   IF(first) THEN
      call MPI_REDUCE((/ nmax,nzero,marknum /),tot,3,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,errMPI)
      if ( rankMPI .eq. 0 ) then
         write(*,*)
         write(*,'(a,i0,a,i0)') ' Aggregates that have reached strainmax: ',tot(1),' of ',tot(3)
         IF(tot(2) > 0) write(*,'(a,i0)') ' Aggregates with no strain rate during some cycles: ',tot(2)
         write(*,*)
      endif
   END IF

   !Computing time of each MPI process: they should be similar
   wt = MPI_Wtime() - wtime ; wt(2) = -wt(2)
   call MPI_ALLREDUCE(MPI_IN_PLACE,wt,2,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,errMPI)
   if ( rankMPI .eq. 0 ) then
      write(*,'(a,f10.2,a,f10.2,a)') ' Computing time of the MPI processes: from ',-wt(2),' to ',wt(1),' sec'
      write(*,*)
   endif

   CONTAINS

      !Each thread has its own variables: ag = FSE and fabric of the aggregate, p = its path
      SUBROUTINE worker(nmax,nzero)

      INTEGER, INTENT(INOUT) :: nmax,nzero

      TYPE(aggregate) :: ag
      TYPE(pathtype) :: p
      INTEGER :: m,i,j
      DOUBLE PRECISION :: Sav1(6,6)

      !$omp do schedule(dynamic,8)
      DO m = 1, marknum

!!! Step 1: state of the aggregate at the end of this file. Its path is computed backward from here
         CALL get_state(m,nf,p)
         mx1(m) = p%x(1) ; mx2(m) = p%x(2) ; mx3(m) = p%x(3)
         rocktype(m) = p%rt ; mYY(m) = p%yy

         IF(p%rt < 100 .OR. (first .AND. .NOT. last)) THEN

!!! Step 2: path during this file, i.e., list of the strain increments
            p%nostrain = 0
            CALL backward_path(p,.TRUE.)
            IF(first) max_strain(m) = p%strain
            IF(first .AND. p%rt >= 100) nmax = nmax + 1
            IF(p%nostrain > 0) nzero = nzero + 1

!!! Step 3: FSE and fabric at the start of this file
            IF(first) THEN
               CALL aggregate_reset(ag)
               IF(fossilfabric == 1) CALL set_fossil_fabric(ag,p%x,p%yy,p%rt)
            ELSE
               CALL aggregate_load(ag,m)
            END IF

!!! Step 4: deform the aggregate, from the first to the last increment
            DO i = p%n, 1, -1

               IF(p%s(1,i) > 0d0) CALL strain(ag,m,p%rti(i),p%a(:,:,i),p%ac(:,:,i),p%s(:,i))

               !The rocktype changes at the end of this increment: go back to the initial fabric (fabrictransformmod = 2), or
               !keep the present one, whose mean energy is not known for the new phase
               IF(p%change(i)) THEN
                  CALL strain_end(ag,m,p%rti(i))
                  IF(fabrictransformmod == 2 .AND. texmod == 0) CALL fab_reset(ag%fab)
                  ag%fab%em = -1
               END IF

            END DO

!!! Step 5: density, temperature, pressure and elastic tensor at the time of the output
            IF(output .AND. rocktype(m) < 100) THEN

               CALL strain_end(ag,m,rocktype(m))
               IF(last .AND. fossilfabric == 2) CALL set_fossil_fabric(ag,(/ mx1(m),mx2(m),mx3(m) /),mYY(m),rocktype(m))

               IF(fsemod == 0) THEN
                  Sav1 = 0d0
                  Tsave(m) = 300d0 ; Psave(m) = 1d5
                  IF(rocktype(m) < 10) THEN
                     IF(feactive) p%itp(1) = 0
                     IF(ptmod > 0) CALL rhopt(0,(/ mx1(m),mx2(m),mx3(m) /),mYY(m),p%db,p%itp,Tsave(m),Psave(m),rho(m))
                     CALL tensorscalc(ag,m,Tsave(m),Psave(m),Sav1)
                  END IF
                  !Only 21 elastic moduli
                  Xsave(:,m) = (/ Sav1(1,1),Sav1(2,2),Sav1(3,3),Sav1(2,3),Sav1(1,3),Sav1(1,2),Sav1(4,4), &
                                  Sav1(5,5),Sav1(6,6),Sav1(1,4),Sav1(2,5),Sav1(3,6),Sav1(3,4),Sav1(1,5), &
                                  Sav1(2,6),Sav1(2,4),Sav1(3,5),Sav1(1,6),Sav1(5,6),Sav1(4,6),Sav1(4,5) /)
               END IF

            END IF

!!! Step 6: save the FSE, and the fabric for the next file
            Fij(:,:,m) = ag%fse
            IF(.NOT. last) CALL aggregate_save(ag,m)

         END IF

!!! Print the progress every 10%
         IF(rankMPI == 0) THEN
            !$omp atomic capture
            ndone = ndone + 1
            j = ndone
            !$omp end atomic
            IF(MOD(INT(j,8)*10,INT(marknum,8)) < 10 .AND. nfiles == 1) THEN
               !$omp critical
               IF(INT(j,8)*10/marknum > k) THEN
                  k = INT(INT(j,8)*10/marknum)
                  write(*,'(a,i4,a,f10.2,a)') '    ',k*10,'% of the aggregates (',MPI_Wtime()-wtime,' sec)'
                  flush(6)
               END IF
               !$omp end critical
            END IF
         END IF

      END DO
      !$omp end do

      END SUBROUTINE worker

   END SUBROUTINE compute_file
