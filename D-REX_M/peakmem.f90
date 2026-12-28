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
!!! module PEAKMEM - peak memory of the run, printed at the end of the log !!!
!!!                                                                        !!!
!!! The memory of a computer (node of a cluster) is the sum of:            !!!
!!! - own memory of each MPI process: its peak, given by Linux, less the   !!!
!!!   part that is shared with other processes                             !!!
!!! - shared memory used by D-REX_M (shmem), only once                     !!!
!!! - libraries, only once                                                 !!!
!!!                                                                        !!!
!!! ORDER OF THE CALLS                                                     !!!
!!! 1) start_memory (once): before shared memory is allocated              !!!
!!! 2) peak_memory(.FALSE.), only if D-REX_M uses shared memory, before it !!!
!!!    is freed: peak until now                                            !!!
!!! 3) peak_memory(.TRUE.), only if D-REX_M uses shared memory: present    !!!
!!!    memory, where the output needs the largest arrays                   !!!
!!! 4) print_peak_memory (once): at the end of the run. If the peak of a   !!!
!!!    process has increased after call 2, it was during the output        !!!
!!!                                                                        !!!
!!! SUGGESTED MEMORY FOR THE JOB: 1.2 times the peak, for each computer.   !!!
!!! If the run can be divided in parts to save memory (see time_memory in  !!!
!!! timeinterp.f90), it is also enough to avoid this division, which makes !!!
!!! the run slower. Example: files of 1.5 GB, used without division if they!!!
!!! need less than 1/4 of the memory, and peak of 1.6 GB: the job needs at !!!
!!! least 2 GB (run divided in parts), but 7 GB are suggested              !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE peakmem

   IMPLICIT NONE

   DOUBLE PRECISION :: shmem = 0d0
   ! shared memory of this computer in use (bytes)

   DOUBLE PRECISION, PARAMETER :: margin = 1.2d0
   ! suggested memory / peak memory

   DOUBLE PRECISION :: mfull = 0d0,mextra = 0d0,mfields = 0d0
   ! available memory with which the run is not divided in parts to save memory (0: it is never divided) ; memory that this run
   ! would have needed in addition without the division ; memory of the files (and fabrics) without the division (bytes)

   LOGICAL :: divided = .FALSE.,withfab = .FALSE.
   ! .TRUE. if this run has been divided to save memory ; .TRUE. if mfields includes the fabrics saved between two outputs

   DOUBLE PRECISION, PRIVATE :: mpeak = 0d0,mlib = 0d0
   ! peak memory of this computer, memory of the libraries (bytes)

   DOUBLE PRECISION, PRIVATE :: top2 = 0d0,own3 = 0d0
   ! peak of this process at call 2, its own memory at call 3 (bytes)

   INTEGER, PRIVATE :: comm,np
   ! communicator and number of the MPI processes of this computer

   CONTAINS

   SUBROUTINE start_memory

   include 'mpif.h'

   DOUBLE PRECISION :: top,now
   INTEGER :: errMPI

   CALL MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,comm,errMPI)
   CALL MPI_COMM_SIZE(comm,np,errMPI)
   CALL process_memory(top,now,mlib)

   END SUBROUTINE start_memory

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine PROCESS_MEMORY, memory (bytes) of this MPI process, from    !!!
!!! the files of Linux in /proc: peak since the start (top), present value !!!
!!! (now), and part of it that is shared with other processes (shr:        !!!
!!! libraries and shared memory). They are 0 in macOS                      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE process_memory(top,now,shr)

   USE ISO_C_BINDING

   DOUBLE PRECISION, INTENT(OUT) :: top,now,shr

   INTERFACE
      INTEGER(C_INT) FUNCTION getpagesize() BIND(C,name='getpagesize')
      IMPORT :: C_INT
      END FUNCTION getpagesize
   END INTERFACE

   CHARACTER (len=200) :: line
   DOUBLE PRECISION :: x(3)
   INTEGER :: iu,ios

   top = 0d0 ; now = 0d0 ; shr = 0d0

   !Peak, in kB
   OPEN(NEWUNIT=iu,FILE='/proc/self/status',STATUS='old',ACTION='read',IOSTAT=ios)
   IF(ios /= 0) RETURN
   DO
      READ(iu,'(a)',IOSTAT=ios) line
      IF(ios /= 0) EXIT
      IF(line(1:6) == 'VmHWM:') THEN
         READ(line(7:),*,IOSTAT=ios) x(1)
         IF(ios == 0) top = x(1)*1024d0
         EXIT
      END IF
   END DO
   CLOSE(iu)

   !Total size, memory really used, and shared part of it, in pages
   OPEN(NEWUNIT=iu,FILE='/proc/self/statm',STATUS='old',ACTION='read',IOSTAT=ios)
   IF(ios /= 0) RETURN
   READ(iu,*,IOSTAT=ios) x
   IF(ios == 0) THEN
      now = x(2)*getpagesize()
      shr = x(3)*getpagesize()
   END IF
   CLOSE(iu)

   END SUBROUTINE process_memory

   SUBROUTINE peak_memory(present)

   LOGICAL, INTENT(IN) :: present

   DOUBLE PRECISION :: top,now,shr

   CALL process_memory(top,now,shr)
   IF(present) THEN
      own3 = now - shr
      CALL add_processes(own3)
   ELSE
      top2 = top
      CALL add_processes(top - shr)
   END IF

   END SUBROUTINE peak_memory

   !Memory of this computer, when its MPI processes have this own memory: update the peak
   SUBROUTINE add_processes(own)

   DOUBLE PRECISION, INTENT(IN) :: own

   include 'mpif.h'

   DOUBLE PRECISION :: total,lib
   INTEGER :: errMPI

   CALL MPI_ALLREDUCE(own,total,1,MPI_DOUBLE_PRECISION,MPI_SUM,comm,errMPI)
   CALL MPI_ALLREDUCE(mlib,lib,1,MPI_DOUBLE_PRECISION,MPI_MAX,comm,errMPI)
   IF(total > 0d0) mpeak = MAX(mpeak,total+shmem+lib)

   END SUBROUTINE add_processes

   SUBROUTINE print_peak_memory

   include 'mpif.h'

   DOUBLE PRECISION :: x(2),y(5),mmax,top,now,shr
   INTEGER :: rank,rnode,n,nmin,errMPI
   CHARACTER (len=60) :: str,parts

   CALL process_memory(top,now,shr)
   IF(shmem == 0d0) mlib = shr
   IF(top > top2) own3 = MAX(own3,top - shr)
   CALL add_processes(own3)

   !With only one process on this computer the peak given by the system is exact
   IF(np == 1) mpeak = top

   !Largest value, and sum over the computers (only the first process of each of them)
   CALL MPI_COMM_RANK(MPI_COMM_WORLD,rank,errMPI)
   CALL MPI_COMM_RANK(comm,rnode,errMPI)
   CALL MPI_ALLREDUCE(mpeak,mmax,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,errMPI)
   x = 0d0
   IF(rnode == 0) x = (/ mpeak,1d0 /)
   CALL MPI_ALLREDUCE(MPI_IN_PLACE,x,2,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,errMPI)

   !Suggested memory: enough for the computer that needs the largest one
   y = (/ margin*mpeak,margin*(mpeak+mextra),1.05d0*mfull,mfields,0d0 /)
   IF(divided) y(5) = 1d0
   CALL MPI_ALLREDUCE(MPI_IN_PLACE,y,5,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,errMPI)
   nmin = CEILING(y(1)/1d9)
   n = CEILING(MAXVAL(y(1:3))/1d9)

   IF(rank /= 0) RETURN
   IF(mmax <= 0d0) THEN
      write(*,'(a)') ' PEAK MEMORY OF THE RUN: not known on this system'
   ELSE IF(NINT(x(2)) == 1) THEN
      write(*,'(a,f10.3,a)') ' PEAK MEMORY OF THE RUN = ',mmax/1d9,' GB (sum of all the MPI processes)'
   ELSE
      write(*,'(a,f10.3,a,f10.3,a,i0,a)') ' PEAK MEMORY OF THE RUN = ',mmax/1d9,' GB for each computer (the largest value), ', &
                                          x(1)/1d9,' GB in total on ',NINT(x(2)),' computers'
   END IF
   write(*,*)
   IF(mmax <= 0d0) RETURN

   write(*,'(a,i0,a)') ' SUGGESTED MEMORY FOR THE JOB: ',n,' GB for each computer'
   write(*,'(a,i0,a,i0,a)') '    Slurm: --mem=',n,'G     PBS: -l mem=',n*NINT(x(2)),'gb (total of all the computers)'
   str = 'velocity files' ; parts = 'in parts'
   IF(withfab) THEN
      str = 'velocity files and the fabrics saved between two outputs' ; parts = 'in more parts'
   END IF
   IF(y(5) > 0d0) THEN
      write(*,'(3a)') '    This run has been divided ',TRIM(parts), &
                      ', and it is slower, because more than 1/4 of the available memory'
      write(*,'(3a,f8.3,a)') '    is needed by the ',TRIM(str),' (',y(4)/1d9,' GB). The suggested memory avoids it'
      write(*,'(a,i0,3a)') '    Minimum: ',nmin,' GB for each computer, with the run divided ',TRIM(parts),' as now'
   ELSE IF(n > nmin) THEN
      write(*,'(3a)') '    With less memory the run is divided ',TRIM(parts), &
                      ', and it is slower, because more than 1/4 of the memory'
      write(*,'(3a,f8.3,a)') '    is needed by the ',TRIM(str),' (',y(4)/1d9,' GB)'
      write(*,'(a,i0,2a)') '    Minimum: ',nmin,' GB for each computer, with the run divided ',TRIM(parts)
   END IF
   write(*,*)

   END SUBROUTINE print_peak_memory

   END MODULE peakmem
