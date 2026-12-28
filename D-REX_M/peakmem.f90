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
!!! SUGGESTED MEMORY FOR THE JOB: margin times the peak, for each computer. !!!
!!! If the run can be divided in parts to save memory (see time_memory in  !!!
!!! timeinterp.f90), it is also enough to avoid this division, which makes !!!
!!! the run slower. It is printed also at the start, from an estimate      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE peakmem

   IMPLICIT NONE

   DOUBLE PRECISION :: shmem = 0d0
   ! shared memory of this computer in use (bytes)

   DOUBLE PRECISION, PARAMETER :: margin = 1.2d0
   ! suggested memory / peak memory

   DOUBLE PRECISION :: mfull = 0d0,mleast = 0d0
   ! estimated memory of the run if it is not divided in parts to save memory, and with the division that needs the minimum
   ! (bytes ; 0 = not known)

   DOUBLE PRECISION :: ffull = 0d0,fpeak = 0d0
   INTEGER :: nfull = 0,npeak = 0
   ! memory (bytes) and number of the velocity files in memory without this division, and in this run

   LOGICAL :: divided = .FALSE.
   ! .TRUE. if this run has been divided to save memory

   DOUBLE PRECISION, PRIVATE :: mpeak = 0d0,mlib = 0d0
   ! peak memory of this computer, memory of the libraries (bytes)

   DOUBLE PRECISION, PRIVATE :: top2 = 0d0,own3 = 0d0
   ! peak of this process at call 2, its own memory at call 3 (bytes)

   INTEGER, PRIVATE :: comm,np,nodes = 1
   ! communicator and number of the MPI processes of this computer ; number of computers

   CONTAINS

   SUBROUTINE start_memory

   include 'mpif.h'

   DOUBLE PRECISION :: top,now
   INTEGER :: rnode,errMPI

   CALL MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,comm,errMPI)
   CALL MPI_COMM_SIZE(comm,np,errMPI)
   CALL MPI_COMM_RANK(comm,rnode,errMPI)
   nodes = 0
   IF(rnode == 0) nodes = 1
   CALL MPI_ALLREDUCE(MPI_IN_PLACE,nodes,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,errMPI)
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

   DOUBLE PRECISION :: total,mmax,top,now,shr
   INTEGER :: rank,rnode,errMPI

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
   total = 0d0
   IF(rnode == 0) total = mpeak
   CALL MPI_ALLREDUCE(MPI_IN_PLACE,total,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,errMPI)

   IF(rank /= 0) RETURN
   IF(mmax <= 0d0) THEN
      write(*,'(a)') ' PEAK MEMORY OF THE RUN: not known on this system'
   ELSE IF(nodes == 1) THEN
      write(*,'(a,f10.3,a)') ' PEAK MEMORY OF THE RUN = ',mmax/1d9,' GB (sum of all the MPI processes)'
   ELSE
      write(*,'(a,f10.3,a,f10.3,a,i0,a)') ' PEAK MEMORY OF THE RUN = ',mmax/1d9,' GB for each computer (the largest value), ', &
                                          total/1d9,' GB in total on ',nodes,' computers'
   END IF
   write(*,*)
   IF(mmax <= 0d0) RETURN

   CALL print_suggested(MAX(mmax,mfull))

   END SUBROUTINE print_peak_memory

   !Suggested memory for the job, if each computer needs mem bytes
   SUBROUTINE print_suggested(mem)

   DOUBLE PRECISION, INTENT(IN) :: mem

   INTEGER :: n,nmin

   IF(mem <= 0d0) RETURN
   n = CEILING(margin*mem/1d9)
   nmin = CEILING(margin*mleast/1d9)

   write(*,'(a,i0,a)') ' SUGGESTED MEMORY FOR THE JOB: ',n,' GB for each computer'
   write(*,'(a,i0,a,i0,a)') '    Slurm: --mem=',n,'G     PBS: -l mem=',n*nodes,'gb (total of all the computers)'
   IF(divided) THEN
      write(*,'(a,i0,a,f8.3,a)') '    Now ',npeak,' files are in memory together (',fpeak/1d9, &
                                 ' GB), and the run is divided in parts to save memory.'
      write(*,'(a,i0,a,f8.3,a)') '    With the suggested memory they are ',nfull,' (',ffull/1d9,' GB), and the run is faster'
   END IF
   IF(mleast > 0d0 .AND. nmin < n) write(*,'(a,i0,a)') '    Minimum: ',nmin, &
                                        ' GB for each computer, but the run is divided in more parts, and it is slower'
   write(*,*)

   END SUBROUTINE print_suggested

   END MODULE peakmem
