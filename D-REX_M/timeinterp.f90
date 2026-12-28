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
!!! module TIMEINTERP: fields of the vtp files (velocity, fraction of      !!!
!!! dislocation creep Fd, temperature, pressure) in memory, and their      !!!
!!! interpolation in time                                                  !!!
!!!                                                                        !!!
!!! INTERVAL OF A FILE: from the time of the previous file to its own time.!!!
!!! For the first file it is the first value of the attribute Time. During !!!
!!! the interval of file n the fields are                                  !!!
!!!                                                                        !!!
!!! fieldtype = 1, instantaneous fields at the time of the files: cubic    !!!
!!!    polynomial through files n-2, n-1, n, n+1                           !!!
!!!                                                                        !!!
!!! fieldtype = 2, fields averaged over the interval of each file:         !!!
!!!    parabola from files n-1, n, n+1. Its mean over the interval is the  !!!
!!!    field of file n, and it is continuous from one interval to the next !!!
!!!                                                                        !!!
!!! At the ends of the run the files that do not exist are left out, and   !!!
!!! the degree of the polynomial is lower. With fieldtype = 1 the field of !!!
!!! the first file is constant during its interval                         !!!
!!!                                                                        !!!
!!! CYCLES: the interval is divided in cycles with the same timestep, and  !!!
!!! the fields are constant during a cycle. They are the mean of the       !!!
!!! polynomial over the cycle. Example with averaged fields: the velocity  !!!
!!! of a node is 2, 4 and 6 cm/yr in files n-1, n and n+1. The parabola    !!!
!!! goes from 3 cm/yr (start of the interval of file n) to 5 cm/yr (end),  !!!
!!! and 4 cycles use 3.25, 3.75, 4.25 and 4.75 cm/yr. With only one cycle  !!!
!!! the velocity would be 4 cm/yr, as without interpolation                !!!
!!!                                                                        !!!
!!! The mean over a cycle is a weighted sum of the files, with the same    !!!
!!! weights for all the nodes. It is not computed for the whole grid: only !!!
!!! the nodes of the cells crossed by the aggregates are needed            !!!
!!! (cell_fields). Steady-state flow (Tinit = Tend): one file, all the     !!!
!!! cycles have the same fields                                            !!!
!!!                                                                        !!!
!!! PARTS OF THE RUN: each aggregate is computed along its whole path,     !!!
!!! from the first to the last file, with all the files in memory. If they !!!
!!! need too much memory, or if there is more than one output, the run is  !!!
!!! divided in parts, of one or more files. Only the files of a part are   !!!
!!! then in memory (and the 2 or 3 needed to interpolate in time), but the !!!
!!! fabrics of all the aggregates must be saved between a part and the next!!!
!!! one (see time_memory)                                                  !!!
!!!                                                                        !!!
!!! SHARED MEMORY: the MPI processes of the same computer (node of a       !!!
!!! cluster) use the same copy of the files, and each of them loads its    !!!
!!! part of the nodes                                                      !!!
!!!                                                                        !!!
!!! ORDER OF THE CALLS                                                     !!!
!!! 1) time_files (once): time and interval of each file                   !!!
!!! 2) time_memory (once): number of parts, memory for the files           !!!
!!! 3) load_part (for each part of the backward and of the forward run):   !!!
!!!    files and list of the cycles of this part                           !!!
!!! 4) cell_fields, cell_tp (for each aggregate and cycle): fields at the  !!!
!!!    nodes of a cell                                                     !!!
!!! 5) time_table (once): print the list of the files                      !!!
!!! 6) free_memory (once): before the last output                          !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE timeinterp

   USE comvar
   USE fegrid
   USE peakmem
   USE omp_lib

   IMPLICIT NONE

   INTEGER, PARAMETER :: mincyc = 4
   ! minimum number of cycles for each file, needed to follow the change of the fields during its interval

   DOUBLE PRECISION, PARAMETER :: maxchange = 20d0
   ! warning if the velocity changes more than this between two files (%)

   DOUBLE PRECISION, PARAMETER :: maxmem = 1.5d0, minmem = 5d8
   ! only if the available memory is not known (macOS): the parts of the run are as long as possible, but for each computer they
   ! need less than the largest of minmem (bytes) and maxmem times the memory of the division that needs the minimum

!!! Files (1 = Tinit, 2 = Tinit + Tstep, etc.)

   INTEGER :: nfiles

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: ftime,finterval,fdt,fchange
   ! time, length of the interval, longest timestep with which no aggregate moves more than half a cell (0 = not known yet),
   ! change of the velocity from the previous file (%, < 0 = not known yet)

   INTEGER, DIMENSION(:), ALLOCATABLE :: fcycles
   ! number of cycles

   LOGICAL, DIMENSION(:), ALLOCATABLE :: fout
   ! .TRUE. if the aggregates are saved at the time of this file

!!! Parts of the run

   INTEGER :: npart
   INTEGER, DIMENSION(:,:), ALLOCATABLE :: pfile
   ! number of parts, first and last file of each of them: pfile(2,npart)

!!! Cycles of the present part, from its start (1) to its end (ncyc). cyc(0) = time of the output, at the end of the part

   TYPE cycletype
      DOUBLE PRECISION :: dt = 0d0    ! duration
      INTEGER :: id = 0               ! number of the fields: cycles with the same id have the same fields
      LOGICAL :: last = .FALSE.       ! last cycle of a file
      INTEGER :: n = 0                ! number of files in the weighted sum
      DOUBLE PRECISION :: w(4) = 0d0  ! their weights
      INTEGER :: kv(4) = 1,kt(4) = 1  ! their position in the memory of velocity and Fd, and of temperature and pressure
   END TYPE cycletype

   INTEGER :: ncyc
   TYPE(cycletype), DIMENSION(:), ALLOCATABLE :: cyc

!!! Fields in memory (single precision). The nodes are in the order of the files: columns of nr nodes along X2 (or along the
!!! radius), one after the other

   TYPE fieldmem
      INTEGER :: nmem = 0                                               ! number of files that can be in memory
      INTEGER, DIMENSION(:), ALLOCATABLE :: file                        ! which files they are (0 = none)
      REAL(4), DIMENSION(:,:,:,:), POINTER, CONTIGUOUS :: f => NULL()   ! (component,node of the column,column,file)
      INTEGER :: win                                                    ! MPI window of the shared memory
   END TYPE fieldmem

   TYPE(fieldmem) :: vel   ! V1, V2, V3, Fd. V1 and V3 are in rad/s in polar and spherical coordinates
   TYPE(fieldmem) :: tpr   ! temperature (K), pressure (Pa)

   INTEGER :: nr,nh,jn1,jn2
   ! nodes of a column, number of columns, first and last column loaded by this MPI process

   LOGICAL :: shared = .FALSE.
   INTEGER :: commnode,nnode = 1,rnode = 0
   ! .TRUE. if the memory of the files is shared by the MPI processes of a computer ; their communicator, number and rank

   CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine TIME_FILES, time and interval of each file                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE time_files(input_dir)

   USE hdf5

   CHARACTER (len=*), INTENT(IN) :: input_dir

   include 'mpif.h'

   INTEGER :: i,error,errMPI
   INTEGER, DIMENSION(1:1) :: dims1D
   INTEGER(HID_T) :: file_id
   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: t

   IF(MOD(Tend-Tinit,MAX(1,Tstep)) /= 0) CALL stop_run('Tend - Tinit must be a multiple of Tstep')

   nfiles = (Tend-Tinit)/MAX(1,Tstep) + 1
   ALLOCATE(ftime(nfiles),finterval(nfiles),fdt(nfiles),fchange(nfiles),fcycles(nfiles),fout(nfiles),t(2,nfiles))
   fdt = 0d0 ; fchange = -1d0 ; fcycles = 0

!!! Step 1: attribute Time of all the files (two values: interval, time), read by one MPI process
   IF(rank() == 0) THEN
      CALL H5open_f(error)
      DO i = 1, nfiles
         CALL H5Fopen_f(filename(i,input_dir),H5F_ACC_RDONLY_F,file_id,error)
         dims1D = 2
         CALL loadsave_double(1,1,file_id,dims1D,H5T_NATIVE_DOUBLE,t(1,i),'Time',0)
         CALL H5Fclose_f(file_id,error)
      END DO
      CALL H5close_f(error)
   END IF
   CALL MPI_BCAST(t,2*nfiles,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,errMPI)

!!! Step 2: interval = difference between the times of two files. For the first file, the first value of Time
   ftime = t(2,:)
   finterval(1) = t(1,1)
   finterval(2:nfiles) = ftime(2:nfiles) - ftime(1:nfiles-1)

   !Steady-state flow: one interval of length timemax
   IF(Tinit == Tend) THEN
      finterval(1) = timemax
      ftime(1) = ftime(1) + timemax
   END IF

   IF(.NOT. ALL(finterval > 0d0)) CALL stop_run('Time interval of a vtp file not positive: check the attribute Time')

!!! Step 3: files after which the aggregates are saved: one every OutputStep files, and the last one
   DO i = 1, nfiles
      fout(i) = i == nfiles
      IF(OutputStep > 0) fout(i) = fout(i) .OR. MOD(i,OutputStep) == 0
   END DO

!!! Step 4: columns of nodes
   IF(feactive) THEN
      nr = fenr ; nh = fenh
   ELSE
      nr = nx2 ; nh = nx1*nx3*yinyang
   END IF

   END SUBROUTINE time_files

   !!! Name of the ith file
   FUNCTION filename(i,input_dir) RESULT(name)
   INTEGER, INTENT(IN) :: i
   CHARACTER (len=*), INTENT(IN) :: input_dir
   CHARACTER (len=len_trim(input_dir)+11) :: name
   write(name,'(a,a,i5.5,a)') trim(input_dir),'vtp',Tinit+(i-1)*Tstep,'.h5'
   END FUNCTION filename

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine TIME_MEMORY, parts of the run and memory of the files       !!!
!!! mfab,mstate = memory (bytes) needed by the aggregates of this MPI      !!!
!!!    process to save their fabrics between two parts, and their state at !!!
!!!    the end of each part                                                !!!
!!!                                                                        !!!
!!! ESTIMATED MEMORY of a computer = rest + files (+ aggregates saved, if  !!!
!!! the run is divided in parts)                                           !!!
!!!    rest = memory already used by all its MPI processes (their          !!!
!!!    aggregates have been allocated before), plus that needed later:     !!!
!!!    work arrays of processes and threads, reading of the files, output  !!!
!!! The run is not divided if margin (see peakmem.f90) times this estimate !!!
!!! is less than the available memory. The files can then use at most      !!!
!!!    available memory/margin - rest                                      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE time_memory(mfab,mstate)

   DOUBLE PRECISION, INTENT(IN) :: mfab,mstate

   include 'mpif.h'

   DOUBLE PRECISION, PARAMETER :: mproc = 1d7, mthread = 2d6, mcryst = 400d0, mout = 350d0
   ! memory needed later (bytes), measured in different models: for each MPI process, for each thread, for each crystal of the
   ! aggregate computed by a thread, for each aggregate during the output

   INTEGER :: i,j,k,n,nf,errMPI,nv,nt2
   DOUBLE PRECISION :: ma(4),free,mlim,avail,limit,rest,top,now,shr
   LOGICAL :: known

   CALL start_memory

!!! Step 1: MPI processes of this computer, and memory of their aggregates
   CALL MPI_COMM_SPLIT_TYPE(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,commnode,errMPI)
   CALL MPI_COMM_SIZE(commnode,nnode,errMPI)
   CALL MPI_COMM_RANK(commnode,rnode,errMPI)
   free = shm_free()
   CALL MPI_ALLREDUCE(MPI_IN_PLACE,free,1,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,errMPI)

   !Own memory of this process: present, and needed later. The libraries (shr) and the reading of the files are added once
   CALL process_memory(top,now,shr)
   n = omp_get_max_threads()
   ma(4) = mproc + n*(mthread + mcryst*size) + mout*marknum
   CALL MPI_ALLREDUCE((/ mfab,mstate,now-shr,ma(4) /),ma,4,MPI_DOUBLE_PRECISION,MPI_SUM,commnode,errMPI)
   CALL MPI_ALLREDUCE(MPI_IN_PLACE,shr,1,MPI_DOUBLE_PRECISION,MPI_MAX,commnode,errMPI)
   rest = ma(3) + ma(4) + shr + 8d0*nr*nh

   !Memory for the whole run: that still free and that already used, but not more than the limit of the job
   avail = ram_free(limit)
   known = avail > 0d0 .AND. ma(3) > 0d0
   avail = MIN(avail+ma(3)+shr,limit)

!!! Step 2: maximum number of files of a part (nf): the largest one for which there is enough memory, otherwise that needing the
!!! minimum. If nf = nfiles and there is only one output, the run is not divided. All the MPI processes must use the same value
   k = 1
   DO i = 2, nfiles ; IF(needed(i) < needed(k)) k = i ; END DO
   mlim = MAX(maxmem*needed(k),minmem)
   IF(known) mlim = avail/margin - rest
   DO nf = nfiles, k+1, -1
      IF(needed(nf) <= mlim) EXIT
   END DO
   CALL MPI_ALLREDUCE(MPI_IN_PLACE,nf,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,errMPI)

   !For the suggested memory (see peakmem.f90). Without division to save memory, the longest part has all the n files between
   !two outputs
   n = 0 ; i = 0
   DO j = 1, nfiles
      IF(fout(j)) THEN ; n = MAX(n,j-i) ; i = j ; END IF
   END DO
   IF(known) THEN
      mfull = rest + needed(n)
      mleast = MIN(mfull,rest+needed(k))
   END IF
   divided = nparts(nf) > nparts(nfiles)
   CALL files_in_memory(n,nfull,nt2)
   ffull = ncopy(n)*mfiles(n)

!!! Step 3: first and last file of each part. A part ends at each output, and has at most nf files
   npart = nparts(nf)
   ALLOCATE(pfile(2,npart))
   i = 0 ; k = 0
   DO j = 1, nfiles
      IF(.NOT. fout(j)) CYCLE
      !n files after the previous output (file i), divided in (n+nf-1)/nf parts with about the same number of files
      n = j - i
      DO WHILE(n > 0)
         k = k + 1
         pfile(1,k) = i + 1
         i = i + CEILING(DBLE(n)/((n+nf-1)/nf))
         pfile(2,k) = i
         n = j - i
      END DO
   END DO
   nf = MAXVAL(pfile(2,:)-pfile(1,:)) + 1
   CALL files_in_memory(nf,nv,nt2)

!!! Step 4: allocate the memory. If it is shared, each process loads its part of the columns of nodes, otherwise all of them
   shared = nnode > 1 .AND. ncopy(nf) == 1
   jn1 = 1 ; jn2 = nh
   IF(shared) THEN
      jn1 = INT(INT(nh,8)*rnode/nnode) + 1
      jn2 = INT(INT(nh,8)*(rnode+1)/nnode)
   END IF
   CALL mem_alloc(vel,4,nv)
   IF(nt2 > 0) CALL mem_alloc(tpr,2,nt2)

!!! Step 5: print the estimate, with a warning if the memory is not enough: in this case Linux stops the program without any
!!! message of D-REX_M
   npeak = nv ; fpeak = ncopy(nf)*mfiles(nf)
   IF(rank() == 0) THEN
      write(*,'(a,i0,a)') ' ESTIMATED MEMORY FOR EACH NODE (MPI processes in the node: ',nnode,')'
      write(*,'(a,f10.3,a,i0,a,i0,a)',advance='no') '    velocity files              : ',fpeak/1d9,' GB (',nv,' of ',nfiles, &
                                                   ' files in memory'
      IF(nnode > 1 .AND. .NOT. shared) write(*,'(a)',advance='no') ', one copy for each MPI process'
      write(*,'(a)') ')'
      IF(npart > 1) write(*,'(a,f10.3,a,i0,a)') '    aggregates saved            : ',(ma(1)+npart*ma(2))/1d9, &
                                                ' GB at most (the run is divided in ',npart,' parts)'
      IF(known) THEN
         write(*,'(a,f10.3,a)') '    aggregates, processes, etc. : ',rest/1d9,' GB'
         write(*,'(a,f10.3,a)') '    TOTAL                       : ',(rest+needed(nf))/1d9,' GB (estimated peak memory)'
         IF(nnode > 1) write(*,'(a,f10.3,a)') '    TOTAL / MPI processes       : ',(rest+needed(nf))/nnode/1d9, &
                                              ' GB for each MPI process'
         write(*,'(a,f10.3,a)') '    available memory            : ',avail/1d9,' GB'
         IF(nfiles > 1) write(*,'(a,f10.3,a,f3.1,a)') '    maximum for the files       : ', &
                MAX(0d0,avail/margin-rest-needed(nf)+fpeak)/1d9,' GB (available memory/',margin,' - memory for all the rest)'
      END IF
      write(*,*)
      CALL print_suggested(mfull)
      IF(known .AND. rest+needed(nf) > avail) THEN
         write(*,'(a)') ' WARNING: the available memory may not be enough. In this case the system stops the run (signal 9, killed,'
         write(*,'(a)') '          out of memory): ask for more memory'
         write(*,*)
      END IF
      flush(6)
   END IF

   CONTAINS

      !Files in memory when a part has at most n files. Velocity and Fd: also those needed to interpolate in time during the
      !intervals of the first and last file. Temperature and pressure: the same files if they define the rocktype during each
      !cycle, otherwise only those needed at the time of an output (1 or 2 files)
      SUBROUTINE files_in_memory(n,nv,nt2)
      INTEGER, INTENT(IN) :: n
      INTEGER, INTENT(OUT) :: nv,nt2
      nv = MIN(nfiles,n+4-fieldtype)
      nt2 = 0
      IF(ptmod > 0) nt2 = MIN(nfiles,fieldtype)
      IF(tpcycles()) nt2 = nv
      END SUBROUTINE files_in_memory

      !Their memory, for one copy
      DOUBLE PRECISION FUNCTION mfiles(n)
      INTEGER, INTENT(IN) :: n
      INTEGER :: nv,nt2
      CALL files_in_memory(n,nv,nt2)
      mfiles = 4d0*nr*nh*(4*nv + 2*nt2)
      END FUNCTION mfiles

      !Number of copies: only one if there is enough shared memory, otherwise one for each MPI process
      INTEGER FUNCTION ncopy(n)
      INTEGER, INTENT(IN) :: n
      ncopy = nnode
      IF(free > 1.05d0*mfiles(n)) ncopy = 1
      END FUNCTION ncopy

      !Number of parts
      INTEGER FUNCTION nparts(n)
      INTEGER, INTENT(IN) :: n
      INTEGER :: i,i0
      nparts = 0 ; i0 = 0
      DO i = 1, nfiles
         IF(fout(i)) THEN ; nparts = nparts + (i-i0+n-1)/n ; i0 = i ; END IF
      END DO
      END FUNCTION nparts

      !Memory for this computer: files, and aggregates if the run is divided in parts
      DOUBLE PRECISION FUNCTION needed(n)
      INTEGER, INTENT(IN) :: n
      needed = ncopy(n)*mfiles(n)
      IF(nparts(n) > 1) needed = needed + ma(1) + nparts(n)*ma(2)
      END FUNCTION needed

   END SUBROUTINE time_memory

   !!! .TRUE. if temperature and pressure are needed during each cycle, to find the rocktype
   LOGICAL FUNCTION tpcycles()
   tpcycles = ptmod == 2 .AND. fabrictransformmod > 0 .AND. fsemod == 0
   END FUNCTION tpcycles

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! function SHM_FREE, space (bytes) for shared memory on this computer    !!!
!!! In Linux the shared memory of MPI is made of files in /dev/shm. If     !!!
!!! they do not fit (for example in a container) the run would crash       !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   DOUBLE PRECISION FUNCTION shm_free()

   USE ISO_C_BINDING

   INTERFACE
      INTEGER(C_INT) FUNCTION statvfs(path,buf) BIND(C,name='statvfs')
      IMPORT :: C_INT,C_CHAR,C_INT64_T
      CHARACTER (kind=C_CHAR), INTENT(IN) :: path(*)
      INTEGER(C_INT64_T), INTENT(OUT) :: buf(*)
      END FUNCTION statvfs
   END INTERFACE

   INTEGER(C_INT64_T) :: buf(64)

   !buf(2) = size of a block, buf(5) = number of free blocks. If /dev/shm does not exist the result is /= 0
   shm_free = 0d0
   IF(statvfs('/dev/shm'//C_NULL_CHAR,buf) == 0) shm_free = DBLE(buf(2))*DBLE(buf(5))

   END FUNCTION shm_free

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! function RAM_FREE, memory (bytes) still available on this computer, 0  !!!
!!! if it is not known (e.g., macOS)                                       !!!
!!! limit = maximum memory of the job, if a queue system (PBS, Slurm) or a !!!
!!!    container sets it with the control groups of Linux, otherwise HUGE  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   DOUBLE PRECISION FUNCTION ram_free(limit)

   DOUBLE PRECISION, INTENT(OUT) :: limit

   CHARACTER (len=1000) :: line,path
   CHARACTER (len=30) :: root,fname
   DOUBLE PRECISION :: x
   INTEGER :: iu,ju,ios,i

   ram_free = 0d0 ; limit = HUGE(limit)

   !Step 1: available memory, in kB
   OPEN(NEWUNIT=iu,FILE='/proc/meminfo',STATUS='old',ACTION='read',IOSTAT=ios)
   IF(ios /= 0) RETURN
   DO
      READ(iu,'(a)',IOSTAT=ios) line
      IF(ios /= 0) EXIT
      IF(line(1:13) == 'MemAvailable:') THEN
         READ(line(14:),*,IOSTAT=ios) x
         IF(ios == 0) ram_free = x*1024d0
         EXIT
      END IF
   END DO
   CLOSE(iu)

   !Step 2: limits of the control group of this process and of those that contain it. Lines of /proc/self/cgroup:
   !0::path (version 2) or number:memory:path (version 1)
   OPEN(NEWUNIT=iu,FILE='/proc/self/cgroup',STATUS='old',ACTION='read',IOSTAT=ios)
   IF(ios /= 0) RETURN
   DO
      READ(iu,'(a)',IOSTAT=ios) line
      IF(ios /= 0) EXIT
      IF(line(1:3) == '0::') THEN
         root = '/sys/fs/cgroup' ; fname = '/memory.max' ; path = line(4:)
      ELSE IF(INDEX(line,':memory:') > 0) THEN
         root = '/sys/fs/cgroup/memory' ; fname = '/memory.limit_in_bytes' ; path = line(INDEX(line,':memory:')+8:)
      ELSE
         CYCLE
      END IF
      DO
         i = INDEX(path,'/',BACK=.TRUE.)
         IF(i == LEN_TRIM(path) .AND. i > 0) path(i:) = ' '
         OPEN(NEWUNIT=ju,FILE=TRIM(root)//TRIM(path)//TRIM(fname),STATUS='old',ACTION='read',IOSTAT=ios)
         IF(ios == 0) THEN
            !The word max (no limit) is not a number: ios /= 0
            READ(ju,*,IOSTAT=ios) x
            IF(ios == 0) limit = MIN(limit,x)
            CLOSE(ju)
         END IF
         IF(LEN_TRIM(path) == 0) EXIT
         path(INDEX(path,'/',BACK=.TRUE.):) = ' '
      END DO
   END DO
   CLOSE(iu)

   END FUNCTION ram_free

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Allocate the memory for nmem files with nc values at each node, and    !!!
!!! free it                                                                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE mem_alloc(mem,nc,nmem)

   USE ISO_C_BINDING

   TYPE(fieldmem), INTENT(INOUT) :: mem
   INTEGER, INTENT(IN) :: nc,nmem

   include 'mpif.h'

   INTEGER(KIND=MPI_ADDRESS_KIND) :: nbytes,addr
   INTEGER :: k,errMPI
   TYPE(C_PTR) :: p

   mem%nmem = nmem
   ALLOCATE(mem%file(nmem))
   mem%file = 0

   IF(.NOT. shared) THEN
      ALLOCATE(mem%f(nc,nr,nh,nmem))
      RETURN
   END IF

   !The first process of this computer allocates all the memory, the others ask for its address
   nbytes = 0
   IF(rnode == 0) nbytes = 4_8*nc*nr*nh*nmem
   shmem = shmem + 4d0*nc*nr*nh*nmem
   CALL MPI_WIN_ALLOCATE_SHARED(nbytes,4,MPI_INFO_NULL,commnode,addr,mem%win,errMPI)
   CALL MPI_WIN_SHARED_QUERY(mem%win,0,nbytes,k,addr,errMPI)
   CALL MPI_WIN_LOCK_ALL(MPI_MODE_NOCHECK,mem%win,errMPI)
   p = TRANSFER(addr,p)
   CALL C_F_POINTER(p,mem%f,(/ nc,nr,nh,nmem /))

   END SUBROUTINE mem_alloc

   SUBROUTINE free_memory

   CALL mem_free(vel)
   CALL mem_free(tpr)
   shmem = 0d0

   CONTAINS

      SUBROUTINE mem_free(mem)
      TYPE(fieldmem), INTENT(INOUT) :: mem
      INTEGER :: errMPI
      IF(.NOT. ASSOCIATED(mem%f)) RETURN
      IF(shared) THEN
         CALL MPI_WIN_UNLOCK_ALL(mem%win,errMPI)
         CALL MPI_WIN_FREE(mem%win,errMPI)
         NULLIFY(mem%f)
      ELSE
         DEALLOCATE(mem%f)
      END IF
      END SUBROUTINE mem_free

   END SUBROUTINE free_memory

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine LOAD_PART, load the files needed by part ip of the run that !!!
!!! are not in memory yet, and make the list of its cycles                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE load_part(ip,input_dir)

   INTEGER, INTENT(IN) :: ip
   CHARACTER (len=*), INTENT(IN) :: input_dir

   INTEGER :: n1,n2,i,i1,i2,k,ic
   DOUBLE PRECISION :: w(4),wout(4),dtf

   n1 = pfile(1,ip) ; n2 = pfile(2,ip)

!!! Step 1: velocity and Fd, from file n-2 (fieldtype = 1) or n-1 (fieldtype = 2) to file n+1 for the interval of each file n
   CALL load_files(1,vel,MAX(1,n1-3+fieldtype),MIN(nfiles,n2+1),input_dir)

!!! Step 2: temperature and pressure: same files, or only those with weight > 0 at the time of the output (the end of the
!!! interval of file n2)
   CALL time_weights(n2,1d0,1d0,wout)
   IF(tpcycles()) THEN
      CALL load_files(2,tpr,MAX(1,n1-3+fieldtype),MIN(nfiles,n2+1),input_dir)
   ELSE IF(ptmod > 0) THEN
      i1 = nfiles ; i2 = 1
      DO i = MAX(1,n2-2), MIN(nfiles,n2+1)
         IF(wout(i-n2+3) /= 0d0) THEN ; i1 = MIN(i1,i) ; i2 = MAX(i2,i) ; END IF
      END DO
      CALL load_files(2,tpr,i1,i2,input_dir)
   END IF

!!! Step 3: change of the velocity between two files in memory
   DO i = 1, nfiles
      IF(fchange(i) < 0d0) CALL velocity_change(i)
   END DO

!!! Step 4: number of cycles of each file. During its interval the velocity comes from 3 or 4 files: take the shortest of
!!! their timesteps, and find how many cycles are needed to cover the interval
   DO i = n1, n2
      dtf = MINVAL(fdt(MAX(1,i-3+fieldtype):MIN(nfiles,i+1)))
      fcycles(i) = MAX(1,CEILING(finterval(i)/dtf*(1d0-1d-12)))
      IF(Tinit < Tend) fcycles(i) = MAX(mincyc,fcycles(i))
   END DO

!!! Step 5: list of the cycles. Cycle k covers the part of the interval from (k-1)/fcycles to k/fcycles, where 0 is the start
!!! of the interval and 1 its end
   ncyc = SUM(fcycles(n1:n2))
   IF(ALLOCATED(cyc)) DEALLOCATE(cyc)
   ALLOCATE(cyc(0:ncyc))
   ic = 0
   DO i = n1, n2 ; DO k = 1, fcycles(i)
      ic = ic + 1
      cyc(ic)%dt = finterval(i)/fcycles(i)
      cyc(ic)%last = k == fcycles(i)
      cyc(ic)%id = ic ; IF(Tinit == Tend) cyc(ic)%id = 1
      CALL time_weights(i,DBLE(k-1)/fcycles(i),DBLE(k)/fcycles(i),w)
      CALL set_weights(cyc(ic),i,w)
   END DO ; END DO
   CALL set_weights(cyc(0),n2,wout)

   END SUBROUTINE load_part

   !!! Weights w of files n-2, n-1, n, n+1 in the list of the cycles: only the files with weight /= 0, and their position in
   !!! memory
   SUBROUTINE set_weights(c,n,w)

   TYPE(cycletype), INTENT(INOUT) :: c
   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: w(4)
   INTEGER :: i

   c%n = 0
   DO i = 1, 4
      IF(w(i) == 0d0) CYCLE
      c%n = c%n + 1
      c%w(c%n) = w(i)
      c%kv(c%n) = MAX(1,position(vel,n+i-3))
      c%kt(c%n) = MAX(1,position(tpr,n+i-3))
   END DO

   END SUBROUTINE set_weights

   !!! Position of file i in memory (0 = not in memory)
   INTEGER FUNCTION position(mem,i)
   TYPE(fieldmem), INTENT(IN) :: mem
   INTEGER, INTENT(IN) :: i
   INTEGER :: k
   position = 0
   DO k = 1, mem%nmem ; IF(mem%file(k) == i) position = k ; END DO
   END FUNCTION position

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine LOAD_FILES, load files i1-i2 in the memory mem, unless they !!!
!!! are already there. what = 1: velocity and Fd                           !!!
!!!                    what = 2: temperature and pressure                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE load_files(what,mem,i1,i2,input_dir)

   USE hdf5

   INTEGER, INTENT(IN) :: what,i1,i2
   TYPE(fieldmem), INTENT(INOUT) :: mem
   CHARACTER (len=*), INTENT(IN) :: input_dir

   INTEGER :: i,k,error
   INTEGER(HID_T) :: file_id

   CALL H5open_f(error)

   DO i = i1, i2

      IF(position(mem,i) > 0) CYCLE

      !Find a file in memory that is not needed anymore, and replace it
      DO k = 1, mem%nmem
         IF(mem%file(k) < i1 .OR. mem%file(k) > i2) EXIT
      END DO
      mem%file(k) = i

      CALL H5Fopen_f(filename(i,input_dir),H5F_ACC_RDONLY_F,file_id,error)
      IF(what == 1) CALL load_velocity(file_id,i,mem%f(:,:,:,k))
      IF(what == 2) CALL load_tp(file_id,mem%f(:,:,:,k))
      CALL H5Fclose_f(file_id,error)

   END DO

   CALL H5close_f(error)

   !Shared memory: wait until all the processes have loaded their part
   IF(shared) THEN
      CALL MPI_WIN_SYNC(mem%win,error)
      CALL MPI_BARRIER(commnode,error)
      CALL MPI_WIN_SYNC(mem%win,error)
   END IF

   END SUBROUTINE load_files

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine LOAD_VELOCITY, velocity and fraction of dislocation creep   !!!
!!! of file i, and longest timestep                                        !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE load_velocity(file_id,i,f)

   USE hdf5

   INTEGER(HID_T), INTENT(IN) :: file_id
   INTEGER, INTENT(IN) :: i
   REAL(4), INTENT(INOUT) :: f(4,nr,nh)

   include 'mpif.h'

   CHARACTER (len=8), PARAMETER :: name(4) = (/ 'Nodes/V1','Nodes/V2','Nodes/V3','Nodes/Fd' /)
   INTEGER :: c,j,k,i1,i3,yy,nbad,ndt(0:300),errMPI
   DOUBLE PRECISION :: v(3),ax(3,3),h1,h2(nr),h3,s,vh
   REAL(4), DIMENSION(:,:), ALLOCATABLE :: a

   IF(basicstag == 2 .AND. cartspher == 2) CALL stop_run('Staggered grid not available yet for spherical coordinates')

!!! Step 1: read the four fields, one at a time. V3 = 0 in 2D models, Fd = 1 if it is not used
   ALLOCATE(a(nr,jn1:jn2))
   DO c = 1, 4
      a = 0e0 ; IF(c == 4) a = 1e0
      IF(c <= dimensions .OR. (c == 4 .AND. fractdislmod > 0)) CALL read_nodes(file_id,name(c),a)
      !$omp parallel do schedule(static)
      DO j = jn1, jn2
         f(c,:,j) = a(:,j)
      END DO
      !$omp end parallel do
   END DO

   !Check the fraction of dislocation creep (differences < 1e-6 are rounding errors of the interpolation)
   IF(fractdislmod > 0) THEN
      nbad = COUNT(a < -1e-6 .OR. a > 1e0+1e-6)
      IF(shared) CALL MPI_ALLREDUCE(MPI_IN_PLACE,nbad,1,MPI_INTEGER,MPI_SUM,commnode,errMPI)
      IF(nbad > 0 .AND. rank() == 0) THEN
         write(*,'(a,i0,a,i0)') ' WARNING: fraction of dislocation creep < 0 or > 1 at ',nbad,' nodes of file ',Tinit+(i-1)*Tstep
         write(*,*)
      END IF
   END IF
   DEALLOCATE(a)

   IF(feactive) THEN

!!! Step 2: finite element grid. Cartesian components of the velocity, and timestep
      s = 1d30
      !$omp parallel do schedule(static) private(k,ax) reduction(min:s)
      DO j = jn1, jn2
         ax = fe_axes(j)
         DO k = 1, nr
            f(1:3,k,j) = REAL(f(1,k,j)*ax(:,1) + f(2,k,j)*ax(:,2) + f(3,k,j)*ax(:,3),4)
            s = MIN(s,fe_dtnode(k,j,f(1,k,j)))
         END DO
      END DO
      !$omp end parallel do
      IF(shared) CALL MPI_ALLREDUCE(MPI_IN_PLACE,s,1,MPI_DOUBLE_PRECISION,MPI_MIN,commnode,errMPI)

      !Very high velocities at a few nodes (less than 1 in 5000) do not limit the timestep: up to 2 elements are crossed there.
      !Count how many nodes need each timestep between s and 4*s, then take the largest timestep that satisfies all the nodes
      !except those few
      ndt = 0 !Number of nodes that require a timestep of (1+k/100)*s
      !$omp parallel do schedule(static) private(k,c) reduction(+:ndt)
      DO j = jn1, jn2 ; DO k = 1, nr
         c = INT(MIN(300d0,(fe_dtnode(k,j,f(1,k,j))/s-1d0)*100d0))
         ndt(c) = ndt(c) + 1
      END DO ; END DO
      !$omp end parallel do
      IF(shared) CALL MPI_ALLREDUCE(MPI_IN_PLACE,ndt,301,MPI_INTEGER,MPI_SUM,commnode,errMPI)
      c = 0
      DO k = 0, 299
         c = c + ndt(k)
         IF(c > nr*nh/5000) EXIT
      END DO
      fdt(i) = s*(1d0 + k/100d0)

   ELSE

!!! Step 3: regular grids. Velocity in rad/s in polar and spherical coordinates. The Yang grid has other axes: the components
!!! along the longitude and colatitude of the Yin grid must be rotated. Timestep: s = maximum of velocity/size of the smallest
!!! cell next to the node
      DO k = 1, nr ; h2(k) = MIN(dX2(MAX(k-1,1)),dX2(MIN(k,nr-1))) ; END DO
      s = 0d0
      !$omp parallel do schedule(static) private(k,i1,i3,yy,ax,v,h1,h3,vh) reduction(max:s)
      DO j = jn1, jn2
         i1 = MOD(j-1,nx1) + 1 ; i3 = MOD((j-1)/nx1,nx3) + 1 ; yy = (j-1)/(nx1*nx3) + 1
         h1 = MIN(dX1(MAX(i1-1,1)),dX1(MIN(i1,nx1-1)))
         h3 = MIN(dX3(MAX(i3-1,1)),dX3(MIN(i3,MAX(1,nx3-1))))
         IF(cartspher == 2) CALL yy_axes(i1,i3,yy,ax,vh)
         DO k = 1, nr
            v = f(1:3,k,j)
            IF(cartspher == 2) THEN
               v = MATMUL(ax,v)
               v(1) = v(1)*vh/X2(k)
               v(3) = v(3)/X2(k)
               f(1:3,k,j) = REAL(v,4)
            END IF
            s = MAX(s,ABS(v(1))/h1,ABS(v(2))/h2(k))
            IF(dimensions == 3) s = MAX(s,ABS(v(3))/h3)
         END DO
      END DO
      !$omp end parallel do
      IF(shared) CALL MPI_ALLREDUCE(MPI_IN_PLACE,s,1,MPI_DOUBLE_PRECISION,MPI_MAX,commnode,errMPI)
      fdt(i) = 0.5d0/MAX(s,1d-30)

   END IF

   CONTAINS

      !!! Regular spherical grids: rotation ax of the velocity to the axes of the Yang grid (yy = 2), and vh = 1/SIN(colatitude)
      SUBROUTINE yy_axes(i1,i3,yy,ax,vh)

      INTEGER, INTENT(IN) :: i1,i3,yy
      DOUBLE PRECISION, INTENT(OUT) :: ax(3,3),vh
      DOUBLE PRECISION :: lr,cr,k1,k2

      ax = 0d0 ; ax(1,1) = 1d0 ; ax(2,2) = 1d0 ; ax(3,3) = 1d0
      vh = 1d0
      IF(dimensions == 2) RETURN

      !At the poles the longitude is not defined: velocity along the longitude = 0
      vh = 0d0
      IF(X3(i3) /= 0d0 .AND. X3(i3) /= pi) vh = 1d0/SIN(X3(i3))
      IF(yy == 1) RETURN

      CALL yin2yang(X1(i1),X3(i3),lr,cr)
      k1 = -SIN(X1(i1))*SIN(lr)
      k2 = 0d0
      IF(vh > 0d0 .AND. COS(X1(i1)) /= 0d0 .AND. ABS(SIN(cr)) >= 1d-10) k2 = COS(lr)*vh
      ax(1,1) = k1  ; ax(1,3) = k2
      ax(3,1) = -k2 ; ax(3,3) = k1

      END SUBROUTINE yy_axes

   END SUBROUTINE load_velocity

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine LOAD_TP, temperature and pressure (>= 0)                    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE load_tp(file_id,f)

   USE hdf5

   INTEGER(HID_T), INTENT(IN) :: file_id
   REAL(4), INTENT(INOUT) :: f(2,nr,nh)

   INTEGER :: c,j,error
   LOGICAL :: found
   REAL(4), DIMENSION(:,:), ALLOCATABLE :: a

   ALLOCATE(a(nr,jn1:jn2))
   DO c = 1, 2
      IF(c == 1) CALL read_nodes(file_id,'Nodes/Tk',a)
      IF(c == 2) THEN
         CALL H5Lexists_f(file_id,'Nodes/P',found,error)
         IF(found) CALL read_nodes(file_id,'Nodes/P',a)
         IF(.NOT. found) CALL read_nodes(file_id,'Nodes/Pr',a)
      END IF
      !$omp parallel do schedule(static)
      DO j = jn1, jn2
         f(c,:,j) = MAX(0e0,a(:,j))
      END DO
      !$omp end parallel do
   END DO
   DEALLOCATE(a)

   END SUBROUTINE load_tp

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine READ_NODES, values of a dataset at the columns of nodes     !!!
!!! jn1-jn2. HDF5 converts them to single precision                        !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE read_nodes(file_id,name,a)

   USE hdf5

   INTEGER(HID_T), INTENT(IN) :: file_id
   CHARACTER (len=*), INTENT(IN) :: name
   REAL(4), INTENT(OUT) :: a(nr,jn1:jn2)

   INTEGER :: error,ndims
   INTEGER(HID_T) :: dset,fspace,mspace
   INTEGER(HSIZE_T) :: np,n(1),i0(1),dims(2)
   REAL(4), DIMENSION(:,:), ALLOCATABLE :: b

   CALL H5Dopen_f(file_id,name,dset,error)
   IF(error /= 0) CALL stop_run('Dataset '//name//' not found in the vtp file')
   CALL H5Dget_space_f(dset,fspace,error)
   CALL H5Sget_simple_extent_npoints_f(fspace,np,error)
   IF(np /= INT(nr,8)*nh) CALL stop_run('The number of nodes of '//name//' in the vtp file is not that of the Eulerian grid')
   CALL H5Sget_simple_extent_ndims_f(fspace,ndims,error)

   IF(ndims == 1) THEN
      !Only this part of the dataset is read
      i0 = INT(jn1-1,8)*nr ; n = INT(jn2-jn1+1,8)*nr
      dims = (/ INT(nr,8),INT(jn2-jn1+1,8) /)
      CALL H5Sselect_hyperslab_f(fspace,H5S_SELECT_SET_F,i0,n,error)
      CALL H5Screate_simple_f(1,n,mspace,error)
      CALL H5Dread_f(dset,H5T_NATIVE_REAL,a,dims,error,mspace,fspace)
      CALL H5Sclose_f(mspace,error)
   ELSE
      !Dataset with 2 or 3 dimensions: read all of it
      ALLOCATE(b(nr,nh))
      dims = (/ INT(nr,8),INT(nh,8) /)
      CALL H5Dread_f(dset,H5T_NATIVE_REAL,b,dims,error)
      a = b(:,jn1:jn2)
      DEALLOCATE(b)
   END IF

   CALL H5Sclose_f(fspace,error)
   CALL H5Dclose_f(dset,error)

   END SUBROUTINE read_nodes

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine CELL_FIELDS, V1, V2, V3 and Fd during cycle ic at the nodes !!!
!!! k and k+1 of nc columns j                                              !!!
!!!                                                                        !!!
!!! subroutine CELL_TP, temperature and pressure                           !!!
!!!                                                                        !!!
!!! A polynomial in time can go beyond the values of the files: Fd must    !!!
!!! remain between 0 and 1, temperature and pressure >= 0                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE cell_fields(ic,nc,k,j,u)

   INTEGER, INTENT(IN) :: ic,nc,k,j(nc)
   DOUBLE PRECISION, INTENT(OUT) :: u(4,2,nc)

   CALL add_files(vel%f)

   CONTAINS

      SUBROUTINE add_files(f)
      REAL(4), INTENT(IN) :: f(4,nr,nh,*)
      REAL(4), PARAMETER :: big = HUGE(1.), umin(4) = (/ -big,-big,-big,0. /), umax(4) = (/ big,big,big,1. /) ! 0 <= Fd <= 1
      REAL(4) :: a(4,2),w
      INTEGER :: b,i,l,m
      DO l = 1, nc
         a = 0.
         DO i = 1, cyc(ic)%n
            w = REAL(cyc(ic)%w(i),4) ; m = cyc(ic)%kv(i)
            DO b = 1, 4
               a(b,1) = a(b,1) + w*f(b,k  ,j(l),m)
               a(b,2) = a(b,2) + w*f(b,k+1,j(l),m)
            END DO
         END DO
         DO b = 1, 4
            u(b,1,l) = MIN(umax(b),MAX(umin(b),a(b,1)))
            u(b,2,l) = MIN(umax(b),MAX(umin(b),a(b,2)))
         END DO
      END DO
      END SUBROUTINE add_files

   END SUBROUTINE cell_fields

   SUBROUTINE cell_tp(ic,nc,k,j,u)

   INTEGER, INTENT(IN) :: ic,nc,k,j(nc)
   DOUBLE PRECISION, INTENT(OUT) :: u(2,2,nc)

   CALL add_files(tpr%f)

   CONTAINS

      SUBROUTINE add_files(f)
      REAL(4), INTENT(IN) :: f(2,nr,nh,*)
      REAL(4) :: a(2,2),w
      INTEGER :: b,i,l,m
      DO l = 1, nc
         a = 0.
         DO i = 1, cyc(ic)%n
            w = REAL(cyc(ic)%w(i),4) ; m = cyc(ic)%kt(i)
            DO b = 1, 2
               a(b,1) = a(b,1) + w*f(b,k  ,j(l),m)
               a(b,2) = a(b,2) + w*f(b,k+1,j(l),m)
            END DO
         END DO
         u(:,:,l) = MAX(0.,a)
      END DO
      END SUBROUTINE add_files

   END SUBROUTINE cell_tp

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine VELOCITY_CHANGE, change of the velocity from file i-1 to    !!!
!!! file i: 100*SQRT( SUM(|V(i) - V(i-1)|^2)/SUM(|V(i)|^2) ), where the    !!!
!!! sums are over the nodes in the region of the aggregates                !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE velocity_change(i)

   INTEGER, INTENT(IN) :: i

   include 'mpif.h'

   INTEGER :: ka,kb,j,k,i1,i3,errMPI
   DOUBLE PRECISION :: s(3),va(3),vb(3),d(2),d1,d2,r(nr)

   IF(i == 1) THEN ; fchange(i) = 0d0 ; RETURN ; END IF

   ka = position(vel,i-1) ; kb = position(vel,i)
   IF(ka == 0 .OR. kb == 0) RETURN

   !Coordinates of the nodes along the columns
   IF(feactive) THEN ; r = fer ; ELSE ; r = X2 ; END IF

   d1 = 0d0 ; d2 = 0d0
   !$omp parallel do schedule(static) private(k,i1,i3,s,va,vb) reduction(+:d1,d2)
   DO j = jn1, jn2

      !Only the nodes in the region of the Lagrangian grid, plus one cell. With the Yin-Yang and the finite element grids the
      !aggregates are at all the longitudes and colatitudes
      s = 1d0
      IF(.NOT. feactive) THEN
         i1 = MOD(j-1,nx1) + 1 ; i3 = MOD((j-1)/nx1,nx3) + 1
         IF(yinyang == 1) THEN
            IF(X1(MIN(nx1,i1+1)) < mx1min .OR. X1(MAX(1,i1-1)) > mx1max) CYCLE
            IF(dimensions == 3) THEN
               IF(X3(MIN(nx3,i3+1)) < mx3min .OR. X3(MAX(1,i3-1)) > mx3max) CYCLE
            END IF
         END IF
         IF(cartspher == 2 .AND. dimensions == 3) s(1) = SIN(X3(i3))
      END IF

      DO k = 1, nr
         IF(r(MIN(nr,k+1)) < mx2min .OR. r(MAX(1,k-1)) > mx2max) CYCLE
         va = s*vel%f(1:3,k,j,ka) ; vb = s*vel%f(1:3,k,j,kb)
         !Velocity in m/s: in polar and spherical coordinates the components along longitude and colatitude are in rad/s
         IF(cartspher == 2 .AND. .NOT. feactive) THEN
            va((/1,3/)) = va((/1,3/))*r(k) ; vb((/1,3/)) = vb((/1,3/))*r(k)
         END IF
         d1 = d1 + SUM((vb-va)**2)
         d2 = d2 + SUM(vb**2)
      END DO

   END DO
   !$omp end parallel do

   d = (/ d1,d2 /)
   IF(shared) CALL MPI_ALLREDUCE(MPI_IN_PLACE,d,2,MPI_DOUBLE_PRECISION,MPI_SUM,commnode,errMPI)
   fchange(i) = 0d0
   IF(d(2) > 0d0) fchange(i) = 100d0*SQRT(d(1)/d(2))

   END SUBROUTINE velocity_change

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine TIME_TABLE, print the list of the files. The change of the  !!!
!!! velocity tells if the files are frequent enough                        !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE time_table

   INTEGER :: i

   IF(rank() /= 0) RETURN

   write(*,'(a)') ' VTP FILES (times in s ; change = change of the velocity from the previous file, rms in the region of the'// &
                  ' aggregates)'
   write(*,*)
   write(*,'(a)') '     file          time      interval      timestep    cycles    change'
   DO i = 1, nfiles
      IF(fcycles(i) == 0) CYCLE
      write(*,'(i9,3es14.5,i10)',advance='no') Tinit+(i-1)*Tstep,ftime(i),finterval(i),finterval(i)/fcycles(i),fcycles(i)
      IF(i > 1) write(*,'(f9.1,a)',advance='no') fchange(i),' %'
      IF(fchange(i) > maxchange) write(*,'(a)',advance='no') '  <-- large change'
      write(*,*)
   END DO
   write(*,*)
   write(*,'(a,i0)') ' TOTAL NUMBER OF CYCLES: ',SUM(fcycles)
   write(*,*)

   IF(MAXVAL(fchange) > maxchange) THEN
      write(*,'(a,i0,a)') ' WARNING: the velocity changes more than ',NINT(maxchange),'% between some of the files. The'// &
                          ' interpolation in time can be inaccurate.'
      write(*,'(a)')      ' Save the fields of the geodynamic model more often, if possible when the velocity has changed by'// &
                          ' about 10%'
      write(*,*)
   END IF

   END SUBROUTINE time_table

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine TIME_WEIGHTS, weights of files n-2, n-1, n, n+1 (their sum  !!!
!!! is 1) for the mean of the fields over the part from a to b of the      !!!
!!! interval of file n (0 = start, 1 = end). If a = b, fields at that time !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE time_weights(n,a,b,w)

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: a,b
   DOUBLE PRECISION, INTENT(OUT) :: w(4)

   IF(Tinit == Tend) THEN
      !Steady-state flow: always the same file
      w = (/ 0d0,0d0,1d0,0d0 /)
   ELSE IF(fieldtype == 1) THEN
      CALL weights_cubic(n,a,b,w)
   ELSE
      CALL weights_parabola(n,a,b,w)
   END IF

   END SUBROUTINE time_weights

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine WEIGHTS_CUBIC, instantaneous fields: weights of files n-2,  !!!
!!! n-1, n, n+1 for the mean from a to b of the cubic polynomial that goes !!!
!!! through the 4 files (Lagrange polynomials)                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE weights_cubic(n,a,b,w)

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: a,b
   DOUBLE PRECISION, INTENT(OUT) :: w(4)

   INTEGER :: i,j,g,i1,i2
   DOUBLE PRECISION :: x,l,xf(4)
   DOUBLE PRECISION, PARAMETER :: xg(3) = (/ -0.774596669241483377d0,0d0,0.774596669241483377d0 /)
   DOUBLE PRECISION, PARAMETER :: wg(3) = (/ 5d0,8d0,5d0 /)/18d0
   ! Gauss points, exact for a cubic polynomial

!!! Step 1: files that can be used, from i1 to i2 (1 = n-2, 2 = n-1, 3 = n, 4 = n+1)
   i1 = MAX(1,4-n)          !first file: Tinit
   i2 = MIN(4,nfiles-n+3)   !last file: Tend
   IF(n == 1) i2 = 3        !interval before Tinit: field of Tinit, without extrapolation

!!! Step 2: time of these files, scaled so that the interval of file n goes from 0 (time of file n-1) to 1 (time of file n)
   xf = 0d0
   DO i = i1, i2
      xf(i) = 1d0 + (ftime(n+i-3)-ftime(n))/finterval(n)
   END DO

!!! Step 3: at the time x, the weight of file i is the Lagrange polynomial l, that is 1 at the time of file i and 0 at the
!!! time of the other files. Its mean from a to b is computed with 3 Gauss points
   w = 0d0
   DO g = 1, 3
      x = 0.5d0*(a+b) + 0.5d0*(b-a)*xg(g)
      DO i = i1, i2
         l = 1d0
         DO j = i1, i2
            IF(j /= i) l = l*(x-xf(j))/(xf(i)-xf(j))
         END DO
         w(i) = w(i) + wg(g)*l
      END DO
   END DO

   END SUBROUTINE weights_cubic

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine WEIGHTS_PARABOLA, averaged fields: weights of files n-2     !!!
!!! (always 0), n-1, n, n+1 for the mean from a to b of the parabola       !!!
!!!                                                                        !!!
!!!    f(x) = fs + x*(fe-fs) + x*(1-x)*(6*fn - 3*(fs+fe))                  !!!
!!!                                                                        !!!
!!! where x goes from 0 to 1 during the interval, fs and fe are the values !!!
!!! at its start and end, and fn is the field of file n. The mean of f     !!!
!!! from 0 to 1 is fn                                                      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE weights_parabola(n,a,b,w)

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: a,b
   DOUBLE PRECISION, INTENT(OUT) :: w(4)

   DOUBLE PRECISION, DIMENSION(4) :: ws,we,wn
   DOUBLE PRECISION :: h
   ! fs, fe and fn as weights of the 4 files ; weight of file n

   wn = (/ 0d0,0d0,1d0,0d0 /)
   ws = wn
   we = wn

!!! Step 1: value at the start of the interval, between the averages of files n-1 and n. It is their mean if the two
!!! intervals are equal, otherwise it is closer to the file with the shortest interval
   IF(n > 1) THEN
      h = finterval(n-1)/(finterval(n-1)+finterval(n))
      ws = (/ 0d0,1d0-h,h,0d0 /)
   END IF

!!! Step 2: value at the end of the interval, between the averages of files n and n+1. File n+1 has the same value at the
!!! start of its interval, and so the fields are continuous
   IF(n < nfiles) THEN
      h = finterval(n+1)/(finterval(n)+finterval(n+1))
      we = (/ 0d0,0d0,h,1d0-h /)
   END IF

!!! Step 3: first and last file, where one of the two values is not known: straight line with mean fn
   IF(n == 1) ws = 2d0*wn - we
   IF(n == nfiles) we = 2d0*wn - ws

!!! Step 4: mean of f(x) from a to b. The mean of x is (a+b)/2 and the mean of x^2 is (a^2+a*b+b^2)/3
   w = ws + 0.5d0*(a+b)*(we-ws) + (0.5d0*(a+b) - (a*a+a*b+b*b)/3d0)*(6d0*wn - 3d0*(ws+we))

   END SUBROUTINE weights_parabola

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   INTEGER FUNCTION rank()
   include 'mpif.h'
   INTEGER :: errMPI
   CALL MPI_COMM_RANK(MPI_COMM_WORLD,rank,errMPI)
   END FUNCTION rank

   SUBROUTINE stop_run(message)
   include 'mpif.h'
   CHARACTER (len=*), INTENT(IN) :: message
   INTEGER :: errMPI
   IF(rank() == 0) THEN ; write(*,'(1x,a)') message ; flush(6) ; END IF
   CALL MPI_BARRIER(MPI_COMM_WORLD,errMPI) ! wait until the message is written
   STOP
   END SUBROUTINE stop_run

   END MODULE timeinterp
