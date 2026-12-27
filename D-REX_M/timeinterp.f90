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
!!! module TIMEINTERP: time-dependent models (Tinit < Tend), interpolation !!!
!!! in time of velocity, temperature, pressure and fraction of dislocation !!!
!!! creep between the vtp files.                                           !!!
!!!                                                                        !!!
!!! The interval of a file goes from the time of the previous file to its  !!!
!!! own time. For the first file it is the first value of the attribute    !!!
!!! Time. During the interval of file n the fields are                     !!!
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
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE timeinterp

   USE comvar, ONLY : Tinit,Tstep,Tend,fieldtype,dt,dt0,timesum,numdt,ncycmax, &
                      ptmod,fractdislmod,nodenum,yinyang,Ui,Tk,Pa,Fd
   USE fegrid, ONLY : feactive,fenr,fenh,fev,fetk,fepa,fefd

   IMPLICIT NONE

   PRIVATE
   PUBLIC :: time_intervals,load_time,set_fields

   INTEGER, PARAMETER :: mincyc = 4
   ! minimum number of cycles for each file, needed to follow the change of the fields during its interval

   INTEGER :: nfiles,n
   ! number of vtp files, and present file (1 = Tinit, 2 = Tinit + Tstep, etc.)

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: ftime,finterval
   ! time of each file and length of its interval

   INTEGER, DIMENSION(:), ALLOCATABLE :: fcycles
   ! number of cycles of each file

   INTEGER :: nmem
   INTEGER, DIMENSION(4) :: filemem = 0
   ! number of files kept in memory, and which files they are

   REAL(4), DIMENSION(:,:), ALLOCATABLE :: vmem,tmem,pmem,fmem
   ! velocity, temperature, pressure, fraction of dislocation creep of the files in memory (nodes,nmem)

   CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine TIME_INTERVALS, interval and number of cycles of each file, !!!
!!! and total number of cycles                                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE time_intervals(input_dir)

   CHARACTER (len=*), INTENT(IN) :: input_dir

   INTEGER :: i
   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: fdt

   IF(Tinit == Tend) THEN
      CALL load(0,Tinit,input_dir)
      ncycmax = numdt + 1 !add 1 cycle to save initial setup
      RETURN
   END IF

   IF(MOD(Tend-Tinit,Tstep) /= 0) CALL stop_run('Tend - Tinit must be a multiple of Tstp')

   nfiles = (Tend-Tinit)/Tstep + 1
   ALLOCATE(ftime(nfiles),finterval(nfiles),fcycles(nfiles),fdt(nfiles))

   DO i = 1, nfiles
      CALL load(0,Tinit+(i-1)*Tstep,input_dir)
      ftime(i) = timesum
      finterval(i) = dt0
      IF(i > 1) finterval(i) = ftime(i) - ftime(i-1)
      fdt(i) = dt
      IF(.NOT. finterval(i) > 0d0) CALL stop_run('Time interval of a vtp file not positive: check the attribute Time')
   END DO

   ncycmax = 1 !1 cycle to save initial setup
   DO i = 1, nfiles
      !Timestep short enough for all the files used in this interval
      dt = MINVAL(fdt(MAX(1,i-3+fieldtype):MIN(nfiles,i+1)))
      fcycles(i) = MAX(mincyc,CEILING(finterval(i)/dt*(1d0-1d-12)))
      ncycmax = ncycmax + fcycles(i)
   END DO

   END SUBROUTINE time_intervals

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine LOAD_TIME, load file t and those needed to interpolate      !!!
!!! during its interval, unless they are already in memory                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE load_time(t,input_dir)

   INTEGER, INTENT(IN) :: t
   CHARACTER (len=*), INTENT(IN) :: input_dir

   INTEGER :: i,i1,i2,k,nv,ns

   IF(Tinit == Tend) THEN

      CALL load(2,t,input_dir)

   ELSE

      n = (t-Tinit)/Tstep + 1

      IF(feactive) THEN ; ns = fenr*fenh ; ELSE ; ns = nodenum*yinyang ; END IF
      nv = 3*ns

      IF(.NOT. ALLOCATED(vmem)) THEN
         nmem = 5 - fieldtype
         ALLOCATE(vmem(nv,nmem)) ; vmem = 0e0
         IF(ptmod > 0) THEN ; ALLOCATE(tmem(ns,nmem),pmem(ns,nmem)) ; tmem = 0e0 ; pmem = 0e0 ; END IF
         IF(fractdislmod > 0) THEN ; ALLOCATE(fmem(ns,nmem)) ; fmem = 0e0 ; END IF
      END IF

      i1 = MAX(1,n-3+fieldtype)
      i2 = MIN(nfiles,n+1)

      DO i = i1, i2

         IF(ANY(filemem(1:nmem) == i)) CYCLE

         CALL load(2,Tinit+(i-1)*Tstep,input_dir)

         !Replace a file that is not needed anymore
         DO k = 1, nmem
            IF(filemem(k) < i1 .OR. filemem(k) > i2) EXIT
         END DO
         filemem(k) = i

         IF(feactive) THEN
            CALL keep4(nv,fev,vmem(1,k))
            IF(ptmod > 0) CALL keep4(ns,fetk,tmem(1,k))
            IF(ptmod > 0) CALL keep4(ns,fepa,pmem(1,k))
            IF(fractdislmod > 0) CALL keep4(ns,fefd,fmem(1,k))
         ELSE
            CALL keep8(nv,Ui,vmem(1,k))
            IF(ptmod > 0) CALL keep8(ns,Tk,tmem(1,k))
            IF(ptmod > 0) CALL keep8(ns,Pa,pmem(1,k))
            IF(fractdislmod > 0) CALL keep8(ns,Fd,fmem(1,k))
         END IF

      END DO

      timesum = ftime(n)
      dt0 = finterval(n)
      numdt = fcycles(n)
      dt = dt0/DBLE(numdt)

   END IF

   IF(rank() == 0) THEN

      IF(Tinit < Tend) THEN
         write(*,'(a,1es13.6)') ' TOTAL TIMESTEP     = ',dt0
         write(*,*)
         write(*,'(a,1es13.6,a,i13)') ' ADVECTION TIMESTEP = ',dt,', NUMBER OF CYCLES = ',numdt
         write(*,*)
      END IF

      OPEN(19,file='cycle.txt',status='replace')
      write(19,"(a)")  'VTP file number'
      write(19,'(i5)') t
      write(19,"(a)")  'Cycle'
      CLOSE(19)

   END IF

   END SUBROUTINE load_time

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine SET_FIELDS, fields during cycle k of the present file       !!!
!!! (1 = start of its interval, numdt = end), mean over the cycle          !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE set_fields(k)

   INTEGER, INTENT(IN) :: k

   INTEGER :: i,nv,ns
   DOUBLE PRECISION :: w(4),wmem(4)
   DOUBLE PRECISION, PARAMETER :: big = HUGE(1d0)

   IF(Tinit == Tend) RETURN

   IF(fieldtype == 1) CALL weights_cubic(DBLE(k-1)/numdt,DBLE(k)/numdt,w)
   IF(fieldtype == 2) CALL weights_parabola(DBLE(k-1)/numdt,DBLE(k)/numdt,w)

   !Same order as the files in memory
   wmem = 0d0
   DO i = 1, nmem
      IF(filemem(i) >= n-2 .AND. filemem(i) <= n+1) wmem(i) = w(filemem(i)-n+3)
   END DO

   IF(feactive) THEN
      ns = fenr*fenh ; nv = 3*ns
      CALL mix4(nv,wmem,vmem,-big,big,fev)
      IF(ptmod > 0) CALL mix4(ns,wmem,tmem,0d0,big,fetk)
      IF(ptmod > 0) CALL mix4(ns,wmem,pmem,0d0,big,fepa)
      IF(fractdislmod > 0) CALL mix4(ns,wmem,fmem,0d0,1d0,fefd)
   ELSE
      ns = nodenum*yinyang ; nv = 3*ns
      CALL mix8(nv,wmem,vmem,-big,big,Ui)
      IF(ptmod > 0) CALL mix8(ns,wmem,tmem,0d0,big,Tk)
      IF(ptmod > 0) CALL mix8(ns,wmem,pmem,0d0,big,Pa)
      IF(fractdislmod > 0) CALL mix8(ns,wmem,fmem,0d0,1d0,Fd)
   END IF

   END SUBROUTINE set_fields

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Weights of files n-2, n-1, n, n+1: mean over the part from a to b of   !!!
!!! the interval of file n (0 = start, 1 = end)                            !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   !Instantaneous fields: polynomial through the files (Lagrange)

   SUBROUTINE weights_cubic(a,b,w)

   DOUBLE PRECISION, INTENT(IN) :: a,b
   DOUBLE PRECISION, INTENT(OUT) :: w(4)

   INTEGER :: i,j,g,i1,i2
   DOUBLE PRECISION :: x,l,xf(4)
   DOUBLE PRECISION, PARAMETER :: xg(3) = (/ -0.774596669241483377d0,0d0,0.774596669241483377d0 /)
   DOUBLE PRECISION, PARAMETER :: wg(3) = (/ 5d0,8d0,5d0 /)/18d0
   ! Gauss points, exact for a cubic polynomial

   i1 = MAX(1,4-n)          !first file: Tinit
   i2 = MIN(4,nfiles-n+3)   !last file: Tend
   IF(n == 1) i2 = 3        !interval before Tinit: field of Tinit, without extrapolation

   !Position of the files in the interval of file n
   xf = 0d0
   DO i = i1, i2
      xf(i) = 1d0 + (ftime(n+i-3)-ftime(n))/finterval(n)
   END DO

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

   !Averaged fields: parabola with mean equal to file n. The values at the start and at the end of the interval are
   !the means of the two closest files (weighted if their intervals are different)

   SUBROUTINE weights_parabola(a,b,w)

   DOUBLE PRECISION, INTENT(IN) :: a,b
   DOUBLE PRECISION, INTENT(OUT) :: w(4)

   DOUBLE PRECISION, DIMENSION(4) :: ws,we,wn
   DOUBLE PRECISION :: h

   wn = (/ 0d0,0d0,1d0,0d0 /)
   ws = wn
   we = wn

   IF(n > 1) THEN
      h = finterval(n-1)/(finterval(n-1)+finterval(n))
      ws = (/ 0d0,1d0-h,h,0d0 /)
   END IF

   IF(n < nfiles) THEN
      h = finterval(n+1)/(finterval(n)+finterval(n+1))
      we = (/ 0d0,0d0,h,1d0-h /)
   END IF

   !First and last interval: straight line
   IF(n == 1) ws = 2d0*wn - we
   IF(n == nfiles) we = 2d0*wn - ws

   !Mean from a to b of ws + x*(we-ws) + x*(1-x)*(6*wn - 3*(ws+we))
   w = ws + 0.5d0*(a+b)*(we-ws) + (0.5d0*(a+b) - (a*a+a*b+b*b)/3d0)*(6d0*wn - 3d0*(ws+we))

   END SUBROUTINE weights_parabola

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Copy of a field to the memory of the files, and weighted sum of the    !!!
!!! files, for fields in single (4) and double precision (8)               !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE keep4(m,f,fmem1)
   INTEGER, INTENT(IN) :: m
   REAL(4), INTENT(IN) :: f(m)
   REAL(4), INTENT(OUT) :: fmem1(m)
   INTEGER :: i
   !$omp parallel do schedule(static)
   DO i = 1, m
      fmem1(i) = f(i)
   END DO
   !$omp end parallel do
   END SUBROUTINE keep4

   SUBROUTINE keep8(m,f,fmem1)
   INTEGER, INTENT(IN) :: m
   DOUBLE PRECISION, INTENT(IN) :: f(m)
   REAL(4), INTENT(OUT) :: fmem1(m)
   INTEGER :: i
   !$omp parallel do schedule(static)
   DO i = 1, m
      fmem1(i) = REAL(f(i),4)
   END DO
   !$omp end parallel do
   END SUBROUTINE keep8

   SUBROUTINE mix4(m,w,fmem1,fmin,fmax,f)
   INTEGER, INTENT(IN) :: m
   DOUBLE PRECISION, INTENT(IN) :: w(4),fmin,fmax
   REAL(4), INTENT(IN) :: fmem1(m,nmem)
   REAL(4), INTENT(OUT) :: f(m)
   INTEGER :: i
   !$omp parallel do schedule(static)
   DO i = 1, m
      f(i) = REAL(MIN(fmax,MAX(fmin,SUM(w(1:nmem)*fmem1(i,1:nmem)))),4)
   END DO
   !$omp end parallel do
   END SUBROUTINE mix4

   SUBROUTINE mix8(m,w,fmem1,fmin,fmax,f)
   INTEGER, INTENT(IN) :: m
   DOUBLE PRECISION, INTENT(IN) :: w(4),fmin,fmax
   REAL(4), INTENT(IN) :: fmem1(m,nmem)
   DOUBLE PRECISION, INTENT(OUT) :: f(m)
   INTEGER :: i
   !$omp parallel do schedule(static)
   DO i = 1, m
      f(i) = MIN(fmax,MAX(fmin,SUM(w(1:nmem)*fmem1(i,1:nmem))))
   END DO
   !$omp end parallel do
   END SUBROUTINE mix8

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
