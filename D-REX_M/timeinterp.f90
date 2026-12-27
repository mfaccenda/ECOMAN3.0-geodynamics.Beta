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
!!! CYCLES: the interval is divided in cycles with the same timestep dt,   !!!
!!! and the fields are constant during a cycle. They are the mean of the   !!!
!!! polynomial over the cycle. Example with averaged fields: the velocity  !!!
!!! of a node is 2, 4 and 6 cm/yr in files n-1, n and n+1. The parabola    !!!
!!! goes from 3 cm/yr (start of the interval of file n) to 5 cm/yr (end),  !!!
!!! and 4 cycles use 3.25, 3.75, 4.25 and 4.75 cm/yr. With only one cycle  !!!
!!! the velocity would be 4 cm/yr, as without interpolation                !!!
!!!                                                                        !!!
!!! ORDER OF THE CALLS:                                                    !!!
!!! 1) time_intervals (once, from init0): read the time and the velocity   !!!
!!!    of all the files, find the interval and the number of cycles of     !!!
!!!    each file, print the change of the velocity between the files       !!!
!!! 2) load_time (for each file, backward and forward run): read the files !!!
!!!    needed during the interval of file n that are not in memory yet     !!!
!!! 3) set_fields (for each cycle): fields used during the cycle           !!!
!!! 4) set_fields_end (only for the output): fields at the end of the      !!!
!!!    interval, i.e., at the time of file n                               !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE timeinterp

   USE comvar, ONLY : Tinit,Tstep,Tend,fieldtype,dt,dt0,timesum,numdt,ncycmax, &
                      ptmod,fractdislmod,dimensions,cartspher,yinyang,nodenum, &
                      nx1,nx2,nx3,X1,X2,X3,Ui,Tk,Pa,Fd,                        &
                      mx1min,mx1max,mx2min,mx2max,mx3min,mx3max
   USE fegrid, ONLY : feactive,fenr,fenh,fer,fev,fetk,fepa,fefd

   IMPLICIT NONE

   PRIVATE
   PUBLIC :: time_intervals,load_time,set_fields,set_fields_end

   INTEGER, PARAMETER :: mincyc = 4
   ! minimum number of cycles for each file, needed to follow the change of the fields during its interval

   DOUBLE PRECISION, PARAMETER :: maxchange = 20d0
   ! warning if the velocity changes more than this between two files (%)

   INTEGER :: nfiles,n
   ! number of vtp files, and present file (1 = Tinit, 2 = Tinit + Tstep, etc.)

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: ftime,finterval
   ! time of each file and length of its interval

   INTEGER, DIMENSION(:), ALLOCATABLE :: fcycles
   ! number of cycles of each file

   INTEGER :: nmem
   INTEGER, DIMENSION(4) :: filemem = 0
   ! number of files kept in memory (4 for the cubic polynomial, 3 for the parabola), and which files they are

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
   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: fdt,change
   REAL(4), DIMENSION(:,:), ALLOCATABLE :: vold

!!! Steady-state flow: only one file, the timestep and the number of cycles are computed in loadsave.f90
   IF(Tinit == Tend) THEN
      CALL load(0,Tinit,input_dir)
      ncycmax = numdt + 1 !add 1 cycle to save initial setup
      RETURN
   END IF

   IF(MOD(Tend-Tinit,Tstep) /= 0) CALL stop_run('Tend - Tinit must be a multiple of Tstp')

   nfiles = (Tend-Tinit)/Tstep + 1
   ALLOCATE(ftime(nfiles),finterval(nfiles),fcycles(nfiles),fdt(nfiles),change(nfiles))
   change = 0d0

!!! Step 1: read the time and the velocity of all the files
   DO i = 1, nfiles

      !load gives the two values of the attribute Time (dt0 and timesum), the velocity, and the longest advection
      !timestep dt with which no aggregate moves more than half a cell
      CALL load(0,Tinit+(i-1)*Tstep,input_dir)

      !Interval: difference between the times of two files. For the first file, the first value of Time
      ftime(i) = timesum
      finterval(i) = dt0
      IF(i > 1) finterval(i) = ftime(i) - ftime(i-1)
      fdt(i) = dt
      IF(.NOT. finterval(i) > 0d0) CALL stop_run('Time interval of a vtp file not positive: check the attribute Time')

      !Change of the velocity from the previous file (only one MPI process, because all of them load the same file)
      IF(rank() == 0) CALL velocity_change(i == 1,vold,change(i))

   END DO

!!! Step 2: number of cycles of each file
   ncycmax = 1 !1 cycle to save initial setup
   DO i = 1, nfiles
      !During this interval the velocity comes from 3 or 4 files: take the shortest of their timesteps
      dt = MINVAL(fdt(MAX(1,i-3+fieldtype):MIN(nfiles,i+1)))
      !Cycles needed to cover the interval with this timestep, at least mincyc
      fcycles(i) = MAX(mincyc,CEILING(finterval(i)/dt*(1d0-1d-12)))
      ncycmax = ncycmax + fcycles(i)
   END DO

!!! Step 3: print the change of the velocity, that tells if the files are frequent enough
   IF(rank() == 0) THEN
      write(*,'(a)') ' CHANGE OF THE VELOCITY BETWEEN CONSECUTIVE VTP FILES (rms, in the region of the aggregates)'
      write(*,*)
      DO i = 2, nfiles
         write(*,'(a,i6,a,i6,a,f8.1,a)',advance='no') '    files ',Tinit+(i-2)*Tstep,' - ',Tinit+(i-1)*Tstep,' :',change(i),' %'
         IF(change(i) > maxchange) write(*,'(a)',advance='no') '   <-- large change'
         write(*,*)
      END DO
      write(*,*)
      IF(MAXVAL(change) > maxchange) THEN
         write(*,'(a,i0,a)') ' WARNING: the velocity changes more than ',NINT(maxchange),'% between some of the files. The'// &
                             ' interpolation in time can be inaccurate.'
         write(*,'(a)')      ' Save the fields of the geodynamic model more often, if possible when the velocity has changed by'// &
                             ' about 10%'
         write(*,*)
      END IF
   END IF

   END SUBROUTINE time_intervals

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine VELOCITY_CHANGE, change of the velocity from the previous   !!!
!!! file: 100*SQRT( SUM(|V - Vold|^2)/SUM(|V|^2) ), where the sums are     !!!
!!! over the nodes in the region of the aggregates                         !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE velocity_change(first,vold,change)

   LOGICAL, INTENT(IN) :: first
   ! .TRUE. for the first file: only save its velocity

   REAL(4), DIMENSION(:,:), ALLOCATABLE, INTENT(INOUT) :: vold
   ! velocity of the previous file (3,nodes) in m/s

   DOUBLE PRECISION, INTENT(OUT) :: change

   INTEGER :: i1,i2,i3,yy,k
   DOUBLE PRECISION :: v(3),d2,v2

   change = 0d0
   d2 = 0d0
   v2 = 0d0

   IF(feactive) THEN

!!! Finite element grid: the velocity is already in m/s (cartesian components)
      IF(first) THEN ; ALLOCATE(vold(3,fenr*fenh)) ; vold = 0e0 ; END IF

      !$omp parallel do schedule(static) private(i2,k,v) reduction(+:d2,v2)
      DO i1 = 1, fenh ; DO i2 = 1, fenr
         !Radii of the aggregates, plus one element
         IF(fer(MIN(fenr,i2+1)) < mx2min .OR. fer(MAX(1,i2-1)) > mx2max) CYCLE
         k = i2 + (i1-1)*fenr
         v = fev(:,i2,i1)
         d2 = d2 + SUM((v-vold(:,k))**2)
         v2 = v2 + SUM(v**2)
         vold(:,k) = REAL(v,4)
      END DO ; END DO
      !$omp end parallel do

   ELSE

!!! Regular grids
      IF(first) THEN ; ALLOCATE(vold(3,yinyang*nodenum)) ; vold = 0e0 ; END IF

      !$omp parallel do schedule(static) private(i1,i2,yy,k,v) reduction(+:d2,v2)
      DO i3 = 1, nx3 ; DO i2 = 1, nx2 ; DO i1 = 1, nx1 ; DO yy = 1, yinyang

         !Only the nodes in the region of the Lagrangian grid, plus one cell. With the Yin-Yang grids the aggregates
         !are at all the longitudes and colatitudes
         IF(X2(MIN(nx2,i2+1)) < mx2min .OR. X2(MAX(1,i2-1)) > mx2max) CYCLE
         IF(yinyang == 1) THEN
            IF(X1(MIN(nx1,i1+1)) < mx1min .OR. X1(MAX(1,i1-1)) > mx1max) CYCLE
            IF(dimensions == 3) THEN
               IF(X3(MIN(nx3,i3+1)) < mx3min .OR. X3(MAX(1,i3-1)) > mx3max) CYCLE
            END IF
         END IF

         !Velocity in m/s: in polar and spherical coordinates the components along longitude and colatitude are in rad/s
         v = Ui(yy,:,i1,i2,i3)
         IF(cartspher == 2) THEN
            v(1) = v(1)*X2(i2)
            IF(dimensions == 3) THEN ; v(1) = v(1)*SIN(X3(i3)) ; v(3) = v(3)*X2(i2) ; END IF
         END IF

         k = yy + yinyang*((i1-1) + nx1*((i2-1) + nx2*(i3-1)))
         d2 = d2 + SUM((v-vold(:,k))**2)
         v2 = v2 + SUM(v**2)
         vold(:,k) = REAL(v,4)

      END DO ; END DO ; END DO ; END DO
      !$omp end parallel do

   END IF

   IF(.NOT. first .AND. v2 > 0d0) change = 100d0*SQRT(d2/v2)

   END SUBROUTINE velocity_change

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine LOAD_TIME, load file t and those needed to interpolate      !!!
!!! during its interval, unless they are already in memory                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE load_time(t,input_dir)

   INTEGER, INTENT(IN) :: t
   CHARACTER (len=*), INTENT(IN) :: input_dir

   INTEGER :: i,i1,i2,k,nv,ns

   IF(Tinit == Tend) THEN

!!! Steady-state flow: only one file, nothing to interpolate
      CALL load(2,t,input_dir)

   ELSE

!!! Step 1: position of file t in the list of the files
      n = (t-Tinit)/Tstep + 1

!!! Step 2: the first time, allocate the memory for the files (ns nodes, nv components of the velocity)
      IF(feactive) THEN ; ns = fenr*fenh ; ELSE ; ns = nodenum*yinyang ; END IF
      nv = 3*ns

      IF(.NOT. ALLOCATED(vmem)) THEN
         nmem = 5 - fieldtype
         ALLOCATE(vmem(nv,nmem)) ; vmem = 0e0
         IF(ptmod > 0) THEN ; ALLOCATE(tmem(ns,nmem),pmem(ns,nmem)) ; tmem = 0e0 ; pmem = 0e0 ; END IF
         IF(fractdislmod > 0) THEN ; ALLOCATE(fmem(ns,nmem)) ; fmem = 0e0 ; END IF
      END IF

!!! Step 3: files needed during the interval of file n, without those that do not exist:
!!! from n-2 (fieldtype = 1) or n-1 (fieldtype = 2) to n+1
      i1 = MAX(1,n-3+fieldtype)
      i2 = MIN(nfiles,n+1)

!!! Step 4: load those that are not in memory yet. Going from a file to the next one (or to the previous one in the
!!! backward run) only one new file is needed
      DO i = i1, i2

         IF(ANY(filemem(1:nmem) == i)) CYCLE

         !The fields of the file are loaded in the arrays used by the rest of the code (Ui,Tk,Pa,Fd or fev,fetk,fepa,fefd)
         CALL load(2,Tinit+(i-1)*Tstep,input_dir)

         !Find a file in memory that is not needed anymore, and replace it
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

!!! Step 5: time, interval, number of cycles and timestep of file n, computed in time_intervals
      timesum = ftime(n)
      dt0 = finterval(n)
      numdt = fcycles(n)
      dt = dt0/DBLE(numdt)

   END IF

!!! Print the timestep, and start the list of the cycles of this file in cycle.txt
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

   !Steady-state flow: the fields are always those of the file
   IF(Tinit == Tend) RETURN

   !Cycle k covers the part of the interval from (k-1)/numdt to k/numdt, where 0 is the start of the interval and 1 the end
   CALL mix_files(DBLE(k-1)/numdt,DBLE(k)/numdt)

   END SUBROUTINE set_fields

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine SET_FIELDS_END, fields at the end of the interval of the    !!!
!!! present file, i.e., at the time of the output. The elastic tensors     !!!
!!! need the temperature and the pressure at this time, and not their mean !!!
!!! over the last cycle                                                    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE set_fields_end

   IF(Tinit == Tend) RETURN

   CALL mix_files(1d0,1d0)

   END SUBROUTINE set_fields_end

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine MIX_FILES, mean of the fields over the part from a to b of  !!!
!!! the interval of file n (0 = start, 1 = end). If a = b, fields at that  !!!
!!! time. It is a weighted sum of the files in memory, with the same       !!!
!!! weights for all the nodes                                              !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE mix_files(a,b)

   DOUBLE PRECISION, INTENT(IN) :: a,b

   INTEGER :: i,nv,ns
   DOUBLE PRECISION :: w(4),wmem(4)
   DOUBLE PRECISION, PARAMETER :: big = HUGE(1d0)

!!! Step 1: weights of files n-2, n-1, n, n+1 (their sum is 1)
   IF(fieldtype == 1) CALL weights_cubic(a,b,w)
   IF(fieldtype == 2) CALL weights_parabola(a,b,w)

!!! Step 2: put them in the same order as the files in memory
   wmem = 0d0
   DO i = 1, nmem
      IF(filemem(i) >= n-2 .AND. filemem(i) <= n+1) wmem(i) = w(filemem(i)-n+3)
   END DO

!!! Step 3: weighted sum of the files, saved in the arrays used by the rest of the code. A polynomial can go beyond the
!!! values of the files: temperature and pressure must remain >= 0, the fraction of dislocation creep between 0 and 1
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

   END SUBROUTINE mix_files

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine WEIGHTS_CUBIC, instantaneous fields: weights of files n-2,  !!!
!!! n-1, n, n+1 for the mean from a to b of the cubic polynomial that goes !!!
!!! through the 4 files (Lagrange polynomials)                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE weights_cubic(a,b,w)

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

   SUBROUTINE weights_parabola(a,b,w)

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
