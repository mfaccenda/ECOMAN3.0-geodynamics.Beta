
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

!-----------------------------------------------------------------------------------------
!  MODULE: DistGrid
!
!> @brief Structured grid distibution
!
!> @details
!! This module is used to manage structured grid among MPI ranks
!
!> @author Giovanni Isotton
!
!> @version 1.0
!
!> @date June 2021
!
!> @par License:
!! This program is intended for internal research only and can not be distributed
!! elsewhere without authors' consent.
!-----------------------------------------------------------------------------------------
module class_DistGrid

!    Distribution of the aggregates among the MPI ranks
!
!    The global index i of an aggregate (1,2,3, ...) is its position in the output files:
!       Cartesian grid : loop over X, over Y, and over Z (the fastest)
!       Spherical grid : loop over the radius, over the colatitude, and over the longitude (the fastest)
!
!    The time needed for an aggregate depends on its deformation, which is concentrated in some parts of the domain. If each
!    rank had a block of the domain, most of the ranks would wait for that with the most deformed block. The aggregates do
!    not depend on their neighbours, and each rank can read the whole Eulerian grid. Therefore the aggregates of a rank are
!    scattered in the whole domain:
!
!       rank of aggregate i = 1 + integer part of [ number of ranks * fractional part of (i-1)*0.618034 ]
!
!    With this number (golden ratio) all the ranks have the same number of aggregates (the difference is at most a few of
!    them) in each part of the domain, and so almost the same work. Example with 4 ranks:
!
!       aggregate   1  2  3  4  5  6  7  8  9 10 11 12
!       rank        1  3  1  4  2  1  3  2  4  3  1  4
!

! Modules
use class_precision
use class_DistComm

implicit none

!!!!!!!!!!!!!!
!#define DEBUG
!!!!!!!!!!!!!!

! Local private parameters
real(kind=double), parameter, private :: pi = 3.141592653589793238462643383279d0

! Public function/subroutines
public :: DistGrid,RmDistGrid,DistMrkValR,DistMrkValI
public :: GetCoord

! Private function/subroutines
private :: DistInfo,SetUnk
private :: MrkRank,MrkLoop
private :: DistMrkInd
private :: resizei,binsearch

! Private types

! - type for storing MPI info
type, private :: t_infoMPI
   integer :: rankMPI
   integer :: sizeMPI
end type

! - type for storing Computational domain
type, private :: t_CompDom
   ! - Eulerian Grid / Axis 1 (X-cart or Long)
   real(kind=double) :: x1min
   real(kind=double) :: x1max
   integer           :: nx1
   integer           :: x1periodic
   ! - Eulerian Grid / Axis 2 (Y-cart or Radial)
   real(kind=double) :: x2min
   real(kind=double) :: x2max
   integer           :: nx2
   integer           :: x2periodic
   ! - Eulerian Grid / Axis 3 (Z-cart or Colat)
   real(kind=double) :: x3min
   real(kind=double) :: x3max
   integer           :: nx3
   integer           :: x3periodic
   ! - Lagrangian Grid / Axis 1 (X-cart or Long)
   real(kind=double) :: mx1min
   real(kind=double) :: mx1max
   real(kind=double) :: mx1stp
   ! - Lagrangian Grid / Axis 2 (Y-cart or Radial)
   real(kind=double) :: mx2min
   real(kind=double) :: mx2max
   real(kind=double) :: mx2stp
   ! - Lagrangian Grid / Axis 3 (Z-cart or Colat)
   real(kind=double) :: mx3min
   real(kind=double) :: mx3max
   real(kind=double) :: mx3stp
end type

! Private variables

! - MPI info
type(t_infoMPI), private :: infoMPI

! - Computational domain
type(t_CompDom), public :: CompDom

! - Communication management
type(t_DistComm), private :: DistMrk

! Lagrangian grid
! - number of marks to print (owned + received from communications)
integer, private :: nnmrk
! - Pointers to the first global marknum (to print output)
integer, allocatable, public :: ptnmrk(:)
! - Marks to print in global reference (unsorted: as received from lists communication)
integer, allocatable, private :: indglomrk(:)

! Local Rank Lagrangian grid
! - number of local marks
integer, public :: Ranknnmrk
! - Local marks in global reference (local rank index to global index)
integer, allocatable, private :: mrkglo(:)
! - Their coordinates at the start of the calculation
real(kind=double), allocatable, private :: mrkx(:,:)

!-----------------------------------------------------------------------------------------

contains

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: DistGrid
   !
   !> @brief Distributes the aggregates among the MPI ranks
   !
   !> @details
   !! nproc1,nproc2,nproc3: only their product is used, it must be the number of MPI ranks
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !
   !> @date June 2021
   !--------------------------------------------------------------------------------------

   subroutine DistGrid(nproc1,nproc2,nproc3,                                              &
   &                   dimensions,cartspher,                                              &
   &                   x1min,x1max,nx1,x1periodic,                                        &
   &                   x2min,x2max,nx2,x2periodic,                                        &
   &                   x3min,x3max,nx3,x3periodic,                                        &
   &                   mx1min,mx1max,mx1stp,                                              &
   &                   mx2min,mx2max,mx2stp,                                              &
   &                   mx3min,mx3max,mx3stp)

   implicit none

   ! Input variables
   integer, intent(in) :: nproc1,nproc2,nproc3 
   integer, intent(in) :: dimensions,cartspher

   real(kind=double), intent(in) :: x1min,x1max
   integer,           intent(in) :: nx1,x1periodic
   real(kind=double), intent(in) :: x2min,x2max
   integer,           intent(in) :: nx2,x2periodic
   real(kind=double), intent(in) :: x3min,x3max
   integer,           intent(in) :: nx3,x3periodic
   real(kind=double), intent(in) :: mx1min,mx1max,mx1stp
   real(kind=double), intent(in) :: mx2min,mx2max,mx2stp
   real(kind=double), intent(in) :: mx3min,mx3max,mx3stp

   ! Local variables
   integer :: rankMPI,sizeMPI,errMPI
   integer :: allmrk

   ! Store MPI info
   call MPI_COMM_SIZE(MPI_COMM_WORLD,sizeMPI,errMPI)
   call MPI_COMM_RANK(MPI_COMM_WORLD,rankMPI,errMPI)
   rankMPI = rankMPI + 1
   infoMPI%sizeMPI = sizeMPI 
   infoMPI%rankMPI = rankMPI 

   ! Check number of MPI ranks
   if ( sizeMPI .ne. nproc1 * nproc2 * nproc3 ) then
      write(*,'(a,i5)') "*** ERROR in DistGrid : sizeMPI /= nproc1 * nproc2 * nproc3",rankMPI
      stop
   endif

   ! Check dimension
   if ( dimensions .eq. 2 .and. nx3 .gt. 1 ) then
      write(*,'(a,i5)') "*** ERROR in DistGrid : dimensions == 2 and nx3 > 1",rankMPI
      stop
   endif
   if ( dimensions .eq. 3 .and. nx3 .eq. 1 ) then
      write(*,'(a,i5)') "*** ERROR in DistGrid : dimensions == 3 and nx3 == 1",rankMPI
      stop
   endif

   ! Store computational domain
   CompDom%x1min      = x1min
   CompDom%x1max      = x1max
   CompDom%nx1        = nx1
   CompDom%x1periodic = x1periodic
   CompDom%x2min      = x2min
   CompDom%x2max      = x2max
   CompDom%nx2        = nx2
   CompDom%x2periodic = x2periodic
   CompDom%x3min      = x3min
   CompDom%x3max      = x3max
   CompDom%nx3        = nx3
   CompDom%x3periodic = x3periodic
   CompDom%mx1min     = mx1min
   CompDom%mx1max     = mx1max
   CompDom%mx1stp     = mx1stp
   CompDom%mx2min     = mx2min
   CompDom%mx2max     = mx2max
   CompDom%mx2stp     = mx2stp
   CompDom%mx3min     = mx3min
   CompDom%mx3max     = mx3max
   CompDom%mx3stp     = mx3stp

   ! Number of aggregates of the whole grid (allmrk) and of this rank (Ranknnmrk)
   call MrkLoop(.false.,dimensions,cartspher,allmrk)
   if ( allmrk .lt. 2*sizeMPI ) then
      if ( rankMPI .eq. 1 ) write(*,'(a,i0,a)') "*** ERROR in DistGrid : only ",allmrk," aggregates, use less MPI processes"
      stop
   endif

   ! Global index and coordinates of the aggregates of this rank
   allocate(mrkglo(Ranknnmrk),mrkx(3,Ranknnmrk))
   call MrkLoop(.true.,dimensions,cartspher,allmrk)

   if ( sizeMPI .gt. 1 ) then

      ! Communications needed by the output routine
      call DistMrkInd(allmrk)

   else

      nnmrk = allmrk

      ! Pointers used by the output routine
      if ( .not. allocated(ptnmrk) ) allocate(ptnmrk(2))
      ptnmrk(1) = 1
      ptnmrk(2) = allmrk + 1

   endif

   end subroutine DistGrid

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: RmDistGrid
   !
   !> @brief Remove all
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !
   !> @date June 2021
   !--------------------------------------------------------------------------------------

   subroutine RmDistGrid

   implicit none

   ! Local variables
   integer :: ierr

   if ( infoMPI%sizeMPI .eq. 1 ) return

   call dlt_DistComm(DistMrk)

   deallocate(mrkglo,stat=ierr)
   if ( ierr .ne. 0 ) then
      write(*,'(a,i5)') "*** ERROR in RmDistGrid : deallocating mrkglo",infoMPI%rankMPI
      stop
   endif

   deallocate(ptnmrk,stat=ierr)
   if ( ierr .ne. 0 ) then
      write(*,'(a,i5)') "*** ERROR in RmDistGrid : deallocating ptnmrk",infoMPI%rankMPI
      stop
   endif

   deallocate(indglomrk,stat=ierr)
   if ( ierr .ne. 0 ) then
      write(*,'(a,i5)') "*** ERROR in RmDistGrid : deallocating indglomrk",infoMPI%rankMPI
      stop
   endif

   end subroutine RmDistGrid

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! FUNCTION: MrkRank
   !
   !> @brief MPI rank of the aggregate with global index i (see the top of this file)
   !--------------------------------------------------------------------------------------

   pure integer function MrkRank(i)

   implicit none

   integer, intent(in) :: i

   real(kind=double), parameter :: golden = 0.61803398874989485d0
   real(kind=double) :: x

   x = (i-1) * golden
   MrkRank = 1 + min(infoMPI%sizeMPI-1,int(infoMPI%sizeMPI*(x-aint(x))))

   end function MrkRank

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: MrkLoop
   !
   !> @brief Loop over all the aggregates, in the order of their global index
   !
   !> @details
   !! fill = .false. : count the aggregates of the whole grid (allmrk) and those of this rank
   !!                  (Ranknnmrk)
   !! fill = .true.  : store the global index (mrkglo) and the coordinates (mrkx) of those of
   !!                  this rank
   !--------------------------------------------------------------------------------------

   subroutine MrkLoop(fill,dimensions,cartspher,allmrk)

   implicit none

   ! Input variables
   logical, intent(in) :: fill
   integer, intent(in) :: dimensions,cartspher

   ! Output variables
   integer, intent(out) :: allmrk

   ! Local variables
   integer           :: i1,i2,i3
   integer           :: n1,n2,n3
   real(kind=double) :: x1,x2,x3
   real(kind=double) :: x1stp,x3stp

   allmrk = 0
   Ranknnmrk = 0

   if ( cartspher .eq. 1 ) then

      ! Cartesian grid
      n1 = nint( ( CompDom%mx1max - CompDom%mx1min ) / CompDom%mx1stp )
      n2 = nint( ( CompDom%mx2max - CompDom%mx2min ) / CompDom%mx2stp )
      n3 = 1
      if ( dimensions .eq. 3 ) n3 = nint( ( CompDom%mx3max - CompDom%mx3min ) / CompDom%mx3stp )

      do i1 = 1,n1
         x1 = CompDom%mx1min + CompDom%mx1stp * ( i1 - 0.5d0 )
         do i2 = 1,n2
            x2 = CompDom%mx2min + CompDom%mx2stp * ( i2 - 0.5d0 )
            do i3 = 1,n3
               x3 = 0.d0
               if ( dimensions .eq. 3 ) x3 = CompDom%mx3min + CompDom%mx3stp * ( i3 - 0.5d0 )
               call add
            end do
         end do
      end do

   else

      ! Polar or spherical grid: X1 = longitude, X2 = radius, X3 = colatitude (radians). mx1stp and
      ! mx3stp are distances: the number of aggregates along an arc depends on its length

      ! Loop over radius
      n2 = floor( ( CompDom%mx2max - CompDom%mx2min ) / CompDom%mx2stp )
      do i2 = 1,n2
         x2 = CompDom%mx2min + CompDom%mx2stp * ( i2 - 0.5d0 )

         ! Number of aggregates along the colatitude (great circle arc), and their distance in radians
         n3 = 1
         x3stp = 0.d0
         if ( dimensions .eq. 3 ) then
            n3 = floor( ( CompDom%mx3max - CompDom%mx3min ) * x2 / CompDom%mx3stp )
            x3stp = ( CompDom%mx3max - CompDom%mx3min ) / real(n3)
         endif

         ! Loop over colatitude. 2D models are on the equatorial plane
         do i3 = 1,n3
            x3 = pi/2.d0
            if ( dimensions .eq. 3 ) x3 = CompDom%mx3min + x3stp * ( i3 - 0.5d0 )

            ! Number of aggregates along the longitude, and their distance in radians
            n1 = floor( ( CompDom%mx1max - CompDom%mx1min ) * x2 * dsin(x3) / CompDom%mx1stp )
            x1stp = ( CompDom%mx1max - CompDom%mx1min ) / real(n1)

            ! Loop over longitude
            do i1 = 1,n1
               x1 = CompDom%mx1min + x1stp * ( i1 - 0.5d0 )
               call add
            end do

         end do

      end do

   endif

   contains

      ! Aggregate with coordinates x1,x2,x3
      subroutine add

      allmrk = allmrk + 1
      if ( MrkRank(allmrk) .ne. infoMPI%rankMPI ) return
      Ranknnmrk = Ranknnmrk + 1
      if ( fill ) then
         mrkglo(Ranknnmrk) = allmrk
         mrkx(:,Ranknnmrk) = (/ x1,x2,x3 /)
      endif

      end subroutine add

   end subroutine MrkLoop

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: GetCoord
   !
   !> @brief Coordinates of the aggregates of this rank at the start of the calculation
   !--------------------------------------------------------------------------------------

   subroutine GetCoord(innmrk,outmx1,outmx2,outmx3)

   implicit none

   ! Input variables
   integer, intent(in) :: innmrk

   ! Output variables
   real(kind=double), intent(out) :: outmx1(innmrk)
   real(kind=double), intent(out) :: outmx2(innmrk)
   real(kind=double), intent(out) :: outmx3(innmrk)

   ! Check nnmrk
   if ( innmrk .ne. Ranknnmrk ) then
      write(*,'(a,i5)') "*** ERROR in GetCoord : innmrk /= Ranknnmrk",infoMPI%rankMPI
      stop
   endif

   outmx1 = mrkx(1,:)
   outmx2 = mrkx(2,:)
   outmx3 = mrkx(3,:)
   deallocate(mrkx)

   end subroutine GetCoord

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: DistMrkInd
   !
   !> @brief Distributes indeces for Lagrangian nodes (marknum)
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !
   !> @date June 2021
   !--------------------------------------------------------------------------------------
   subroutine DistMrkInd(allmrk)

   implicit none

   ! Input variables
   integer, intent(in) :: allmrk

   ! Local types
   type :: t_list
      integer          :: nterm = 0
      integer          :: lsize = 0
      integer, pointer :: terms(:) => null()
   end type

   ! Local parameters
   integer,           parameter :: size0 = 2
   real(kind=double), parameter :: fac_resize = 1.5d0

   ! Local variables
   ! - local
   integer :: ierr
   integer :: i,j
   ! - infoMPI
   integer :: rankMPI,sizeMPI
   ! - list communication
   integer          :: lsize
   integer          :: dest
   integer          :: nterm
   integer, pointer :: terms(:) => null()
   integer          :: istart
   type(t_list)     :: ind_list(infoMPI%sizeMPI),own_list 
   integer          :: SendNterm,SendAllNterm(infoMPI%sizeMPI),SendNcomm
   integer          :: RecvNterm,RecvAllNterm(infoMPI%sizeMPI),RecvNcomm
   integer, pointer :: SendList(:) => null(),SendOffset(:) => null()
   integer, pointer :: SendComm(:) => null(),SendStatus(:) => null()
   integer, pointer :: RecvList(:) => null(),RecvOffset(:) => null()
   integer, pointer :: RecvComm(:) => null(),RecvStatus(:) => null()

   ! Set handles
   sizeMPI = infoMPI%sizeMPI
   rankMPI = infoMPI%rankMPI

   ! Initialize error flag
   ierr = 0

   ! Allocate poniters to the first global nodes
   allocate(ptnmrk(sizeMPI+1),stat=ierr)
   if ( ierr .ne. 0 ) then
      write(*,'(a,i5)') "*** ERROR in DistMrkInd : allocating ptnnum",rankMPI
      stop
   endif

   ! Retrieve distribution info
   call SetUnk(sizeMPI,allmrk,ptnmrk)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#if defined(DEBUG)
   write(1000000+rankMPI,*)
   write(1000000+rankMPI,'(a,i10)') "allmrk",allmrk
   write(1000000+rankMPI,*)
   write(1000000+rankMPI,'(a)') "ptnmrk"
   do i = 1,sizeMPI
      write(1000000+rankMPI,'(3i10)') i,ptnmrk(i),ptnmrk(i+1)-1
   end do
#endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Initialization
   lsize = max(size0,(ptnmrk(rankMPI+1)-ptnmrk(rankMPI))/size0)

   SendNterm = 0
   do i = 1,sizeMPI
      SendAllNterm(i) = 0
      ind_list(i)%lsize = lsize
      allocate(ind_list(i)%terms(lsize),stat=ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistMrkInd : allocating ind_list",rankMPI
         stop
      endif
   end do
   own_list%lsize = lsize
   allocate(own_list%terms(lsize),stat=ierr)
   if( ierr .ne. 0 ) then
      write(*,'(a,i5)') "*** ERROR in DistMrkInd : allocating own_list",rankMPI
      stop
   endif

   ! Loop over nodes
   SendNcomm = 0
   do i = 1, Ranknnmrk 

      ! Retrieve destination ranks
      dest = 0
      j = 1
      do while ( ptnmrk(j) .le. mrkglo(i) )
         dest = dest + 1
         j = j + 1
      end do

     ! Update lists
     if ( dest .ne. rankMPI ) then
        ! not owned node
        ! update number of communications
        if ( ind_list(dest)%nterm .eq. 0 ) SendNcomm = SendNcomm + 1
        ! update number of terms to communicate
        ind_list(dest)%nterm = ind_list(dest)%nterm + 1
        SendNterm = SendNterm + 1
        ! store term to communicate
        if ( ind_list(dest)%nterm .lt. ind_list(dest)%lsize ) then
           ind_list(dest)%terms(ind_list(dest)%nterm) = i
        else
           lsize = int ( real ( lsize )  * fac_resize )
           ierr = resizei(lsize,ind_list(dest)%terms)
           if( ierr .ne. 0 ) then
              write(*,'(a,i10,i5)') "*** ERROR in DistMrkInd : resizing ind_list",lsize,rankMPI
              stop
           endif
           ind_list(dest)%lsize = lsize
           ind_list(dest)%terms(ind_list(dest)%nterm) = i
        endif
     else
        ! owned node
        own_list%nterm = own_list%nterm + 1
        if ( own_list%nterm .lt. own_list%lsize ) then
           own_list%terms(own_list%nterm) = i
        else
           lsize = int ( real ( lsize )  * fac_resize )
           ierr = resizei(lsize,own_list%terms)
           if( ierr .ne. 0 ) then
              write(*,'(a,i5)') "*** ERROR in DistMrkInd : resizeing own_list",rankMPI
              stop
           endif
           own_list%lsize = lsize
           own_list%terms(own_list%nterm) = i
        endif
     endif

   ! end loop over nodes
   end do
 
   ! Set-up sending buffer and remove lists
   if ( SendNcomm .gt. 0 ) then
      allocate(SendList(SendNterm),SendOffset(SendNcomm+1),                                  &
      &        SendComm(SendNcomm),SendStatus(SendNcomm),stat=ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistNodInd : allocating Send scratches",rankMPI
         stop
      endif
      SendNcomm = 0
      SendOffset(1) = 1
      istart = 1
      do i = 1,sizeMPI
         nterm =  ind_list(i)%nterm
         terms => ind_list(i)%terms
         do j = 1,nterm
            SendList(istart) = mrkglo(terms(j))
            istart = istart + 1
         end do
         SendAllNterm(i) = nterm
         if( nterm .gt. 0 )then
            SendNcomm = SendNcomm + 1
            SendComm(SendNcomm) = i
            SendOffset(SendNcomm+1) = SendOffset(SendNcomm) + nterm
         endif
         ind_list(i)%nterm = 0
         deallocate(ind_list(i)%terms,stat=ierr)
         if( ierr .ne. 0 ) then
            write(*,'(a,i5)') "*** ERROR in DistNodInd : deallocating ind_list",rankMPI
            stop
         endif
      end do
   else
      do i = 1,sizeMPI
         deallocate(ind_list(i)%terms,stat=ierr)
         if( ierr .ne. 0 ) then
            write(*,'(a,i5)') "*** ERROR in DistNodInd : deallocating ind_list",rankMPI
            stop
         endif
      end do
   endif
 
   ! Scatter sizes and set-up receiving buffers
   RecvNterm = 0
   RecvNcomm = 0
   do i = 1,sizeMPI
      call MPI_scatter(SendAllNterm,1,MPI_INTEGER,RecvAllNterm(i),1,MPI_INTEGER,i-1,         &
      &                MPI_COMM_WORLD,ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistNodInd : scattering sizes",rankMPI
         stop
      endif
       RecvNterm = RecvNterm + RecvAllNterm(i)
       if ( RecvAllNterm(i) .gt. 0 ) RecvNcomm = RecvNcomm + 1
   end do
   if ( RecvNcomm .gt. 0 ) then
      allocate(RecvList(RecvNterm),RecvOffset(RecvNcomm+1),                                  &
      &        RecvComm(RecvNcomm),RecvStatus(RecvNcomm),stat=ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistNodInd : allocating Recv scratches",rankMPI
         stop
      endif
      RecvNcomm = 0
      RecvOffset(1) = 1
      do i = 1,sizeMPI
         if ( RecvAllNterm(i) .gt. 0 ) then
            RecvNcomm = RecvNcomm + 1
            RecvComm(RecvNcomm) = i
            RecvOffset(RecvNcomm+1) = RecvOffset(RecvNcomm) + RecvAllNterm(i)
         endif
      end do
   endif

   ! Store ditribution communications
   DistMrk%SendNcomm  =  SendNcomm
   DistMrk%SendList   => SendList
   DistMrk%SendOffset => SendOffset
   DistMrk%SendComm   => SendComm
   DistMrk%SendStatus => SendStatus
   DistMrk%RecvNcomm  =  RecvNcomm
   DistMrk%RecvList   => RecvList
   DistMrk%RecvOffset => RecvOffset
   DistMrk%RecvComm   => RecvComm
   DistMrk%RecvStatus => RecvStatus

   ! Start communicating list
   call StartDistList(1,DistMrk)

   ! Copy own data into the GS data structure
   nnmrk = own_list%nterm + RecvNterm
   allocate(indglomrk(nnmrk),stat=ierr)
   if (ierr .ne. 0) then
      write(*,'(a,i5)') "*** ERROR in DistMrkInd : allocating indglomrk",rankMPI
      stop
   else
      terms => own_list%terms
      do i = 1,own_list%nterm
         indglomrk(i) = mrkglo(terms(i))
      end do
      deallocate(own_list%terms,stat=ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistMrkInd : deallocating own_list",rankMPI
         stop
      endif
   endif
 
   ! Wait end of Recv communications
   call WaitRecvComm(DistMrk)

   ! Copy received list into the GS data structure
   istart = own_list%nterm
   do i = 1,RecvNterm
      indglomrk(istart+i) = RecvList(i)
   end do

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#if defined(DEBUG)
   write(1000000+rankMPI,*)
   write(1000000+rankMPI,'(a)') "indglomrk"
   write(1000000+rankMPI,'(i10)') nnmrk
   do i = 1,nnmrk
      write(1000000+rankMPI,'(2i10)') i,indglomrk(i)
   end do
#endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Wait end of send communications
   call WaitSendComm(DistMrk)
 
   end subroutine DistMrkInd

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: DistMrkValR
   !
   !> @brief Distributes real values for lagrangian nodes
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !     
   !> @date June 2021
   !--------------------------------------------------------------------------------------
   subroutine DistMrkValR(n1,n2,valI,valO)

   implicit none

   ! Input variables
   integer,           intent(in) :: n1
   integer,           intent(in) :: n2
   real(kind=double), intent(in) :: valI(n1,n2,Ranknnmrk)
    
   ! Output variables
   real(kind=double), intent(out) :: valO(n1,n2,nnmrk)
    
   ! Local variables
   ! - local 
   integer                        :: ierr
   integer                        :: i,ii,j,j1,j2,k,kk,kkk
   integer                        :: istr,iend
   real(kind=double), allocatable :: valscr(:)
#if defined(DEBUG)
   integer :: errMPI
#endif
   ! - infoMPI
   integer :: rankMPI,sizeMPI
   ! - list communication
   integer                        :: nown
   integer                        :: dest
   integer                        :: SendNterm,SendNcomm
   integer,           pointer     :: SendComm(:),SendOffset(:)
   integer                        :: RecvNterm,RecvNcomm
   integer,           pointer     :: RecvOffset(:)
   real(kind=double), pointer     :: SendSCR(:) => null()
   integer,           allocatable :: nterm(:)

   ! Set handles
   rankMPI       =  infoMPI%rankMPI
   sizeMPI       =  infoMPI%sizeMPI
   SendNcomm     =  DistMrk%SendNcomm
   SendComm      => DistMrk%SendComm
   SendOffset    => DistMrk%SendOffset
   RecvNcomm     =  DistMrk%RecvNcomm
   RecvOffset    => DistMrk%RecvOffset

   ! No communications
   if ( sizeMPI .eq. 1 .and. Ranknnmrk .ne. nnmrk ) then
      write(*,'(a,i5)') "*** ERROR in DistMrkValR : sizeMPI == 1 and Ranknnmrk /= nnmrk ",rankMPI
      stop
   endif
   if ( sizeMPI .eq. 1 ) then
      do i = 1,nnmrk
         do j2 = 1,n2
            do j1 = 1,n1
               valO(j1,j2,i) = valI(j1,j2,i) 
            end do
         end do
      end do
      return
   endif

   ! Allocate receiving scratch
   allocate(valscr(n1*n2*nnmrk),stat=ierr)
   if (ierr .ne. 0) then
      write(*,'(a,i5)') "*** ERROR in DistMrkValR : allocating valscr",rankMPI
      stop
   endif

   ! Allocate sending scratch
   SendNterm = 0
   if ( SendNcomm .gt. 0 ) then
      SendNterm = SendOffset(SendNcomm+1)-SendOffset(1)
      allocate(SendSCR(n1*n2*SendNterm),nterm(SendNcomm),stat=ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistMrkValR : allocating sending scratches",rankMPI
         return
      endif
   endif

   ! Loop over nodes
   nown = 0
   do i = 1,SendNcomm
      nterm(i) = 0
   end do
   do i = 1,Ranknnmrk

      ! Retrieve destination ranks
      dest = 0
      j = 1
      do while ( ptnmrk(j) .le. mrkglo(i) )
         dest = dest + 1
         j = j + 1
      end do

      ! Update lists
      if ( dest .ne. rankMPI ) then
         ! not owned node
         ! store value to communicate
         k = binsearch(dest,SendNcomm,SendComm)
         nterm(k) = nterm(k) + 1
         kk = (SendOffset(k)-1+nterm(k)-1)*n1*n2
         kkk = 0
         do j2 = 1,n2
            do j1 = 1,n1
               kkk = kkk + 1
               SendSCR(kk+kkk) = valI(j1,j2,i)
            end do
         end do
      else
         ! owned node
         ! store owned value
         nown = nown + 1
         kk = (nown-1)*n1*n2
         kkk = 0
         do j2 = 1,n2
            do j1 = 1,n1
               kkk = kkk + 1
               valscr(kk+kkk) = valI(j1,j2,i)
            end do
         end do
      endif

   ! end loop over nodes
   end do

   ! Start communicationg values
   RecvNterm = 0
   if ( RecvNcomm .gt. 0 ) then
      RecvNterm = RecvOffset(RecvNcomm+1)-RecvOffset(1)
   endif
   istr = nown*n1*n2+1
   iend = n1*n2*nnmrk 
   call StartDistValueR(n1*n2,SendNterm,SendSCR,RecvNterm,valscr(istr:iend),DistMrk)

   ! Wait end of communications and remove sending buffer
   call WaitRecvComm(DistMrk)
   call WaitSendComm(DistMrk)
   if ( SendNcomm .gt. 0 ) then
      deallocate(SendSCR,nterm,stat=ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistMrkValR : deallocating sending scratches",rankMPI
         stop
      endif
   endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#if defined(DEBUG)
   write(1000000+rankMPI,*)
   write(1000000+rankMPI,'(a)') "valscr"
   write(1000000+rankMPI,'(i10)') nnmrk
   do i = 1,nnmrk
      kk = (i-1)*n1*n2
      kkk = 0
      do j2 = 1,n1
         do j1 = 1,n1
            kkk = kkk + 1
            write(1000000+rankMPI,'(3i10,e25.11)') i,j2,j1,valscr(kk+kkk)
         end do
      end do
   end do
#endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Sorting
   do i = 1,nnmrk
      ii = indglomrk(i) - ptnmrk(rankMPI) + 1
      kk = (i-1)*n1*n2
      kkk = 0
      do j2 = 1,n2
         do j1 = 1,n1
            kkk = kkk + 1
            valO(j1,j2,ii) = valscr(kk+kkk) 
         end do
      end do
   end do

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#if defined(DEBUG)
   write(1000000+rankMPI,*)
   write(1000000+rankMPI,'(a)') "valO"
   write(1000000+rankMPI,'(i10)') nnmrk
   do i = 1,nnmrk
      do j2 = 1,n2
         do j1 = 1,n1
            write(1000000+rankMPI,'(3i10,e25.11)') i,j2,j1,valO(j1,j2,i)
         end do
      end do
   end do
#endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#if defined(DEBUG)
   do ii = 1,sizeMPI
      if ( ii .eq. rankMPI) then
         ! open file
         if ( rankMPI .eq. 1 ) then
            open(1000000,file="DEBUG",status='replace')
         else
            open(1000000,file="DEBUG",status='old',position='append')
         endif
         do i = 1,nnmrk
            do j2 = 1,n2
               do j1 = 1,n1
!                 write(1000000,'(5i10,e25.11)') i+ptnmrk(ii)-1,ii,i,j2,j1,valO(j1,j2,i) 
                  write(1000000,'(3i10,e25.11)') i+ptnmrk(ii)-1,j2,j1,valO(j1,j2,i) 
               end do
            end do
         end do
         close(1000000)
      endif
      call MPI_Barrier(MPI_COMM_WORLD,errMPI)
   end do
#endif
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Deallocate receiving scratch
   deallocate(valscr,stat=ierr)
   if (ierr .ne. 0) then
      write(*,'(a,i5)') "*** ERROR in DistMrkValR : deallocating valscr",rankMPI
      stop
   endif

   end subroutine DistMrkValR

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: DistMrkValI
   !
   !> @brief Distributes integer values for lagrangian nodes
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !     
   !> @date June 2021
   !--------------------------------------------------------------------------------------
   subroutine DistMrkValI(n1,n2,valI,valO)

   implicit none

   ! Input variables
   integer, intent(in) :: n1
   integer, intent(in) :: n2
   integer, intent(in) :: valI(n1,n2,Ranknnmrk)
    
   ! Output variables
   integer, intent(out) :: valO(n1,n2,nnmrk)
    
   ! Local variables
   ! - local 
   integer              :: ierr
   integer              :: i,ii,j,j1,j2,k,kk,kkk
   integer              :: istr,iend
   integer, allocatable :: valscr(:)
   ! - infoMPI
   integer :: rankMPI,sizeMPI
   ! - list communication
   integer              :: nown
   integer              :: dest
   integer              :: SendNterm,SendNcomm
   integer, pointer     :: SendComm(:),SendOffset(:)
   integer              :: RecvNterm,RecvNcomm
   integer, pointer     :: RecvOffset(:)
   integer, pointer     :: SendSCR(:) => null()
   integer, allocatable :: nterm(:)

   ! Set handles
   rankMPI       =  infoMPI%rankMPI
   sizeMPI       =  infoMPI%sizeMPI
   SendNcomm     =  DistMrk%SendNcomm
   SendComm      => DistMrk%SendComm
   SendOffset    => DistMrk%SendOffset
   RecvNcomm     =  DistMrk%RecvNcomm
   RecvOffset    => DistMrk%RecvOffset

   ! No communications
   if ( sizeMPI .eq. 1 .and. Ranknnmrk .ne. nnmrk ) then
      write(*,'(a,i5)') "*** ERROR in DistMrkValI : sizeMPI == 1 and Ranknnmrk /= nnmrk ",rankMPI
      stop
   endif
   if ( sizeMPI .eq. 1 ) then
      do i = 1,nnmrk
         do j2 = 1,n2
            do j1 = 1,n1
               valO(j1,j2,i) = valI(j1,j2,i) 
            end do
         end do
      end do
      return
   endif

   ! Allocate receiving scratch
   allocate(valscr(n1*n2*nnmrk),stat=ierr)
   if (ierr .ne. 0) then
      write(*,'(a,i5)') "*** ERROR in DistMrkValI : allocating valscr",rankMPI
      stop
   endif

   ! Allocate sending scratch
   SendNterm = 0
   if ( SendNcomm .gt. 0 ) then
      SendNterm = SendOffset(SendNcomm+1)-SendOffset(1)
      allocate(SendSCR(n1*n2*SendNterm),nterm(SendNcomm),stat=ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistMrkValI : allocating sending scratches",rankMPI
         return
      endif
   endif

   ! Loop over nodes
   nown = 0
   do i = 1,SendNcomm
      nterm(i) = 0
   end do
   do i = 1,Ranknnmrk

      ! Retrieve destination ranks
      dest = 0
      j = 1
      do while ( ptnmrk(j) .le. mrkglo(i) )
         dest = dest + 1
         j = j + 1
      end do

      ! Update lists
      if ( dest .ne. rankMPI ) then
         ! not owned node
         ! store value to communicate
         k = binsearch(dest,SendNcomm,SendComm)
         nterm(k) = nterm(k) + 1
         kk = (SendOffset(k)-1+nterm(k)-1)*n1*n2
         kkk = 0
         do j2 = 1,n2
            do j1 = 1,n1
               kkk = kkk + 1
               SendSCR(kk+kkk) = valI(j1,j2,i)
            end do
         end do
      else
         ! owned node
         ! store owned value
         nown = nown + 1
         kk = (nown-1)*n1*n2
         kkk = 0
         do j2 = 1,n2
            do j1 = 1,n1
               kkk = kkk + 1
               valscr(kk+kkk) = valI(j1,j2,i)
            end do
         end do
      endif

   ! end loop over nodes
   end do

   ! Start communicationg values
   RecvNterm = 0
   if ( RecvNcomm .gt. 0 ) then
      RecvNterm = RecvOffset(RecvNcomm+1)-RecvOffset(1)
   endif
   istr = nown*n1*n2+1
   iend = n1*n2*nnmrk 
   call StartDistValueI(n1*n2,SendNterm,SendSCR,RecvNterm,valscr(istr:iend),DistMrk)

   ! Wait end of communications and remove sending buffer
   call WaitRecvComm(DistMrk)
   call WaitSendComm(DistMrk)
   if ( SendNcomm .gt. 0 ) then
      deallocate(SendSCR,nterm,stat=ierr)
      if( ierr .ne. 0 ) then
         write(*,'(a,i5)') "*** ERROR in DistMrkValI : deallocating sending scratches",rankMPI
         stop
      endif
   endif

   ! Sorting
   do i = 1,nnmrk
      ii = indglomrk(i) - ptnmrk(rankMPI) + 1
      kk = (i-1)*n1*n2
      kkk = 0
      do j2 = 1,n2
         do j1 = 1,n1
            kkk = kkk + 1
            valO(j1,j2,ii) = valscr(kk+kkk) 
         end do
      end do
   end do

   ! Deallocate receiving scratch
   deallocate(valscr,stat=ierr)
   if (ierr .ne. 0) then
      write(*,'(a,i5)') "*** ERROR in DistMrkValI : deallocating valscr",rankMPI
      stop
   endif

   end subroutine DistMrkValI

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: DistInfo
   !
   !> @brief Computes distribution info
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !
   !> @date June 2021
   !--------------------------------------------------------------------------------------

   subroutine DistInfo(sizeMPI,nUnk,res,blksize)

   implicit none

   ! Input variables
   integer, intent(in) :: sizeMPI
   integer, intent(in) :: nUnk

   ! Output variables
   integer, intent(out) :: res
   integer, intent(out) :: blksize

   res = mod(nUnk,sizeMPI)
   blksize = nUnk/sizeMPI + 1

   end subroutine DistInfo

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! SUBROUTINE: SetUnk
   !
   !> @brief Sets pointer to the first unknown for each MPI process
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !
   !> @date June 2021
   !--------------------------------------------------------------------------------------

   subroutine SetUnk(sizeMPI,nUnk,ptUnk)

   implicit none

   ! Input variables
   integer, intent(in) :: sizeMPI
   integer, intent(in) :: nUnk

   ! Output variables
   integer, intent(out) :: ptUnk(sizeMPI+1)

   ! Local variables
   integer :: i
   integer :: res,blksize

   ! Retrieve distribution info
   call DistInfo(sizeMPI,nUnk,res,blksize)

   ! Set pointers to the first unknown
   ptUnk(1) = 1
   do i = 1,res
      ptUnk(i+1) = ptUnk(i) + blksize
   end do
   blksize = blksize - 1
   do i = res+1,sizeMPI
     ptUnk(i+1) = ptUnk(i) + blksize
   end do

   end subroutine SetUnk

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! FUNCION: resizei 
   !
   !> @brief Resizes an integer array
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !
   !> @date June 2021
   !--------------------------------------------------------------------------------------
   function resizei(n,vec) result(info)

   implicit none

   !Input variables
   integer,          intent(in)    :: n
   integer, pointer, intent(inout) :: vec(:)

   ! Output variables
   integer :: info

   ! Local variables
   integer          :: n_old,i
   integer, pointer :: tmp(:),tmp1(:)

   info = 0
   n_old = size(vec)
   if (n_old .ne. n) then
      ! Allocate a temporary array
      allocate(tmp(n),stat=info)
      if (info.ne.0) then
         return
      endif
      ! Swap pointers
      tmp1 => vec
      vec  => tmp
      ! Copy old entries in the new array
      do i = 1,min(n,n_old)
         vec(i) = tmp1(i)
      end do
      ! Deallocate old array
      deallocate(tmp1,stat=info)
      tmp => null()
   endif

   end function resizei

!-----------------------------------------------------------------------------------------

   !--------------------------------------------------------------------------------------
   ! FUNCION: binsearch
   !
   !> @brief Retrieves the position of a term in a sorted list
   !
   !> @author Giovanni Isotton
   !
   !> @version 1.0
   !
   !> @date June 2021
   !--------------------------------------------------------------------------------------
   function binsearch(ii,n,v) result(ipos)

   implicit none

   integer, intent(in) :: ii,n,v(n)
   integer             :: ipos
   integer             :: istart,iend,imid

   ! Initialization
   ipos = 0
   istart = 1
   iend = n

   ! Check if ii is into the bounds
   if ((ii .lt. v(istart)) .or. (ii .gt. v(iend)) ) return

   do while (iend - istart .gt. 1)
      imid = (istart + iend) / 2
      if (v(imid) .gt. ii) then
         iend = imid
      else
         istart = imid
      endif
   enddo

   ! Check last two positions
   if (v(istart) .eq. ii) ipos = istart
   if (v(iend)   .eq. ii) ipos = iend

   end function binsearch

!-----------------------------------------------------------------------------------------

end module class_DistGrid
