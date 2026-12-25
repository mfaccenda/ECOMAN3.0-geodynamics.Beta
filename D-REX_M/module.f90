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

   MODULE comvar

   USE fabric_kind, ONLY : wk

   ! MPI proc distribution along axis
   integer :: nproc1,nproc2,nproc3

   !! interval of calculation of the LPO in time      
   INTEGER :: Tinit, Tstep, Tend, OutputStep, tnum, numdt, nt
   INTEGER :: ncyctot,ncycmax !26062024
   ! time step and file number
   DOUBLE PRECISION :: dt,timesum,dt0,timesum0,timemax,pi,deg2rad,strainmax
   CHARACTER (3) :: dt_to_str
   ! Operating modes
   INTEGER :: texmod,drexlpoinitmod,fsemod,ptmod,fractdislmod,fabrictransformmod,uppermantlemod,eosmod,fossilfabric
   ! ODFTEX parameters and variables
   INTEGER :: nbox3,nbox,nboxnum

!!! Density thermodynamic database
   
   INTEGER :: tknum,pbnum
   DOUBLE PRECISION :: tkmin,pbmin,tkstp,pbstp
   DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: td_rho,td_vp,td_vs

!!! Eulerian grid points - Velocity field - Temperature - Pressure - Fraction of dislocation creep

   INTEGER :: dimensions,cartspher,basicstag,x1periodic,x2periodic,x3periodic,yinyang
   INTEGER :: nx1, nx2, nx3 !! grid size in X1 and X2 direction
   INTEGER :: nodenum !! number of Eulerian grid nodes       
   DOUBLE PRECISION :: x1min,x2min,x3min     
   DOUBLE PRECISION :: x1max,x2max,x3max     
   DOUBLE PRECISION :: x1stp,x2stp,x3stp     

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: X1,X2,X3
   ! X,Y grid points coordinate

   DOUBLE PRECISION, DIMENSION(:,:,:,:,:), ALLOCATABLE :: Ui,Ux
   ! velocity vector - U1(x1,x2,x3)=Ui(1,x1,x2,x3)

   DOUBLE PRECISION, DIMENSION(:,:,:,:,:,:), ALLOCATABLE :: Dij
   ! velocity gradient tensor - D11(x1,x2,x3)=Dij(1,1,x1,x2,x3)

   DOUBLE PRECISION, DIMENSION(:,:,:,:), ALLOCATABLE :: Tk,Pa,Fd
   ! temperature, pressure, fraction of dislocation creep

!!! Lagrangian grid - crystal aggregates   

   INTEGER :: marknum,marknumtot
   DOUBLE PRECISION :: mx1min,mx2min,mx3min     
   DOUBLE PRECISION :: mx1max,mx2max,mx3max     
   DOUBLE PRECISION :: mx1stp,mx2stp,mx3stp 
   DOUBLE PRECISION :: mx1minfab,mx1maxfab,mx2minfab,mx2maxfab,mx3minfab,mx3maxfab !! X1-X2-X3 range for setting fossil fabric

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: mx1,mx2,mx3
   REAL(4), DIMENSION(:,:,:), ALLOCATABLE :: mx123 !26062024
   ! trajmode = 1: mx123 contains only the final position. The displacements during each cycle are stored in mdx as
   !               2 byte integers, in units of x1stp/2^14, etc. ; ipos = present position in the same units
   ! trajmode = 0: mx123 contains the position at each cycle (always used for yin-yang grids)
   INTEGER :: trajmode
   INTEGER(2), DIMENSION(:,:,:), ALLOCATABLE :: mdx
   INTEGER(8), DIMENSION(:,:), ALLOCATABLE :: ipos
   INTEGER(1), DIMENSION(:,:,:), ALLOCATABLE :: mrtYY !26062024
   INTEGER(1), DIMENSION(:), ALLOCATABLE :: mdb !26062024
   ! X,Y grid points coordinates 

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: rho,max_strain!,time_max_strain
   ! density, cumulative maximum strain

   INTEGER, DIMENSION(:), ALLOCATABLE :: rocktype,mYY
   ! rocktype        

   DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: Fij
   ! finite strain tensor - F11(marknum)=Fij(1,1,marknum)

!!! Rock properties

   DOUBLE PRECISION, DIMENSION(5) :: Xol,stressexp,lambda,Mob,chi,fractdislrock,minx2,maxx2
   DOUBLE PRECISION, DIMENSION(5,12) :: tau
   INTEGER, DIMENSION(5,2) :: single_crystal_elastic_db
   ! Xol = fraction of anisotropic phase in the aggregate
   ! stressexp = stress exponent for non-Newtonian behavior
   ! lambda = nucleation parameter
   ! Mob = grain mobility
   ! threshold volume fraction for activation of grain boundary sliding
   ! tau = RSS for the slip systems of mineral phases

!!! LPO calculation

   INTEGER, PARAMETER :: tpad = 16
   ! distance between threads in l,e,epsnot (each thread has its own cache lines)

   DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: l,e
   ! local velocity gradient tensor and strain rate tensor

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: epsnot
   ! reference strain rate

!!! Dynamic recrystallization
   
   INTEGER :: size3, size ! size = size3^3
   ! number of points in the (metric) Eulerian space

   DOUBLE PRECISION, DIMENSION(3,3,3) :: alt ! \epsilon_{ijk} tensor
   DOUBLE PRECISION, DIMENSION(3,3) :: del ! \delta_{ij} tensor
   INTEGER, DIMENSION(3,3) :: ijkl ! tensor of indices to form Cijkl from Sij
   INTEGER, DIMENSION(6) :: l1,l2 ! tensot of indices to form Sij from Cijkl

   ! volume fractions and orientations of the crystals are in module fabstore (fabric.f90)

   DOUBLE PRECISION, DIMENSION(:,:,:),   ALLOCATABLE :: acs0
!   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: f1_ol,f1_opx
   REAL(wk), DIMENSION(:,:,:,:), ALLOCATABLE :: pham,tham,psam,fm,fm_nodrx ! (nbox,nbox,nbox,marknum)
   DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: pha0,tha0,psa0,f0
   !! matrix of direction cosine

!!! Output

!!! Elastic tensor 

   DOUBLE PRECISION, DIMENSION(20,6,6) :: S0,dS0dp,dS0dp2,dS0dt,dS0dpt
   DOUBLE PRECISION, DIMENSION(6,6) :: dS0dp5,dS0dt5,mandel_scale
   DOUBLE PRECISION :: fractvoigt
   ! stiffness matrix

   END MODULE comvar

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

