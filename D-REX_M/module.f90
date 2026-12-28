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

   !! interval of calculation of the LPO in time      
   INTEGER :: Tinit, Tstep, Tend, OutputStep, nt
   INTEGER :: fieldtype ! 1 = instantaneous fields; 2 = averaged fields. See timeinterp.f90
   ! timestep and time of the output, duration of steady-state flow
   DOUBLE PRECISION :: dt,timesum,timemax,pi,deg2rad,strainmax
   ! Operating modes
   INTEGER :: texmod,drexlpoinitmod,fsemod,ptmod,fractdislmod,fabrictransformmod,uppermantlemod,eosmod,fossilfabric

!!! Density thermodynamic database
   
   INTEGER :: tknum,pbnum
   DOUBLE PRECISION :: tkmin,pbmin,tkstp,pbstp
   DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: td_rho,td_vp,td_vs

!!! Eulerian grid points (velocity, temperature, etc. are in timeinterp.f90)

   INTEGER :: dimensions,cartspher,basicstag,x1periodic,x2periodic,x3periodic,yinyang
   INTEGER :: nx1, nx2, nx3 !! grid size in X1 and X2 direction
   INTEGER :: nodenum !! number of Eulerian grid nodes       
   DOUBLE PRECISION :: x1min,x2min,x3min     
   DOUBLE PRECISION :: x1max,x2max,x3max     
   DOUBLE PRECISION :: x1stp,x2stp,x3stp !! average grid spacing

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: X1,X2,X3
   ! X,Y grid points coordinate

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: dX1,dX2,dX3
   ! size of the cells: dX1(i1) = X1(i1+1)-X1(i1)

!!! Lagrangian grid - crystal aggregates   

   INTEGER :: marknum,marknumtot
   DOUBLE PRECISION :: mx1min,mx2min,mx3min     
   DOUBLE PRECISION :: mx1max,mx2max,mx3max     
   DOUBLE PRECISION :: mx1stp,mx2stp,mx3stp 
   DOUBLE PRECISION :: mx1minfab,mx1maxfab,mx2minfab,mx2maxfab,mx3minfab,mx3maxfab !! X1-X2-X3 range for setting fossil fabric

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: mx1,mx2,mx3
   INTEGER(1), DIMENSION(:), ALLOCATABLE :: mdb !26062024
   ! position, thermodynamic database

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: max_strain
   ! strain by dislocation creep from the present time to the end of the run

   INTEGER, DIMENSION(:), ALLOCATABLE :: rocktype,mYY
   ! rocktype (see pathline.f90), grid (1 = Yin, 2 = Yang)

   DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: Fij
   ! finite strain tensor - F11(marknum)=Fij(1,1,marknum)

   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: rho,Tsave,Psave
   ! density (kg/m^3), temperature (K), pressure (GPa) at the time of the output

   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Xsave
   ! 21 elastic moduli (GPa) at the time of the output

   ! The arrays above contain the aggregates at the time of the output. State of all the aggregates at the end of the interval of
   ! each file, except the last one, found by the backward run (see get_state in D-REX_M.f90)
   REAL(4), DIMENSION(:,:,:), ALLOCATABLE :: filex       ! position and max_strain
   INTEGER(1), DIMENSION(:,:,:), ALLOCATABLE :: filert   ! rocktype and grid

   ! State at the end of the run: final position
   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: endx
   INTEGER(1), DIMENSION(:,:), ALLOCATABLE :: endrt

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

!!! Dynamic recrystallization
   
   INTEGER :: size3, size ! size = size3^3
   ! number of points in the (metric) Eulerian space

   ! volume fractions and orientations of the crystals are in modules fabstore (fabric.f90) and odfstore (odfdrx.f90)

   DOUBLE PRECISION, DIMENSION(:,:,:),   ALLOCATABLE :: acs0
   !! matrix of direction cosine

   DOUBLE PRECISION, DIMENSION(:,:,:),   ALLOCATABLE :: fosacs1,fosacs2
   DOUBLE PRECISION, DIMENSION(:),       ALLOCATABLE :: fosodf1,fosodf2
   DOUBLE PRECISION, DIMENSION(3,3) :: fosfse
   ! fossil fabric: orientations and volume fractions of the crystals of the main and minor phase, finite strain tensor

!!! Elastic tensor 

   DOUBLE PRECISION, DIMENSION(20,6,6) :: S0,dS0dp,dS0dp2,dS0dt,dS0dpt
   DOUBLE PRECISION, DIMENSION(6,6) :: dS0dp5,dS0dt5,mandel_scale
   DOUBLE PRECISION :: fractvoigt
   ! stiffness matrix

   END MODULE comvar

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

