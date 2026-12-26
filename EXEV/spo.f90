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


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!   Read input file spo_input.dat and allocate matrices    !!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE initspo

   USE comvar
   USE omp_lib
   
   INTEGER :: ii,jj,kk,ll,j1,j2,rt,nt

   OPEN(15,file='spo_input.dat')

!!! Read input values for SPO model       

   !Grain-scale / rock-scale SPO
   call read_par_int(15,spograinmod)
   call read_par_int(15,sporockmod)
   call read_par_double(15,volfractrock(1))
   call read_par_double(15,volfractrock(2))
   call read_par_double(15,volfractrock(3))
   call read_par_double(15,volfractrock(4))
   call read_par_double(15,volfractrock(5))

   !Porosity from geodynamic model
   call read_par_int(15,meltspomod)
   call read_par_char(15,meltfilename)

   !Constant Cij
   call read_par_double6(15,Cback(1,1:6))
   call read_par_double6(15,Cback(2,1:6))
   call read_par_double6(15,Cback(3,1:6))
   call read_par_double6(15,Cback(4,1:6))
   call read_par_double6(15,Cback(5,1:6))
   call read_par_double6(15,Cback(6,1:6))
   call read_par_double(15,ro_back)
   call read_par_double6(15,Cinc(1,1:6))
   call read_par_double6(15,Cinc(2,1:6))
   call read_par_double6(15,Cinc(3,1:6))
   call read_par_double6(15,Cinc(4,1:6))
   call read_par_double6(15,Cinc(5,1:6))
   call read_par_double6(15,Cinc(6,1:6))
   call read_par_double(15,ro_incl)

   !DEM parameter
   call read_par_double(15,esa(1))
   call read_par_double(15,esa(2))
   call read_par_double(15,esa(3))
   call read_par_double(15,Vmax)   
   call read_par_double(15,Vstp)   

   !Angle between SPO fabric and max FSE or max compression
   call read_par_double(15,phi_spo)

   if(spomod > 0) then

      write(*,*)
      write(*,"(a)"),' SPO MODELLING IS ACTIVE'
      write(*,*)
      if(spomod == 1) then
         write(*,"(a,i1,a)"),' spomod :          ',spomod,' --> STILWE'
         write(*,"(a,i1)")  ,' spograinmod :     ',spograinmod
         write(*,"(a,i1)")  ,' sporockmod :      ',sporockmod
      end if
      if(spomod >  1) then
         write(*,"(a,i1,a)"),' spomod :          ',spomod,' --> DEM'
         write(*,"(a,i1)")  ,' meltspomod :      ',meltspomod
      end if
      write(*,"(a,f8.2)")   ,' phi_spo :  ',phi_spo
      write(*,*)

      !Convert degrees to radians
      phi_spo = phi_spo*deg2rad

      !!! STILWE models
      if(spomod == 1 .and. ptmod == 0) then

         write(*,"(a)"),' STILWE with constant Cijs and Vmax from ../VIZTOMO/spo_input.dat'

      else if(spomod == 1 .and. ptmod > 0 .and. spograinmod > 0 .and. sporockmod == 0) then

         write(*,"(a)"),' Grain-scale SPO. LPO fabrics are ignored'
         write(*,"(a)"),' STILWE with isotropic moduli and density from databases f(P,T)'
         write(*,*)
         write(*,"(a)")                         ,' Rock types           :   Dunite Harzb. Pyrol.  MORB  Pyrox.'
         write(*,"(a,f7.2,f7.2,f7.2,f7.2,f7.2)"),' Rock vol. fract. (%) : ',volfractrock

         if(sum(volfractrock) /= 100.0) then
            write(*,*)
            write(*,"(a,f8.2)"),' Sum of rock volume fractions should be 100 (%), but is instead',sum(volfractrock)
            write(*,*)
            stop
         end if

         if(volfractrock(1) > 0) then
            print *,' No grain-scale SPO for dunite as it is made by olivine only' 
            stop
         end if

      else if(spomod == 1 .and. ptmod > 0 .and. spograinmod == 0 .and. sporockmod > 0) then

         write(*,"(a)"),' Rock-scale SPO. LPO fabrics are ignored'
         write(*,"(a)"),' STILWE with isotropic moduli and density from databases f(P,T)'
         write(*,*)
         write(*,"(a)")                         ,' Rock types           :   Dunite Harzb. Pyrol.  MORB  Pyrox.'
         write(*,"(a,f7.2,f7.2,f7.2,f7.2,f7.2)"),' Rock vol. fract. (%) : ',volfractrock

         if(sum(volfractrock) /= 100.0) then
            write(*,*)
            write(*,"(a,f8.2)"),' Sum of rock volume fractions should be 100 (%), but is instead',sum(volfractrock)
            write(*,*)
            stop
         end if

      !!! DEM models
      else if(spomod == 2 .and. meltspomod == 0) then

         write(*,"(a)"),' DEM with constant Cij, ellipsoid shape and Vmax from spo_input.dat'
         write(*,*)
         write(*,'(a,2f10.3)') ' Vamx, Vstp: ',Vmax,Vstp
         write(*,*)
         write(*,'(a,3f10.3)') ' FSE semiaxes max, med, min: ',esa   

      else if(spomod == 2 .and. meltspomod >  0) then

         write(*,"(a)"),' DEM with constant Cij, ellipsoid shape and melt content from geodynamic model'
         write(*,*)
         write(*,'(a,2f10.3)') ' Vamx, Vstp: ',Vmax,Vstp
         write(*,*)
         write(*,'(a,3f10.3)') ' FSE semiaxes max, med, min: ',esa   

      else if(spomod == 3 .and. meltspomod == 0) then

         write(*,"(a)"),' DEM with Cij from LPO for matrix, constant Cij for inclusions, &
                         &ellipsoid shape and Vmax from spo_input.dat'
         write(*,*)
         write(*,'(a,2f10.3)') ' Vmax, Vstp: ',Vmax,Vstp
         write(*,*)
         write(*,'(a,3f10.3)') ' FSE semiaxes max, med, min: ',esa   

      else if(spomod == 3 .and. meltspomod >  0) then

         write(*,"(a)"),' DEM with Cij from LPO for matrix, constant Cij for inclusions, &
                         &ellipsoid shape and melt content from geodynamic model'
         write(*,*)
         write(*,'(a,2f10.3)') ' Vamx, Vstp: ',Vmax,Vstp
         write(*,*)
         write(*,'(a,3f10.3)') ' FSE semiaxes max, med, min: ',esa   

      else

         write(*,"(a)"),'NO allowed SPO model' 
         stop

      end if

      volfractrock = volfractrock / 100.0

      !write(*,*)
      !write(*,"(a)"),'--------------------------------------------------------'

   end if
 
   Is = 0d0 ; kron = 0d0

   !Kronecker delta
   kron(1,1)=1;
   kron(2,2)=1;
   kron(3,3)=1;
   
   !Symmetricic symmetric fourth-rank unit tensor
   DO ii = 1,3; DO jj = 1,3; DO kk = 1,3; DO ll=1,3
      Is(ii,jj,kk,ll) = Is(ii,jj,kk,ll) + 0.5*(kron(ii,kk)*kron(jj,ll)+kron(ii,ll)*kron(jj,kk));
   END DO; END DO; END DO; END DO

   !Directions for the DEM model
   IF(spomod > 1) CALL demdirections

   IF(spomod == 1 .AND. ptmod > 0.AND. (spograinmod > 0 .OR. sporockmod > 0)) THEN

   !P-T grid
   tnum = 85
   pnum=1401
   ptnum = pnum*tnum

   !!! Grain-scale SPO  
   IF(spograinmod > 0) THEN

      numminer(:) = 21
      numminer(2) = 20 !Hartzburgite 

      !!! Load databases for minerals made with HeFESTo (Stixrude & Lithgow-Bertelloni, 2005, 2011, GJI) 
      CALL loadHefestograin

   END IF
   
   !!! Rock-scale SPO  
   IF(sporockmod > 0) THEN

      !!! Load databases for minerals made with HeFESTo (Stixrude & Lithgow-Bertelloni, 2005, 2011, GJI) 
      CALL loadHefestorock

   END IF

   END IF
   
   END SUBROUTINE initspo  

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!  DEM model !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE DEM(Cmat,Vmaxm,Cdem)              

   USE comvar   

   IMPLICIT NONE

   !Cmat = elastic tensor of the matrix (6x6)
   !Cdem = elastic tensor of the composite for volume fractions 0, Vstp, 2*Vstp, etc.

   INTEGER :: ii,jj,kk,ll,cyc,ncyc
   DOUBLE PRECISION :: vol_fract,Vmin,Vmaxm
   DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: Vol
   DOUBLE PRECISION, DIMENSION(6,6) :: Cmat
   DOUBLE PRECISION, DIMENSION(1000,6,6) :: Cdem
   DOUBLE PRECISION, DIMENSION(3,3,3,3) :: c0dem,Cback3,Cinc3,Ctemp,dC1,dC2,dC3,dC4

   Vmin = 0d0
   ncyc=INT((Vmaxm-Vmin)/Vstp+1d-6)+1 !1d-6: 0.3/0.1 = 2.9999999999999996
   ALLOCATE(Vol(ncyc))
   DO ii = 1,ncyc
      Vol(ii) = Vmin + Vstp*(ii-1)
   END DO
       
   !Convert from Voigt notation to 4th order tensor
   DO ii = 1,3; DO jj = 1,3; DO kk = 1,3; DO ll=1,3
      Cback3(ii,jj,kk,ll) = Cmat(ijkl(ii,jj),ijkl(kk,ll))
      Cinc3(ii,jj,kk,ll)  = Cinc(ijkl(ii,jj),ijkl(kk,ll))
   END DO; END DO; END DO; END DO

   DO cyc=1,ncyc

      IF(Vol(cyc) .EQ. 0d0) THEN

         c0dem = Cback3

      ELSE IF(Vol(cyc) .EQ. 1d0) THEN

         c0dem = Cinc3

      ELSE

         vol_fract = log(1d0+Vstp/(1d0-Vol(cyc))) 

         !Calculate symmetrical tensor Green function
         !4th order Runge-Kutta integration scheme    
         Ctemp = c0dem 
         CALL greenfunction(Ctemp,Cinc3,vol_fract,dC1)
         Ctemp = c0dem + 0.5d0*dC1
         CALL greenfunction(Ctemp,Cinc3,vol_fract,dC2)
         Ctemp = c0dem + 0.5d0*dC2
         CALL greenfunction(Ctemp,Cinc3,vol_fract,dC3)
         Ctemp = c0dem + dC3
         CALL greenfunction(Ctemp,Cinc3,vol_fract,dC4)
         
         c0dem = c0dem + (dC1 + 2d0*dC2 + 2d0*dC3 + dC4)/6d0
 
      END IF
        
      !Convert to Voigt notation
      DO ii = 1, 6 ; DO jj = 1 , 6
         Cdem(cyc,ii,jj) = c0dem(l1(ii),l2(ii),l1(jj),l2(jj))
      END DO ; END DO

   END DO 

   DEALLOCATE(Vol)
   
   END SUBROUTINE DEM    

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!  Double index 4th order tensor contraction                       !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE tensorcontraction(A,B,C)

   IMPLICIT NONE

   INTEGER :: ii,jj,kk,ll,mm,nn
   DOUBLE PRECISION, DIMENSION(3,3,3,3) :: A,B,C

   C = 0d0
   DO ii = 1,3; DO jj = 1,3; DO kk = 1,3; DO ll=1,3; DO mm = 1,3; DO nn = 1,3
      C(ii,jj,kk,ll) = C(ii,jj,kk,ll) + A(ii,jj,mm,nn)*B(mm,nn,kk,ll)
   END DO; END DO; END DO; END DO; END DO; END DO

   END SUBROUTINE tensorcontraction
  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!  Green function 4th order tensor                                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE greenfunction(c0dem,Cinc3,vol_fract,dc0dem)

   USE comvar    

   IMPLICIT NONE

   INTEGER :: ii,jj,kk,ll
   DOUBLE PRECISION :: vol_fract             
   DOUBLE PRECISION, DIMENSION(3,3,3,3) :: c0dem,Cinc3,dc0dem,Ai,Ainv,dC,Gs,G,SdC
   DOUBLE PRECISION, DIMENSION(6,6) :: Ai_mandel,Ainv_mandel 
  
   !Calculate interaction tensor
   CALL interactiontensor(c0dem,G)

   ! Symmetric interaction tensor
   Gs = 0d0
   DO ii = 1,3; DO jj = 1,3; DO kk = 1,3; DO ll=1,3
      !Mainprice
      !Gs(ii,kk,jj,ll) = 0.5d0*(G(ii,kk,jj,ll)+G(jj,kk,ii,ll))
      !Hornby
      Gs(ii,jj,kk,ll) = 0.5d0*(G(ii,kk,jj,ll)+G(jj,kk,ii,ll))
   END DO; END DO; END DO; END DO
   
   !Difference in viscous tensor between inclusion and matrix 
   dC = Cinc3 - c0dem

   !Eshelby tensor = S = Jd*T*Cm = Ts*Cm 
   CALL tensorcontraction(Gs,dC,SdC)
   
   !Add symmetric identity 4th-order tensor
   Ai =  Is + SdC

   !Convert Ai to Mandel notation
   DO ii = 1, 6 ; DO jj = 1 , 6
      Ai_mandel(ii,jj) = Ai(l1(ii),l2(ii),l1(jj),l2(jj))*mandel_scale(ii,jj)
   END DO ; END DO
   
   !Invert Ai
   CALL inverse(Ai_mandel,Ainv_mandel,6)

   !Convert from Mandel notation to 4th order tensor
   DO ii = 1 , 3 ; DO jj = 1 , 3 ; DO kk = 1 , 3 ; DO ll = 1 , 3
      Ainv(ii,jj,kk,ll) = Ainv_mandel(ijkl(ii,jj),ijkl(kk,ll))/mandel_scale(ijkl(ii,jj),ijkl(kk,ll))
   END DO ; END DO ; END DO ; END DO
         
   !New composite stiffness tensor
   CALL tensorcontraction(dC,Ainv,dc0dem)
   
   !Multiply by volume fraction increment
   dc0dem = vol_fract*dc0dem

   END SUBROUTINE greenfunction

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Directions used to integrate the interaction tensor of the DEM model   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE demdirections

   !Directions x on a grid of 100 x 200 intervals in colatitude and longitude,
   !divided by the semiaxes of the inclusions (esa). As opposite directions give 
   !the same contribution to the interaction tensor, each pair is taken once,
   !with the sum of the two weights

   USE comvar

   IMPLICIT NONE

   INTEGER, PARAMETER :: n = 100
   INTEGER :: pp,qq,it,ip
   DOUBLE PRECISION, PARAMETER :: stpdem = 3.14159265358979324d0/n
   DOUBLE PRECISION :: x(3),w(n/2,0:2*n-1),SurfArea

   w = 0d0
   !The poles have zero weight
   DO pp = 1,n-1 ; DO qq = 0,2*n-1
      it = pp ; ip = qq
      !Opposite direction in the upper hemisphere
      IF(it > n/2 .OR. (it == n/2 .AND. ip >= n)) THEN
         it = n - it ; ip = MOD(ip + n,2*n)
      END IF
      w(it,ip) = w(it,ip) + sin(stpdem*pp)
   END DO ; END DO
   SurfArea = SUM(w)

   ndem = COUNT(w /= 0d0)
   IF(ALLOCATED(demx)) DEALLOCATE(demx,demw)
   ALLOCATE(demx(ndem,6),demw(ndem,6))

   ndem = 0
   DO it = 1,n/2 ; DO ip = 0,2*n-1
      IF(w(it,ip) /= 0d0) THEN
         ndem = ndem + 1
         x(1) = sin(stpdem*it)*cos(stpdem*ip)/esa(1)
         x(2) = sin(stpdem*it)*sin(stpdem*ip)/esa(2)
         x(3) = cos(stpdem*it)/esa(3)
         demx(ndem,1) = x(1)*x(1) ; demx(ndem,2) = x(2)*x(2) ; demx(ndem,3) = x(3)*x(3)
         demx(ndem,4) = x(2)*x(3) ; demx(ndem,5) = x(1)*x(3) ; demx(ndem,6) = x(1)*x(2)
         demw(ndem,:) = demx(ndem,:)*w(it,ip)/SurfArea
      END IF
   END DO ; END DO

   END SUBROUTINE demdirections

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Interaction tensor of the DEM model                                    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   
   SUBROUTINE interactiontensor(c0dem,G)
   
   USE comvar    

   IMPLICIT NONE

   INTEGER, PARAMETER :: nb = 256 !Directions are processed in blocks of nb
   INTEGER, PARAMETER :: r1(6) = (/1,2,3,2,1,1/), r2(6) = (/1,2,3,3,3,2/)
   INTEGER :: ii,jj,kk,ll,i,i0,n
   DOUBLE PRECISION :: a(6,6),G6(6,6),k1,k2,k3,k4,k5,k6,d,s
   DOUBLE PRECISION :: Kinv(nb,6)
   DOUBLE PRECISION, DIMENSION(3,3,3,3) :: c0dem,G

   !Christoffel stiffness tensor K = a*x (11,22,33,23,13,12)
   DO ii = 1,6
      DO jj = 1,3
         a(ii,jj) = c0dem(r1(ii),jj,r2(ii),jj)
      END DO
      DO jj = 4,6
         a(ii,jj) = c0dem(r1(ii),r1(jj),r2(ii),r2(jj)) + c0dem(r1(ii),r2(jj),r2(ii),r1(jj))
      END DO
   END DO
  
   G6 = 0d0
   DO i0 = 0,ndem-1,nb

      n = MIN(nb,ndem-i0)

      !Find inverse of K
      !$omp simd private(k1,k2,k3,k4,k5,k6,d)
      DO i = 1,n
         k1 = a(1,1)*demx(i0+i,1)+a(1,2)*demx(i0+i,2)+a(1,3)*demx(i0+i,3)+a(1,4)*demx(i0+i,4)+a(1,5)*demx(i0+i,5)+a(1,6)*demx(i0+i,6)
         k2 = a(2,1)*demx(i0+i,1)+a(2,2)*demx(i0+i,2)+a(2,3)*demx(i0+i,3)+a(2,4)*demx(i0+i,4)+a(2,5)*demx(i0+i,5)+a(2,6)*demx(i0+i,6)
         k3 = a(3,1)*demx(i0+i,1)+a(3,2)*demx(i0+i,2)+a(3,3)*demx(i0+i,3)+a(3,4)*demx(i0+i,4)+a(3,5)*demx(i0+i,5)+a(3,6)*demx(i0+i,6)
         k4 = a(4,1)*demx(i0+i,1)+a(4,2)*demx(i0+i,2)+a(4,3)*demx(i0+i,3)+a(4,4)*demx(i0+i,4)+a(4,5)*demx(i0+i,5)+a(4,6)*demx(i0+i,6)
         k5 = a(5,1)*demx(i0+i,1)+a(5,2)*demx(i0+i,2)+a(5,3)*demx(i0+i,3)+a(5,4)*demx(i0+i,4)+a(5,5)*demx(i0+i,5)+a(5,6)*demx(i0+i,6)
         k6 = a(6,1)*demx(i0+i,1)+a(6,2)*demx(i0+i,2)+a(6,3)*demx(i0+i,3)+a(6,4)*demx(i0+i,4)+a(6,5)*demx(i0+i,5)+a(6,6)*demx(i0+i,6)
         d  = 1d0/(k1*(k2*k3 - k4*k4) - k6*(k6*k3 - k4*k5) + k5*(k6*k4 - k2*k5))
         Kinv(i,1) = (k2*k3 - k4*k4)*d
         Kinv(i,2) = (k1*k3 - k5*k5)*d
         Kinv(i,3) = (k1*k2 - k6*k6)*d
         Kinv(i,4) = (k5*k6 - k1*k4)*d
         Kinv(i,5) = (k4*k6 - k2*k5)*d
         Kinv(i,6) = (k4*k5 - k3*k6)*d
      END DO

      DO jj = 1,6 ; DO ii = 1,6
         s = 0d0
         !$omp simd reduction(+:s)
         DO i = 1,n
            s = s + Kinv(i,ii)*demw(i0+i,jj)
         END DO
         G6(ii,jj) = G6(ii,jj) + s
      END DO ; END DO

   END DO

   !Hornby, 1994, Geophysics
   !Mainprice, 2015, Treat. Geophys., has G(ii,kk,jj,ll) instead of G(ii,jj,kk,ll)
   DO ii = 1,3; DO kk = 1,3; DO jj = 1,3; DO ll=1,3
      G(ii,jj,kk,ll) = G6(ijkl(ii,jj),ijkl(kk,ll))
   END DO; END DO; END DO; END DO

   END SUBROUTINE interactiontensor
      
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!  STILWE    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE stilwe(m,mtk1,mpgpa1,C1)              

   USE comvar

   IMPLICIT NONE

   INTEGER :: m,n1,n2
   DOUBLE PRECISION :: mtk1,mpgpa1
   DOUBLE PRECISION :: tmin,tstp,pmin,pstp,ee,nnn
   DOUBLE PRECISION :: A,B,C,F,Lh,N,R,S,T,RRhom
   DOUBLE PRECISION :: A0,A1,A2,A3       
   DOUBLE PRECISION :: B0,B1,B2,B3       
   DOUBLE PRECISION :: CC0,CC1,CC2,CC3       
   DOUBLE PRECISION :: F00,F1,F2,F3       
   DOUBLE PRECISION :: LL0,LL1,LL2,LL3       
   DOUBLE PRECISION :: NN0,NN1,NN2,NN3       
   DOUBLE PRECISION :: RR0,RR1,RR2,RR3       
   DOUBLE PRECISION :: K1,K2,mu1,mu2,lambda1,lambda2
   DOUBLE PRECISION :: theta1,theta2,fract1,fract2
   DOUBLE PRECISION, DIMENSION(6,6) :: C1

   !!! Smoothed, transversely isotropic, long-wavelength equivalent medium
   !!! (Backus, 1962, JGR)

   IF(ptmod > 0 .AND. (spograinmod > 0 .OR. sporockmod > 0)) THEN

   tmin = 300 ; tstp = 50
   pmin = 0 ; pstp = 0.1

   !Find nearest nodes in the P,T grid
   ! ABCD-4Cell Number 
   ee = (mtk1-tmin)/tstp
   IF(ee < 0) ee=0
   IF(ee > REAL(tnum)) ee=REAL(tnum)
   nnn=(mpgpa1-pmin)/pstp
   IF(nnn < 0) nnn=0
   IF(nnn > REAL(pnum)) nnn=REAL(pnum)
   n1=FLOOR(ee) + 1
   IF(n1 < 1) n1=1
   IF(n1 > tnum-1) n1=tnum-1
   n2=FLOOR(nnn)+1
   IF(n2 < 1) n2=1
   IF(n2 > pnum-1) n2=pnum-1
   ! Calc normalized distances 
   ee=(ee-REAL(n1-1))
   nnn=(nnn-REAL(n2-1))

   ! Ro values
   ! 0 2
   ! 1 3 
   A0=AA(n1  ,n2  )
   A1=AA(n1  ,n2+1)
   A2=AA(n1+1,n2  )
   A3=AA(n1+1,n2+1)

   A = ((A0*(1.0-nnn)+A1*nnn)*(1.0-ee)+(A2*(1.0-nnn)+A3*nnn)*ee) 

   B0=BB(n1  ,n2  )
   B1=BB(n1  ,n2+1)
   B2=BB(n1+1,n2  )
   B3=BB(n1+1,n2+1)

   B = ((B0*(1.0-nnn)+B1*nnn)*(1.0-ee)+(B2*(1.0-nnn)+B3*nnn)*ee) 

   CC0=CC(n1  ,n2  )
   CC1=CC(n1  ,n2+1)
   CC2=CC(n1+1,n2  )
   CC3=CC(n1+1,n2+1)

   C = ((CC0*(1.0-nnn)+CC1*nnn)*(1.0-ee)+(CC2*(1.0-nnn)+CC3*nnn)*ee) 

   F00=FF(n1  ,n2  )
   F1=FF(n1  ,n2+1)
   F2=FF(n1+1,n2  )
   F3=FF(n1+1,n2+1)

   F = ((F00*(1.0-nnn)+F1*nnn)*(1.0-ee)+(F2*(1.0-nnn)+F3*nnn)*ee) 

   LL0=LLL(n1  ,n2  )
   LL1=LLL(n1  ,n2+1)
   LL2=LLL(n1+1,n2  )
   LL3=LLL(n1+1,n2+1)

   Lh = ((LL0*(1.0-nnn)+LL1*nnn)*(1.0-ee)+(LL2*(1.0-nnn)+LL3*nnn)*ee) 

   NN0=NN(n1  ,n2  )
   NN1=NN(n1  ,n2+1)
   NN2=NN(n1+1,n2  )
   NN3=NN(n1+1,n2+1)

   N = ((NN0*(1.0-nnn)+NN1*nnn)*(1.0-ee)+(NN2*(1.0-nnn)+NN3*nnn)*ee) 

   RR0=RRho(n1  ,n2  )
   RR1=RRho(n1  ,n2+1)
   RR2=RRho(n1+1,n2  )
   RR3=RRho(n1+1,n2+1)

   RRhom = ((RR0*(1.0-nnn)+RR1*nnn)*(1.0-ee)+(RR2*(1.0-nnn)+RR3*nnn)*ee) 

   ELSE

   !!! Phase 1 
   C1 = Cback
   mu1 = (C1(1,1)+C1(2,2)+C1(3,3)-(C1(1,2)+C1(1,3)+C1(2,3))+3*(C1(4,4)+C1(5,5)+C1(6,6)))/15
   K1  = (C1(1,1)+C1(2,2)+C1(3,3)+2*(C1(1,2)+C1(1,3)+C1(2,3)))/9
   lambda1= K1-2*mu1/3
   
   !!! Phase 2
   C1 = Cinc 
   mu2 = (C1(1,1)+C1(2,2)+C1(3,3)-(C1(1,2)+C1(1,3)+C1(2,3))+3*(C1(4,4)+C1(5,5)+C1(6,6)))/15
   K2  = (C1(1,1)+C1(2,2)+C1(3,3)+2*(C1(1,2)+C1(1,3)+C1(2,3)))/9
   lambda2= K2-2*mu2/3

   theta1=mu1/(lambda1+2d0*mu1)
   theta2=mu2/(lambda2+2d0*mu2)
   fract1 = 1d0 - Vmax
   fract2 = Vmax

   R=fract1*theta1/mu1+fract2*theta2/mu2
   S=fract1*theta1*mu1+fract2*theta2*mu2
   T=fract1*theta1+fract2*theta2

   N=fract1*mu1+fract2*mu2 !Vsh^2*rho

   Lh=(fract1/mu1+fract2/mu2) !Vsv^2*rho
   Lh=1/Lh

   IF(mu1==0 .OR. mu2==0) THEN
      IF(mu1==0) print *,'WARNING: shear modulus of medium 1 is 0, then L = 0 and radial anisotropy is infinite'
      IF(mu2==0) print *,'WARNING: shear modulus of medium 2 is 0, then L = 0 and radial anisotropy is infinite'
      stop
   END IF

   C=1d0/R !Vph^2*rho
   F=C*(1d0-2d0*T)
   B=2d0*N - 4d0*S + C*(1d0-2d0*T)**2d0
   A=B+2d0*N !Vpv^2*rho

   RRhom = ro_back*fract1 + ro_incl*fract2

   END IF
   
   !New elastic tensor
   C1(:,:) = 0d0
   C1(1,1) = A ; C1(1,2) = B ; C1(1,3) = F
   C1(2,1) = B ; C1(2,2) = A ; C1(2,3) = F
   C1(3,1) = F ; C1(3,2) = F ; C1(3,3) = C
   C1(4,4) = Lh; C1(5,5) = Lh; C1(6,6) = N

   !New density
   rho(m) = RRhom

   END SUBROUTINE stilwe

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Load/Save dataset, format double precision                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE loadHefestograin

   USE comvar
   USE hdf5

   IMPLICIT NONE

   INTEGER :: i,j,k,rt,gi,dum_int(2)
   DOUBLE PRECISION :: volfractmin,rhomin,vsmin,vpmin,mu,theta
   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Rhodum,Vpdum,Vsdum,Vdum,N,Lh,R,S,T
   CHARACTER(12), PARAMETER :: rockname(5) = (/'dunite      ','hartzburgite','pyrolite    ','morb        ','pyroxenite  '/)
   INTEGER(HID_T)  :: file_id, group_id !Handles
   INTEGER     ::   error  ! Error flag

   dum_int(1)=ptnum
   dum_int(2)=21

   ALLOCATE(Rhodum(ptnum,21),Vpdum(ptnum,21),Vsdum(ptnum,21),Vdum(ptnum,21))
   ALLOCATE(N(tnum,pnum),Lh(tnum,pnum),R(tnum,pnum),S(tnum,pnum),T(tnum,pnum))
   ALLOCATE(AA(tnum,pnum),BB(tnum,pnum),CC(tnum,pnum),FF(tnum,pnum),LLL(tnum,pnum),NN(tnum,pnum),RRho(tnum,pnum))
   N = 0d0 ; Lh = 0d0 ; R = 0d0 ; S = 0d0 ; T = 0d0 ; RRho = 0d0

   !Dunite, hartzburgite (Xu et al., 2008, EPSL), pyrolite, basalt, pyroxenite
   DO rt = 1, rocknum

      IF(volfractrock(rt) == 0) CYCLE

      !Read mineral density, vs, vp and volume fraction         
      CALL H5open_f (error)
      CALL H5Fopen_f("../DATABASES/MMA-EoS/"//TRIM(rockname(rt))//".h5", H5F_ACC_RDONLY_F, file_id, error)
      CALL H5Gopen_f(file_id, "/minerals", group_id, error)

      CALL load_database(2,group_id,dum_int,Rhodum,'Rho')
      CALL load_database(2,group_id,dum_int,Vpdum,'Vp')
      CALL load_database(2,group_id,dum_int,Vsdum,'Vs')
      CALL load_database(2,group_id,dum_int,Vdum,'Volume')

      CALL H5Gclose_f(group_id, error)
      CALL H5Fclose_f(file_id, error)
      CALL H5close_f(error)
      !Close FORTRAN interface.

      !Contribution of the rock to STILWE f(P,T)
      DO k = 1, numminer(rt) ; DO i = 1 , pnum ; DO j = 1 , tnum
         gi = j + (i-1)*tnum
         IF(Vdum(gi,k) .GT. 0d0) THEN
            !Mineral volume fraction
            volfractmin = Vdum(gi,k)*volfractrock(rt)
            !Mineral density
            rhomin = Rhodum(gi,k) ; IF(isnan(rhomin)) rhomin = 0d0
            !Mineral Vs
            vsmin = Vsdum(gi,k) ; IF(isnan(vsmin)) vsmin = 0d0
            !Mineral Vp
            vpmin = Vpdum(gi,k) ; IF(isnan(vpmin)) vpmin = 0d0
            !Shear modulus (GPa)
            mu = rhomin*vsmin**2d0*1d-3
            !Vs^2/Vp^2
            theta = (vsmin/vpmin)**2d0
            !Love parameters
            N(j,i) = N(j,i) + volfractmin*mu
            Lh(j,i) = Lh(j,i) + volfractmin/mu
            R(j,i) = R(j,i) + volfractmin*theta/mu
            S(j,i) = S(j,i) + volfractmin*theta*mu
            T(j,i) = T(j,i) + volfractmin*theta
            RRho(j,i) = RRho(j,i) + volfractmin*rhomin
         END IF
      END DO ; END DO ; END DO

   END DO

   !Compute STILWE f(P,T)
   LLL = 1d0/Lh
   CC = 1d0/R !Vph^2*rho
   FF = CC*(1d0-2d0*T)
   BB = 2d0*N - 4d0*S + CC*(1d0-2d0*T)**2d0
   AA = BB+2d0*N !Vpv^2*rho
   NN = N

   DEALLOCATE(Rhodum,Vpdum,Vsdum,Vdum,N,Lh,R,S,T)

   END SUBROUTINE loadHefestograin

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Load/Save dataset, format double precision                             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE loadHefestorock

   USE comvar
   USE hdf5

   IMPLICIT NONE

   INTEGER :: i,j,rt,gi
   DOUBLE PRECISION :: dum(3),A,B,C,F,Lh,N,S,R,T,RRhom
   DOUBLE PRECISION :: volfractmin,rhomin,vsmin,vpmin,mu,theta
   DOUBLE PRECISION, DIMENSION(5,ptnum) :: Rhodum,Vpdum,Vsdum
   INTEGER(HID_T)  :: file_id, group_id, dataspace_id, dataset_id, attr_id, dcpl,memtype !Handles
   INTEGER     ::   error  ! Error flag

   !Read mineral density, vs, vp

   !Dunite   
   CALL H5open_f (error)
   CALL H5Fopen_f("../DATABASES/MMA-EoS/dunite.h5", H5F_ACC_RDONLY_F, file_id, error)
   CALL H5Gopen_f(file_id, "/rock", group_id, error)

   CALL load_database(1,group_id,ptnum,Rhodum(1,:),'Rho')
   CALL load_database(1,group_id,ptnum,Vpdum(1,:),'Vp')
   CALL load_database(1,group_id,ptnum,Vsdum(1,:),'Vs')

   CALL H5Gclose_f(group_id, error)
   CALL H5Fclose_f(file_id, error)
   CALL H5close_f(error)
   !Close FORTRAN interface.
  
   !Hartzburgite
   CALL H5open_f (error)
   CALL H5Fopen_f("../DATABASES/MMA-EoS/hartzburgite.h5", H5F_ACC_RDONLY_F, file_id, error)
   CALL H5Gopen_f(file_id, "/rock", group_id, error)

   CALL load_database(1,group_id,ptnum,Rhodum(2,:),'Rho')
   CALL load_database(1,group_id,ptnum,Vpdum(2,:),'Vp')
   CALL load_database(1,group_id,ptnum,Vsdum(2,:),'Vs')

   CALL H5Gclose_f(group_id, error)
   CALL H5Fclose_f(file_id, error)
   CALL H5close_f(error)
   !Close FORTRAN interface.
  
   !Pyrolite
   CALL H5open_f (error)
   CALL H5Fopen_f("../DATABASES/MMA-EoS/pyrolite.h5", H5F_ACC_RDONLY_F, file_id, error)
   CALL H5Gopen_f(file_id, "/rock", group_id, error)

   CALL load_database(1,group_id,ptnum,Rhodum(3,:),'Rho')
   CALL load_database(1,group_id,ptnum,Vpdum(3,:),'Vp')
   CALL load_database(1,group_id,ptnum,Vsdum(3,:),'Vs')

   CALL H5Gclose_f(group_id, error)
   CALL H5Fclose_f(file_id, error)
   CALL H5close_f(error)
   !Close FORTRAN interface.

   !Basalt
   CALL H5open_f (error)
   CALL H5Fopen_f("../DATABASES/MMA-EoS/morb.h5", H5F_ACC_RDONLY_F, file_id, error)
   CALL H5Gopen_f(file_id, "/rock", group_id, error)

   CALL load_database(1,group_id,ptnum,Rhodum(4,:),'Rho')
   CALL load_database(1,group_id,ptnum,Vpdum(4,:),'Vp')
   CALL load_database(1,group_id,ptnum,Vsdum(4,:),'Vs')

   CALL H5Gclose_f(group_id, error)
   CALL H5Fclose_f(file_id, error)
   CALL H5close_f(error)
   !Close FORTRAN interface.

   !Pyroxenite
   CALL H5open_f (error)
   CALL H5Fopen_f("../DATABASES/MMA-EoS/pyroxenite.h5", H5F_ACC_RDONLY_F, file_id, error)
   CALL H5Gopen_f(file_id, "/rock", group_id, error)

   CALL load_database(1,group_id,ptnum,Rhodum(5,:),'Rho')
   CALL load_database(1,group_id,ptnum,Vpdum(5,:),'Vp')
   CALL load_database(1,group_id,ptnum,Vsdum(5,:),'Vs')

   CALL H5Gclose_f(group_id, error)
   CALL H5Fclose_f(file_id, error)
   CALL H5close_f(error)
   !Close FORTRAN interface.

   !Compute STILWE f(P,T)
   IF(spograinmod == 0) THEN
      ALLOCATE(AA(tnum,pnum),BB(tnum,pnum),CC(tnum,pnum),FF(tnum,pnum),LLL(tnum,pnum),NN(tnum,pnum),RRho(tnum,pnum))
   ENDIF

   DO j = 1 , tnum ; DO i = 1 , pnum

      N = 0d0 ; Lh = 0d0 ; R = 0d0 ; S = 0d0 ; T = 0d0 ; RRhom = 0d0

      DO rt = 1, rocknum

         gi = j + (i-1)*tnum

         IF(volfractrock(rt) > 0d0) THEN
            !Mineral density
            rhomin = Rhodum(rt,gi)
            !Mineral Vs
            vsmin = Vsdum(rt,gi)
            !Mineral Vp
            vpmin = Vpdum(rt,gi)
            !Shear modulus (GPa)
            mu = rhomin*vsmin**2d0*1d-3
            !Vs^2/Vp^2
            theta = (vsmin/vpmin)**2d0
            !Love parameters
            N = N + volfractrock(rt)*mu
            Lh = Lh + volfractrock(rt)/mu
            R = R + volfractrock(rt)*theta/mu
            S = S + volfractrock(rt)*theta*mu
            T = T + volfractrock(rt)*theta
            RRhom = RRhom + volfractrock(rt)*rhomin
         END IF

      END DO

      Lh=1d0/Lh;
      C=1d0/R !Vph^2*rho
      F=C*(1d0-2d0*T)
      B=2d0*N - 4d0*S + C*(1d0-2d0*T)**2d0
      A=B+2d0*N !Vpv^2*rho

      !Polarization anisotropy
      AA(j,i) = A
      BB(j,i) = B
      CC(j,i) = C
      FF(j,i) = F
      LLL(j,i) = Lh
      NN(j,i) = N
      RRho(j,i) = RRhom

   END DO ; END DO

   END SUBROUTINE loadHefestorock
