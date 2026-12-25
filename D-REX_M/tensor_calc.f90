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

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Calculates elastic tensor cav_{ijkl} for an aggregate using Voigt-Reuss averaging  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE tensorscalc(m,mtk,mpgpa,Sav1)

   USE comvar
   USE fabstore
   USE odfstore

   IMPLICIT NONE

   INTEGER :: i,j,m
   DOUBLE PRECISION :: mtk,mpgpa
   DOUBLE PRECISION, DIMENSION(6,6) :: C0,Cav,CMP,CMP0,Sav1,CMP6,Voigt,Reuss,C1,CMP1
   DOUBLE PRECISION, DIMENSION(size) :: f1_ol,f1_opx
   DOUBLE PRECISION, DIMENSION(size,3,3) :: acs_ol,acs_opx

   !All 4th order tensors are 6x6 matrices with the index convention of l1,l2 

10 Cav = 0d0 ; CMP = 0d0 ; Sav1 = 0d0 ; Voigt = 0d0 ; Reuss = 0d0

   !!! Major phase

   !!! single crystal stiffness and compliance tensors
   CALL S0_2_C0(1,m,mtk,mpgpa,C0,CMP0)

   !Phases without fabric: ringwoodite for D-REX, all but olivine for ODFTEX
   IF((texmod > 0 .AND. rocktype(m) /= 1) .OR. (texmod == 0 .AND. rocktype(m) == 3)) THEN

      IF(ptmod > 0) THEN
         !Find isotropic tensor of rock from TD database               
         CALL isotensor(m,mtk,mpgpa,1,Sav1)
         RETURN 
      ELSE
         !Find isotropic tensor of major phase and add to total tensor
         Sav1 = C0
         CALL isotensor(m,mtk,mpgpa,0,Sav1)
         Voigt = Sav1*Xol(rocktype(m))
         Cav = Voigt
         CALL isocompliance(Sav1,CMP6)
         CMP = CMP6*Xol(rocktype(m))
      END IF

   ELSE IF(texmod > 0) THEN

      !ODFTEX: olivine and enstatite have the same texture and are averaged together
      C0 = C0*Xol(1) ; CMP0 = CMP0*Xol(1)
      IF(Xol(1) < 1d0) THEN
         CALL S0_2_C0(2,m,mtk,mpgpa,C1,CMP1)
         CALL odf_addopx(1d0-Xol(1),C1,C0)
         CALL odf_addopx(1d0-Xol(1),CMP1,CMP0)
      END IF
      CALL odf_getacs(m,lambda(1),acs_ol,f1_ol)
      CALL Caverage(size,1d0,f1_ol,acs_ol,fractvoigt,C0,CMP0,Cav,CMP)

   ELSE

      CALL fab_getacs(1,m,acs_ol,f1_ol)
      CALL Caverage(size,Xol(rocktype(m)),f1_ol,acs_ol,fractvoigt,C0,CMP0,Cav,CMP)

   END IF

   !!! Minor phase
   IF(Xol(rocktype(m)) < 1d0 .AND. .NOT. (texmod > 0 .AND. rocktype(m) == 1)) THEN

   !!! single crystal stiffness and compliance tensors
   CALL S0_2_C0(2,m,mtk,mpgpa,C0,CMP0)
   
   IF(rocktype(m) == 1) THEN

      CALL fab_getacs(2,m,acs_opx,f1_opx)
      CALL Caverage(size,1d0-Xol(rocktype(m)),f1_opx,acs_opx,fractvoigt,C0,CMP0,Cav,CMP)

   ELSE

      !Find isotropic tensor of minor phase and add to total tensor
      Sav1 = C0
      CALL isotensor(m,mtk,mpgpa,0,Sav1)

      IF(texmod > 0) THEN
         Sav1 = Voigt + Sav1*(1.0-Xol(rocktype(m)))
         RETURN
      END IF

      Cav = Cav + Sav1*(1.0-Xol(rocktype(m)))
      !The Reuss average needs the compliance of the isotropic phase, not its stiffness
      CALL isocompliance(Sav1,CMP6)
      CMP = CMP + CMP6*(1.0-Xol(rocktype(m)))
      
   END IF

   END IF

   !Reset fabric if bulk moduli are NaN
   IF(notfinite(Cav(1,1)) .OR. (Cav(1,1)>400d0 .AND. rocktype(m)==1)) THEN

      IF(notfinite(Cav(1,1))) THEN ; print *,"Cav Nan at"
      ELSE ; print *,"Cav too large at" ; END IF

      write(*,'(2i10,8f17.6)') m,rocktype(m),mx1(m),mx2(m),mx3(m),mtk,mpgpa,sum(f1_ol),Cav(1,1)

      IF(texmod == 0 ) THEN
         CALL fab_reset(m)
      ELSE
         CALL odf_reset(m)
      END IF

      goto 10

   END IF

   !!! Average stiffness matrix
   Voigt = Cav

   !!! Inverse of CMP
   IF(fractvoigt < 1d0) THEN
   
      CMP6 = CMP*mandel_scale

      CALL inverse(CMP6,Reuss,6)

      DO i = 1 , 6 ; DO j = 1 , 6
         Sav1(i,j) = fractvoigt*Voigt(i,j) + (1d0-fractvoigt)*Reuss(i,j)/mandel_scale(i,j)
      END DO ; END DO

   ELSE

      Sav1 = Voigt  

   END IF

   !!! Correct isotropic component of aggregate elastic tensor with that from thermodynamic database
   IF(ptmod > 0) CALL isocorrection(m,mtk,mpgpa,Sav1)

   RETURN

   CONTAINS

      !!! Compliance (tensor components) of a stiffness tensor
      SUBROUTINE isocompliance(C,S)
      DOUBLE PRECISION, intent(in) :: C(6,6)
      DOUBLE PRECISION, intent(out) :: S(6,6)
      DOUBLE PRECISION :: a(6,6)
      a = C*mandel_scale
      CALL inverse(a,S,6)
      S = S/mandel_scale
      END SUBROUTINE isocompliance

   END SUBROUTINE tensorscalc

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Add to Cav (stiffness) and CMP (compliance) the average over n crystals!!!
!!! of the single crystal tensors C0 and CMP0 rotated in the external frame!!!
!!!                                                                        !!!
!!! With k(a,I) = products of direction cosines, the rotated tensor is     !!!
!!! C(I,J) = SUM_ab k(a,I)*C0(a,b)*k(b,J), the same as the 8 nested loops  !!!
!!! over Cijkl. Null C0(a,b) are skipped, so that any crystal symmetry can !!!
!!! be used, and k is common to stiffness and compliance.                  !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE Caverage(n,w,f,acss,fvoigt,C0,CMP0,Cav,CMP)

   IMPLICIT NONE

   INTEGER, intent(in) :: n
   DOUBLE PRECISION, intent(in) :: w,f(n),acss(n,3,3),fvoigt,C0(6,6),CMP0(6,6)
   DOUBLE PRECISION, intent(inout) :: Cav(6,6),CMP(6,6)

   INTEGER, PARAMETER :: nb = 128
   INTEGER, PARAMETER :: i1(6) = (/ 1,2,3,2,3,1 /), i2(6) = (/ 1,2,3,3,1,2 /)
   DOUBLE PRECISION :: k(nb,6,6)
   INTEGER :: i0,nn,i,a,j,p,q,r,s

   !!! acs(k,j) = cosine of the angle between the kth crystallographic axes and
   !the jth external axes 
   DO i0 = 0, n-1, nb

      nn = MIN(nb,n-i0)

      DO j = 1, 6
         r = i1(j) ; s = i2(j)
         DO a = 1, 6
            p = i1(a) ; q = i2(a)
            IF(a < 4) THEN
!$omp simd
               DO i = 1, nn
                  k(i,a,j) = acss(i0+i,p,r)*acss(i0+i,p,s)
               END DO
            ELSE
!$omp simd
               DO i = 1, nn
                  k(i,a,j) = acss(i0+i,p,r)*acss(i0+i,q,s) + acss(i0+i,q,r)*acss(i0+i,p,s)
               END DO
            END IF
         END DO
      END DO

      IF(fvoigt > 0d0) CALL addrot(C0,Cav)
      IF(fvoigt < 1d0) CALL addrot(CMP0,CMP)

   END DO

   CONTAINS

      SUBROUTINE addrot(C,D)

      DOUBLE PRECISION, intent(in) :: C(6,6)
      DOUBLE PRECISION, intent(inout) :: D(6,6)
      DOUBLE PRECISION :: u(nb),cc,x
      INTEGER :: ii,ia,ib,jj

      DO jj = 1, 6
         DO ia = 1, 6
            u(1:nn) = 0d0
            DO ib = 1, 6
               IF(C(ia,ib) == 0d0) CYCLE
               cc = w*C(ia,ib)
!$omp simd
               DO ii = 1, nn
                  u(ii) = u(ii) + cc*k(ii,ib,jj)
               END DO
            END DO
!$omp simd
            DO ii = 1, nn
               u(ii) = u(ii)*f(i0+ii)
            END DO
            DO ib = 1, jj
               x = 0d0
!$omp simd reduction(+:x)
               DO ii = 1, nn
                  x = x + k(ii,ia,ib)*u(ii)
               END DO
               D(ib,jj) = D(ib,jj) + x
               IF(ib /= jj) D(jj,ib) = D(jj,ib) + x
            END DO
         END DO
      END DO

      END SUBROUTINE addrot

   END SUBROUTINE Caverage

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Single crystal stiffness (C0) and compliance (CMP0) at the P-T of m    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE S0_2_C0(phase,m,mtk,mpgpa,C0,CMP0)

   USE comvar

   IMPLICIT NONE

   INTEGER :: phase,mtype,i,j,m
   DOUBLE PRECISION :: mpgpa,mtk,DP,DTk
   DOUBLE PRECISION, DIMENSION (6,6) :: S0dummy,S0pt,dSdt,dSdp,CMP,CMPpt,C0,CMP0

   S0pt = 0d0 ; dSdt = 0d0 ; dSdp = 0d0 ; CMP = 0d0 ; CMPpt = 0d0 ; C0 = 0d0 ; CMP0 = 0d0
 
   mtype = single_crystal_elastic_db(rocktype(m),phase)
   
!!! Room P-T 
   IF(ptmod == 0 .OR. mtype == 8 .OR. mtype >= 17) THEN

      C0 = S0(mtype,:,:)
  
      IF(fractvoigt < 1d0) THEN
         S0dummy=S0(mtype,:,:)
         DO i = 1, 6 ; DO j = 1 , 6
            S0dummy(i,j) = S0dummy(i,j)*mandel_scale(i,j)
         END DO ; END DO

         CALL inverse(S0dummy,CMP,6)
        
         DO i = 1, 6 ; DO j = 1 , 6
            CMP(i,j) = CMP(i,j)/mandel_scale(i,j)
         END DO ; END DO

         CMP0 = CMP
 
      END IF
 
!!! Correction of elastic moduli for pressure and temperature derivatives
   ELSE
     
      DP=mpgpa-1d-4
      DTk=mtk-298d0

      !!! Interpolate pressure and temperature derivatives between 0 and 100 GPa
      IF(mtype == 7 .and. mpgpa <= 100d0) THEN
         DO i = 1, 6 ; DO j = 1 , 6
            dSdp(i,j) = dS0dp5(i,j) - (dS0dp5(i,j)-dS0dp(mtype,i,j))/100d0*DP
            dSdt(i,j) = dS0dt5(i,j) - (dS0dt5(i,j)-dS0dt(mtype,i,j))/100d0*DP
         END DO ; END DO
      ELSE 
         DO i = 1, 6 ; DO j = 1 , 6
            dSdp(i,j) = dS0dp(mtype,i,j) 
            dSdt(i,j) = dS0dt(mtype,i,j) 
         END DO ; END DO
      END IF
    
      IF(mtype == 15) THEN
         DTk=mtk-1500
         DP=mpgpa-34
      END IF
      IF(mtype == 16) THEN
         DTk=mtk-1500
         DP=mpgpa-48
      END IF
      IF(mtype == 11) THEN
         DTk=mtk - 1500d0
         DP=mpgpa - 99.95d0
      END IF

      IF(DP < 0d0) DP = 0d0!; END IF
      IF(DTk< 0d0) DTk= 0d0!; END IF

      DO i = 1, 6 ; DO j = 1 , 6
         S0pt(i,j) = S0(mtype,i,j) - dSdt(i,j)*DTk + &
               dSdp(i,j)*DP + 0.5*dS0dp2(mtype,i,j)*(DP**2) + dS0dpt(mtype,i,j)*DP*DTk
      END DO ; END DO

      C0 = S0pt
   
      IF(fractvoigt < 1d0) THEN
         DO i = 1, 6 ; DO j = 1 , 6
            S0pt(i,j) = S0pt(i,j)*mandel_scale(i,j)
         END DO ; END DO

         CALL inverse(S0pt,CMPpt,6)

         DO i = 1, 6 ; DO j = 1 , 6
            CMPpt(i,j) = CMPpt(i,j)/mandel_scale(i,j)
         END DO ; END DO

         CMP0 = CMPpt
 
      END IF

   END IF

   END SUBROUTINE S0_2_C0

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE isocorrection(m,mtk,mpgpa,Sav1)

   IMPLICIT NONE
   
   INTEGER :: m
   DOUBLE PRECISION :: mtk,mpgpa,Mcur,Gcur,Lcur,Mnew,Gnew,Lnew 
   DOUBLE PRECISION, DIMENSION(21) :: XE
   DOUBLE PRECISION, DIMENSION(6,6) :: Sav1

   !Find current isotropic elastic moduli
   XE = 0d0 
   CALL V21DD(Sav1,XE)
   Mcur = 3D0/15D0*(XE(1)+XE(2)+XE(3))+sqrt(2D0)/15D0*(XE(4)+XE(5)+XE(6))+2D0/15D0*(XE(7)+XE(8)+XE(9))
   Gcur = (2D0/15D0*(XE(1)+XE(2)+XE(3))-sqrt(2D0)/15D0*(XE(4)+XE(5)+XE(6))+1D0/5D0*(XE(7)+XE(8)+XE(9)))/2
   !Lambda
   Lcur = Mcur - 2*Gcur

   !Find new isotropic elastic moduli
   CALL isotropicmoduli(m,mtk,mpgpa,Mnew,Gnew)
   !Lambda
   Lnew = Mnew - 2.0*Gnew

   Sav1(1,1) = Sav1(1,1) + (Mnew - Mcur)  
   Sav1(2,2) = Sav1(2,2) + (Mnew - Mcur)  
   Sav1(3,3) = Sav1(3,3) + (Mnew - Mcur)  
   Sav1(1,2) = Sav1(1,2) + (Lnew - Lcur)  
   Sav1(2,1) = Sav1(1,2)
   Sav1(1,3) = Sav1(1,3) + (Lnew - Lcur)  
   Sav1(3,1) = Sav1(1,3)
   Sav1(2,3) = Sav1(2,3) + (Lnew - Lcur)  
   Sav1(3,2) = Sav1(2,3)
   Sav1(4,4) = Sav1(4,4) + (Gnew - Gcur)  
   Sav1(5,5) = Sav1(5,5) + (Gnew - Gcur)  
   Sav1(6,6) = Sav1(6,6) + (Gnew - Gcur)  

   END SUBROUTINE isocorrection

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE isotensor(m,mtk,mpgpa,minrock,Sav1)

   USE comvar

   IMPLICIT NONE
   
   INTEGER :: m,minrock
   DOUBLE PRECISION :: mtk,mpgpa,Mnew,Gnew,Lnew 
   DOUBLE PRECISION, DIMENSION(21) :: XE
   DOUBLE PRECISION, DIMENSION(6,6) :: Sav1

   !Find new isotropic elastic moduli
   IF(minrock > 0) THEN
      CALL isotropicmoduli(m,mtk,mpgpa,Mnew,Gnew)
   ELSE
      XE = 0d0
      CALL V21DD(Sav1,XE)
      Mnew = 3D0/15D0*(XE(1)+XE(2)+XE(3))+sqrt(2D0)/15D0*(XE(4)+XE(5)+XE(6))+2D0/15D0*(XE(7)+XE(8)+XE(9))
      Gnew = (2D0/15D0*(XE(1)+XE(2)+XE(3))-sqrt(2D0)/15D0*(XE(4)+XE(5)+XE(6))+1D0/5D0*(XE(7)+XE(8)+XE(9)))/2   
   END IF

   !Lambda
   Lnew = Mnew - 2.0*Gnew

   Sav1(1,1) = Mnew   
   Sav1(2,2) = Sav1(1,1)
   Sav1(3,3) = Sav1(1,1)
   Sav1(1,2) = Lnew
   Sav1(2,1) = Sav1(1,2)
   Sav1(1,3) = Sav1(1,2)
   Sav1(3,1) = Sav1(1,2)
   Sav1(2,3) = Sav1(1,2)
   Sav1(3,2) = Sav1(1,2)
   Sav1(4,4) = Gnew
   Sav1(5,5) = Sav1(4,4)
   Sav1(6,6) = Sav1(4,4)

   END SUBROUTINE isotensor    

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE V21DD(C,X)

   IMPLICIT NONE

   DOUBLE PRECISION, DIMENSION(6,6) :: C
   DOUBLE PRECISION, DIMENSION(21) :: X

   X  = 0D0
   X(1)  = C(1,1)
   X(2)  = C(2,2)
   X(3)  = C(3,3)
   X(4)  = sqrt(2D0)*C(2,3)
   X(5)  = sqrt(2D0)*C(1,3)
   X(6)  = sqrt(2D0)*C(1,2)
   X(7)  = 2D0*C(4,4)
   X(8)  = 2D0*C(5,5)
   X(9)  = 2D0*C(6,6)
   X(10) = 2D0*C(1,4)
   X(11) = 2D0*C(2,5)
   X(12) = 2D0*C(3,6)
   X(13) = 2D0*C(3,4)
   X(14) = 2D0*C(1,5)
   X(15) = 2D0*C(2,6)
   X(16) = 2D0*C(2,4)
   X(17) = 2D0*C(3,5)
   X(18) = 2D0*C(1,6)
   X(19) = 2D0*sqrt(2D0)*C(5,6)
   X(20) = 2D0*sqrt(2D0)*C(4,6)
   X(21) = 2D0*sqrt(2D0)*C(4,5)

   RETURN

   END SUBROUTINE V21DD

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE isotropicmoduli(m,mtk,mpgpa,K,G) 

   USE comvar
   USE omp_lib

   IMPLICIT NONE
  
   DOUBLE PRECISION mtk,mpa,mpgpa,mpb,ee,n,Vp,Vs,K,K0,K1,K2,K3,G,G0,G1,G2,G3
   INTEGER m,n1,n2,db

!                          
!                          
!                 2----4   
!       +Y        |    |   
!       |         |    |  
!       |         |    | 
!       |         1----3
!       |  
!       ----- +X
 
   mpa = mpgpa*1.0d9

   IF(mtk<300.0d0) mtk=300.0d0
   IF(mpa<1.0d5) mpa=1.0d5

   ! Transform pressure from Pascal to bar
   mpb = mpa / 1.0d5

   ! ABCD-4Cell Number 
   ee = (mtk-tkmin)/tkstp
   IF(ee < 0) ee=0
   IF(ee > REAL(tknum)) ee=REAL(tknum)
   n=(mpb-pbmin)/pbstp 
   IF(n < 0) n=0
   IF(n > REAL(pbnum)) n=REAL(pbnum)
   n1=FLOOR(ee) + 1
   IF(n1 < 1) n1=1
   IF(n1 > tknum-1) n1=tknum-1
   n2=FLOOR(n)+1
   IF(n2 < 1) n2=1
   IF(n2 > pbnum-1) n2=pbnum-1
   ! Calc normalized distances 
   ee=(ee-REAL(n1-1))
   n=(n-REAL(n2-1))

   ! Choose database
   db = mdb(m)

   ! Vs,Vp values
   ! 0 2
   ! 1 3 
   G0=td_vs(db,n1  ,n2  )
   G1=td_vs(db,n1  ,n2+1)
   G2=td_vs(db,n1+1,n2  )
   G3=td_vs(db,n1+1,n2+1)
   K0=td_vp(db,n1  ,n2  )
   K1=td_vp(db,n1  ,n2+1)
   K2=td_vp(db,n1+1,n2  )
   K3=td_vp(db,n1+1,n2+1)
   
   !Vs (km/s)
   Vs = ((G0*(1.0-n)+G1*n)*(1.0-ee)+(G2*(1.0-n)+G3*n)*ee)
   !Swave modulus (GPa)
   G = rho(m)*(Vs)**2.0d0/1.0d3

   !Vp (km/s)
   Vp = ((K0*(1.0-n)+K1*n)*(1.0-ee)+(K2*(1.0-n)+K3*n)*ee)
   !Pwave modulus (GPa)
   K = rho(m)*(Vp)**2.0d0/1.0d3 

   RETURN

   END SUBROUTINE isotropicmoduli 

