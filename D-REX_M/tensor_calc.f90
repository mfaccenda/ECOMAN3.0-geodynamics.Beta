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

   SUBROUTINE tensorscalc(ag,m,mtk,mpgpa,Sav1)

   USE comvar
   USE deform

   IMPLICIT NONE

   TYPE(aggregate) :: ag
   ! fabric of aggregate m. For D-Rex call strain_end before, so that the crystals are in the external frame

   INTEGER :: i,j,m
   LOGICAL :: undef
   DOUBLE PRECISION :: mtk,mpgpa
   DOUBLE PRECISION, DIMENSION(6,6) :: C0,Cav,CMP,CMP0,Sav1,CMP6,Voigt,Reuss,C1,CMP1
   REAL(wk), DIMENSION(size) :: f1
   REAL(wk), DIMENSION(size,3,3) :: acs1
   ! volume fractions and direction cosines of the crystals of one phase

   !All 4th order tensors are 6x6 matrices with the index convention of l1,l2 

10 Cav = 0d0 ; CMP = 0d0 ; Sav1 = 0d0 ; Voigt = 0d0 ; Reuss = 0d0

   !!! Major phase

   !!! single crystal stiffness and compliance tensors
   CALL S0_2_C0(1,m,mtk,mpgpa,C0,CMP0)

   !Phases without fabric: ringwoodite for D-REX, all but olivine for ODFTEX
   !Below the upper mantle, also the aggregates that have not been deformed
   undef = texmod == 0 .AND. rocktype(m) /= 1 .AND. ag%fab%new(1)
   IF((texmod > 0 .AND. rocktype(m) /= 1) .OR. (texmod == 0 .AND. rocktype(m) == 3) .OR. (undef .AND. ptmod > 0)) THEN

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
      CALL odf_getacs(ag%odf,lambda(1),acs1,f1)
      CALL Caverage(size,1d0,f1,acs1,fractvoigt,C0,CMP0,Cav,CMP)

   ELSE

      CALL fab_getacs(ag%fab,1,acs1,f1)
      CALL Caverage(size,Xol(rocktype(m)),f1,acs1,fractvoigt,C0,CMP0,Cav,CMP)

   END IF

   !!! Minor phase
   IF(Xol(rocktype(m)) < 1d0 .AND. .NOT. (texmod > 0 .AND. rocktype(m) == 1)) THEN

   !!! single crystal stiffness and compliance tensors
   CALL S0_2_C0(2,m,mtk,mpgpa,C0,CMP0)
   
   IF(rocktype(m) == 1) THEN

      CALL fab_getacs(ag%fab,2,acs1,f1)
      CALL Caverage(size,1d0-Xol(rocktype(m)),f1,acs1,fractvoigt,C0,CMP0,Cav,CMP)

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

      write(*,'(2i10,8f17.6)') m,rocktype(m),mx1(m),mx2(m),mx3(m),mtk,mpgpa,Cav(1,1)

      IF(texmod == 0 ) THEN
         CALL fab_reset(ag%fab)
      ELSE
         CALL odf_reset(ag%odf)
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

   !Undeformed aggregate: the initial orientations are not perfectly isotropic, remove the small anisotropic part
   IF(undef) CALL isotensor(m,mtk,mpgpa,0,Sav1)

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
!!! w = fraction of this phase in the aggregate ; f = volume fractions of  !!!
!!! the crystals                                                           !!!
!!! acs(k,p,j) = cosine of the angle between the pth crystallographic axis !!!
!!! of crystal k and the jth external axis                                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE Caverage(n,w,f,acs,fvoigt,C0,CMP0,Cav,CMP)

   USE fabric_kind, ONLY : wk

   IMPLICIT NONE

   INTEGER, intent(in) :: n
   REAL(wk), intent(in) :: f(n),acs(n,3,3)
   DOUBLE PRECISION, intent(in) :: w,fvoigt,C0(6,6),CMP0(6,6)
   DOUBLE PRECISION, intent(inout) :: Cav(6,6),CMP(6,6)
   DOUBLE PRECISION :: s(15,3),d(6,6)

   !Crystals with orthorhombic (or higher) symmetry: the average comes from 45 sums over the crystals, the same for
   !stiffness and compliance. All the crystals of the elastic database are of this type
   IF(ortho(C0) .AND. ortho(CMP0)) THEN
      CALL axesmean(n,acs,f,s)
      IF(fvoigt > 0d0) THEN ; CALL orthomean(s,C0,d)   ; Cav = Cav + w*d ; END IF
      IF(fvoigt < 1d0) THEN ; CALL orthomean(s,CMP0,d) ; CMP = CMP + w*d ; END IF
   ELSE
      CALL Caverage_any(n,w,f,acs,fvoigt,C0,CMP0,Cav,CMP)
   END IF

   CONTAINS

      !!! .TRUE. if the components that are 0 with orthorhombic symmetry are 0
      LOGICAL FUNCTION ortho(C)
      DOUBLE PRECISION, intent(in) :: C(6,6)
      ortho = ALL(C(1:3,4:6) == 0d0) .AND. ALL(C(4:6,1:3) == 0d0) .AND. &
              C(4,5) == 0d0 .AND. C(4,6) == 0d0 .AND. C(5,6) == 0d0 .AND. &
              C(5,4) == 0d0 .AND. C(6,4) == 0d0 .AND. C(6,5) == 0d0
      END FUNCTION ortho

   END SUBROUTINE Caverage

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Mean products of the crystal axes: s(:,p) = mean over the n crystals   !!!
!!! of a_i*a_j*a_k*a_l, where a is the p-th axis. The 15 different products!!!
!!! are 1111,2222,3333, 1122,1133,2233, 1112,1113,1222,2223,1333,2333,     !!!
!!! 1123,1223,1233                                                         !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE axesmean(n,acs,f,s)

   USE fabric_kind, ONLY : wk

   IMPLICIT NONE

   INTEGER, intent(in) :: n
   REAL(wk), intent(in) :: acs(n,3,3),f(n)
   DOUBLE PRECISION, intent(out) :: s(15,3)

   INTEGER, PARAMETER :: nb = 128
   REAL(wk) :: x,y,z,xx,yy,zz
   REAL(wk) :: s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15
   INTEGER :: i,p,i0

   !The crystals are divided in blocks, so that the sums in single precision remain accurate
   s = 0d0
   DO p = 1, 3 ; DO i0 = 0, n-1, nb
      s1 = 0 ; s2 = 0 ; s3 = 0 ; s4 = 0 ; s5 = 0 ; s6 = 0 ; s7 = 0 ; s8 = 0
      s9 = 0 ; s10 = 0 ; s11 = 0 ; s12 = 0 ; s13 = 0 ; s14 = 0 ; s15 = 0
!$omp simd private(x,y,z,xx,yy,zz) reduction(+:s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15)
      DO i = i0+1, MIN(i0+nb,n)
         x = acs(i,p,1) ; y = acs(i,p,2) ; z = acs(i,p,3)
         !Squares of the components, multiplied by the volume of the crystal
         xx = f(i)*x*x ; yy = f(i)*y*y ; zz = f(i)*z*z
         s1  = s1  + xx*x*x ; s2  = s2  + yy*y*y ; s3  = s3  + zz*z*z
         s4  = s4  + xx*y*y ; s5  = s5  + xx*z*z ; s6  = s6  + yy*z*z
         s7  = s7  + xx*x*y ; s8  = s8  + xx*x*z ; s9  = s9  + yy*x*y
         s10 = s10 + yy*y*z ; s11 = s11 + zz*x*z ; s12 = s12 + zz*y*z
         s13 = s13 + xx*y*z ; s14 = s14 + yy*x*z ; s15 = s15 + zz*x*y
      END DO
      s(:,p) = s(:,p) + (/ s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15 /)
   END DO ; END DO

   END SUBROUTINE axesmean

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Mean over the crystals of an orthorhombic tensor C0 (stiffness or      !!!
!!! compliance), from the mean products s of the crystal axes. With        !!!
!!!                                                                        !!!
!!!    N(p)_ijkl   = <a_i a_j a_k a_l>       a = axis p                    !!!
!!!    M(pq)_ijkl  = <a_i a_j b_k b_l + b_i b_j a_k a_l>/2   a,b = axes p,q!!!
!!!                                                                        !!!
!!! the mean of the rotated tensor is                                      !!!
!!!                                                                        !!!
!!!    C_ijkl = SUM_p  C_pp N(p)_ijkl                                      !!!
!!!           + SUM_pq 2*C_pq M(pq)_ijkl + 2*G_pq (M(pq)_ikjl + M(pq)_iljk)!!!
!!!                                                                        !!!
!!! where pq = 23,13,12 and G_pq = C44,C55,C66. The three axes are normal  !!!
!!! to each other (a_i a_j + b_i b_j + c_i c_j = 1 if i = j, 0 otherwise)  !!!
!!! and therefore the M come from the N:                                   !!!
!!!                                                                        !!!
!!!    R(p) = (SUM_m N(p)_ijmm d_kl + d_ij SUM_m N(p)_mmkl)/2 - N(p)_ijkl  !!!
!!!    M(23) = (R(2)+R(3)-R(1))/2 , M(13) = (R(1)+R(3)-R(2))/2 , ...       !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE orthomean(s,C0,C)

   IMPLICIT NONE

   DOUBLE PRECISION, INTENT(IN) :: s(15,3),C0(6,6)
   DOUBLE PRECISION, INTENT(OUT) :: C(6,6)

   INTEGER, PARAMETER :: i1(6) = (/ 1,2,3,2,3,1 /), i2(6) = (/ 1,2,3,3,1,2 /) ! indices ij of each row
   INTEGER, PARAMETER :: ij(3,3) = RESHAPE((/ 1,6,5,6,2,4,5,4,3 /),(/3,3/))
   !Position in s of the product of two pairs of indices
   INTEGER, PARAMETER :: t(6,6) = RESHAPE((/ 1, 4, 5,13, 8, 7, &
                                             4, 2, 6,10,14, 9, &
                                             5, 6, 3,12,11,15, &
                                            13,10,12, 6,15,14, &
                                             8,14,11,15, 5,13, &
                                             7, 9,15,14,13, 4 /),(/6,6/))
   INTEGER :: a,b,p,i,j,k,l
   DOUBLE PRECISION :: r(6,6,3),m(6,6,3),d(6,3),g(6,6),h(6,6)

   !Step 1: R(p), with d = SUM_m N(p)_ijmm
   DO p = 1, 3
      DO a = 1, 6 ; d(a,p) = s(t(a,1),p) + s(t(a,2),p) + s(t(a,3),p) ; END DO
      DO b = 1, 6 ; DO a = 1, 6
         r(a,b,p) = -s(t(a,b),p)
         IF(b <= 3) r(a,b,p) = r(a,b,p) + 0.5d0*d(a,p)
         IF(a <= 3) r(a,b,p) = r(a,b,p) + 0.5d0*d(b,p)
      END DO ; END DO
   END DO

   !Step 2: sum of the terms with N and with M(ijkl) (g), and of those with M(ikjl) + M(iljk) (h)
   m(:,:,1) = 0.5d0*(r(:,:,2)+r(:,:,3)-r(:,:,1))   !M(23)
   m(:,:,2) = 0.5d0*(r(:,:,1)+r(:,:,3)-r(:,:,2))   !M(13)
   m(:,:,3) = 0.5d0*(r(:,:,1)+r(:,:,2)-r(:,:,3))   !M(12)
   g = 2d0*(C0(2,3)*m(:,:,1) + C0(1,3)*m(:,:,2) + C0(1,2)*m(:,:,3))
   h = 2d0*(C0(4,4)*m(:,:,1) + C0(5,5)*m(:,:,2) + C0(6,6)*m(:,:,3))

   !Step 3: sum of all the terms
   DO b = 1, 6 ; DO a = 1, b
      i = i1(a) ; j = i2(a) ; k = i1(b) ; l = i2(b)
      C(a,b) = C0(1,1)*s(t(a,b),1) + C0(2,2)*s(t(a,b),2) + C0(3,3)*s(t(a,b),3) + g(a,b) &
             + h(ij(i,k),ij(j,l)) + h(ij(i,l),ij(j,k))
      C(b,a) = C(a,b)
   END DO ; END DO

   END SUBROUTINE orthomean

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Same average as Caverage for crystals of any symmetry (about 30 times  !!!
!!! slower)                                                                !!!
!!!                                                                        !!!
!!! With k(a,I) = products of direction cosines, the rotated tensor is     !!!
!!! C(I,J) = SUM_ab k(a,I)*C0(a,b)*k(b,J), the same as the 8 nested loops  !!!
!!! over Cijkl. Null C0(a,b) are skipped, and k is common to stiffness and !!!
!!! compliance.                                                            !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE Caverage_any(n,w,f,acss,fvoigt,C0,CMP0,Cav,CMP)

   USE fabric_kind, ONLY : wk

   IMPLICIT NONE

   INTEGER, intent(in) :: n
   REAL(wk), intent(in) :: f(n),acss(n,3,3)
   DOUBLE PRECISION, intent(in) :: w,fvoigt,C0(6,6),CMP0(6,6)
   DOUBLE PRECISION, intent(inout) :: Cav(6,6),CMP(6,6)

   INTEGER, PARAMETER :: nb = 128
   INTEGER, PARAMETER :: i1(6) = (/ 1,2,3,2,3,1 /), i2(6) = (/ 1,2,3,3,1,2 /)
   DOUBLE PRECISION :: k(nb,6,6)
   INTEGER :: i0,nn,i,a,j,p,q,r,s

   DO i0 = 0, n-1, nb

      nn = MIN(nb,n-i0)

      DO j = 1, 6
         r = i1(j) ; s = i2(j)
         DO a = 1, 6
            p = i1(a) ; q = i2(a)
            IF(a < 4) THEN
!$omp simd
               DO i = 1, nn
                  k(i,a,j) = DBLE(acss(i0+i,p,r))*acss(i0+i,p,s)
               END DO
            ELSE
!$omp simd
               DO i = 1, nn
                  k(i,a,j) = DBLE(acss(i0+i,p,r))*acss(i0+i,q,s) + DBLE(acss(i0+i,q,r))*acss(i0+i,p,s)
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

   END SUBROUTINE Caverage_any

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

   Sav1 = 0d0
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

