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
!!! Compact storage of the elastic tensors: 21 independent moduli          !!!
!!! The order is that of the dataset 'Sav' of the Cijkl*.h5 files          !!!
!!!                                                                        !!!
!!! The 6x6 matrix of a tensor is symmetric: only 21 of its 36 moduli are  !!!
!!! different. Less memory and shorter loops over the nodes of the grid    !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE voigt21

   IMPLICIT NONE

   !Position of the modulus Cij among the 21 moduli, e.g., C(5,6) -> S(v56)
   INTEGER, PARAMETER :: v11= 1,v22= 2,v33= 3,v23= 4,v13= 5,v12= 6,v44= 7
   INTEGER, PARAMETER :: v55= 8,v66= 9,v14=10,v25=11,v36=12,v34=13,v15=14
   INTEGER, PARAMETER :: v26=15,v24=16,v35=17,v16=18,v56=19,v46=20,v45=21

   !Row and column of the 21 moduli in the 6x6 matrix
   INTEGER, PARAMETER :: irow(21) = (/1,2,3,2,1,1,4,5,6,1,2,3,3,1,2,2,3,1,5,4,4/)
   INTEGER, PARAMETER :: icol(21) = (/1,2,3,3,3,2,4,5,6,4,5,6,4,5,6,4,5,6,6,6,5/)

   CONTAINS

   !!! 21 moduli -> full symmetric 6x6 matrix
   PURE SUBROUTINE unpack21(S,C)

   DOUBLE PRECISION, INTENT(IN)  :: S(21)
   DOUBLE PRECISION, INTENT(OUT) :: C(6,6)
   INTEGER :: i

   !Each modulus is also copied on the other side of the diagonal
   DO i = 1,21
      C(irow(i),icol(i)) = S(i)
      C(icol(i),irow(i)) = S(i)
   END DO

   END SUBROUTINE unpack21

   !!! 6x6 matrix -> 21 moduli
   PURE SUBROUTINE pack21(C,S)

   DOUBLE PRECISION, INTENT(IN)  :: C(6,6)
   DOUBLE PRECISION, INTENT(OUT) :: S(21)
   INTEGER :: i

   DO i = 1,21
      S(i) = C(irow(i),icol(i))
   END DO

   END SUBROUTINE pack21

   !!! 21 moduli of an isotropic tensor
   PURE SUBROUTINE iso21(PwaveMod,SwaveMod,S)

   DOUBLE PRECISION, INTENT(IN)  :: PwaveMod,SwaveMod
   DOUBLE PRECISION, INTENT(OUT) :: S(21)

   !C11 = C22 = C33 = P-wave modulus ; C44 = C55 = C66 = S-wave modulus ; C12 = C13 = C23 = C11 - 2*C44 ; the others = 0
   S = 0d0
   S(v11:v33) = PwaveMod
   S(v23:v12) = PwaveMod - 2d0*SwaveMod
   S(v44:v66) = SwaveMod

   END SUBROUTINE iso21

   !!! P- and S-wave moduli of the isotropic part of the elastic tensor
   PURE SUBROUTINE PSwavemod(S,PwaveMod,SwaveMod)

   DOUBLE PRECISION, INTENT(IN)  :: S(21)
   DOUBLE PRECISION, INTENT(OUT) :: PwaveMod,SwaveMod
   DOUBLE PRECISION :: a,b,c

   !Sums of the moduli with the same position in an isotropic tensor. The combinations below (Voigt average) do not change
   !when the tensor is rotated
   a = S(v11) + S(v22) + S(v33)
   b = S(v23) + S(v13) + S(v12)
   c = S(v44) + S(v55) + S(v66)

   PwaveMod = (3d0*a + 2d0*b + 4d0*c)/15d0
   SwaveMod = (a - b + 3d0*c)/15d0

   END SUBROUTINE PSwavemod

   !!! S-wave modulus of the velocity selected with itype: 3 = Vsv, 4 = Vsh, 5 = their Voigt average
   !!! The vertical is axis 2 in Cartesian models (cartspher = 1), axis 3 in the local frame of polar and spherical models
   PURE FUNCTION SVSHmod(itype,cartspher,S) RESULT(SwaveMod)

   INTEGER, INTENT(IN) :: itype,cartspher
   DOUBLE PRECISION, INTENT(IN) :: S(21)
   DOUBLE PRECISION :: SwaveMod,L,N

   !Averages over all the horizontal directions: L = density * Vsv**2, N = density * Vsh**2, as for radialmod
   IF(cartspher == 1) THEN
      L = 0.5d0*(S(v44) + S(v66))
      N = 0.125d0*(S(v11) + S(v33)) - 0.25d0*S(v13) + 0.5d0*S(v55)
   ELSE
      L = 0.5d0*(S(v44) + S(v55))
      N = 0.125d0*(S(v11) + S(v22)) - 0.25d0*S(v12) + 0.5d0*S(v66)
   END IF

   SELECT CASE(itype)
      CASE(3) ; SwaveMod = L
      CASE(4) ; SwaveMod = N
      CASE DEFAULT ; SwaveMod = (2d0*L + N)/3d0
   END SELECT

   END FUNCTION SVSHmod

   !!! Rotate the 21 moduli with the rotation matrix acs
   SUBROUTINE rot21(S,acs)

   DOUBLE PRECISION, INTENT(INOUT) :: S(21)
   DOUBLE PRECISION :: acs(3,3),C(6,6),Crot(6,6)

   !21 moduli -> matrix -> rotated matrix -> 21 moduli
   CALL unpack21(S,C)
   CALL rotvoigt(C,acs,Crot)
   CALL pack21(Crot,S)

   END SUBROUTINE rot21

   !!! Christoffel tensor for the propagation direction n
   PURE SUBROUTINE christoffel(S,n,G)

   DOUBLE PRECISION, INTENT(IN)  :: S(21),n(3)
   DOUBLE PRECISION, INTENT(OUT) :: G(3,3)
   DOUBLE PRECISION :: xx,yy,zz,yz,xz,xy

   !G(i,k) = C(ijkl)*n(j)*n(l), written with the Voigt moduli. The eigenvalues of G are density * velocity**2 of the 3
   !seismic waves that propagate along n, and the eigenvectors are their polarizations
   xx = n(1)*n(1) ; yy = n(2)*n(2) ; zz = n(3)*n(3)
   yz = n(2)*n(3) ; xz = n(1)*n(3) ; xy = n(1)*n(2)

   G(1,1) = S(v11)*xx + S(v66)*yy + S(v55)*zz + 2d0*(S(v56)*yz + S(v15)*xz + S(v16)*xy)
   G(2,2) = S(v66)*xx + S(v22)*yy + S(v44)*zz + 2d0*(S(v24)*yz + S(v46)*xz + S(v26)*xy)
   G(3,3) = S(v55)*xx + S(v44)*yy + S(v33)*zz + 2d0*(S(v34)*yz + S(v35)*xz + S(v45)*xy)
   G(2,3) = S(v56)*xx + S(v24)*yy + S(v34)*zz + (S(v23)+S(v44))*yz + (S(v36)+S(v45))*xz + (S(v25)+S(v46))*xy
   G(1,3) = S(v15)*xx + S(v46)*yy + S(v35)*zz + (S(v36)+S(v45))*yz + (S(v13)+S(v55))*xz + (S(v14)+S(v56))*xy
   G(1,2) = S(v16)*xx + S(v26)*yy + S(v45)*zz + (S(v25)+S(v46))*yz + (S(v14)+S(v56))*xz + (S(v12)+S(v66))*xy
   !G is symmetric
   G(3,2) = G(2,3) ; G(3,1) = G(1,3) ; G(2,1) = G(1,2)

   END SUBROUTINE christoffel

   END MODULE voigt21
