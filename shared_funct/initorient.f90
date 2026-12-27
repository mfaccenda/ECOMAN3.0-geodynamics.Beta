 !! ---------------------------------------------------------------------------
 !!    ECOMAN3.0-geodynamics - Copyright (c) 2018-2026, Universita' di Padova, Manuele Faccenda
 !!    GNU General Public License, version 3. See D-REX_M/D-REX_M.f90
 !! ---------------------------------------------------------------------------

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Initial crystal orientations. ODFTEX (texmod = 1) always uses the      !!!
!!! evenly spaced set. For D-Rex (texmod = 0) they are selected with        !!!
!!! drexlpoinitmod                                                         !!!
!!!                                                                        !!!
!!! drexlpoinitmod = 1: evenly spaced set, see orient_even                 !!!
!!! drexlpoinitmod = 2: original D-Rex start, see orient_drex              !!!
!!!                                                                        !!!
!!! n = n3**3 = number of crystals                                         !!!
!!! acs0(i,k,j) = cosine of the angle between the kth crystallographic     !!!
!!! axis of crystal i and the jth external axis                            !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE init_orientations(drexlpoinitmod,n3,n,acs0)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: drexlpoinitmod,n3,n
   DOUBLE PRECISION, INTENT(OUT) :: acs0(n,3,3)

   IF(n == 1) THEN

      !If only 1 crystal, align crystallographic axes with external reference frame
      acs0 = 0d0
      acs0(1,1,1) = 1d0
      acs0(1,2,2) = 1d0
      acs0(1,3,3) = 1d0

   ELSE IF(drexlpoinitmod == 1) THEN

      write(*,"(a)") ' Initial orientations: evenly spaced set'
      write(*,*)
      CALL orient_even(n,acs0)

   ELSE

      write(*,"(a)") ' Initial orientations: original D-Rex start'
      write(*,*)
      CALL orient_drex(n3,n,acs0)

   END IF

   END SUBROUTINE init_orientations

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Evenly spaced set                                                      !!!
!!!                                                                        !!!
!!! 1) super-Fibonacci set of n unit quaternions (Alexa, 2022, CVPR)       !!!
!!! 2) the orientations are spaced evenly by minimising the repulsive      !!!
!!!    energy sum(1/sin(omega/2)**6), where omega is the angle between two !!!
!!!    crystals. The 4 equivalent orientations of an orthorhombic crystal  !!!
!!!    (2-fold rotations about the crystal axes) are taken into account:   !!!
!!!    all the phases with LPO are orthorhombic                            !!!
!!! 3) fixed rotation of the whole set                                     !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE orient_even(n,acs0)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(OUT) :: acs0(n,3,3)

   INTEGER, PARAMETER :: niter = 150            ! iterations of the minimisation
   DOUBLE PRECISION, PARAMETER :: twopi = 6.283185307179586477d0
   DOUBLE PRECISION, PARAMETER :: phisf = 1.414213562373095049d0, psisf = 1.533751168755204288d0
   DOUBLE PRECISION, PARAMETER :: g(4) = (/ 0.132994346876893738d0,-0.899853871868915300d0, &
                                            0.001822804034092098d0, 0.415418091044147453d0 /) ! rotation of the set

   INTEGER :: i,j,it
   DOUBLE PRECISION :: s,r1,r2,al,be,step,frms,fn,fq,qi(4),c(4),w(4),f1,f2,f3,f4
   DOUBLE PRECISION, ALLOCATABLE :: q(:,:),f(:,:)

   ALLOCATE(q(n,4),f(n,4))

!!! Step 1: super-Fibonacci set. The orientations are along two spirals on the sphere of the unit quaternions: the squares
!!! of the two radii r1,r2 change linearly with i, and the two angles al,be increase with constant steps. The numbers phisf
!!! and psisf are those given in the article

   DO i = 1, n
      s = REAL(i,8) - 0.5d0
      r1 = SQRT(s/n) ; r2 = SQRT(1d0 - s/n)
      al = twopi*s/phisf ; be = twopi*s/psisf
      q(i,:) = (/ r1*SIN(al),r1*COS(al),r2*SIN(be),r2*COS(be) /)
   END DO

!!! Step 2: minimise the repulsive energy, moving each orientation away from the others. The largest step decreases
!!! from 0.2 to 0.002 times the mean distance

   !Mean distance: volume of the space of the orientations of an orthorhombic crystal, divided by n, to the power 1/3
   step = 0.2d0*(twopi**2/(16d0*n))**(1d0/3d0)

   DO it = 1, niter

      !$omp parallel do schedule(static) default(shared) private(i,j,qi,c,w,f1,f2,f3,f4,fq)
      DO i = 1, n

         !Step 2a: force on crystal i, sum of the repulsions of all the others
         qi = q(i,:)
         f1 = 0d0 ; f2 = 0d0 ; f3 = 0d0 ; f4 = 0d0

         !Crystal j and its equivalents, rotated by 180 degrees about the crystal axes 1, 2 and 3:
         !c = cos(omega/2) = product of the two quaternions ; w = c/sin(omega/2)**8 = repulsion (derivative of the energy)
         !$omp simd private(c,w) reduction(+:f1,f2,f3,f4)
         DO j = 1, n
            c(1) =  qi(1)*q(j,1) + qi(2)*q(j,2) + qi(3)*q(j,3) + qi(4)*q(j,4)
            c(2) = -qi(1)*q(j,2) + qi(2)*q(j,1) - qi(3)*q(j,4) + qi(4)*q(j,3)
            c(3) = -qi(1)*q(j,3) + qi(2)*q(j,4) + qi(3)*q(j,1) - qi(4)*q(j,2)
            c(4) = -qi(1)*q(j,4) - qi(2)*q(j,3) + qi(3)*q(j,2) + qi(4)*q(j,1)
            !No repulsion of a crystal on itself, but its 3 equivalents count
            c(1) = MERGE(0d0,c(1),i == j)
            w(1) = c(1)/MAX(1d0-c(1)**2,1d-8)**4
            w(2) = c(2)/MAX(1d0-c(2)**2,1d-8)**4
            w(3) = c(3)/MAX(1d0-c(3)**2,1d-8)**4
            w(4) = c(4)/MAX(1d0-c(4)**2,1d-8)**4
            f1 = f1 - w(1)*q(j,1) + w(2)*q(j,2) + w(3)*q(j,3) + w(4)*q(j,4)
            f2 = f2 - w(1)*q(j,2) - w(2)*q(j,1) - w(3)*q(j,4) + w(4)*q(j,3)
            f3 = f3 - w(1)*q(j,3) + w(2)*q(j,4) - w(3)*q(j,1) - w(4)*q(j,2)
            f4 = f4 - w(1)*q(j,4) - w(2)*q(j,3) + w(3)*q(j,2) - w(4)*q(j,1)
         END DO

         !Step 2b: remove the component of the force along qi, that would only change the length of the quaternion
         fq = f1*qi(1) + f2*qi(2) + f3*qi(3) + f4*qi(4)
         f(i,:) = (/ f1,f2,f3,f4 /) - fq*qi

      END DO
      !$omp end parallel do

      !Step 2c: move the orientations. The displacement is step*force/(rms force), but not larger than step
      frms = SQRT(SUM(f**2)/n)
      IF(frms <= 0d0) EXIT

      DO i = 1, n
         fn = MAX(SQRT(SUM(f(i,:)**2)),frms)
         q(i,:) = q(i,:) + step*f(i,:)/fn
         q(i,:) = q(i,:)/SQRT(SUM(q(i,:)**2))
      END DO

      step = step*0.01d0**(1d0/niter)

   END DO

!!! Step 3: rotation of the whole set by the quaternion g (product q*g), and direction cosines

   DO i = 1, n
      qi = q(i,:)
      c(1) = qi(1)*g(1) - qi(2)*g(2) - qi(3)*g(3) - qi(4)*g(4)
      c(2) = qi(1)*g(2) + qi(2)*g(1) + qi(3)*g(4) - qi(4)*g(3)
      c(3) = qi(1)*g(3) - qi(2)*g(4) + qi(3)*g(1) + qi(4)*g(2)
      c(4) = qi(1)*g(4) + qi(2)*g(3) - qi(3)*g(2) + qi(4)*g(1)
      acs0(i,1,:) = (/ 1d0-2d0*(c(3)**2+c(4)**2),2d0*(c(2)*c(3)-c(1)*c(4)),2d0*(c(2)*c(4)+c(1)*c(3)) /)
      acs0(i,2,:) = (/ 2d0*(c(2)*c(3)+c(1)*c(4)),1d0-2d0*(c(2)**2+c(4)**2),2d0*(c(3)*c(4)-c(1)*c(2)) /)
      acs0(i,3,:) = (/ 2d0*(c(2)*c(4)-c(1)*c(3)),2d0*(c(3)*c(4)+c(1)*c(2)),1d0-2d0*(c(2)**2+c(3)**2) /)
   END DO

   DEALLOCATE(q,f)

   END SUBROUTINE orient_even

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Original D-Rex start (Kaminski et al., 2004, GJI): one crystal at a    !!!
!!! random position in each cell of the regular grid of Euler angles.      !!!
!!!                                                                        !!!
!!! The seed is always 0, as in the original code, but the random numbers, !!!
!!! and thus the orientations, depend on the compiler                      !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE orient_drex(size3,size,acs0)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: size3,size
   DOUBLE PRECISION, INTENT(OUT) :: acs0(size,3,3)

   INTEGER :: i,j1,j2,j3
   INTEGER, ALLOCATABLE :: seed(:)
   DOUBLE PRECISION :: phi1,theta,phi2
   DOUBLE PRECISION, ALLOCATABLE :: ran0(:),xe1(:),xe2(:),xe3(:)

   !Step 1: three random numbers between 0 and 1 for each crystal
   ALLOCATE(xe1(size),xe2(size),xe3(size))
   ALLOCATE(ran0(3*size))

   CALL RANDOM_SEED(size=i)
   ALLOCATE(seed(i))
   seed = 0
   CALL RANDOM_SEED(put=seed)
   CALL RANDOM_NUMBER(ran0)
   DEALLOCATE(seed)

   i = 1

   !Step 2: Euler angles. The grid is regular in phi1, cos(theta) and phi2, so that all the cells have the same volume, and
   !the random numbers give the position inside each cell
   DO j1 = 1, size3 ; DO j2 = 1, size3 ; DO j3 = 1, size3
      xe1(i) = (REAL(j1)-ran0(i))/REAL(size3)*ACOS(-1d0)
      xe2(i) = ACOS(-1d0 + (REAL(j2)-ran0(size+i))/REAL(size3)*2d0)
      xe3(i) = (REAL(j3)-ran0(i+2*size))/REAL(size3)*ACOS(-1d0)
      i = i + 1
   END DO ; END DO ; END DO

   DO i = 1, size

      !Step 3: direction cosines of the three crystal axes
      phi1 = xe1(i) ; theta = xe2(i) ; phi2 = xe3(i)

      acs0(i,1,1) = COS(phi2)*COS(phi1)-COS(theta)*SIN(phi1)*SIN(phi2)
      acs0(i,1,2) = COS(phi2)*SIN(phi1)+COS(theta)*COS(phi1)*SIN(phi2)
      acs0(i,1,3) = SIN(phi2)*SIN(theta)

      acs0(i,2,1) = -SIN(phi2)*COS(phi1)-COS(theta)*SIN(phi1)*COS(phi2)
      acs0(i,2,2) = -SIN(phi2)*SIN(phi1)+COS(theta)*COS(phi1)*COS(phi2)
      acs0(i,2,3) = COS(phi2)*SIN(theta)

      acs0(i,3,1) = SIN(theta)*SIN(phi1)
      acs0(i,3,2) = -SIN(theta)*COS(phi1)
      acs0(i,3,3) = COS(theta)

   END DO

   DEALLOCATE(xe1,xe2,xe3,ran0)

   END SUBROUTINE orient_drex
