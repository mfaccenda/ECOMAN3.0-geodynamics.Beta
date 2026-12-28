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
!!!                                                                        !!!
!!! The np MPI processes share the work of orient_even (me = 0,...,np-1 is !!!
!!! the number of this process). addup(k,f) = subroutine that adds the     !!!
!!! arrays f, with k numbers, of all the processes. It is not called if    !!!
!!! np = 1                                                                 !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE init_orientations(drexlpoinitmod,n3,n,acs0,me,np,addup)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: drexlpoinitmod,n3,n,me,np
   DOUBLE PRECISION, INTENT(OUT) :: acs0(n,3,3)
   EXTERNAL :: addup

   IF(n == 1) THEN

      !If only 1 crystal, align crystallographic axes with external reference frame
      acs0 = 0d0
      acs0(1,1,1) = 1d0
      acs0(1,2,2) = 1d0
      acs0(1,3,3) = 1d0

   ELSE IF(drexlpoinitmod == 1) THEN

      IF(me == 0) write(*,"(a)") ' Initial orientations: evenly spaced set'
      IF(me == 0) write(*,*)
      CALL orient_even(n,acs0,me,np,addup)

   ELSE

      IF(me == 0) write(*,"(a)") ' Initial orientations: original D-Rex start'
      IF(me == 0) write(*,*)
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

   SUBROUTINE orient_even(n,acs0,me,np,addup)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: n,me,np
   DOUBLE PRECISION, INTENT(OUT) :: acs0(n,3,3)
   EXTERNAL :: addup

   INTEGER, PARAMETER :: niter = 150            ! iterations of the minimisation
   DOUBLE PRECISION, PARAMETER :: twopi = 6.283185307179586477d0
   DOUBLE PRECISION, PARAMETER :: phisf = 1.414213562373095049d0, psisf = 1.533751168755204288d0
   DOUBLE PRECISION, PARAMETER :: g(4) = (/ 0.132994346876893738d0,-0.899853871868915300d0, &
                                            0.001822804034092098d0, 0.415418091044147453d0 /) ! rotation of the set

   INTEGER :: i,k,it,nb,mb,ib,jb,i1
   DOUBLE PRECISION :: s,r1,r2,al,be,step,frms,fn,qi(4),c(4)
   DOUBLE PRECISION, ALLOCATABLE :: q(:,:),f(:,:),qb(:,:,:),fb(:,:,:,:)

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

   !The crystals are divided in mb blocks of nb. Each MPI process computes a part of the couples of blocks ib <= jb.
   !fb(:,:,j,i) = force of the crystals of block j on those of block i, 0 if another process computes it. In this way the
   !forces are always added in the same order, and the result does not depend on the number of threads
   nb = MAX(64,n/32)
   mb = (n-1)/nb + 1
   ALLOCATE(qb(nb,4,mb),fb(nb,4,mb,mb))
   qb = 0d0 ; fb = 0d0

   DO it = 1, niter

      DO ib = 1, mb
         i1 = (ib-1)*nb
         DO i = 1, MIN(nb,n-i1) ; qb(i,:,ib) = q(i1+i,:) ; END DO
      END DO

      !Step 2a: force on each crystal, sum of the repulsions of all the others
      !$omp parallel do collapse(2) schedule(dynamic,1) default(shared) private(ib,jb)
      DO jb = 1, mb ; DO ib = 1, mb
         IF(ib > jb .OR. MOD(ib+(jb*(jb-1))/2,np) /= me) CYCLE
         CALL repulsion(MIN(nb,n-(ib-1)*nb),MIN(nb,n-(jb-1)*nb),nb,ib == jb,qb(1,1,ib),qb(1,1,jb), &
                        fb(1,1,jb,ib),fb(1,1,ib,jb))
      END DO ; END DO
      !$omp end parallel do

      !$omp parallel do schedule(static) default(shared) private(ib,jb,i,k,i1)
      DO ib = 1, mb ; DO k = 1, 4
         i1 = (ib-1)*nb
         f(i1+1:MIN(n,i1+nb),k) = 0d0
         DO jb = 1, mb
            DO i = 1, MIN(nb,n-i1) ; f(i1+i,k) = f(i1+i,k) + fb(i,k,jb,ib) ; END DO
         END DO
      END DO ; END DO
      !$omp end parallel do
      IF(np > 1) CALL addup(4*n,f)

      !Step 2b: remove the component of the force along q, that would only change the length of the quaternion
      DO i = 1, n
         f(i,:) = f(i,:) - SUM(f(i,:)*q(i,:))*q(i,:)
      END DO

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

   DEALLOCATE(q,f,qb,fb)

   END SUBROUTINE orient_even

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Repulsion between the n1 crystals of block p and the n2 crystals of    !!!
!!! block q: f = force on the first ones, g = force on the others. Each    !!!
!!! couple of crystals is computed once, also if it is the same block      !!!
!!!                                                                        !!!
!!! Crystal j of block q and its equivalents, rotated by 180 degrees about !!!
!!! the crystal axes 1, 2 and 3 (k = 1-4):                                 !!!
!!!    ck = cos(omega/2) = product of the two quaternions                  !!!
!!!    ck/sin(omega/2)**8 = repulsion (derivative of the energy)           !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE repulsion(n1,n2,nb,same,p,q,f,g)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: n1,n2,nb
   LOGICAL, INTENT(IN) :: same
   DOUBLE PRECISION, INTENT(IN) :: p(nb,4),q(nb,4)
   DOUBLE PRECISION, INTENT(INOUT) :: f(nb,4),g(nb,4)
   DOUBLE PRECISION :: a1,a2,a3,a4,b1,b2,b3,b4,c1,c2,c3,c4,d1,d2,d3,d4,r,x,y,f1,f2,f3,f4,h(nb,4)
   INTEGER :: i,j,j1

   h = 0d0

   DO i = 1, n1

      a1 = p(i,1) ; a2 = p(i,2) ; a3 = p(i,3) ; a4 = p(i,4)
      f1 = 0d0 ; f2 = 0d0 ; f3 = 0d0 ; f4 = 0d0
      j1 = 1 ; IF(same) j1 = i+1

      !$omp simd private(b1,b2,b3,b4,c1,c2,c3,c4,d1,d2,d3,d4,r,x,y) reduction(+:f1,f2,f3,f4)
      DO j = j1, n2
         b1 = q(j,1) ; b2 = q(j,2) ; b3 = q(j,3) ; b4 = q(j,4)
         c1 =  a1*b1 + a2*b2 + a3*b3 + a4*b4
         c2 = -a1*b2 + a2*b1 - a3*b4 + a4*b3
         c3 = -a1*b3 + a2*b4 + a3*b1 - a4*b2
         c4 = -a1*b4 - a2*b3 + a3*b2 + a4*b1
         !dk = 1/sin(omega/2)**2, with one division for the four crystals
         d1 = 1d0-c1*c1 ; d2 = 1d0-c2*c2 ; d3 = 1d0-c3*c3 ; d4 = 1d0-c4*c4
         x = d1*d2 ; y = d3*d4
         r = 1d0/MAX(x*y,1d-30)
         x = x*r ; y = y*r
         r = d1*y ; d1 = d2*y ; d2 = r
         r = d3*x ; d3 = d4*x ; d4 = r
         !ck = repulsion
         d1 = d1*d1 ; d2 = d2*d2 ; d3 = d3*d3 ; d4 = d4*d4
         c1 = c1*d1*d1 ; c2 = c2*d2*d2 ; c3 = c3*d3*d3 ; c4 = c4*d4*d4
         f1 = f1 - c1*b1 + c2*b2 + c3*b3 + c4*b4
         f2 = f2 - c1*b2 - c2*b1 - c3*b4 + c4*b3
         f3 = f3 - c1*b3 + c2*b4 - c3*b1 - c4*b2
         f4 = f4 - c1*b4 - c2*b3 + c3*b2 - c4*b1
         h(j,1) = h(j,1) - c1*a1 - c2*a2 - c3*a3 - c4*a4
         h(j,2) = h(j,2) - c1*a2 + c2*a1 + c3*a4 - c4*a3
         h(j,3) = h(j,3) - c1*a3 - c2*a4 + c3*a1 + c4*a2
         h(j,4) = h(j,4) - c1*a4 + c2*a3 - c3*a2 + c4*a1
      END DO

      f(i,1) = f1 ; f(i,2) = f2 ; f(i,3) = f3 ; f(i,4) = f4

   END DO

   IF(same) THEN
      f = f + h
   ELSE
      g = h
   END IF

   END SUBROUTINE repulsion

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
