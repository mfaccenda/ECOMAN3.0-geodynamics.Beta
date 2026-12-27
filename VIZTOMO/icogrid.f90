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

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Icosahedral grid for the visualization of global models                !!!
!!!                                                                        !!!
!!! Each of the 20 faces of an icosahedron projected on the sphere is      !!!
!!! divided in nico x nico triangles. The grid is closed and conformal     !!!
!!! (no boundaries, no overlap), and the area around the nodes changes by  !!!
!!! less than 15%, except at the 12 vertices, which have 5 neighbours.     !!!
!!! The same triangles at all radii give prisms with 6 nodes.              !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   MODULE icogrid

   IMPLICIT NONE

   INTEGER :: nico !! intervals along the edges of the icosahedron
   INTEGER :: nsico,ntico !! number of nodes and triangles on the sphere
   INTEGER, DIMENSION(:,:), ALLOCATABLE :: trico
   ! nodes of the triangles, anticlockwise as seen from outside
   INTEGER, DIMENSION(:,:,:), ALLOCATABLE :: nodico
   ! global index of the node (i,j) of each face
   DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: xico
   ! unit vectors of the nodes

   DOUBLE PRECISION, PRIVATE :: vico(3,12),fcen(3,20),finv(3,3,20)
   ! vertices, centers of the faces, and matrices from x to the face coordinates
   INTEGER, PRIVATE :: fver(3,20)

   !Angle between two vertices of the icosahedron: acos(1/sqrt(5))
   DOUBLE PRECISION, PARAMETER :: angico = 1.10714871779409050d0

   CONTAINS

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Build the grid. n = intervals along the edges of the icosahedron. The  !!!
!!! angle between neighbouring nodes goes from angico/n to 1.22*angico/n   !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE buildico(n)

   INTEGER, INTENT(IN) :: n
   INTEGER :: a,b,c,f,i,j,k,l,ne,edge(12,12)
   DOUBLE PRECISION :: g,det,t(3),v1(3),v2(3),v3(3)
   DOUBLE PRECISION, PARAMETER :: cosico = 0.4472135954999579d0

   nico = n ; nsico = 10*n*n + 2 ; ntico = 20*n*n
   ALLOCATE(xico(3,nsico),trico(3,ntico),nodico(0:n,0:n,20))

   !Step 1: the 12 vertices, nodes 1-12 of the grid: circular permutations of (0,+-1,+-golden ratio)
   g = (1d0 + sqrt(5d0))/2d0
   !g = golden ratio
   k = 0
   DO l = 0,2 ; DO i = -1,1,2 ; DO j = -1,1,2
      k = k + 1
      vico(1+l,k) = 0d0
      vico(1+MOD(1+l,3),k) = i/sqrt(1d0+g*g)
      vico(1+MOD(2+l,3),k) = j*g/sqrt(1d0+g*g)
   END DO ; END DO ; END DO
   xico(:,1:12) = vico

   !Step 2: the 30 edges and the 20 faces, from the vertices next to each other (the cosine of their angle is cosico).
   !Each edge has n-1 nodes inside. They come after the vertices in the list of the nodes: edge(a,b) = index before the first
   !one, going from vertex a to vertex b, with a < b
   ne = 0 ; edge = 0 ; f = 0
   DO a = 1,11 ; DO b = a+1,12
      IF(ABS(DOT_PRODUCT(vico(:,a),vico(:,b)) - cosico) > 1d-6) CYCLE
      edge(a,b) = 12 + ne*(n-1)
      ne = ne + 1
      DO c = b+1,12
         IF(ABS(DOT_PRODUCT(vico(:,a),vico(:,c)) - cosico) > 1d-6) CYCLE
         IF(ABS(DOT_PRODUCT(vico(:,b),vico(:,c)) - cosico) > 1d-6) CYCLE
         f = f + 1
         fver(:,f) = (/a,b,c/)
         !Anticlockwise as seen from outside
         IF(DOT_PRODUCT(cross(vico(:,a),vico(:,b)),vico(:,c)) < 0d0) fver(:,f) = (/a,c,b/)
      END DO
   END DO ; END DO

   !Step 3: nodes and triangles of each face. k = last node with an index, l = last triangle
   k = 12 + 30*(n-1)
   l = 0
   DO f = 1,20

      v1 = vico(:,fver(1,f)) ; v2 = vico(:,fver(2,f)) ; v3 = vico(:,fver(3,f))
      fcen(:,f) = (v1+v2+v3)/sqrt(SUM((v1+v2+v3)**2))

      !Step 3a: inverse of the matrix with v1,v2,v3 as columns. It is used by locateico, to know where a point is in the face
      det = DOT_PRODUCT(cross(v1,v2),v3)
      finv(1,:,f) = cross(v2,v3)/det
      finv(2,:,f) = cross(v3,v1)/det
      finv(3,:,f) = cross(v1,v2)/det

      !Step 3b: index of the nodes. The node (i,j) is at i intervals from v1 toward v2 and at j intervals from v1 toward v3.
      !Nodes shared with the other faces have the same index
      nodico(:,:,f) = 0
      DO j = 0,n ; DO i = 0,n-j
         a = 0
         !On a vertex, or on the edge a-b at c intervals from a
         IF(i == 0 .AND. j == 0) THEN
            nodico(i,j,f) = fver(1,f) ; CYCLE
         ELSE IF(i == n) THEN
            nodico(i,j,f) = fver(2,f) ; CYCLE
         ELSE IF(j == n) THEN
            nodico(i,j,f) = fver(3,f) ; CYCLE
         ELSE IF(j == 0) THEN
            a = fver(1,f) ; b = fver(2,f) ; c = i
         ELSE IF(i == 0) THEN
            a = fver(1,f) ; b = fver(3,f) ; c = j
         ELSE IF(i+j == n) THEN
            a = fver(2,f) ; b = fver(3,f) ; c = j
         END IF
         !The nodes of an edge are counted from the vertex with the lower index. Inside the face: new node
         IF(a > 0) THEN
            IF(a < b) nodico(i,j,f) = edge(a,b) + c
            IF(a > b) nodico(i,j,f) = edge(b,a) + n - c
         ELSE
            k = k + 1
            nodico(i,j,f) = k
         END IF
         !Step 3c: position. t = distances from the 3 sides, between 0 and 1. The tangent of the angle is used instead of the
         !distance, to have more uniform nodes on the sphere
         t = (/n-i-j,i,j/)/DBLE(n)
         t = 0.5d0 + 0.5d0*tan((t-0.5d0)*angico)/tan(0.5d0*angico)
         !Point on the plane of the face, and then projected on the sphere
         t = t(1)*v1 + t(2)*v2 + t(3)*v3
         xico(:,nodico(i,j,f)) = t/sqrt(SUM(t**2))
      END DO ; END DO

      !Step 3d: triangles. Each cell (i,j) has two, except the cells along the side opposite to v1, which have one
      DO j = 0,n-1 ; DO i = 0,n-1-j
         l = l + 1
         trico(:,l) = (/nodico(i,j,f),nodico(i+1,j,f),nodico(i,j+1,f)/)
         IF(i+j < n-1) THEN
            l = l + 1
            trico(:,l) = (/nodico(i+1,j,f),nodico(i+1,j+1,f),nodico(i,j+1,f)/)
         END IF
      END DO ; END DO

   END DO

   END SUBROUTINE buildico

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Nodes nod(3) of the triangle that contains the direction x (unit       !!!
!!! vector) and their weights w(3), with sum = 1                           !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   PURE SUBROUTINE locateico(x,nod,w)

   DOUBLE PRECISION, INTENT(IN) :: x(3)
   INTEGER, INTENT(OUT) :: nod(3)
   DOUBLE PRECISION, INTENT(OUT) :: w(3)
   INTEGER :: f,i,j,it
   DOUBLE PRECISION :: t(3),u(3),q(3),s,ds,fa,fb,tg

   !Step 1: the face with the nearest center contains x
   f = MAXLOC(MATMUL(x,fcen),1)

   !Step 2: coordinates of x in the plane of the face
   t = MAX(0d0,MATMUL(finv(:,:,f),x))
   t = t/SUM(t)

   !Step 3: face coordinates u from the inverse of the relation used in buildico.
   !t is known except for a factor s, such that SUM(u) = 1 (Newton method)
   tg = tan(0.5d0*angico)
   s = 1d0
   DO it = 1,20
      q = (2d0*s*t - 1d0)*tg
      u = 0.5d0 + atan(q)/angico
      ds = (SUM(u) - 1d0)/SUM(2d0*t*tg/(1d0+q*q)/angico)
      s = s - ds
      IF(ABS(ds) < 1d-14) EXIT
   END DO

   !Step 4: cell (i,j) and position fa,fb inside it
   fa = MAX(0d0,MIN(1d0,u(2)))*nico
   fb = MAX(0d0,MIN(1d0,u(3)))*nico
   i = MIN(INT(fa),nico-1)
   j = MIN(INT(fb),nico-1-i)
   fa = MIN(1d0,fa-i) ; fb = MIN(1d0,fb-j)

   !Step 5: triangle of the cell and weights of its nodes (barycentric coordinates)
   IF(fa+fb <= 1d0 .OR. i+j == nico-1) THEN
      nod = (/nodico(i,j,f),nodico(i+1,j,f),nodico(i,j+1,f)/)
      w = (/MAX(0d0,1d0-fa-fb),fa,fb/)
   ELSE
      nod = (/nodico(i+1,j+1,f),nodico(i,j+1,f),nodico(i+1,j,f)/)
      w = (/fa+fb-1d0,1d0-fa,1d0-fb/)
   END IF
   w = w/SUM(w)

   END SUBROUTINE locateico

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! Vector product                                                         !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   PURE FUNCTION cross(a,b) RESULT(c)

   DOUBLE PRECISION, INTENT(IN) :: a(3),b(3)
   DOUBLE PRECISION :: c(3)

   c = (/a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)/)

   END FUNCTION cross

   END MODULE icogrid
