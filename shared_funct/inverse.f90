
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!! subroutine INVERSE, inverse c of the matrix a(n,n)                     !!!
!!!                                                                        !!!
!!! Gauss-Jordan elimination without exchange of rows: the elements on the !!!
!!! diagonal must not become 0. This is always true for the elastic and    !!!
!!! viscous tensors, which are symmetric and positive definite             !!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   SUBROUTINE inverse(a,c,n)

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: n
   DOUBLE PRECISION, INTENT(IN) :: a(n,n)
   DOUBLE PRECISION, INTENT(OUT) :: c(n,n)

   DOUBLE PRECISION :: x(n),p,q
   INTEGER :: j,k

   c = a

   DO k = 1, n

      !Step 1: x = column k, which is then replaced by that of the identity matrix
      p = 1d0/c(k,k)
      x = c(:,k) ; x(k) = 0d0
      c(:,k) = 0d0 ; c(k,k) = 1d0

      !Step 2: divide row k by the element on the diagonal (q), and subtract it, multiplied by x, from the other rows. At the
      !end the columns already used contain the inverse
      DO j = 1, n
         q = p*c(k,j)
         c(:,j) = c(:,j) - q*x
         c(k,j) = q
      END DO

   END DO

   END SUBROUTINE inverse
