!!! Working precision of the fabric calculation (see fabric.f90). One of these two files is compiled:
!!!   fabric_kind_sp.f90: single precision (default for D-REX_M)
!!!   fabric_kind_dp.f90: double precision, slower (default for D-REX_S, and to check D-REX_M)
MODULE fabric_kind
   IMPLICIT NONE
   INTEGER, PARAMETER :: wk = KIND(1d0)
END MODULE fabric_kind
