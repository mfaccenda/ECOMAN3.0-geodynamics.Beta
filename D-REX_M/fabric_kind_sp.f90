!!! Working precision of the fabric calculation (see fabric.f90). One of these two files is compiled:
!!!   fabric_kind_sp.f90: single precision and compact storage, 12 bytes per crystal (default for D-REX_M)
!!!   fabric_kind_dp.f90: double precision, 40 bytes per crystal (default for D-REX_S, and to check D-REX_M)
MODULE fabric_kind
   IMPLICIT NONE
   INTEGER, PARAMETER :: wk = KIND(1e0)
END MODULE fabric_kind
