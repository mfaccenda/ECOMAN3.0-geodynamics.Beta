#!/bin/bash
# Compares the rates of crystal rotation and grain boundary migration of fabric.f90 with deriv() of ECOMAN3.0 beta,
# for random orientations and all rock types, and times both. Double precision is used, so errors should be ~1e-14
FC=${FC:-ifx}
FLAGS="-O3 -xcore-avx512 -qopt-zmm-usage=high -qopenmp"
[ "$FC" = gfortran ] && FLAGS="-O3 -march=native -mprefer-vector-width=512 -ffast-math -fopenmp -ffree-line-length-none -fallow-argument-mismatch -w"
M=../../D-REX_M ; S=../../shared_funct
$FC $FLAGS -o compare_rates $M/fabric_kind_dp.f90 module_beta.f90 $M/fabric.f90 strainLPO_beta.f90 odfdrx_beta.f90 \
    compare_rates.f90 $S/rotmat.f90 $S/dsyevq3.f $S/dsytrd3.f
ulimit -s unlimited ; OMP_NUM_THREADS=1 ./compare_rates ; rm -f *.mod *.o
