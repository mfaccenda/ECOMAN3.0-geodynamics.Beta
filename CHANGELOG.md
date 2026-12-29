
# Change Log
All notable changes to this project will be documented in this file.
 
The format is based on [Keep a Changelog](http://keepachangelog.com/)
and this project adheres to [Semantic Versioning](http://semver.org/).
 
## [2.0] - 2024-02-01
 
Release of [`ECOMAN2.0-geodynamics`](https://github.com/mfaccenda/ECOMAN2.0-geodynamics.git)
 
### Major changes relative to ECOMAN1.0

- `D_REX_S`: 
   - postPerovskite fabric 
   - new MATLAB file for plotting fabrics (M-/J-index, fraction of anisotropy classes)

- `D_REX_M`: 
  - postPerovskite fabric 
  - MPI parallelization 
  - definition of max\_strain above which no more aggregate deformation and advection
  - elastic tensors for isotropic aggregates computed without averaging random orientatons (acs0) but with average. For isotropic rocktypes (3 for D-REX; 2,3,4,5 for SBFTEX), directly taken from databases
  
- `EXEV`: 
  - new DEMelastic: use the DEM theory to compute elastic tensor of a two-phase composite made by ellipsoidal inclusions in a background matrix
  - new MATLAB files readDEMelastic.m and readDEMviscous.m to plot elastic and viscous tensor properties in a Flinn diagram
  
- `VIZTOMO`:
  - possibility to plot fraction of anisotropy classes (triclinic, monoclinic, orthorhombic, tetragonal, hexagonal)
  
- `SKS-SPLIT`: now included in ECOMAN2.0-seismology.SKS-SPLIT

--------------------------------------------------------------------------------------------

## Optimised version of ECOMAN3.0-geodynamics.Beta - 2026-12-24

Same physics and output files. The input files of `D_REX_S` and `D_REX_M` have one new line, `drexlpoinitmod`, and those of `D_REX_M` also `fieldtype`. Before the corrections and the new initial orientations listed below, the elastic tensors differ from those of the Beta version by < 2e-4 (relative).

Corrections (2026-12-25) in `D_REX_M`:
   - `tensor_calc.f90`: the Reuss average of aggregates with an isotropic minor phase (garnet, MgO) uses the compliance of that phase, not its stiffness. Changes rocktypes 2, 4 and 5 when Xol < 100% and fractvoigt < 100%
   - `tensor_calc.f90`: isotropic main phases are included in the average when ptmod = 0 (rocktype 3 with D-REX; rocktypes 2 to 5 with ODFTEX and Xol = 100%)
   - `eulerian2D.f90`, `eulerian3D.f90`: sign of the intermediate Runge-Kutta positions of aggregates that cross the upper periodic boundary
   - `strainLPO.f90`: cycles with 1 to 1.5% strain are now divided in two strain steps. Before, the strain above 1% was lost

SPO models (`EXEV/spo.f90`, used by `D_REX_S` and `VIZTOMO`):
   - reading `meltfilename` from `spo_input.dat` overwrote other variables in memory. `D_REX_S` could crash with "already allocated variable"
   - `VIZTOMO` no longer reads `meltmark`, nor frees `X1`, `X2`, `X3`, when they are not allocated: the layered model always stopped there
   - the rock databases are now read by `load_database` (`shared_funct/readfunct.f90`), which stops the run if they cannot be read, for example if the HDF5 library has no gzip support
   - STILWE with moduli from the databases: the elastic tensor is in GPa (it was in MPa)
   - STILWE at grain scale: the density is no longer summed over the whole P-T grid
   - STILWE at rock scale: Vp and Vs were exchanged
   - `VIZTOMO`: `mx3` in `SPO/Cijkl*.h5` was a copy of `mx2`
   - `VIZTOMO`, STILWE with moduli from the databases: the LPO is now removed from the aggregates that are not sufficiently deformed (`ln_fse < ln_fse_min`), as stated in the output message. Their elastic tensor is reduced to its isotropic part. The condition was never true before

`VIZTOMO`: `vpmax` and `dvsmax` are 0 for rock type 3, for which they are not computed (they contained random values)

`VIZTOMO`: the elastic tensor assigned to the empty nodes of the Eulerian grid is in GPa (it was in Pa). Vp and Vs of these nodes were 31623 times too large, and `dVp`, `dVs` were wrong in all nodes at the same depth

Compilation: all programs compile with the Intel and GNU compilers, on Intel and AMD CPUs
   - the flags can be set with the environment variable `FFLAGS` before running `bash_compile`; the default flags have not changed, except for `VIZTOMO`, which now uses the same as `D_REX_S` and `D_REX_M`
   - `VIZTOMO`, `VIZVISC`, `DEMviscous`: integer switches are compared with 0 in the IF conditions (needed by GNU)
   - `VIZVISC`: corrected list of files in `bash_compile` (it did not compile)

`VIZVISC`: the viscosity contrasts of the DEM database are read with the name used by `DEMviscous` (`etacontr`). Before, they were not read and the largest contrast of the database was used, whatever the value of `etac`

`VIZVISC`: the DEM database is searched along the axes used by `DEMviscous`, log10(a1/a3) and log10(a2/a3). Before, the first axis was taken as log10(a1/a2) and the search ended where the database is empty: most aggregates had a zero tensor and were excluded from the Eulerian grid

Initial crystal orientations (`shared_funct/initorient.f90`, new) in `D_REX_S` and `D_REX_M`:
   - ODFTEX (texmod = 1): always the super-Fibonacci set, evenly spaced, see below
   - D-Rex (texmod = 0): selected with the new input variable `drexlpoinitmod`. The regular grid of Euler angles, used before, gave weaker fabrics: in simple shear to a shear strain of 10, with 2197 crystals and Mob = 125, the maximum S-wave anisotropy was 7.0% instead of 9.1%
      - `drexlpoinitmod` = 1: super-Fibonacci set, evenly spaced taking into account the orthorhombic symmetry of the crystals
      - `drexlpoinitmod` = 2: original D-Rex start, with one crystal at a random position in each cell of the regular grid. The seed is that of the original code, but the random numbers depend on the compiler
   - the input files need the new line `drexlpoinitmod` after `texmod`, also with texmod = 1. All the input files of the repository are updated
   - results with texmod = 0 differ from those of the previous versions. The `fossilfabric.h5` file should be computed again with `D_REX_S`, and each time `drexlpoinitmod` is changed

ODFTEX (`odfdrx.f90`, rewritten) in `D_REX_S` and `D_REX_M`:
   - initial orientations: evenly spaced set instead of the regular grid of Euler angles. In the grid no [001] axis of olivine is closer than 20-30 degrees to the axis x3, and the only active slip system, (010)[100], does not change the [001] axes: they only follow the rotation of the flow. When the flow rotates about x3 (all the 2D models in Cartesian coordinates) the maximum of [001] was thus replaced by a ring, and the anisotropy was too weak: in the 2D convection cookbook the median error of the elastic tensors with 1728 crystals was 11%, now it is 1%
   - new solution of the same equations, exact for a constant strain rate in the frame that rotates with the flow and without trigonometric functions. With the same initial orientations the elastic tensors differ by < 0.2% of their anisotropic part. In the 2D convection cookbook the fabric calculation is about 15 times faster and the memory for the aggregates is 40% less
   - olivine and enstatite have the same texture: their elastic tensors are averaged together
   - `odf` in the output files of `D_REX_S` contains the volume fractions of the crystals, with sum 1, also for ODFTEX. Before, it was the orientation density at the crystal, which `viz/read_Cij_LPO.m` used as a volume fraction
   - `viz/read_Cij_LPO.m`: the pole figures of enstatite use the volume fractions of enstatite (they used those of olivine, because of a misspelled name)
   - input files: with texmod = 1 the recommended values are `lambda(1)` = 2.6 and `Mob(1)` = 5, as in Ribe et al. (2026). The tests of the article (simple shear and uniaxial compression) repeated with the new initial orientations give the best fit for `lambda` between 2.3 and 2.9

Input files (2026-12-26): texmod = 0 (D-Rex) in all the files. `D_REX_M/drexm_input_default.dat` and the 2D Cartesian convection cookbook had texmod = 1: they now also have the values for D-Rex, `lambda(1)` = 5 and `Mob(1)` = 10. To use ODFTEX set texmod = 1, `lambda(1)` = 2.6 and `Mob(1)` = 5

File names: the number in the names of the `vtp`, `Cijkl`, `eulerian`, `lagrangian`, `3Dfse`, `azianis` and `psitomo` files has 5 digits in all programs (before, `D_REX_M` used 5 digits, `VIZTOMO`, `VIZVISC` and the cookbooks used 4). `cookbooks/rename_vtp_files.sh` renames existing `vtp` files

- `D_REX_M` (2026-12-29): `tensor_calc.f90`, exact isotropic elastic tensor for the undeformed aggregates below the upper mantle (D-Rex). Before, it was the average over the initial orientations of the crystals, with an anisotropic part up to 0.012% with `drexlpoinitmod` = 1 and 0.12% with `drexlpoinitmod` = 2. The other elastic tensors do not change

- D-REX_M, placement of the processes and log (2026-12-29):
   - `pbs_drex_m`, `slurm_drex_m`, `RUN` and the Julia wrapper start D-REX_M with `mpirun --map-by socket --bind-to socket` (Open MPI) instead of `--bind-to none`: each process uses the cores of one socket, close to its memory. With `--bind-to none` the system can move the threads to other sockets. On a machine with several sockets of 28 cores (4 processes with 28 threads) the time was 90 s, instead of 92 to 120 s. In the scripts the options are in the variable `BIND`. If the threads of one process are more than the cores of a socket, use `--bind-to none`
   - `D-REX_M.f90`: the first line of the log gives the branch of the program
   - `read_input_file.f90`: `fieldtype` is written in the log also in steady state, where it is not used. `fractvoigt` is written in %: before, the log gave 0.50 % for 50 %. The value used in the calculation was right, so the results do not change

- `D_REX_M` (2026-12-28): new organisation of the calculation. Same physics, input files and output files. The report `D-REX_M/D-REX_M_optimization_report.pdf` describes the changes, their effect on time and memory, and how to run the code. Times and memory (sum of all the processes) of the version of 2026-12-27 and of this one, with 2 MPI processes of 2 threads:

| model | time (s) | memory (MB) |
|---|---|---|
| 3D Cartesian slab, 20 files, 52800 aggregates of 512 crystals | 6.7 -> 1.2 | 743 -> 175 |
| same, 1000 crystals, 4 outputs | 15.8 -> 3.0 | 1272 -> 737 |
| same, 145^3 nodes, 8 files, 216 crystals | 6.3 -> 0.9 | 1332 -> 720 |
| 2D polar subduction, 1082 aggregates of 512 crystals | 2.7 -> 0.5 | 221 -> 141 |
| 3D global model on the Yin-Yang grid, 156194 aggregates of 512 crystals | 3.9 -> 0.6 | 806 -> 230 |
| 2D convection with ODFTEX, 2400 aggregates of 1728 crystals | 1.3 -> 0.4 | 182 -> 123 |
| same, 9600 aggregates | 2.8 -> 1.0 | 361 -> 130 |

   - `D-REX_M.f90`: each aggregate is computed along its whole path (backward advection, deformation, elastic tensor) before the next one. Before, all of them were advanced together, one cycle at a time. In memory there are only the results of all the aggregates (about 300 bytes each), and not their trajectories and fabrics. The environment variable `DREX_TRAJ` has no effect any more
   - `timeinterp.f90`: the velocity, Fd, T and P of all the files are in memory in single precision (16 bytes per node and file, 24 with T and P), in one copy for all the MPI processes of a computer (MPI-3 shared memory). Before, each process had its own copy. With more than one output, or if the memory of the computer is not enough for all the files (see the estimate below), the run is divided in parts of one or more files, and the fabrics of all the aggregates are saved between a part and the next one (8 bytes per crystal of each phase; before 12). The available memory is read from the system, and is not larger than the limit of the job given by PBS or Slurm (control groups of Linux). If it is not known (e.g., macOS) the limit is 0.5 GB
   - `DistGrid.F90`: the aggregates of each MPI process are scattered in the whole domain, and no longer in a block. All the processes have almost the same work: the slowest one takes 1.05 to 1.2 times the mean time, instead of 1.35 to 1.9 times with 8-16 processes and 3.3 to 3.7 times with 64. `nproc1`, `nproc2`, `nproc3` have been removed from the input files: the number of processes is that of the `mpirun` command, and it can be any number. The old input files, that contain them, can still be used. If the MPI library of `mpirun` is not the one used to compile, each process would make the whole run alone: `read_input_file.f90` finds it and stops the run with an error message. In the Julia wrapper the number of processes is the argument `nproc` of `run_drexm` and `submit_drexm`. The order of the aggregates in the output files is the same
   - `fabric.f90`: D-Rex computes the rates of rotation and grain boundary migration once for each strain step, at its middle (midpoint method), and not twice. Orientations at the middle of the step from the rates of the previous step; exact solution for the crystals below the threshold of grain boundary sliding
   - `strainLPO.f90`, `pathline.f90`: consecutive strain increments of an aggregate are added up to 2.5% (before 1%), but only if their velocity gradients are similar. Larger increments are divided in steps of 2.5%
   - `odfdrx.f90`: ODFTEX with steps of 5% (before 2%) and a 4th order method, that takes into account the change of the strain rate during the step
   - rms error of the elastic tensors (% of the anisotropic part, 216 crystals) compared with converged solutions (strain steps of 0.5%, timestep 4 times shorter, double precision), before -> now: 2D convection 0.28 -> 0.25, spherical slab 1.5 -> 0.2 (olivine) and 5.5 -> 0.5 (other phases), polar convection 2.1 -> 2.1 and 0.8 -> 0.8, CitcomS models 0.4-0.5 -> 0.7-0.9 (olivine: the median is the same or smaller, 0.14-0.15, but in 1 to 3 aggregates of 1332, where a few crystals prevail, the error is up to 16-24%, before 5-11%) and 0.26 -> 0.12. With ODFTEX 0.39 -> 0.36, 0.16 -> 0.14, 1.9 -> 1.9. The difference between the two versions is < 0.2% of the elastic tensors, 0.5% in one aggregate of a CitcomS model
   - `tensor_calc.f90`: Voigt and Reuss averages of orthorhombic crystals from 45 sums over the crystals: same result, 30 times faster. `shared_funct/initorient.f90` (2 to 4 times faster) and `shared_funct/inverse.f90` (inverse of a 6x6 matrix): same results
   - `eulerian.f90`, `pathline.f90` (new) replace `eulerian2D.f90` and `eulerian3D.f90`. The same routines are used for all the grids
   - corrections:
      - rocktype in the output file at the time of the output (before, at the start of the last cycle)
      - 2D models: aggregates outside the grid use the velocity of the closest point of its boundary
      - spherical grids: the velocity along the longitude is 0 at the poles, where the longitude is not defined
      - the change of the velocity listed in the log file does not depend any more on the number of MPI processes
   - the file `cycle.txt` is no longer written, because there is no common cycle of all the aggregates. The log file is shorter

- `D_REX_M` (2026-12-28): the end of the log file gives the peak memory of the run, for each computer (node) and, with more than one, also the total (`peakmem.f90`, new). Memory shared by the MPI processes is counted once. It is read from the files of Linux in `/proc`: in macOS it is not known. It differs by less than 5% from the memory measured from outside in 5 models with 1 to 4 processes
   - `timeinterp.f90`: the beginning of the log gives the estimated memory for each node (computer), and the mean for each MPI process: velocity files, aggregates saved between the parts of the run, and all the rest, that depends on the number of aggregates, MPI processes and threads. The run is divided in parts only if 1.2 times this estimate is more than the available memory. Before, it was divided when the files needed more than 1/4 of the memory. In 10 runs the estimate is 3 to 39% more than the measured peak (3 to 4% in the runs with 1.5 GB of files, all in memory)
   - the suggested memory for the job, 1.2 times the estimate or the peak (the largest), is given after the estimate and at the end of the log. With this memory the run is not divided to save memory. If it can run with less, the log gives also the minimum
   - warning at the beginning of the log if the available memory is less than the estimate. In this case the system can stop the run (signal 9), and D-REX_M cannot write any other message

- Scripts for clusters (2026-12-28):
   - `D-REX_M/pbs_drex_m`, `D-REX_M/RUN` and the Julia wrapper start D-REX_M with `mpirun --bind-to none` (Open MPI) and `I_MPI_PIN_DOMAIN=omp` (Intel MPI). Without them the threads of a process can run on the same core. All the examples use 2 MPI processes, as the resources of the PBS script
   - `D-REX_M/pbs_drex_m` and `D-REX_M/slurm_drex_m` write the messages of D-REX_M also in `drexm.log`, to follow the run with `tail -f drexm.log`
   - new Slurm scripts, one for each PBS script: `slurm_drex_m`, `slurm_julia`, `slurm_viztomo`, `slurm_vizvisc` and `slurm_dem` (`EXEV/DEMelastic` and `EXEV/DEMviscous`)
   - `cookbooks/2Dpolar_convection/drexm_input.dat`: `input_dir` is now the folder that contains the `vtp` file

- `D_REX_S` (2026-12-28): uses the new routines of `D_REX_M`, 2 times faster with 1728 crystals. In `fossilfabric.h5` the finite strain tensor and the fabric are at the same strain (before, one step apart)

- `D_REX_S`, `D_REX_M`:
   - `fabric.f90` (new): rates of crystal rotation and grain boundary migration computed in the crystal frame, orientations as quaternions, vectorised
   - `fabric_kind_sp.f90`, `fabric_kind_dp.f90` (new): working precision, selected in `bash_compile`
   - `strainLPO.f90`: uses `fabric.f90`; `deriv` removed; `eigen_fse` does not modify the FSE
   - `tensor_calc.f90`: 6x6 averaging for Voigt and Reuss at once

- `D_REX_M`:
   - D-Rex (texmod = 0): the small strain increments of an aggregate are added, and its fabric is updated only when they reach the maximum strain step (2026-12-26; 1%, now 2.5%, see above). Before, it was updated at every cycle, unless the environment variable `DREX_DSMERGE` was set: this variable has been removed. The rms difference in the anisotropic part of the elastic tensors is 0.1-0.3%. The fabric calculation is up to 4 times faster where the strain in each cycle is much less than 1%, and takes the same time where it is larger
   - `julia/` (new, 2026-12-27): Julia wrapper that reads and modifies `drexm_input.dat`, runs `drex_m` and submits it to a PBS queue. See `D-REX_M/julia/README.md`
   - runs with a single MPI process
   - aggregates deleted at the start (yin-yang grids) are not processed
   - the unused serial routine `stifftenzsave` has been removed
   - `eulerian2D.f90`, `eulerian3D.f90`, `loadsave.f90` (2026-12-26): the velocity gradient of an aggregate is computed directly from the velocity at the nodes of its cell, as the derivative of the interpolated velocity that moves the aggregate. The arrays `Dij` and `Ux` have been removed (96 bytes per grid node for each MPI process: with 145^3 nodes, 400 MB instead of 650 MB per process), and the files are loaded up to 3 times faster
      - the divergence is that of the whole cell (0 with ODFTEX), because the interpolated velocity does not conserve the volume in each point
      - the results change, more where the grid is coarse: compared with a grid 3 times finer, the mean error of the elastic tensors of the 3D slab cookbook (37 nodes per side) decreases from 32.5% to 21.5% of the anisotropic part. In the 2D convection cookbook, compared with a grid 4 times finer, from 2.9% to 2.3%
   - `eulerian2D.f90`, `eulerian3D.f90`, `D-REX_M.f90` (2026-12-27): in each cycle the velocity gradient and Fd of an aggregate are computed at the middle of its path (new subroutines `midpoint2D` and `midpoint`, 2nd order Runge-Kutta) and not at its start. No new input parameter and no measurable increase of the computing time
      - rms error of the fabric (% of its anisotropy) compared with runs with cycles 4-8 times shorter: 2D convection cookbook from 2.1% to 0.3%, 3D Cartesian slab cookbook from 1.6% to 0.7%, 3D spherical slab cookbook from 1.2% to 0.8%. The results change by about the same amount
      - tested and not used: mean of 2 Gauss points (LPO calculation about 30% slower) and 4th order Runge-Kutta (about 60% slower). The error of the 3D Cartesian slab model with 1 file every 0.1 Myr is 0.6% with the middle of the path, 0.4% with both of them
      - the same gradient is used in the backward run for the strain that is compared with `strainmax`
   - `D_REX_M` (2026-12-26): grids with variable spacing along each axis. If the first `vtp` file contains the coordinates of the nodes (`Nodes/gx`, `gy`, `gz`, or `Grid/X1`, `X2`, `X3`) and their spacing is not constant, they are used in place of the regular grid; no new input parameter. Only the relative spacing is used, so units and origin are free: the limits of the grid are those of the `.dat` file. Files without coordinates or with constant spacing give the same results as before
   - `fegrid.f90` (2026-12-26): new Eulerian grid for global models made of columns of hexahedral finite elements, e.g., the caps of CitcomS. It is active when the `vtp` files contain `Grid/lon`, `Grid/colat`, `Grid/R` and `Grid/dims`; no new input parameter. Velocity, velocity gradient, P, T and Fd of the aggregates are computed from the 8 nodes of their element with linear shape functions, without interpolation to the Yin-Yang grid. The advection timestep is half of the shortest side of an element divided by the velocity for all the nodes except the fastest ones (less than 1 in 5000), where up to 2 elements can be crossed
   - `make_HDF5_vtp_files/CitcomS_to_DREX_M.m`, `make_HDF5_vtp_files/CitcomS_to_DREX_M.py` (new, 2026-12-26): MATLAB and Python scripts that convert the output of CitcomS (`GDA.h5`, `GDA.NNNNN.h5`) in `vtp` files. They have the same parameters and give the same files
      - the variable `gridmod` selects the grid of the `vtp` files: 1 (default) original grid of CitcomS, without interpolation; 2 Yin-Yang grid with the radial nodes of CitcomS; 3 Yin-Yang grid with constant spacing. `D_REX_M` recognises the grid from the file
      - Fd is computed at each node of the upper mantle from the flow laws of dry olivine (diffusion and dislocation creep, Hirth and Kohlstedt, 2003, with the activation energies and volumes in Becker, 2006), with the strain rate, T and P of the model and the grain size `grainsize` (default 5 mm). Below 410 km Fd = 1
      - the fields are saved in single precision and compressed with gzip. The HDF5 library uncompresses them when `D_REX_M` reads the files
   - `loadsave.f90` (2026-12-26): time-dependent models (`Tinit` < `Tend`). The flow of each `vtp` file is used from the time of the previous file to its own time (second value of the attribute `Time`), and the first file for the interval given by the first value of `Time`. Before, with `Tstp` > 1 the intervals of the backward run were zero or negative, and with `Tstp` = 1 they were always the first value of `Time`. The time saved in the `Cijkl` files is that of the `vtp` file (before, one interval later)
   - `timeinterp.f90` (new, 2026-12-27): time-dependent models (`Tinit` < `Tend`), interpolation in time of velocity, temperature, pressure and Fd between the `vtp` files. Before, the fields of a file were constant during its interval
      - it is selected with the new input variable `fieldtype`, in the line after `timemax`: 1 instantaneous fields, cubic polynomial through 4 files (two before and two after the current time); 2 averaged fields, parabola from 3 files whose mean over the interval is the field of the file. It has no effect on steady-state models (`Tinit` = `Tend`), whose results have not changed
      - the interval of a file is the difference between its time and that of the previous file. For the first file it is the first value of `Time`, and with `fieldtype` = 1 its field is constant during this interval
      - each file has at least 4 advection cycles, and the timestep is short enough for all the files used in the interval. See above for the files kept in memory
      - 2D convection model of 60 Myr, compared with a run with a file every 0.1 Myr: with a file every 1 Myr the rms error of the upper mantle fabric is 0.4% of its anisotropy, instead of 0.7% (averaged fields) and 13% (instantaneous fields). With a file every 2 Myr it is 1.1%, instead of 2.4% and 21%. With the velocity gradient at the middle of the path (see above) it is 0.2% and 1.0%
      - the elastic tensors are computed with temperature and pressure at the time of the output. In the 3D slab cookbook, using their mean over the last cycle would change Vp and Vs by 0.01-0.02% (rms), 0.3% at most
      - the log file lists the change of the velocity between consecutive files, 100*sqrt(sum(|V2-V1|^2)/sum(|V2|^2)) over the nodes in the region of the aggregates, with a warning if it is more than 20%. As a guide, a file each time the velocity has changed by about 10% gives an error of the fabric of 1-2%. In the two models tested it is 2-8% with a change of 16-17%, and 4-21% with a change of 27%
      - comments that explain each step of the calculation in `timeinterp.f90`, `D-REX_M.f90` and `strainLPO.f90`
      - all the input files of the repository are updated. `fieldtype` = 2 in the 3D sinking slab cookbooks, whose fields are averages
   - `loadsave.f90` (2026-12-26): values of Fd < 0 or > 1 in the `vtp` files give one warning with the number of nodes, not a line for each node. Differences < 1e-6 are ignored: they are rounding errors of the interpolation, and gave log files of up to 190 MB

- `VIZTOMO` (2026-12-26): results equal to those of the previous version except for rounding errors and for the corrections listed below, and independent of the number of threads. The files of the global cookbook are computed 57 times faster, those of the other cookbooks 15 to 57 times (4 threads, GNU compiler); memory 10 to 40% less. Most of the gain is in the maximum Vp and dVs: without them the files are computed 1.3 to 4 times faster
   - `voigt21.f90` (new): elastic tensors stored as 21 moduli, with the operations on them
   - `lagrangian.f90`: the search of the maximum Vp and dVs is vectorised, parallel, and takes opposite directions once
   - `eulerian.f90`: the interpolation of the aggregates on the nodes, the loops on the grid and the formatting of the specfem3D and PSI files are parallel; the grid cell of an aggregate is found without a search. The log contains the number of empty nodes, not a line for each of them
   - `spo.f90` (also `D_REX_S`): vectorised interaction tensor for the DEM model; the layered model reads one rock database at a time (400 MB less)

- `VIZTOMO` (2026-12-26): new icosahedral grid for the Eulerian fields of global models (`icogrid.f90`, new), in place of the Yin-Yang grids. It is a single closed mesh with almost uniform node spacing, without overlaps or boundaries, written in one file (`eulerian*.h5`, cells of type Wedge; no `eulerianY*.h5`)
   - it is selected with the new input variable `icofact`, in the line after `nx31`: ratio (>= 1) between the horizontal node spacing and the aggregate spacing in `D_REX_M`, read from the `Cijkl` file. `icofact` = 1 gives the finest grid allowed. With `icofact` = 0, or without this line (input files of previous versions), the Yin-Yang grids are used as before
   - the grid is never finer than the aggregates: the shortest horizontal distance between nodes, measured at the bottom of the grid, is >= `icofact` * the aggregate spacing, and `nx21` is reduced if the radial spacing is smaller than that of the aggregates. The longest distance is 1.22 times the shortest
   - axis 2 is used as before, axes 1 and 3 are ignored. The PSI and specfem3D files, and `reflectmod`, need the regular grids: they are not available when `icofact` > 0, with a warning
   - the mean Vp and Vs used for `dVp` and `dVs` (`dvpvsmod` = 1) are computed on the whole sphere, not only on the Yin grid

- `VIZTOMO` (2026-12-26): comparison of global models with tomography models (`tomography.f90`, new). It needs the icosahedral grid (`icofact` >= 1) and is selected with the optional lines at the end of `viztomo_input.dat` (`tomomod`, `tomolmax`, `tomodep`, `tomofile`, `tomovs`, `tomodvsmodel`, `tomoxi`, `tomoazi`, `tomophi`)
   - S-wave anomaly, radial anisotropy (N/L - 1) and azimuthal anisotropy (G/L, i.e. peak-to-peak variation of Vsv), all in %, at the chosen depths. Both models are filtered to spherical harmonic degrees <= `tomolmax`, with generalised harmonics for the azimuthal anisotropy
   - `tomofile` can be a NetCDF-4 file, as those of the EarthScope EMC catalogue, read with the HDF5 library (which must include zlib), or a text file as SL2016svA (Schaeffer et al., 2016)
   - output: `tomo*.h5` and `XDMF.tomo*.xmf` (both models and the angle between their fast directions on spheres at all depths; use the filter Threshold with Depth in Paraview), `tomo*.txt` (correlation, mean angle, rms at each depth)
   - the vectors in `azianis*.h5` do not change: their length is G in GPa, not in %

- `viztomo_input.dat` (2026-12-26): all the input files of `VIZTOMO` and of the cookbooks contain the new lines, `icofact` and the block on the tomography models. They are switched off (0) in the cookbooks, except `icofact` = 1 in `3Dspherical_global`, which therefore no longer writes the PSI file (`psitomomod` = 0)
   - `VIZTOMO/viztomo_input.dat` is now `VIZTOMO/viztomo_input_default.dat`, as in `D-REX_M`: paths to be set, all flags off and empty grid

- `VIZTOMO` (2026-12-26): smaller output files. The files for visualization (`eulerian`, `azianis`, `tomo`, `lagrangian`, `3Dfse`) are written in single precision; the calculations, the text files, the elastic tensors in `SPO/Cijkl*.h5` and the node coordinates `X1`, `X2`, `X3` stay in double precision. Relative differences < 1e-7
   - the list of the nodes of the cells (`connectivity`) is compressed without loss, if HDF5 was built with zlib. ParaView, h5py and MATLAB read it as before

- `VIZTOMO` (2026-12-26): with `azimod` = 1 the azimuthal anisotropy (`azianis` files of 3D models, `eulerian` files of 2D models) is the peak-to-peak variation of Vsv with azimuth in %, 100*sqrt(Gc^2+Gs^2)/L, as in the `tomo` files. Before, it was sqrt(Gc^2+Gs^2) in GPa. The scale bar is now 1% (before, 1 GPa)

- `VIZTOMO` (2026-12-27): new options for `Vs` and `dVs` of the Eulerian grid: 3 = Vsv, 4 = Vsh, 5 = isotropic Vs from the Voigt average of both, ((2*Vsv^2 + Vsh^2)/3)^0.5
   - `vpvsmod` = 3, 4, 5: velocity written in `Vs`. `Vp` is isotropic. The anomalies follow it when `dvpvsmod` = 1 or 2
   - `dvpvsmod` = 3, 4, 5: velocity used for `dVs`, relative to its horizontal average, whatever the velocity in `Vs`. For example, `vpvsmod` = 1 and `dvpvsmod` = 3 give the isotropic Vs and the anomaly of Vsv
   - options 1 and 2 do not change. Option 1 uses the isotropic part of the whole elastic tensor, so it differs from option 5 when the tensor is anisotropic
   - nodes that are not sufficiently deformed (`ln_fse < ln_fse_min`) are isotropic, as for `radialmod`

- `VIZTOMO` (2026-12-27): `tomosv` is now `tomodvsmodel`, the velocity of the geodynamic model used for `dVs` in the `tomo` files, and has the same numbers as `dvpvsmod`: 3 = Vsv, 4 = Vsh (new), 5 = isotropic Vs (Voigt average of both). Before, 1 = Vsv and 2 = Voigt average: files with `tomosv` or with these values stop with a message.
   - `tomoxi` given as Vsh is compared only with `tomodvsmodel` = 3, because it needs the absolute Vsv in `tomovs`

- `VIZTOMO` (2026-12-28): with `tomomod` = 1 the `tomo` files contain the same fields as the Eulerian grid, filtered: `dVp` and `dVs` (`vpvsmod` and `dvpvsmod` > 0), radial anisotropy (`radialmod` > 0) and azimuthal anisotropy (`azimod` > 0), with the same definitions and units. The fields that are switched off are not written, and `tomodvsmodel` is used only with `tomomod` = 2
   - the radial anisotropy is therefore Vsh^2/Vsv^2 with `radialmod` = 1 (before, always 100*(Vsh^2/Vsv^2 - 1), which is still used with `tomomod` = 2)
   - nodes that are not sufficiently deformed (`ln_fse < ln_fse_min`) are isotropic, as in the `eulerian` and `azianis` files
   - `tomo*.txt` contains only the rms of these fields and the average radial anisotropy

Corrections (2026-12-26) in `D_REX_M`, included in the new calculation of the velocity gradient:
   - 2D models: the velocity gradient was wrong in the cells next to the non-periodic boundaries, because the derivatives normal to the boundary were 0 at the boundary nodes
   - 2D models in polar coordinates with ODFTEX: the condition of incompressibility was applied to the derivatives along Phi and R of the Cartesian components, which have different units
   - staggered grids (`basicstag` = 2): the shear components of the velocity gradient were not interpolated between the nodes. In 3D also the velocity was not interpolated in half of each cell, which gave wrong paths of the aggregates

Comments (2026-12-27): the new files explain the calculation step by step. Only comments have changed, not the code: `D-REX_M/fabric.f90`, `fegrid.f90`, `odfdrx.f90`, `julia/DREXM.jl`, `julia/run_drexm.jl`, `make_HDF5_vtp_files/CitcomS_to_DREX_M.m` and `.py`, `shared_funct/initorient.f90`, `VIZTOMO/tomography.f90`, `icogrid.f90`, `voigt21.f90`, `tests/compare_rates/compare_rates.f90`

Corrections (2026-12-26) in `VIZTOMO`:
   - `dec.f90` (also `D_REX_S`): symmetry axis of tensors with two equal eigenvalues, such as those of the layered model (STILWE). The axis was wrong or missing for most of the aggregates (70% in the 3D slab cookbook). Tensors without this symmetry give the same results as before
   - `loadgrad.f90`: the velocity gradient at the non-periodic boundaries of 3D models was not initialised. It is used by the DEM model, and gave wrong tensors or NaN in the cells next to the boundaries
   - DEM model with constant tensors (spomod = 2): the tensors computed for the different volume fractions were not passed to the threads, which used random values
   - DEM model with the LPO as matrix (spomod = 3): the matrix tensor was shared by all threads, which could overwrite it
   - DEM model: rounding of `Vmax/Vstp` (for example, 0.3/0.1 gave 2 steps), also in `D_REX_S`, and porosity of the geodynamic model higher than `Vmax`
   - `3Dfse*.h5`: the left stretch tensor had random non-diagonal terms. Only the aggregates inside the grid are saved
   - `psitomo*.dat`: the coordinates were all 0 because `rad2deg` was not set. Yin-yang grids: the arrays had half of the needed size
   - runs with several files (`Tinit` < `Tend`) stopped at the second file, and the limits of spherical grids were converted to radians at each file
   - files that contain only Fij (without `rho` and `Sav`) can be read again
   - length of the domain with periodic boundaries, used by the DEM model, and time in `XDMF.3Dfse*.xmf` and `XDMF.azianis*.xmf`
   - `reflectmod` = 3 or -3 in Cartesian models: the elastic tensors were mirrored along the vertical axis and not along axis 3, so the fast directions and the symmetry axes in the mirrored half were wrong
   - `vpvsmod` = 2 and `zoeppritzmod` = 2 in spherical models: the component of the propagation direction along the colatitude had the opposite sign. Directions along one axis or with `cosx3` = 90 are not affected
   - `radialmod` = 2: the radial anisotropy of the nodes that are not sufficiently deformed is 0% (it was 1%)
   - Yin-Yang grids: `dVp` and `dVs` are relative to the average of both grids at each depth, weighted by the area of the nodes and with the overlap counted once. Before, only the Yin grid was used
   - `spomod` > 0 with `Lagrangian` = 0: the SPO was ignored in the Eulerian files. `Lagrangian` is now set to 1, with a warning
   - icosahedral grid: the limits of axes 1 and 3 are ignored also in the `lagrangian` files
   - a missing `Cijkl` file stops the program with a message; output paths can contain spaces

--------------------------------------------------------------------------------------------

Release of [`ECOMAN3.0-geodynamics.Beta`](https://github.com/mfaccenda/ECOMAN3.0-geodynamics.Beta.git)
 
### Major changes relative to ECOMAN2.0

- `D_REX_M`:
   - possibility to utilize several lookup tables at once by defining the path and ID in initgrid.f90
   - particle position traced backward, which allows to follow the exact same path during the forward run 
   - upper mantle fabrics with ODFTEX (Ribe et al., 2025, submitted)

