# Julia wrapper of D-REX_M

`DREXM.jl` reads and modifies the input file of D-REX_M, runs `drex_m` with `mpirun`, and submits it to a PBS queue. It starts the compiled program, so the results are the same as without Julia. It needs Julia 1.6 or later, and no other package.

| File | Content |
|---|---|
| `DREXM.jl` | the wrapper |
| `run_drexm.jl` | example: runs with different values of one parameter |
| `pbs_julia`, `slurm_julia` | PBS and Slurm scripts that run `run_drexm.jl` inside a job |

## 1. Before the first run

Compile D-REX_M as usual (`bash_compile` in the folder `D-REX_M`). The wrapper uses `D-REX_M/drex_m` and `DATABASES` of the ECOMAN folder that contains it.

## 2. Modify the input file

```julia
include("DREXM.jl"); using .DREXM

p = read_input("../../cookbooks/2Dcartesian_convection/drexm_input.dat")

p                               # shows all the values
p["Mob(1)"]                     # one value

p["Tend"]       = 10            # change a value
p["lambda(1)"]  = 5
p["tau(1,2)"]   = 2.5
p["input_dir"]  = "/path/to/vtp_files"
p["output_dir"] = "/path/to/results"

write_input("drexm_input_new.dat", p)
```

- The names are those written after `#` in the file. The two folders have no name in the file: they are `input_dir` and `output_dir`.
- Only the values change. The comments and the order of the lines stay as they are, and the original file is not modified.
- A name that does not exist, or a decimal value for an integer, gives an error.
- Folders set from Julia start from the current folder, if they are relative. Relative folders already written in the file start from the folder `D-REX_M`, as when `drex_m` runs without Julia.

`change` makes a copy with other values, and `changes` lists the differences:

```julia
q = change(p, "Mob(1)" => 50, "size3" => 10, "output_dir" => "run_Mob50")
changes(p, q)
```

## 3. Run on the computer in use

```julia
run_drexm(q; nproc = 2, threads = 14)
```

`nproc` is the number of MPI processes, and `threads` is the number of OpenMP threads of each process. The function waits for the end of the run, and gives an error with the last messages of D-REX_M if the run has stopped before the end. The processes are started with `mpirun --map-by socket --bind-to socket:if-supported` (Open MPI): each process uses the cores of one socket, close to its memory. If `threads` is larger than the cores of a socket, use the argument ``mpirun = `mpirun --bind-to none` ``. Intel MPI ignores these options and uses the variable `I_MPI_PIN_DOMAIN`.

`<output_dir>` contains the usual `Cijkl*.h5` files and the folder `run`, with the input file used (`drexm_input.dat`) and the messages of D-REX_M (`drexm.log`). If the folder already contains a run, the wrapper stops. To repeat the run in the same folder use `overwrite = true`.

## 4. Run with PBS

### One job for each model (recommended)

On the login node, from Julia:

```julia
submit_drexm(q; nproc = 2, threads = 28, nodes = 1, walltime = "02:00:00", queue = "sm",
             setup = "module load intel hdf5")
```

It writes the PBS script `<output_dir>/run/drexm.pbs`, submits it with `qsub` and returns the identifier of the job. Julia is not needed on the compute nodes. Use `qstat` to follow the job, and `finished("<output_dir>")` to know if D-REX_M has reached the end.

- `setup`: the commands that prepare the compiler, MPI and HDF5 on the cluster, the same as in your PBS scripts.
- Resources: with 2 MPI processes of 28 threads (56 cores) the job asks for `nodes=1:ppn=2:ncpus=28`, as in `D-REX_M/pbs_drex_m`. With `pbs_pro = true` it asks for `select=1:ncpus=56:mpiprocs=2:ompthreads=28`, the newer syntax of PBS Pro and OpenPBS.
- `options`: other PBS options, for example `options = ["-l mem=50gb", "-A project"]`.
- `submit = false`: only writes the script, to read it before `qsub`.

If a job ends without results, look at `run/pbs.log` (messages of the job, for example a wrong `module load`) and at `run/drexm.log` (messages of D-REX_M).

For several models, set the parameters in section A of `run_drexm.jl`, then:

```
julia run_drexm.jl pbs
```

### All the models in one job

For many short runs. Set section A of `run_drexm.jl`, and the resources in `pbs_julia`, then:

```
qsub pbs_julia
```

The models run one after the other. Julia must be available on the compute nodes.

With Slurm use `slurm_julia` in the same way: `sbatch slurm_julia`. `submit_drexm` works only with PBS.

## 5. Several values of a parameter

```julia
for M in (10, 50, 125)
    q = change(p, "Mob(1)" => M, "output_dir" => "Mob_$M")
    submit_drexm(q; nproc = 2, threads = 28)
end
```

Each model needs its own `output_dir`. Several runs can be active at the same time, because each one has its own working folder.
