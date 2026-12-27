# Example: D-REX_M runs with different values of one parameter
#
#    julia run_drexm.jl run     run the models here, one after the other
#    julia run_drexm.jl pbs     submit one PBS job for each model (on the login node)

include(joinpath(@__DIR__, "DREXM.jl"))
using .DREXM

mode = isempty(ARGS) ? "run" : ARGS[1]
mode in ("run", "pbs") || error("use: julia run_drexm.jl run, or julia run_drexm.jl pbs")

##############################################################################
# A) Set these parameters

input   = joinpath(DREXM.ROOT, "cookbooks", "2Dcartesian_convection", "drexm_input.dat")
outdir  = "drexm_runs"               # one folder for each model is created here
threads = 14                         # OpenMP threads of each MPI process

p = read_input(input)                # original values
p["nproc1"] = 2                      # MPI processes = nproc1 x nproc2 x nproc3
p["nproc3"] = 1
p["size3"]  = 8                      # 8^3 crystals

mobility = [10, 50, 125]             # values of the parameter Mob(1)

# PBS jobs
pbs = (nodes    = 1,
       walltime = "02:00:00",
       queue    = "",                # "" = default queue
       setup    = "",                # e.g., "module load intel hdf5"
       pbs_pro  = false)             # true = resources with the syntax of PBS Pro and OpenPBS

##############################################################################
# B) Run

for M in mobility

    # Copy of the input with the value of this model, and its own output folder
    q = change(p, "Mob(1)" => M, "output_dir" => joinpath(outdir, "Mob_$M"))

    # Wait until the run ends, or submit the job and go on with the next model
    if mode == "run"
        run_drexm(q; threads = threads)
    else
        submit_drexm(q; threads = threads, name = "drexm_Mob$M", pbs...)
    end

end
