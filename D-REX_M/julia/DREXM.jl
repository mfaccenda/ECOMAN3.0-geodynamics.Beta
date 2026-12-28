"""
Julia wrapper of D-REX_M: reads, modifies and writes `drexm_input.dat`, runs `drex_m` with
`mpirun`, or submits it to a PBS queue. No other Julia package is needed.

    include("DREXM.jl"); using .DREXM

    p = read_input("../../cookbooks/2Dcartesian_convection/drexm_input.dat")
    p["output_dir"] = "my_run"
    p["Mob(1)"] = 50
    run_drexm(p; nproc = 2, threads = 14)         # run here
    submit_drexm(p; nproc = 2, threads = 28)      # or submit a PBS job

See README.md in this folder.
"""
module DREXM

export read_input, write_input, change, changes, run_drexm, submit_drexm, finished

"Folder of ECOMAN, with `D-REX_M/drex_m` and `DATABASES`"
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

#--------------------------------------------------------------------------------------------
# Names of the values in drexm_input.dat, in the order in which read_input_file.f90 reads them
#--------------------------------------------------------------------------------------------

# r = rocktype (1-5), n = number of slip systems. For example lpo(1) gives "stressexp(1)", "Mob(1)", etc.
layer(r)  = ["Xol($r)", "minx2($r)", "maxx2($r)"]
lpo(r)    = ["stressexp($r)", "Mob($r)", "chi($r)", "lambda($r)", "fractdislrock($r)"]
tau(r, n) = ["tau($r,$i)" for i in 1:n]
db(r)     = ["single_crystal_elastic_db($r,$i)" for i in 1:2]

# If a value is added to the input file, or removed, this list must be changed too, and INTEGERS if it is an
# integer
const NAMES = vcat(
    ["input_dir", "output_dir"],
    ["Tinit", "Tstp", "Tend", "OutputStep", "timemax", "fieldtype"],
    ["dimensions", "cartspher", "basicstag"],
    [n for i in 1:3 for n in ("x$(i)min", "x$(i)max", "nx$i", "x$(i)periodic")],
    [n for i in 1:3 for n in ("mx$(i)min", "mx$(i)max", "mx$(i)stp")],
    ["size3"],
    layer(1), lpo(1), tau(1, 5), db(1),
    layer(2), lpo(2), tau(2, 9), db(2),
    layer(3), db(3),
    layer(4), lpo(4), tau(4, 12), db(4),
    ["Xol(5)"], lpo(5), tau(5, 10), db(5),
    ["fossilfabric"],
    [n for i in 1:3 for n in ("mx$(i)minfab", "mx$(i)maxfab")],
    ["texmod", "drexlpoinitmod", "fsemod", "uppermantlemod", "fractdislmod",
     "fabrictransformmod", "ptmod", "eosmod", "fractvoigt"])

# The two folders are the only values that are text
const FOLDERS = ("input_dir", "output_dir")

# Values that D-REX_M reads as integers. All the others are real numbers
const INTEGERS = Set(filter(NAMES) do n
    occursin(r"^(nx\d|x\dperiodic|size3|single_crystal.*|fossilfabric|\w+mod)$", n) ||
    n in ("Tinit", "Tstp", "Tend", "OutputStep", "fieldtype", "dimensions", "cartspher", "basicstag")
end)

#--------------------------------------------------------------------------------------------
# Input file
#--------------------------------------------------------------------------------------------

"Input file of D-REX_M: all its lines, and the line of each value. See [`read_input`](@ref)"
struct Input
    lines::Vector{String}
    row::Dict{String,Int}
end

# Functions that make p["name"], keys(p), haskey(p, "name") and copy(p) work as for a dictionary.
# The position of the values (row) never changes, so that copies can share it
Base.copy(p::Input) = Input(copy(p.lines), p.row)
Base.keys(p::Input) = NAMES
Base.haskey(p::Input, name::AbstractString) = haskey(p.row, name)

"""
    p = read_input(file)

Read an input file of D-REX_M. `p["Tend"]` gives a value, `p["Tend"] = 10` changes it.
The names are those written after `#` in the file, for example `"lambda(1)"` or `"tau(1,2)"`.
The two folders are `"input_dir"` and `"output_dir"`. The comments of the file are kept.
"""
function read_input(file::AbstractString)
    # Step 1: the values have no name for D-REX_M, which reads them one after the other. The n-th
    # line that is not empty and not a comment has the n-th name of the list NAMES. The first lines of
    # the files made before 2026-12-28 (nproc1, nproc2, nproc3) are not used any more
    lines = readlines(file)
    row = Dict{String,Int}()
    n = 0
    for (i, line) in enumerate(lines)
        (startswith(line, '#') || isempty(strip(line))) && continue    # as in readfunct.f90
        n == 0 && occursin(r"^[\s\d]+(#|$)", line) && continue
        n == length(NAMES) && break
        n += 1
        name = NAMES[n]
        if !(name in FOLDERS)
            # Step 2: the name after # must be the same. Otherwise a line is missing or has moved
            m = match(r"#\s*([A-Za-z]\w*(?:\([\d,]+\))?)", line)
            found = m === nothing ? "no name" : m[1]
            found == name || error("$file, line $i: expected $name, found $found.\n",
                "The values must be in the same order as in D-REX_M/drexm_input_default.dat")
        end
        row[name] = i
    end
    n == length(NAMES) || error("$file: the value of $(NAMES[n+1]) is missing")
    p = Input(lines, row)
    foreach(name -> p[name], NAMES)                                    # check all the values
    return p
end

"""
    write_input(file, p)

Write the input file of D-REX_M.
"""
write_input(file::AbstractString, p::Input) = (write(file, join(p.lines, '\n') * "\n"); file)

function line_number(p::Input, name::AbstractString)
    # Name not found: the error message shows the names that start with the same 3 letters
    haskey(p.row, name) && return p.row[name]
    similar = filter(n -> startswith(lowercase(n), lowercase(first(name, 3))), NAMES)
    error("no value named \"$name\" in the input file",
          isempty(similar) ? "" : ". Similar names: " * join(similar, ", "))
end

function Base.getindex(p::Input, name::AbstractString)
    # The value is the first word of the line, or the whole line for the folders
    line = p.lines[line_number(p, name)]
    name in FOLDERS && return String(rstrip(line))
    word = String(first(split(line)))
    # Fortran writes the exponent of a real number also with d (1.5d-15), Julia only with e
    value = name in INTEGERS ? tryparse(Int, word) :
            tryparse(Float64, replace(lowercase(word), 'd' => 'e'))
    value === nothing && error("wrong value of $name in the input file: $word")
    return value
end

function Base.setindex!(p::Input, value, name::AbstractString)
    i = line_number(p, name)
    if name in FOLDERS
        # A relative path starts from the current folder
        p.lines[i] = folder(abspath(expanduser(String(value))))
    else
        # Only the first word of the line is replaced, aligned to the right, so that the comment stays
        # in the same column
        m = match(r"^(\s*\S+)(.*)$", p.lines[i])
        p.lines[i] = lpad(fortran(name, value), length(m[1])) * m[2]
    end
    return p
end

# D-REX_M joins the folders and the names of the files: a / is needed at the end
folder(path) = endswith(path, '/') ? path : path * "/"

# Text of a number as D-REX_M reads it: integer, or real in double precision (0.3 -> 0.3d0)
function fortran(name, value)
    value isa Real && isfinite(value) || error("$name must be a number, not $(repr(value))")
    if name in INTEGERS
        isinteger(value) || error("$name must be an integer, not $value")
        return string(Int(value))
    end
    s = string(Float64(value))
    return occursin('e', s) ? replace(s, 'e' => 'd') : s * "d0"
end

"""
    q = change(p, "Mob(1)" => 50, "output_dir" => "run_50", ...)

Copy of the input `p` with some values changed. `p` stays as it is.
"""
function change(p::Input, pairs::Pair...)
    q = copy(p)
    for (name, value) in pairs
        q[name] = value
    end
    return q
end

"""
    changes(p, q)

Values that are different in the inputs `p` and `q`: a list of `name => (value in p, value in q)`.
"""
changes(p::Input, q::Input) = [n => (p[n], q[n]) for n in NAMES if p[n] != q[n]]

# What Julia prints for an input: the names, the values and the comments of the file
function Base.show(io::IO, ::MIME"text/plain", p::Input)
    println(io, "Input of D-REX_M:")
    for n in NAMES
        m = match(r"#\s*[A-Za-z]\w*(?:\([\d,]+\))?\s*:?\s*(.*?)\s*$", p.lines[p.row[n]])
        println(io, "  ", rpad(n, 32), rpad(p[n], 13), " ", m === nothing || n in FOLDERS ? "" : m[1])
    end
end
Base.show(io::IO, p::Input) = print(io, "Input of D-REX_M (", p["output_dir"], ")")

#--------------------------------------------------------------------------------------------
# Runs
#--------------------------------------------------------------------------------------------

# Launcher of the MPI processes. With Open MPI each process uses the cores of one socket, so its threads stay close
# to their memory. If the threads of one process are more than the cores of a socket: `mpirun --bind-to none`.
# if-supported: no error on the systems that cannot bind the processes (macOS)
# Intel MPI ignores these options (with a warning): it uses the variable I_MPI_PIN_DOMAIN = omp
const MPIRUN = `mpirun --map-by socket --bind-to socket:if-supported`

"""
Prepare a run in `<output_dir>/run`:

    drexm_input.dat     input file
    D-REX_M/            folder where drex_m runs. Each run has its own
    DATABASES, D-REX_S  links to the folders of ECOMAN, which drex_m reads as ../DATABASES, etc.
"""
function prepare(p::Input, nproc::Integer, root::AbstractString, overwrite::Bool)
    # Step 1: check the program and the number of processes
    root = abspath(expanduser(root))
    exe = joinpath(root, "D-REX_M", "drex_m")
    isfile(exe) || error("$exe not found: compile D-REX_M with bash_compile")
    nproc > 0 || error("nproc must be > 0")

    # Step 2: absolute paths of the two folders, because drex_m will run in another folder. Relative
    # paths of the original input file start from the folder D-REX_M. drex_m reads 500 characters
    q = copy(p)
    for name in FOLDERS
        q[name] = normpath(joinpath(root, "D-REX_M", expanduser(p[name])))
        length(q[name]) <= 470 || error("the path of $name is too long: $(q[name])")
    end
    input_dir, output_dir = q["input_dir"], q["output_dir"]
    # Step 3: check that all the files of the geodynamic model are present
    for t in p["Tinit"]:p["Tstp"]:p["Tend"]
        vtp = joinpath(input_dir, "vtp" * lpad(t, 5, '0') * ".h5")
        isfile(vtp) || error("$vtp not found. Check input_dir, Tinit, Tstp and Tend")
    end
    occursin(r"\s", output_dir) && error("output_dir cannot contain spaces: $output_dir")

    # Step 4: do not write over the results of another run, unless it is asked for
    rundir = joinpath(output_dir, "run")
    if !overwrite && isdir(output_dir) &&
       (ispath(rundir) || any(f -> occursin(r"^Cijkl.*\.h5$", f), readdir(output_dir)))
        error("$output_dir already contains a run. Change output_dir, or use overwrite = true")
    end

    # Step 5: create the folder of the run with the links and the input file. The log of an old run is
    # removed, because it is used to know if the run has reached the end
    mkpath(joinpath(rundir, "D-REX_M"))
    for name in ("DATABASES", "D-REX_S")
        link = joinpath(rundir, name)
        islink(link) && rm(link)
        symlink(joinpath(root, name), link)
    end
    rm(joinpath(rundir, "drexm.log"); force = true)
    write_input(joinpath(rundir, "drexm_input.dat"), q)
    return rundir, exe
end

"""
    run_drexm(p; nproc, threads, mpirun = MPIRUN, root = DREXM.ROOT, overwrite = false)

Run D-REX_M with the input `p` and wait until it ends. Returns the output folder.

- `nproc`: number of MPI processes
- `threads`: OpenMP threads of each MPI process
- `mpirun`: launcher with its options, for example `` `mpirun --bind-to none` ``. The default is
  `` `mpirun --map-by socket --bind-to socket:if-supported` ``
- `root`: folder of ECOMAN
- `overwrite`: allow a run in an output folder that already contains one

The messages of D-REX_M are saved in `<output_dir>/run/drexm.log`.
"""
function run_drexm(p::Input; nproc::Integer, threads::Integer, mpirun::Cmd = MPIRUN, root = ROOT,
                   overwrite = false)
    # Step 1: folder of the run
    rundir, exe = prepare(p, nproc, root, overwrite)
    output_dir, log = dirname(rundir), joinpath(rundir, "drexm.log")
    # Step 2: command. OMP_NUM_THREADS = number of threads of each process
    # The folder is set after the variable: in Julia 1.6 addenv removes it
    cmd = addenv(`$mpirun -np $nproc $exe ../drexm_input.dat`, "OMP_NUM_THREADS" => string(threads),
                 "I_MPI_PIN_DOMAIN" => "omp")
    cmd = Cmd(cmd; dir = joinpath(rundir, "D-REX_M"), ignorestatus = true)
    # Step 3: run, with all the messages in the log
    println("D-REX_M: ", nproc, " MPI processes x ", threads, " threads, output in ", output_dir)
    time = @elapsed open(log, "w") do io
        run(pipeline(cmd; stdout = io, stderr = io))
    end
    # Step 4: check that the run has reached the end. Otherwise show the last 15 lines of the log
    if !finished(output_dir)
        lines = readlines(log)
        error("D-REX_M stopped before the end. Last lines of $log:\n",
              join(lines[max(1, end - 14):end], '\n'))
    end
    println("D-REX_M: end of the run, ", round(time; digits = 1), " s")
    return output_dir
end

"""
    finished(output_dir)

`true` if the run in this folder has reached the end. D-REX_M ends without an error code also
when it stops because of a wrong input, so the last message of its log is searched.
"""
function finished(output_dir::AbstractString)
    log = joinpath(output_dir, "run", "drexm.log")
    return isfile(log) && any(contains("ELAPSED TIME FOR THE ENTIRE RUN"), eachline(log))
end

"""
    submit_drexm(p; nproc, threads, nodes = 1, walltime = "02:00:00", queue = "", name = "drex_m",
                 setup = "", pbs_pro = false, options = String[], submit = true,
                 mpirun = MPIRUN, root = DREXM.ROOT, overwrite = false)

Write the PBS script `<output_dir>/run/drexm.pbs` and submit it with `qsub`. Returns the
identifier of the job. To be used on the login node.

- `nproc`: total number of MPI processes
- `threads`: OpenMP threads of each MPI process
- `nodes`: number of nodes. `nproc` must be a multiple of it
- `setup`: commands to run before D-REX_M, for example `"module load intel hdf5"`
- `pbs_pro`: `false` asks for the resources as in D-REX_M/pbs_drex_m
  (`nodes=1:ppn=2:ncpus=28`), `true` with the syntax of PBS Pro and OpenPBS
  (`select=1:ncpus=56:mpiprocs=2:ompthreads=28`)
- `options`: other PBS options, for example `["-l mem=50gb", "-A project"]`
- `submit`: `false` only writes the script, and returns its path

The other arguments are those of [`run_drexm`](@ref).
"""
function submit_drexm(p::Input; nproc::Integer, threads::Integer, nodes::Integer = 1,
                      walltime = "02:00:00", queue = "", name = "drex_m", setup = "", pbs_pro = false,
                      options = String[], submit = true, mpirun::Cmd = MPIRUN,
                      root = ROOT, overwrite = false)
    # Step 1: checks, before writing any file
    nproc % nodes == 0 || error("$nproc MPI processes cannot be divided equally among $nodes nodes")
    submit && Sys.which("qsub") === nothing &&
        error("qsub not found. Use the login node, or submit = false to only write the script")
    # Step 2: folder of the run, resources (ppn = processes on each node) and command
    rundir, exe = prepare(p, nproc, root, overwrite)
    ppn = nproc ÷ nodes
    resources = pbs_pro ? "select=$nodes:ncpus=$(ppn * threads):mpiprocs=$ppn:ompthreads=$threads" :
                          "nodes=$nodes:ppn=$ppn:ncpus=$threads"
    command = Base.shell_escape_posixly(`$mpirun -np $nproc $exe ../drexm_input.dat`)

    # Step 3: PBS script. The lines with #PBS are the options of the job, the others are the commands
    script = joinpath(rundir, "drexm.pbs")
    open(script, "w") do io
        println(io, "#!/bin/bash")
        println(io, "#PBS -N ", name)
        println(io, "#PBS -l walltime=", walltime)
        println(io, "#PBS -l ", resources)
        isempty(queue) || println(io, "#PBS -q ", queue)
        foreach(o -> println(io, "#PBS ", o), options)
        println(io, "#PBS -j oe")
        println(io, "#PBS -o ", joinpath(rundir, "pbs.log"))
        println(io)
        isempty(setup) || println(io, setup, "\n")
        println(io, "export OMP_NUM_THREADS=", threads)
        println(io, "export I_MPI_PIN_DOMAIN=omp")
        println(io, "cd ", joinpath(rundir, "D-REX_M"))
        println(io, command, " > ../drexm.log 2>&1")
    end
    # Step 4: submit it. qsub prints the identifier of the job
    submit || return script

    job = readchomp(`qsub $script`)
    println("Job ", job, ": ", nodes, " nodes x ", ppn, " MPI processes x ", threads,
            " threads, output in ", dirname(rundir))
    return job
end

end # module
