# usage:
# fits sims/segs$i.tsv; infdir contains temp .sh for mxq and results.
# A job is submitted only if its segs are present and its result is absent.
# Run after schedule-sim.jl jobs are done.

include("/project/minus3-simulation/code/fit-and-plot/simulation-ex/params.jl")

groupname = "23101234"
jobname = "none"
cpu = 6
mem = "10G"
time = "7h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/simulation-ex/compute.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)

mkpath(infdir)
touch(lockfile)

for i in 1:reps
    if isfile(simdir * "/segs$i.tsv") && !isfile(infdir * "/result-j$i")
        open("$infdir/j$i.sh", "w") do io
            println(io, "#!/bin/bash")
            println(io, "export JULIA_CPU_TARGET=generic")
            println(io, "$julia --proj=$project --threads=$cpu $script $i")
        end
        run(pipeline(
            `mxqsub -e $infdir/j$i.err
            -j $cpu -m $mem --tmpdir=$sizedir -t $time -N $jobname --group-name $groupname
            bash $infdir/j$i.sh`
        ),wait=false)
    end
end
