# usage:
# simdir contains serialized jobs, temp .sh for mxq and the simulated
# segs$i.tsv, times$i.tsv. Jobs are submitted only if outputs are absent.

include("/project/minus3-simulation/code/fit-and-plot/simulation-ex/params.jl")

using Serialization

groupname = "13111653"
jobname = "none"
cpu = 1
mem = "20G"
time = "2h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/simulation-ex/simulate.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)

mkpath(simdir)
touch(lockfile)

for i in 1:simreps
    if !isfile(simdir * "/times$i.tsv") || !isfile(simdir * "/segs$i.tsv")
        j = (; mu, rho, times, sizes, seed=i, L)
        serialize(simdir * "/j$i", j)
        open("$simdir/j$i.sh", "w") do io
            println(io, "#!/bin/bash")
            println(io, "export JULIA_CPU_TARGET=generic")
            println(io, "$julia --proj=$project --threads=$cpu $script $simdir j$i $lockfile")
        end
        run(pipeline(
            `mxqsub -e $simdir/j$i.err
            -j $cpu -m $mem --tmpdir=$sizedir -t $time -N $jobname --group-name $groupname
            bash $simdir/j$i.sh`
        ),wait=false)
    end
end
