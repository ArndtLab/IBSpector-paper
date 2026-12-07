# usage:
# jobdir contains both serialized jobs, results and temp .sh for mxq
# (remove it later by hand)
# jobs are saved only if absent, result are computed only if absent

include("/project/minus3-simulation/code/fit-and-plot/detectability/params.jl")

# jobdir = ""
groupname = "18091705"
jobname = "none"
cpu = 1
mem = "20G"
time = "2h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/detectability/simulate.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)

touch(lockfile)

for i in 1:reps
    for ln in lnorder
        L = lengths[ln]
        jobdir = joinpath(out_path,"sims-$ln")
        if !isfile(jobdir * "/times$i.tsv") || !isfile(jobdir * "/segs$i.tsv")
            j = (; mu, rho, times, sizes, seed=i, L, reps)
            serialize(jobdir * "/j$i", j)
            open("$jobdir/j$i.sh", "w") do io
                println(io, "#!/bin/bash")
                println(io, "export JULIA_CPU_TARGET=generic")
                println(io, "$julia --proj=$project --threads=$cpu $script $jobdir j$i $lockfile")
            end
            run(pipeline(
                `mxqsub -o log.out
                -j $cpu -m $mem --tmpdir=$sizedir -t $time -N $jobname --group-name $groupname
                bash $jobdir/j$i.sh`
            ),wait=false)
        end
    end
end