# usage:
# jobdir contains both serialized jobs, results and temp .sh for mxq
# (remove it later by hand)
# jobs are saved only if absent, result are computed only if absent

include("/project/minus3-simulation/code/fit-and-plot/detectability/params.jl")

# jobdir = ""
groupname = "02121457"
jobname = "none"
cpu = 7
mem = "20G"
time = "10h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/detectability/compute-ibspector.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)
using DataFrames, CSV
using HistogramBinnings

# Prepare and submit jobs

function prepare_jobs(mu, rho, times, sizes, out_path)
    for (ln,L) in lengths
        jobdir = joinpath(out_path,"inf-$ln")
        for i in fitreps
            if !isfile(jobdir * "/j$i") && isfile(out_path * "/sims-$ln/segs$i.tsv")
                seg = Int.(CSV.read(
                    out_path * "/sims-$ln/segs$i.tsv", DataFrame; delim="\t", header=0)[:,1]
                )
                j = (; mu, rho, times, sizes, seg)
                serialize(jobdir * "/j$i", j)
            end
        end
    end
end
prepare_jobs(mu, rho, times, sizes, out_path)

touch(lockfile)

for i in fitreps
    for ln in lnorder
        jobdir = joinpath(out_path,"inf-$ln")
        if isfile(jobdir * "/j$i") && !isfile(jobdir * "/result-j$i")
            open("$jobdir/j$i.sh", "w") do io
                println(io, "#!/bin/bash")
                println(io, "export JULIA_CPU_TARGET=generic")
                println(io, "$julia --proj=$project --threads=$cpu $script $jobdir j$i $lockfile")
            end
            run(pipeline(
                `mxqsub -e $jobdir/j$i.err
                -j $cpu -m $mem --tmpdir=$sizedir -t $time -N $jobname --group-name $groupname
                bash $jobdir/j$i.sh`
            ),wait=false)
        end
    end
end