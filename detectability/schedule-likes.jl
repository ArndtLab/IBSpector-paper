# usage:
# jobdir contains both serialized jobs, results and temp .sh for mxq
# (remove it later by hand)
# jobs are saved only if absent, result are computed only if absent
# for each fit two likelihood jobs are run: "likes" on the held-out replicate
# (test) and "trainlikes" on the replicate used for fitting (training)

include("/project/minus3-simulation/code/fit-and-plot/detectability/params.jl")

# jobdir = ""
groupname = "02121541"
jobname = "none"
cpu = 1
mem = "20G"
time = "12h"
sizedir = "60G"
script = "/project/minus3-simulation/code/fit-and-plot/detectability/compute-likes.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)
using DataFrames, CSV
using HistogramBinnings

function prepare_jobs(mu, rho, times, sizes, out_path)
    for (ln,L) in lengths
        jobdir = joinpath(out_path,"inf-$ln")
        for i in testreps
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
        for (kind, datafile) in (("likes", "j$(testrep(i))"), ("trainlikes", "j$i"))
            outfile = "result-$kind-j$i"
            if isfile(jobdir * "/$datafile") &&
                isfile(jobdir * "/result-j$i") &&
                !isfile(jobdir * "/$outfile")
                open("$jobdir/$outfile.sh", "w") do io
                    println(io, "#!/bin/bash")
                    println(io, "export JULIA_CPU_TARGET=generic")
                    println(io, "$julia --proj=$project --threads=$cpu $script $jobdir j$i $lockfile $datafile $outfile")
                end
                run(pipeline(
                    `mxqsub -e $jobdir/$outfile.err
                    -j $cpu -m $mem --tmpdir=$sizedir -t $time -N $jobname --group-name $groupname
                    bash $jobdir/$outfile.sh`
                ),wait=false)
            end
        end
    end
end
