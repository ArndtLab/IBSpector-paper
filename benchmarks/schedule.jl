# usage:
# jobdir contains both serialized jobs, results and temp .sh for mxq
# (remove it later by hand)
# jobs are saved only if absent, result are computed only if absent

project = "/project/minus3-simulation/code/fit-and-plot"
# jobdir = ""
lockfile = "/project/HetDisterPublication/stdpopsim-simulations/.io_lock"
groupname = "02121018"
cpu = 10
mem = "20G"
time = "24h"
sizedir = "20G"
script = "/project/minus3-simulation/code/fit-and-plot/benchmarks/compute.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)

out_path = "/project/HetDisterPublication/stdpopsim-simulations/simulations"

sets = readdir(out_path)
sets = sets[endswith.(sets, "seed1")]

meta = joinpath(out_path, "metadata.tsv")

touch(lockfile)

res_label = "fit-results"
for id in sets
    result = joinpath(out_path,id,res_label)
    if !isfile(result)
        open("$out_path/$id/temp.sh", "w") do io
            println(io, "#!/bin/bash")
            println(io, "export JULIA_CPU_TARGET=generic")
            println(io, "$julia --proj=$project --threads=$cpu $script $out_path/$id $lockfile $meta")
        end
        run(pipeline(
            `mxqsub -o $out_path/$id/stdoutmxq.log
            -j $cpu -m $mem --tmpdir=$sizedir -t $time --group-name $groupname
            bash $out_path/$id/temp.sh`
        ),wait=false)
    end
end