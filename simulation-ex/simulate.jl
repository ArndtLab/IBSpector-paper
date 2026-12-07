jobdir = ARGS[1]
jobfile = ARGS[2]
lockfile = ARGS[3]

println(ENV["JULIA_CPU_TARGET"])
println(Base.active_project())
println(Threads.nthreads())

using CSV, DataFrames, Serialization

function run_msprime(job)
    ts = DataFrame(times=job.times)
    sz = DataFrame(sizes=job.sizes)
    CSV.write("times.tsv", ts; delim="\t")
    CSV.write("sizes.tsv", sz; delim="\t")
    CSV.write("params.tsv",
        DataFrame(L=job.L, mu=job.mu, rho=job.rho, seed=job.seed);
        delim="\t"
    )
    run(pipeline(
        `/project/minus3-simulation/msprime_env/bin/python \
        /project/minus3-simulation/code/fit-and-plot/simulation-ex/simulate.py`
    ))
end

tmpdir = ENV["TMPDIR"]
cd(tmpdir)

run(pipeline(
    `flock $lockfile -c
    "cp $jobdir/$jobfile ./"`
))

job = deserialize(jobfile)
run_msprime(job)

run(pipeline(
    `flock $lockfile -c
    "cp times$(job.seed).tsv $jobdir/; cp segs$(job.seed).tsv $jobdir/; cp ibd$(job.seed).tsv $jobdir/; \
    rm $jobdir/$jobfile; rm $jobdir/$jobfile.sh"`
))
