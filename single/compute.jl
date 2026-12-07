jobdir = ARGS[1]
jobfile = ARGS[2]
lockfile = ARGS[3]

println(ENV["JULIA_CPU_TARGET"])
println(Base.active_project())
println(Threads.nthreads())

using IBSpector, StatsBase, Serialization

function fit_mld_single(job)
    fop = FitOptions(job.L, job.nhet, job.mu, job.rho; locut=job.locut)
    n = job.locut == 1 ? 9 : 8
    wallsec = @elapsed(res = demoinfer(job.h, 1:n, fop))
    return (;
        res...,
        fop,
        job,
        wallsec,
        ho = gethostname(),
        nthr = Threads.nthreads()
    )
end

tmpdir = ENV["TMPDIR"]
cd(tmpdir)

run(pipeline(
    `flock $lockfile -c
    "cp $jobdir/$jobfile ./"`
))

job = deserialize(jobfile)
result = fit_mld_single(job);
serialize("result-$jobfile", result)

run(pipeline(
    `flock $lockfile -c
    "cp result-$jobfile $jobdir/; rm $jobdir/$jobfile; rm $jobdir/$jobfile.sh"`
))