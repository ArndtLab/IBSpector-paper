jobdir = ARGS[1]
jobfile = ARGS[2]
lockfile = ARGS[3]

println(ENV["JULIA_CPU_TARGET"])
println(Base.active_project())
println(Threads.nthreads())

using IBSpector, StatsBase, Serialization

function fit_mld(job)
    L = sum(job.seg)
    nepochs = L < 1e9 ? 5 : 8
    h = adapt_histogram(job.seg)
    fop = FitOptions(L, length(job.seg), job.mu, job.rho)
    wallsec = @elapsed(res = demoinfer(h, 1:nepochs, fop))
    return (;
        res...,
        fop,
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
result = fit_mld(job)
serialize("result-$jobfile", result)

run(pipeline(
    `flock $lockfile -c
    "cp result-$jobfile $jobdir/"`
))