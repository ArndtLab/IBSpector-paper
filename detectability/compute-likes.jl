jobdir = ARGS[1]
jobfile = ARGS[2]
lockfile = ARGS[3]
datafile = ARGS[4]
outfile = ARGS[5]

println(ENV["JULIA_CPU_TARGET"])
println(Base.active_project())
println(Threads.nthreads())

using IBSpector, StatsBase, Serialization, HistogramBinnings
using IBSpector: IntegralArrays, timegrid
include("/project/minus3-simulation/code/fit-and-plot/detectability/psmc_loglik.jl")

function psmcfa(segments::Vector{Int}, sample::String)
    positions = cumsum(segments)
    table = ['T', 'K']
    open("./$sample.psmcfa", "w") do io
        println(io, "> $sample")
        bin = 1
        v = 0
        for p in positions
            if (p > (bin-1) * 100) && (p <= bin * 100)
                v = 1
                if bin % 60 == 0
                    println(io, table[v+1])
                else
                    print(io, table[v+1])
                end
                bin += 1
            elseif p > bin * 100
                v = 0
                while p > bin * 100
                    if bin % 60 == 0
                        println(io, table[v+1])
                    else
                        print(io, table[v+1])
                    end
                    bin += 1
                end
                v = 1
                if bin % 60 == 0
                    println(io, table[v+1])
                else
                    print(io, table[v+1])
                end
                bin += 1
            end
        end
    end
end

function compute_psmc_ll(job, fits)
    psmcfile = "tmp-$jobfile"
    psmcfa(job.seg, psmcfile)
    L = sum(job.seg)
    N0 = length(job.seg) / (4 * job.mu * L)
    llhmmtrue = psmc_loglik(
        4 * N0 * job.mu * 100,
        4 * N0 * job.rho * 100,
        job.sizes[1:end] ./ N0,
        job.times ./ 2N0,
        "$psmcfile.psmcfa",
        emission = :exact
    )
    best = compare_models(fits)
    over = best.nepochs + 1
    overover = best.nepochs + 2
    models = [fits[best.nepochs-1], best, fits[over], fits[overover]]
    llhmmfits = []
    for m in models
        sizes = [IBSpector.Spectra.getns(get_para(m), i) for i in 1:m.nepochs]
        times = [IBSpector.Spectra.getts(get_para(m), i) for i in 1:m.nepochs]
        push!(times, max(2*times[end], job.times[end]))
        llfit = psmc_loglik(
            4 * N0 * job.mu * 100,
            4 * N0 * job.rho * 100,
            sizes ./ N0,
            times ./ 2N0,
            "$psmcfile.psmcfa",
            emission = :exact
        )
        push!(llhmmfits, llfit)
    end
    return (;
        llhmmtrue,
        llhmmfits
    )
end

function bckw2tn(L, times, sizes)
    ds = reverse(diff(times))
    ns = reverse(sizes)
    TN = [L, ns[1]]
    # last time interval not needed, goes to infinity
    for i in 2:length(ns)
        append!(TN, ds[i], ns[i])
    end
    return TN
end

function computell(job, res)
    L = sum(job.seg)
    fop = res.fop
    h_ll = adapt_histogram(job.seg; nbins=800)
    rs = midpoints(h_ll.edges[1])
    tn = bckw2tn(L, job.times, job.sizes)
    epochs = length(tn) ÷ 2
    bag = IntegralArrays(timegrid(epochs; msub = fop.msub, nfin = fop.nfin, ntail = fop.ntail),
        length(h_ll.weights),
        rs,
        h_ll.edges[1],
        Val{2epochs}
    )
    lltrue = IBSpector.llsmcp!(bag, h_ll.edges[1], h_ll.weights, job.mu, job.rho, fop.locut, tn)
    llfit = []
    llfit_L = []
    for i in 1:length(res.fits)
        epochs = length(res.fits[i].para) ÷ 2
        bag = IntegralArrays(
            timegrid(epochs; msub = fop.msub, nfin = fop.nfin, ntail = fop.ntail),
            length(h_ll.weights),
            rs,
            h_ll.edges[1],
            Val{2epochs}
        )
        p = get_para(res.fits[i])
        push!(llfit, 
        IBSpector.llsmcp!(bag, h_ll.edges[1], h_ll.weights, job.mu, job.rho, fop.locut, p))
        p[1] = L * 1.0
        push!(llfit_L, 
        IBSpector.llsmcp!(bag, h_ll.edges[1], h_ll.weights, job.mu, job.rho, fop.locut, p))
    end
    return (;
        h_ll,
        lltrue,
        llfit,
        llfit_L
    )
end

tmpdir = ENV["TMPDIR"]
cd(tmpdir)

run(pipeline(
    `flock $lockfile -c
    "cp $jobdir/result-$jobfile ./
    cp $jobdir/$datafile ./"`
))

res = deserialize("result-$jobfile")
job = deserialize(datafile)
result = computell(job, res)
hmmres = compute_psmc_ll(job, res.fits)
serialize(outfile, (;result..., hmmres...))

run(pipeline(
    `flock $lockfile -c
    "cp $outfile $jobdir/; rm $jobdir/$outfile.sh"`
))