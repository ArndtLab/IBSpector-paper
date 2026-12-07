jobdir = ARGS[1]
lockfile = ARGS[2]
meta = ARGS[3]

println(ENV["JULIA_CPU_TARGET"])
println(Base.active_project())
println(Threads.nthreads())

using CSV, DataFrames
using IBSpector
using HistogramBinnings, StatsBase
using Serialization

function getsegments(df, indv1, indv2, allele1, allele2)
    pos = [0]
    for r in eachrow(df)
        a1 = allele1 == 1 ? r[indv1][1] : r[indv1][3]
        a2 = allele2 == 1 ? r[indv2][1] : r[indv2][3]
        @assert a1 != '.' && a1 != '|'
        @assert a2 != '.' && a2 != '|'
        if a1 != a2
            push!(pos, r.POS)
        end
    end
    ils = pos[2:end] .- pos[1:end-1]
end
function aggsegs!(segs, df; nsamples=1, name="tsk_")
    for i in 0:nsamples-1
        indv = "$name$i"
        ils = getsegments(df, indv, indv, 1, 2)
        if length(ils) == 0
            @error "No segments for $indv, skipping."
            continue
        end
        append!(segs, ils)
    end
end

function fit_m(segs, mu, rho)
    fop = FitOptions(sum(segs), length(segs), mu, rho)
    h = adapt_histogram(segs)
    pre = pre_fit!(fop, h, 10)
    lps = map(x->x.lp, pre)
    maxep = 10
    for i in 1:length(lps)-1
        if lps[i+1] - lps[i] < 1
            maxep = i
            break
        end
    end
    wallsec = @elapsed(res = demoinfer(h, 1:maxep, fop))
    return (;
        res...,
        pre,
        fop,
        wallsec,
        ho = gethostname(),
        nthr = Threads.nthreads()
    )
end

function rmse_tv(ts, ns, infpara)
    rmse = 0
    tv = 0
    sumtrue = 0
    suminf = 0
    for i in 1:length(ts)-1
        ninf = IBSpector.Spectra.Nt(ts[i], infpara)
        if ts[i] <= 1e6
            rmse += (log(ninf) - log(ns[i]))^2 * (ts[i+1] - ts[i]) / ts[i]
        end

        ctr = 1 / 2ns[i]
        cinf = 1 / 2ninf
        sumtrue += ctr * (ts[i+1] - ts[i])
        suminf += cinf * (ts[i+1] - ts[i])
        tv += abs(ctr * exp(-sumtrue) - cinf * exp(-suminf)) * (ts[i+1] - ts[i])
    end
    return sqrt(rmse), tv * 0.5
end


tmpdir = ENV["TMPDIR"]
cd(tmpdir)

run(pipeline(
    `flock $lockfile -c
    "cp $jobdir/*.vcf ./; cp $meta ./; cp $jobdir/true_history.tsv ./"`
))

vcfs = filter(x -> endswith(x, ".vcf"), readdir(tmpdir))
nsamples = split(jobdir, "sample")[2]
nsamples = parse(Int, split(nsamples, "_")[1])

segs = Int[]
for vcf in vcfs
    df = CSV.read(vcf, DataFrame, comment = "##", drop = [:INFO])
    aggsegs!(segs, df, nsamples=nsamples, name="tsk_")
end

md = CSV.read("metadata.tsv", DataFrame; delim="\t")
mu, rho = 0, 0
for r in eachrow(md)
    if occursin(r.scenario_id, jobdir)
        global mu = r.mutation_rate
        global rho = r.mean_recombination_rate
        break
    end
end

res_label = "fit-results"
res = fit_m(segs, mu, rho);
serialize(res_label, res)

th = CSV.read("true_history.tsv", DataFrame; delim="\t")
scores = [rmse_tv(th.time, th.N, get_para(f)) for f in res.fits]

serialize("scores", [(; rmse = s[1], tv = s[2]) for s in scores])

run(pipeline(
    `flock $lockfile -c
    "cp $res_label $jobdir/; cp scores $jobdir/; rm $jobdir/temp.sh"`
))