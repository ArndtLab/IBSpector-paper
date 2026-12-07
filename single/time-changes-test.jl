project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using StatsBase, Statistics
using DataFrames, Arrow, CSV
using IBSpector
using Serialization
using Printf
using Logging

panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));
out_path = "/project/minus3-simulation-data/fit-modern-40on"
mu = 1.25e-8
rho = 1e-8
g = 1

pops = []
ids = []
suppop = []
for df in groupby(panel, :super_pop)
    for df_ in groupby(df, :pop)
        append!(pops, df_[:,:pop])
        append!(ids, df_[:,:sample])
        append!(suppop, df_[:,:super_pop])
    end
end

# For every individual: the fitted TN parameters `p` (for boundary Nt lookups),
# and for every epoch change i in 2:nepochs the change time (getts applied to
# the para vector).
function gather_fits(ids, pops, suppop, out_path)
    tbc = 0
    times = Float64[]
    changesuper = []
    paras = []
    parasuper = []
    for (id, pop, sup) in zip(ids, pops, suppop)
        path = joinpath(out_path, pop, "result-j$id")
        if !isfile(path)
            tbc += 1
            continue
        end
        res = deserialize(path)
        logger = ConsoleLogger(stdout, Logging.Error)
        f = with_logger(logger) do
            compare_models(res.fits)
        end
        p = get_para(f)
        for i in 2:f.nepochs
            push!(times, IBSpector.Spectra.getts(p, i))
            push!(changesuper, sup)
        end
        push!(paras, p)
        push!(parasuper, sup)
    end
    println("To be computed: $tbc")
    return times, changesuper, paras, parasuper
end

times, changesuper, paras, parasuper = gather_fits(ids, pops, suppop, out_path)

afbot = [7e4, 2e5] # africa bottleneck
afgr = [1e4, 5e4] # africa growth
ooabo = [2e3, 1e4] # out of africa bottleneck
ooagr = [3e2, 2e3] # out of africa growth

intervals = [
    ("afbot", afbot),
    ("afgr", afgr),
    ("ooabo", ooabo),
    ("ooagr", ooagr),
]

superpops = unique(suppop)

# Time-change values, split by superpopulation, for one interval.
function interval_sets(times, changesuper, superpops, lo, hi)
    sets = Dict()
    for sup in superpops
        mask = (changesuper .== sup) .& (times .>= lo) .& (times .< hi)
        sets[sup] = times[mask]
    end
    return sets
end

# n, mean, std and median for one set.
function set_stats(vals)
    n = length(vals)
    n == 0 && return (n=0, mean=NaN, std=NaN, median=NaN)
    return (n=n, mean=mean(vals), std=(n > 1 ? std(vals) : NaN), median=median(vals))
end

# z-score for the difference of plain (raw) means, for every pair of
# superpopulations within one interval. SE is the raw std (not std/sqrt(n)).
function pairwise_zscores(sets, superpops)
    results = []
    for i in eachindex(superpops)
        for j in (i+1):length(superpops)
            sa, sb = superpops[i], superpops[j]
            sta = set_stats(sets[sa])
            stb = set_stats(sets[sb])
            z_mean = (sta.mean - stb.mean) / sqrt(sta.std^2 + stb.std^2)
            push!(results, (sa, sb, z_mean))
        end
    end
    return results
end

# All interval boundaries (union of the intervals' endpoints).
boundaries = sort(unique(vcat(afbot, afgr, ooabo, ooagr)))

# Nt(t, p) at each boundary, split by superpopulation, plus a pooled
# "global" set (all superpopulations combined) and a "global_nonAFR" set
# (all superpopulations except AFR): n/mean/std/median across individuals.
function boundary_sizes(paras, parasuper, superpops, boundaries)
    result = Dict()
    for t in boundaries
        supdict = Dict()
        allns = Float64[]
        nonafrns = Float64[]
        for sup in superpops
            ns = [IBSpector.Spectra.Nt(t, p) for (p, s) in zip(paras, parasuper) if s == sup]
            n = length(ns)
            supdict[sup] = (n=n, mean=(n > 0 ? mean(ns) : NaN), std=(n > 1 ? std(ns) : NaN),
                median=(n > 0 ? median(ns) : NaN))
            append!(allns, ns)
            sup != "AFR" && append!(nonafrns, ns)
        end
        supdict["global"] = (n=length(allns), mean=(!isempty(allns) ? mean(allns) : NaN),
            std=(length(allns) > 1 ? std(allns) : NaN),
            median=(!isempty(allns) ? median(allns) : NaN))
        supdict["global_nonAFR"] = (n=length(nonafrns), mean=(!isempty(nonafrns) ? mean(nonafrns) : NaN),
            std=(length(nonafrns) > 1 ? std(nonafrns) : NaN),
            median=(!isempty(nonafrns) ? median(nonafrns) : NaN))
        result[t] = supdict
    end
    return result
end

all_sets = Dict(name => interval_sets(times, changesuper, superpops, lo, hi)
                for (name, (lo, hi)) in intervals)
bsizes = boundary_sizes(paras, parasuper, superpops, boundaries)

open("time-changes-test.txt", "w") do io
    for (name, (lo, hi)) in intervals
        sets = all_sets[name]
        println(io, "Interval $name [$lo, $hi]:")
        for sup in superpops
            st = set_stats(sets[sup])
            println(io, @sprintf("  %s: n=%d mean=%.4g std=%.4g median=%.4g",
                string(sup), st.n, st.mean, st.std, st.median))
        end
        global_st = set_stats(vcat((sets[sup] for sup in superpops)...))
        println(io, @sprintf("  global: n=%d mean=%.4g std=%.4g median=%.4g",
            global_st.n, global_st.mean, global_st.std, global_st.median))
        nonafr_st = set_stats(vcat((sets[sup] for sup in superpops if sup != "AFR")...))
        println(io, @sprintf("  global_nonAFR: n=%d mean=%.4g std=%.4g median=%.4g",
            nonafr_st.n, nonafr_st.mean, nonafr_st.std, nonafr_st.median))
        println(io, "  Pairwise z-scores (raw mean/std):")
        for (s1, s2, z_mean) in pairwise_zscores(sets, superpops)
            println(io, @sprintf("    %s vs %s: z_mean=%.4g",
                string(s1), string(s2), z_mean))
        end
        afr_st = set_stats(sets["AFR"])
        z_nonafr = (afr_st.mean - nonafr_st.mean) / sqrt(afr_st.std^2 + nonafr_st.std^2)
        println(io, @sprintf("    AFR vs global_nonAFR: z_mean=%.4g", z_nonafr))
        println(io)
    end

    println(io, "Boundary population sizes (Nt at interval endpoints):")
    for t in boundaries
        println(io, "  t = $t:")
        for sup in superpops
            st = bsizes[t][sup]
            println(io, @sprintf("    %s: n=%d mean=%.4g std=%.4g median=%.4g",
                string(sup), st.n, st.mean, st.std, st.median))
        end
        gst = bsizes[t]["global"]
        println(io, @sprintf("    global: n=%d mean=%.4g std=%.4g median=%.4g",
            gst.n, gst.mean, gst.std, gst.median))
        nst = bsizes[t]["global_nonAFR"]
        println(io, @sprintf("    global_nonAFR: n=%d mean=%.4g std=%.4g median=%.4g",
            nst.n, nst.mean, nst.std, nst.median))
    end
end
