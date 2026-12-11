# Same plots as benchmarks/pa.jl, split into pages of a given size.
# Usage: julia benchmarks-pages.jl <page width (in)> <page height (in)>
project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot, PyCall
using StatsBase, HistogramBinnings
using DataFrames, Arrow, CSV
using IBSpector
using Serialization

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

page_w = parse(Float64, ARGS[1])
page_h = parse(Float64, ARGS[2])

# each row has the aspect of the original 12x3 figure, plus room for its title;
# only a fraction of the page height is used, to stay on the safe side
row_h = page_w / 4 + 0.3
usable_h = 0.9 * page_h
rows_per_page = floor(Int, usable_h / row_h)
@assert rows_per_page >= 1 "page too small for a single row"

out_path = "/project/HetDisterPublication/stdpopsim-simulations/simulations"

sets = readdir(out_path)
sets = sets[endswith.(sets, "seed1")]

meta = joinpath(out_path, "metadata.tsv")
md = CSV.read(meta, DataFrame; delim="\t")

res_label = "fit-results"
ready = filter(id -> isfile(joinpath(out_path, id, res_label)) && isfile(joinpath(out_path, id, "scores")), sets)
println("To be computed: $(length(sets) - length(ready))")

# RMSE as in Terhorst 2025 (phlash, SizeHistory.squared_l2 with log=True):
# sqrt of the integral of (ln N̂(t) - ln N(t))^2 d(ln t) from t_lo to T, computed exactly
# on the merged breakpoints of both piecewise-constant histories.
# th: true history (columns time, N; N constant on [time_i, time_{i+1}));
# para: IBSpector parameters [L, N0, T1, N1, ...], see IBSpector.Spectra.getts.
# the original squared_l2 function might actually neglect the history before
# 10 generations (unclear from the versions stated)
function rmse_log(th, para; T = 1e6, tlo_cap = 1.0)
    bps = [IBSpector.Spectra.getts(para, j) for j in 2:length(para)÷2] # epoch boundaries
    tlo = min(tlo_cap, minimum(filter(>(0), bps); init = Inf))
    grid = sort(unique([tlo; filter(t -> tlo < t < T, [th.time; bps]); T]))
    s = 0.0
    for i in 1:length(grid)-1
        a, b = grid[i], grid[i+1]
        nhat = IBSpector.Spectra.Nt(sqrt(a * b), para)
        ntrue = th.N[max(1, searchsortedlast(th.time, a))] # truth taken constant before th.time[1]
        s += (log(nhat) - log(ntrue))^2 * log(b / a)
    end
    return sqrt(s)
end

function plot_row(id, ax)
    result = joinpath(out_path,id,res_label)
    score = joinpath(out_path,id,"scores")
    label = ""
    mu = 0
    rho = 0
    for r in eachrow(md)
        if occursin(r.scenario_id, id)
            label = r.scenario_id
            mu = r.mutation_rate
            rho = r.mean_recombination_rate
            break
        end
    end
    nsamples = split(id, "sample")[2]
    nsamples = parse(Int, split(nsamples, "_")[1])

    res = deserialize(result)
    best = compare_models(res.fits)

    th = CSV.read(joinpath(out_path, id, "true_history.tsv"), DataFrame; delim="\t")
    scores = deserialize(score)[best.nepochs]
    rmse = rmse_log(th, get_para(best))

    murho = round(mu/rho, sigdigits=3)
    ax[2].set_title(label*" (n=$(nsamples)) μ/ρ=$murho")

    aic = map(i->4*res.fits[i].nepochs - 2res.fits[i].lp, 1:length(res.fits))
    best_aic = 1
    maxlp = res.fits[1].lp
    for i in eachindex(aic)
        if aic[i] < aic[best_aic] && res.fits[i].lp > maxlp
            best_aic = i
            maxlp = res.fits[i].lp
        end
    end
    plot_demography(res.fits[best_aic], ax[1]; g=1, max_t=1e7, color="grey",
        label="aic $best_aic", alpha=0.5)
    plot_demography(best, ax[1]; g=1, max_t=1e7, color="tab:blue",
        label="evidence $(best.nepochs)")
    ax[1].step(th.time, th.N; where = "post", color="black", ls="--", label="true history")

    resid = IBSpector.compute_residuals(res.h_obs, mu, rho, best.para; naive=false)
    x, _ = xy(res.h_obs)
    ax[2].scatter(x[res.fop.locut:end], resid[res.fop.locut:end]; s=4, alpha=0.5)

    x, y = xy(res.h_obs)
    ax[3].scatter(x, y; s=2)
    ax[3].text(0.05, 0.2, "TV = $(round(scores.tv, sigdigits=3))";
        transform=ax[3].transAxes, ha="left", va="top"
    )
    ax[3].text(0.05, 0.1, "RMSE = $(round(rmse, sigdigits=3))";
        transform=ax[3].transAxes, ha="left", va="top"
    )

    ax[1].set_xlim(1, 1e7)
    ax[1].set_ylim(1e1, 1e8)
    ax[1].set_xscale("log")
    ax[1].set_yscale("log")
    ax[1].set_ylabel(L"N_e(t)")
    ax[1].set_xlabel("time (generations in the past)")
    ax[1].legend(loc="best", fontsize=5, frameon=false)
    ax[1].spines.top.set_visible(false)
    ax[1].spines.right.set_visible(false)

    ax[2].set_xscale("log")
    ax[2].set_xlabel("IBS length (bp)")
    ax[2].set_ylabel("residuals z-scores")
    ax[2].spines.top.set_visible(false)
    ax[2].spines.right.set_visible(false)

    ax[3].set_xscale("log")
    ax[3].set_yscale("log")
    ax[3].set_xlabel("IBS length (bp)")
    ax[3].set_ylabel("density of counts")
    ax[3].spines.top.set_visible(false)
    ax[3].spines.right.set_visible(false)

    return (; scenario = label, n = nsamples, nepochs = best.nepochs,
        rmse_old = scores.rmse, rmse_new = rmse, tv = scores.tv)
end

rows = DataFrame()
for (page, ids) in enumerate(Iterators.partition(ready, rows_per_page))
    nrows = length(ids)
    fig, ax = subplots(nrows, 3; figsize=(page_w, nrows * row_h), squeeze=false,
        gridspec_kw=Dict("wspace"=>0.4, "hspace"=>0.6))
    for (i, id) in enumerate(ids)
        push!(rows, plot_row(id, ax[i, :]))
    end
    savefig("benchmarks-$page.pdf", bbox_inches = "tight")
    close()
end
CSV.write("benchmarks-rmse.csv", rows)
