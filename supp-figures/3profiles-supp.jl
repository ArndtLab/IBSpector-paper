project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot
using StatsBase, HistogramBinnings
using DataFrames, Arrow, CSV
using IBSpector
using IBSpector.Spectra.CoalescentBase: sampleN, quantilesN
using LinearAlgebra
using PopSim
using Serialization
using Random
using Printf

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

mu = 1.25e-8
rho = 1e-8
gen = 1
panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));

fig = figure(figsize=(7.09, 6))
ax = fig.subplot_mosaic([["A","B","C"],
                        ["D","E","F"],
                        ["G","H","I"]];
    gridspec_kw=Dict("wspace"=>0.35, "hspace"=>0.5)
)
rows = [("A","B","C"), ("D","E","F"), ("G","H","I")]

pick = [("ITU","HG04212"),("TSI","NA20504"),("ESN","HG03514")]
cols = []
pops = []
ids = []
popnames = []
segs = []
for (p,i) in pick
    sd = panel[panel.pop .== p,:]
    r = sd[sd.sample .== i, :][1, :]
    push!(ids, r.sample)
    push!(cols, r.PopulationColor)
    push!(pops, r.pop)
    push!(popnames, r.PopulationDescription)
    push!(segs, r.intervallengths)
end

t = 1:1e6
for (k,(id,c,pop,pname,seg)) in enumerate(zip(ids,cols,pops,popnames,segs))
    aS, aR, aN = rows[k]
    path = joinpath("/project/minus3-simulation-data/fit-modern", pop, "result-j$id")
    res = deserialize(path)
    f = compare_models(res.fits)
    b = f.nepochs

    # IBS spectrum with best fit
    ax[aS].set_title("$pname\n($id)", loc="left", size=7)
    h = adapt_histogram(seg; nbins=90, tailthr=0)
    x, y = xy(h)
    ax[aS].scatter(x[x .>40], y[x .>40]; s=3, color=c)
    ax[aS].scatter(x[x .<=40], y[x .<=40]; s=4, color=c, marker="x", linewidths=0.5)
    edges = res.h_obs.edges[1]
    x = midpoints(edges)
    wbest = mldsmcp(x, edges, mu, rho, f.para)
    ybest = wbest ./ diff(edges)
    ax[aS].plot(x, ybest; color="black", lw=0.7, label="best fit\n($b epochs)")

    # residuals of the best model
    ax[aR].scatter(x, res.resid[b]; s=3, color=c)
    ax[aR].hlines(0, 1, 5e7, color="grey", linestyle=":", lw=1)
    _, hi, lo, hifam, lofam = residstructure(res.h_obs.weights, wbest)
    for ci in (hi, lo)
        ax[aR].plot(x, ci; color="grey", linestyle="--", lw=0.5)
    end
    for ci in (hifam, lofam)
        ax[aR].plot(x, ci; color="grey", linestyle="-", lw=0.5)
    end

    # sampled instantaneous effective size from the best model
    Nsam, _ = sampleN(t, [get_para(f)], rho)
    ax[aN].plot(t .* gen, Nsam[1, :]; color=c, lw=0.5, alpha=0.3)
    plot_demography(f, ax[aN]; g=gen, color="black", alphapatch=0, linewidth=0.5)
end

for (k,(aS, aR, aN)) in enumerate(rows)
    last = k == length(rows)

    ax[aS].set_xscale("log")
    ax[aS].set_yscale("log")
    ax[aS].set_xlim(0.5, 5e7)
    ax[aS].set_yticks([], minor=true)
    ax[aS].set_xticks([], minor=true)
    ax[aS].set_ylabel("density of counts")
    last && ax[aS].set_xlabel("IBS length (bp)")
    ax[aS].legend(loc="lower left", frameon=false)

    ax[aR].set_xscale("log")
    ax[aR].set_xlim(0.5, 5e7)
    ax[aR].set_xticks([], minor=true)
    ax[aR].set_ylabel("residuals (z-scores)")
    last && ax[aR].set_xlabel("IBS length (bp)")

    ax[aN].set_xscale("log")
    ax[aN].set_yscale("log")
    ax[aN].set_xlim(gen, gen*1e6)
    ax[aN].set_ylim(1e1, 1e8)
    ax[aN].set_ylabel(L"N_e(t)")
    last && ax[aN].set_xlabel("time (generations in the past)")

    for a in (aS, aR, aN)
        ax[a].spines.top.set_visible(false)
        ax[a].spines.right.set_visible(false)
        ax[a].text(-0.3, 1.0, lowercase(a), transform=ax[a].transAxes, fontweight="bold",
                   va="bottom", ha="left", fontsize=10)
    end
end

savefig("3profiles-supp.png", bbox_inches="tight", dpi=600)
