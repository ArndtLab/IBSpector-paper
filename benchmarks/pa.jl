project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot, PyCall
using StatsBase, HistogramBinnings
using Distributions, HypothesisTests
using DataFrames, Arrow, CSV
using IBSpector
using LinearAlgebra
using PopSim
using Serialization
using Random
using Printf
using Logging

include("../DemoPlots.jl")
using .DemoPlots

@pyimport matplotlib.backends.backend_pdf as backend_pdf

out_path = "/project/HetDisterPublication/stdpopsim-simulations/simulations"

sets = readdir(out_path)
sets = sets[endswith.(sets, "seed1")]

meta = joinpath(out_path, "metadata.tsv")
md = CSV.read(meta, DataFrame; delim="\t")

pdfp = backend_pdf.PdfPages(
    joinpath(out_path, "benchmarks.pdf")
)
tbc = 0
res_label = "fit-results"
for id in sets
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
    if isfile(result) && isfile(score)
        res = deserialize(result)
        best = compare_models(res.fits)
        
        th = CSV.read(joinpath(out_path, id, "true_history.tsv"), DataFrame; delim="\t")
        scores = deserialize(score)[best.nepochs]

        fig, ax = subplots(1,3,figsize=(12, 3))
        murho = round(mu/rho, sigdigits=3)
        fig.suptitle(label*" (n=$(nsamples)) μ/ρ=$murho")

        aic = map(i->2*res.fits[i].nepochs - 2res.fits[i].lp, 1:length(res.fits))
        best_aic = 1
        maxlp = res.fits[1].lp
        for i in eachindex(aic)
            if aic[i] < aic[best_aic] && res.fits[i].lp > maxlp
                best_aic = i
                maxlp = res.fits[i].lp
            end
        end
        plot_demography(res.fits[best_aic], ax[1]; g=1, max_t=1e7, color="tab:red", 
            label="aic $best_aic", alpha=0.5)
        plot_demography(best, ax[1]; g=1, max_t=1e7, color="tab:blue",
            label="evidence $(best.nepochs)")
        ax[1].step(th.time, th.N; where = "post", color="grey", ls="--", label="true history")

        resid = IBSpector.compute_residuals(res.h_obs, mu, rho, best.para; naive=false)
        x, _ = xy(res.h_obs)
        res.p[best.nepochs] > 0.05 ? alpha = 1.0 : alpha = 0.3
        ax[2].scatter(x[res.fop.locut:end], resid[res.fop.locut:end]; s=6, alpha)

        x, y = xy(res.h_obs)
        ax[3].plot(x, y; lw=0.5)
        ax[3].text(0.05, 0.3, "p = $(round(res.p[best.nepochs], sigdigits=2))";
            transform=ax[3].transAxes, ha="left", va="top"
        )
        ax[3].text(0.05, 0.2, "TV = $(round(scores.tv, sigdigits=3))";
            transform=ax[3].transAxes, ha="left", va="top"
        )
        ax[3].text(0.05, 0.1, "RMSE = $(round(scores.rmse, sigdigits=3))";
            transform=ax[3].transAxes, ha="left", va="top"
        )

        ax[1].set_xlim(1, 1e7)
        ax[1].set_ylim(1e1, 1e8)
        ax[1].set_xscale("log")
        ax[1].set_yscale("log")
        ax[1].set_ylabel(L"N_e(t)")
        ax[1].set_xlabel("time (generations in the past)")
        ax[1].legend(loc="lower right")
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

        pdfp.savefig(fig, bbox_inches = "tight")
        close()
    else
        global tbc += 1
    end
end
pdfp.close()
println("To be computed: $tbc")
