project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using DataFrames, Arrow
using Statistics, StatsBase, MultivariateStats
using HistogramBinnings
using IBSpector
using Serialization
using PyPlot, PyCall
using Logging

include("../DemoPlots.jl")
using .DemoPlots

@pyimport matplotlib.backends.backend_pdf as backend_pdf

panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));
out_paths = [
    "/project/minus3-simulation-data/fit-modern",
    "/project/minus3-simulation-data/fit-modern-40on"
]
mu = 1.25e-8
rho = 1e-8
g = 1

segs = []
cols = []
pops = []
ids = []
popnames = []
for df in groupby(panel, :super_pop)
    for df_ in groupby(df, :pop)
        append!(segs, df_[:,"intervallengths"])
        append!(cols, df_[:,:PopulationColor])
        append!(pops, df_[:,:pop])
        append!(ids, df_[:,:sample])
        append!(popnames, df_[:,:PopulationShort])
    end
end

function plotall(ids, pops, cols, segs, panel, out_paths)
    tbc = 0
    prevpop = pops[1]
    ref = reduce(vcat, panel[panel.pop .== prevpop,"intervallengths"])
    href = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 150))
    append!(href, ref)
    thetaref = 1/mean(ref)
    h_obs = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 150))
    pdfp = backend_pdf.PdfPages(
        joinpath(out_paths[1], "thebookofallindividuals.pdf")
    )
    println("Plotting $prevpop")
    for (id,c,pop,seg) in zip(ids,cols,pops,segs)
        for (out_path, locut) in zip(out_paths, [1, 40])
            path = joinpath(out_path, pop, "result-j$id")
            if !isfile(path)
                tbc += 1
                continue
            end
            res = deserialize(path)
            if pop != prevpop
                prevpop = pop
                ref = reduce(vcat, panel[panel.pop .== prevpop,"intervallengths"])
                href.weights .= 0
                append!(href, ref)
                thetaref = 1/mean(ref)
                println("Plotting $pop")
            end
            fig, ax = subplots(1,3,figsize=(12, 3))
            logger = ConsoleLogger(stdout, Logging.Error)
            f = with_logger(logger) do
                compare_models(res.fits) 
            end
            plot_demography(f, ax[1]; g, max_t=2e7, color=c, label="$pop ($id)")
            resid = res.resid[f.nepochs]
            x, _ = xy(res.h_obs)
            res.p[f.nepochs] > 0.05 ? alpha = 1.0 : alpha = 0.3
            ax[2].scatter(x[locut:end], resid[locut:end]; color=c, s=6, alpha)
            ax[2].text(0.95, 0.95, "p = $(round(res.p[f.nepochs], sigdigits=2))";
                transform=ax[2].transAxes, ha="right", va="top"
            )
            
            ax[1].set_xlim(g, g*1e7)
            ax[1].set_ylim(1e1, 1e8)
            ax[1].set_xscale("log")
            ax[1].set_yscale("log")
            ax[1].set_ylabel(L"N_e(t)")
            ax[1].set_xlabel("time (generations in the past)")
            ax[1].legend(loc="lower right", ncols=2)
            ax[1].spines.top.set_visible(false)
            ax[1].spines.right.set_visible(false)

            ax[2].set_xscale("log")
            ax[2].set_xlabel("IBS length (bp)")
            ax[2].set_ylabel("residuals z-scores")
            ax[2].spines.top.set_visible(false)
            ax[2].spines.right.set_visible(false)

            h_obs.weights .= 0
            append!(h_obs, seg)
            x = midpoints(h_obs.edges[1])
            factor = sum(href.weights) / sum(h_obs.weights)
            vars = href.weights .+ factor^2 .* h_obs.weights
            resid = (href.weights .- factor .* h_obs.weights) ./ sqrt.(vars)
            resid[(vars .== 0) .| (h_obs.weights .== 0) .| (href.weights .== 0)] .= 0
            
            ax[3].scatter(x, resid; s=6, color=c)
            ax[3].set_xscale("log")
            ax[3].set_xlabel("IBS length (bp)")
            ax[3].set_ylabel("z-scores relative to\nmean pop spectrum")
            ax[3].spines.top.set_visible(false)
            ax[3].spines.right.set_visible(false)

            fig.tight_layout()
            pdfp.savefig(fig, bbox_inches = "tight")
            close()
        end
    end
    pdfp.close()
    println("To be computed: $tbc")
end

plotall(ids, pops, cols, segs, panel, out_paths)