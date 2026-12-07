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
out_paths = ["/project/minus3-simulation-data/fit-modern",
    "/project/minus3-simulation-data/fit-modern-40on"
]
mu = 1.25e-8
rho = 1e-8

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

function plotsummary(ids, pops, cols, segs, panel, out_paths)
    tbc = 0
    prevpop = pops[1]
    ref = reduce(vcat, panel[panel.pop .== prevpop,"intervallengths"])
    href = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 150))
    append!(href, ref)
    thetaref = 1/mean(ref)
    h_obs = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 150))
    pdfp = backend_pdf.PdfPages(joinpath(out_paths[1], "26summaries.pdf"))
    fig, ax = subplots(1,4,figsize=(13, 3))
    println("Plotting $prevpop")
    for (id,c,pop,seg) in zip(ids,cols,pops,segs)
        for (out_path,cut) in zip(out_paths, [1, 40])
            path = joinpath(out_path, pop, "result-j$id")
            if !isfile(path)
                tbc += 1
                continue
            end
            res = deserialize(path)
            fits = res.fits
            if pop != prevpop
                prevpop = pop
                ref = reduce(vcat, panel[panel.pop .== prevpop,"intervallengths"])
                href.weights .= 0
                append!(href, ref)
                thetaref = 1/mean(ref)
                pdfp.savefig(fig, bbox_inches = "tight")
                close()
                fig, ax = subplots(1,4,figsize=(13, 3))
                println("Plotting $pop")
            end
            fig.suptitle("$pop")

            logger = ConsoleLogger(stdout, Logging.Error)
            f = with_logger(logger) do
                compare_models(fits) 
            end

            if cut == 1
                h_obs.weights .= 0
                append!(h_obs, seg)

                x, y = xy(h_obs)
                ax[1].scatter(x, y, color=c, s=1, alpha=0.1)
                ax[1].set_xscale("log")
                ax[1].set_yscale("log")
                ax[1].set_xlabel("IBS length (bp)")
                ax[1].set_ylabel("density of counts")
                ax[1].set_xticks([1e0, 1e1, 1e3, 1e5, 1e7])

                factor = sum(href.weights) / sum(h_obs.weights)
                vars = href.weights .+ factor^2 .* h_obs.weights
                resid = (href.weights .- factor .* h_obs.weights) ./ sqrt.(vars)
                resid[(vars .== 0) .| (h_obs.weights .== 0) .| (href.weights .== 0)] .= 0
                
                ax[2].scatter(x, resid; s=1, color=c, alpha=0.1)
                ax[2].set_xscale("log")
                ax[2].set_xlabel("IBS length (bp)")
                ax[2].set_ylabel("z-score vs\npopulation mean (s.d.)")

                plot_demography(f, ax[3]; g=1, max_t=2e8, color=c, linewidth=1, alpha=0.05)
                ax[3].set_xlim(1, 2e7)
                ax[3].set_ylim(1e1, 1e8)
                ax[3].set_xscale("log")
                ax[3].set_yscale("log")
                ax[3].set_ylabel(L"N_e(t)")
                ax[3].set_xlabel("time (generations in the past)")
            else
                plot_demography(f, ax[4]; g=1, max_t=2e8, color=c, linewidth=1, alpha=0.05)
                ax[4].set_xlim(1, 2e7)
                ax[4].set_ylim(1e1, 1e8)
                ax[4].set_xscale("log")
                ax[4].set_yscale("log")
                ax[4].set_ylabel(L"N_e(t)")
                ax[4].set_xlabel("time (generations in the past)")
            end

            ax[1].spines.top.set_visible(false)
            ax[1].spines.right.set_visible(false)
            ax[1].text(-0.27, 1, "a", transform=ax[1].transAxes, fontweight="bold", 
                va="top", ha="left", fontsize=10)
            ax[2].spines.top.set_visible(false)
            ax[2].spines.right.set_visible(false)
            ax[2].text(-0.3, 1, "b", transform=ax[2].transAxes, fontweight="bold", 
                va="top", ha="left", fontsize=10)
            ax[3].spines.top.set_visible(false)
            ax[3].spines.right.set_visible(false)
            ax[3].text(-0.25, 1, "c", transform=ax[3].transAxes, fontweight="bold", 
                va="top", ha="left", fontsize=10)
            ax[4].spines.top.set_visible(false)
            ax[4].spines.right.set_visible(false)
            ax[4].text(-0.25, 1, "d", transform=ax[4].transAxes, fontweight="bold", 
                va="top", ha="left", fontsize=10)

            fig.tight_layout()
        end
    end
    pdfp.savefig(fig, bbox_inches = "tight")
    close()
    pdfp.close()
    println("To be computed: $tbc")
end

plotsummary(ids, pops, cols, segs, panel, out_paths)