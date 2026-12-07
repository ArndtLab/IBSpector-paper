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

panel = DataFrame(Arrow.Table("/project/minus3-simulation-data/Turtles/panel.arrow"));
out_path = "/project/minus3-simulation-data/Turtles"
mu = 7.9e-9
rho = mu / 5 # -r5 parameter in psmc, defined in psmc/cli.c
g = [15, 15, 25]
segs = panel.intervallengths
ids = panel.species
cols = ["lightcoral", "olive", "skyblue"]
pops = ["P.cas", "E.sub", "M.tub"]
popnames = ["Pelusios castaneus", "Emydura subglobosa", "Mesoclemmys tubercolata"]

function plotall(segs, ids, pops, cols, out_path)
    pdfp = backend_pdf.PdfPages(
        joinpath(out_path, "allturtles.pdf")
    )
    for (seg,id,c,pop) in zip(segs, ids, cols, pops)
        for locut in [1, 40]
            path = joinpath(out_path, "result-j$id-$locut")
            if !isfile(path)
                continue
            end
            res = deserialize(path)

            fig, ax = subplots(1,3,figsize=(10, 3))
            logger = ConsoleLogger(stdout, Logging.Error)
            f = compare_models(res.fits)

            h_obs = adapt_histogram(seg; nbins = 150)
            x, y = xy(h_obs)
            ax[1].scatter(x, y; color=c, s=6)
            ax[1].set_xscale("log")
            ax[1].set_yscale("log")
            ax[1].set_xlabel("IBS length (bp)")
            ax[1].set_ylabel("density of counts")

            resid = res.resid[f.nepochs]
            x, _ = xy(res.h_obs)
            res.p[f.nepochs] > 0.05 ? alpha = 1.0 : alpha = 0.3
            ax[2].scatter(x[locut:end], resid[locut:end]; color=c, s=6, alpha)
            ax[2].text(0.95, 0.95, "p = $(round(res.p[f.nepochs], sigdigits=2))";
                transform=ax[2].transAxes, ha="right", va="top"
            )
            
            plot_demography(f, ax[3]; g=1, max_t=1e7, color=c, label="$pop ($id)")
            ax[3].set_xlim(1, 1e7)
            ax[3].set_ylim(1e1, 1e8)
            ax[3].set_xscale("log")
            ax[3].set_yscale("log")
            ax[3].set_ylabel(L"N_e(t)")
            ax[3].set_xlabel("time (generations in the past)")
            ax[3].legend(loc="lower right", ncols=2)

            ax[2].set_xscale("log")
            ax[2].set_xlabel("r (bp)")
            ax[2].set_ylabel("residuals z-scores")

            fig.tight_layout()
            pdfp.savefig(fig, bbox_inches = "tight")
            close()
        end
    end
    pdfp.close()
end

plotall(segs, ids, pops, cols, out_path)