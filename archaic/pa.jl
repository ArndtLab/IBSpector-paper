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

panel = DataFrame(Arrow.Table("/project/minus3-data/ArchaicHumans/panel.arrow"));
out_path = "/project/minus3-simulation-data/fit-archaic"
mu = 1.25e-8
rho = 1e-8

segs = panel.intervalsMasked
ids = panel.species
cols = ["tab:pink", "tab:grey"]
cuts = [1, 40]

function plotall(ids, cols, segs, cuts, out_path)
    pdfp = backend_pdf.PdfPages(
        joinpath(out_path, "all-archaic.pdf")
    )
    for cut in cuts
        fig, ax = subplots(3,2,figsize=(8, 12))
        fig.suptitle("cutoff = $cut")
        pn = 1
        for (id,c,seg) in zip(ids,cols,segs)
            path = joinpath(out_path, "result-j$id-$cut")
            if !isfile(path)
                continue
            end
            res = deserialize(path)
            logger = ConsoleLogger(stdout, Logging.Error)
            f = with_logger(logger) do
                compare_models(res.fits) 
            end
            plot_demography(f, ax[pn]; max_t=2e8, color=c, label="$id")
            plot_demography(f, ax[3]; max_t=2e8, color=c, label="$id")

            resid = res.resid[f.nepochs]
            x, _ = xy(res.h_obs)
            res.p[f.nepochs] > 0.05 ? alpha = 1.0 : alpha = 0.3
            ax[3+pn].scatter(x[cut:end], resid[cut:end]; color=c, s=6, alpha)
            ax[3+pn].text(0.95, 0.95, "p = $(round(res.p[f.nepochs], sigdigits=2))";
                transform=ax[3+pn].transAxes, ha="right", va="top"
            )
            
            ax[pn].set_xlim(29, 2e8)
            ax[pn].set_ylim(1e1, 1e8)
            ax[pn].set_xscale("log")
            ax[pn].set_yscale("log")
            ax[pn].set_ylabel(L"N_e(t)")
            ax[pn].set_xlabel("time (years in the past)")
            ax[pn].legend(loc="lower right", ncols=2)

            ax[3+pn].set_xscale("log")
            ax[3+pn].set_xlabel("r (bp)")
            ax[3+pn].set_ylabel("residuals z-scores")
            pn += 1
        end

        hd = Histogram(LogEdgeVector(lo = 1, hi = 500_000, nbins = 150))
        hn = Histogram(LogEdgeVector(lo = 1, hi = 500_000, nbins = 150))
        append!(hd, segs[1])
        append!(hn, segs[2])
        x = midpoints(hd.edges[1])
        factor = sum(hd.weights) / sum(hn.weights)
        vars = hd.weights .+ factor^2 .* hn.weights
        resid = (hd.weights .- factor .* hn.weights) ./ sqrt.(vars)
        resid[(vars .== 0) .| (hd.weights .== 0) .| (hn.weights .== 0)] .= 0
        ax[3+pn].scatter(x, resid; s=6, color="tab:purple")
        ax[3+pn].set_xscale("log")
        ax[3+pn].set_xlabel("r\$\\theta\$")
        ax[3+pn].set_ylabel("distance between spectra (s.d.)")

        ax[pn].set_xlim(29, 2e8)
        ax[pn].set_ylim(1e1, 1e8)
        ax[pn].set_xscale("log")
        ax[pn].set_yscale("log")
        ax[pn].set_ylabel(L"N_e(t)")
        ax[pn].set_xlabel("time (years in the past)")
        ax[pn].legend(loc="lower right")

        fig.tight_layout()
        pdfp.savefig(fig, bbox_inches = "tight")
        close()
    end
    pdfp.close()
end

plotall(ids, cols, segs, cuts, out_path)