recompute = false
if length(ARGS) > 0
    recompute = parse(Bool, ARGS[1])
end

include("/project/minus3-simulation/code/fit-and-plot/detectability/params.jl")

Base.set_active_project(project)
using PyPlot
using StatsBase, HistogramBinnings
using Distributions, HypothesisTests, Statistics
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

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

hmmbins(key) = lengths[key] ÷ 100
hbins = 800

function get_loglikes(file::String; recompute::Bool=false)
    if isfile(file) && !recompute
        df = CSV.read(file, DataFrame; delim="\t")
        return df
    else
        tbc = 0
        tbctrain = 0
        # fits whose best model has no best+2 epochs model, which are left out
        nooverover = Dict(ln => 0 for ln in keys(lengths))
        df = []
        for ln in keys(lengths)
            for i in fitreps
                resfile = "/project/minus3-simulation-data/detectability/inf-$ln/result-j$i"
                llfile = "/project/minus3-simulation-data/detectability/inf-$ln/result-likes-j$i"
                trainfile = "/project/minus3-simulation-data/detectability/inf-$ln/result-trainlikes-j$i"
                if !isfile(resfile) || !isfile(llfile)
                    tbc += 1
                else
                    res = deserialize(resfile)
                    logger = ConsoleLogger(stdout, Logging.Error)
                    f = with_logger(logger) do
                        compare_models(res.fits) 
                    end
                    lls = deserialize(llfile)
                    
                    epochs = f.nepochs
                    over = epochs + 1
                    overover = epochs + 2
                    if epochs < length(res.fits)-1
                        deltafit_sub = lls.llfit[f.nepochs-1] - lls.lltrue
                        deltafit_best = lls.llfit[f.nepochs] - lls.lltrue
                        deltafit_over = lls.llfit[over] - lls.lltrue
                        deltafit_overover = lls.llfit[overover] - lls.lltrue
                        deltahmm_sub = lls.llhmmfits[1] - lls.llhmmtrue
                        deltahmm_best = lls.llhmmfits[2] - lls.llhmmtrue
                        deltahmm_over = lls.llhmmfits[3] - lls.llhmmtrue
                        deltahmm_overover = lls.llhmmfits[4] - lls.llhmmtrue
                        # on the training replicate, and train - test; both shifted by the true
                        # model on the same replicate, since the raw likelihoods of two
                        # replicates differ by much more than the fits do. NaN until the
                        # training likelihoods are computed
                        if isfile(trainfile)
                            tlls = deserialize(trainfile)
                            trainfit_sub = tlls.llfit[f.nepochs-1] - tlls.lltrue
                            trainfit_best = tlls.llfit[f.nepochs] - tlls.lltrue
                            trainfit_over = tlls.llfit[over] - tlls.lltrue
                            trainfit_overover = tlls.llfit[overover] - tlls.lltrue
                            trainhmm_sub = tlls.llhmmfits[1] - tlls.llhmmtrue
                            trainhmm_best = tlls.llhmmfits[2] - tlls.llhmmtrue
                            trainhmm_over = tlls.llhmmfits[3] - tlls.llhmmtrue
                            trainhmm_overover = tlls.llhmmfits[4] - tlls.llhmmtrue
                            # IBSpector training likelihood non-decreasing from best-1 to best+2
                            trainmono = issorted(tlls.llfit[epochs-1:overover])
                        else
                            tbctrain += 1
                            trainfit_sub = trainfit_best = trainfit_over = trainfit_overover = NaN
                            trainhmm_sub = trainhmm_best = trainhmm_over = trainhmm_overover = NaN
                            trainmono = missing
                        end
                        gapfit_sub = trainfit_sub - deltafit_sub
                        gaphmm_sub = trainhmm_sub - deltahmm_sub
                        gapfit_best = trainfit_best - deltafit_best
                        gapfit_over = trainfit_over - deltafit_over
                        gapfit_overover = trainfit_overover - deltafit_overover
                        gaphmm_best = trainhmm_best - deltahmm_best
                        gaphmm_over = trainhmm_over - deltahmm_over
                        gaphmm_overover = trainhmm_overover - deltahmm_overover

                        push!(df, (; L=lengths[ln], job=i,
                            deltafit_sub, deltafit_best, deltafit_over, deltafit_overover,
                            deltahmm_sub, deltahmm_best, deltahmm_over, deltahmm_overover,
                            trainfit_sub, trainfit_best, trainfit_over, trainfit_overover,
                            trainhmm_sub, trainhmm_best, trainhmm_over, trainhmm_overover,
                            gapfit_sub, gapfit_best, gapfit_over, gapfit_overover,
                            gaphmm_sub, gaphmm_best, gaphmm_over, gaphmm_overover,
                            trainmono, converged=f.converged
                        )
                        )
                    else
                        nooverover[ln] += 1
                    end
                end
            end
        end
        println("to be computed (fit): $tbc")
        println("to be computed (train likelihoods): $tbctrain")
        for ln in lnorder
            println("no best+2 epochs model (left out), $ln: $(nooverover[ln])")
        end
        df = DataFrame(df)
        CSV.write(file, df; delim="\t")
        return df
    end
end

df = get_loglikes(out_path * "/detectability-loglikes"; recompute)

# fits whose best model did not converge, or whose training likelihood is not monotonic
# in the number of epochs, are kept: only count them
for ln in lnorder
    sel = df.L .== lengths[ln]
    println("best model not converged, $ln: ", count(.!df.converged[sel]))
    println("non-monotonic training likelihood, $ln: ", count(isequal(false), df.trainmono[sel]))
end

# rows: differences (a, b), likelihoods (a, b), spacer, differences (c, d), likelihoods (c, d),
# spacer, differences (e, f), likelihoods (e, f); every panel is split into one axis per length
fig = figure(figsize=(8,11))
gs = fig.add_gridspec(8, 2; wspace=0.2, hspace=0.1,
    height_ratios=[0.6,1,0.3,0.6,1,0.3,0.6,1])

# axes of the panel at (row, col) of gs: one per length, side by side
function panelaxes(row, col)
    sub = gs[row, col].subgridspec(1, length(lnorder); wspace=0.08)
    return [fig.add_subplot(sub[1, j]) for j in eachindex(lnorder)]
end

# significance convention: a p-value below the threshold gets the corresponding stars;
# U+2217 is centred on the line, unlike "*" which sits high and drifts when rotated
const SIGNIF_STARS = [1e-4 => "∗∗∗∗", 1e-3 => "∗∗∗", 1e-2 => "∗∗", 0.05 => "∗"]

function stars(p::Real)
    for (thr, s) in SIGNIF_STARS
        p < thr && return s
    end
    return "n.s."
end

# significance of p at (x, y): horizontal text sits above y, vertical text hangs
# below it, centred on x
function signif!(axis, x, y, p; vertical::Bool=false)
    s = stars(p)
    fontsize = s == "n.s." ? 6 : 4.5
    if vertical
        axis.text(x, y, s; rotation=90, rotation_mode="anchor", ha="right",
            va = s == "n.s." ? "center_baseline" : "center", fontsize)
    else
        axis.text(x, y, s; ha="center", va="bottom", fontsize)
    end
end

# lengths sorted from shortest to longest, with the colour used for each of them
colors = ["#d9b341", "#a62d2d", "#5483bf"] # as in figures/detectability.jl
lnlabel = Dict("30M" => "30 Mb", "3G" => "3 Gb", "300G" => "300 Gb")

# violin positions, labelled with the number of epochs relative to the best model
shifts = [-1, 0, 1, 2]
shiftlabels = ["-1", "0", "+1", "+2"]
vwidth = 0.8

function getcol(col; hmm::Bool)
    return [
        filter(!isnan, df[!, col][df.L .== lengths[ln]]) ./ (hmm ? hmmbins(ln) : hbins)
        for ln in lnorder
    ]
end

function styleviolin!(vp, color, alphas)
    vp["cmedians"].set_color("black")
    vp["cmedians"].set_linewidth(0.5)
    for (pc, alpha) in zip(vp["bodies"], alphas)
        pc.set_facecolor(color)
        pc.set_alpha(alpha)
    end
    return vp
end

# no y axis, only the zero line: each length has its own scale
function stylesubaxis!(axis)
    axis.hlines(0, xmin=shifts[1]-0.6, xmax=shifts[end]+0.6;
        color="black", ls="--", lw=0.5, zorder=0)
    axis.set_xlim(shifts[1]-0.6, shifts[end]+0.6)
    axis.set_yticks([])
    for s in ("top", "right", "left")
        axis.spines[s].set_visible(false)
    end
end

function plot_panel!(row, col, cols::AbstractVector, ylabel, letter; hmm::Bool=false)
    axesdiff = panelaxes(row, col)
    axes = panelaxes(row + 1, col)
    n = length(cols)
    data = [getcol(col; hmm) for col in cols]
    # alpha decreasing with the number of epochs
    alphas = (n:-1:1) ./ (n+1)
    mids = (shifts[1:end-1] .+ shifts[2:end]) ./ 2

    for (i, ln) in enumerate(lnorder)
        axis = axes[i]
        d = [data[k][i] for k in 1:n]
        nsamples = length(d[1])
        @assert all(length.(d) .== nsamples) "different number of samples in the violins of $ln"
        styleviolin!(axis.violinplot(d; positions=shifts, widths=vwidth,
            showextrema=false, showmedians=true), colors[i], alphas)

        # significance bracket over every consecutive pair of violins, stacked upwards;
        # the gaps are fractions of the y-range matplotlib picked for the violins, so
        # that they stay legible whatever the actual values are
        ylo, yhi = axis.get_ylim()
        span = yhi - ylo
        y = maximum(maximum(v) for v in d) + 0.1span
        top = yhi
        for k in 1:n-1
            xa, xb = shifts[k], shifts[k+1]
            axis.hlines(y, xmin=xa+0.05, xmax=xb-0.05; color="black", lw=0.5)
            axis.vlines([xa+0.05, xb-0.05], ymin=y-0.02span, ymax=y; color="black", lw=0.5)
            signif!(axis, (xa + xb)/2, y + 0.02span, pvalue(SignTest(d[k+1] .- d[k])))
            top = max(top, y + 0.12span)
            y += 0.12span
        end

        # significance of each violin against zero, written vertically below it
        bottom = ylo
        for k in 1:n
            yb = minimum(d[k]) - 0.05span
            signif!(axis, shifts[k], yb, pvalue(SignTest(d[k])); vertical=true)
            bottom = min(bottom, yb - 0.35span)
        end
        axis.set_ylim(bottom, top)

        stylesubaxis!(axis)
        axis.set_xticks(shifts, shiftlabels)
        # bottom row of the figure: number of samples below the length
        axis.set_xlabel(row + 1 == gs.nrows ? "$(lnlabel[ln])\n(n=$nsamples)" : lnlabel[ln])

        # distributions of the differences between consecutive violins (the ones the
        # brackets test), each placed midway between the two violins it compares
        axdiff = axesdiff[i]
        styleviolin!(axdiff.violinplot([d[k+1] .- d[k] for k in 1:n-1]; positions=mids,
            widths=vwidth, showextrema=false, showmedians=true),
            colors[i], (alphas[1:end-1] .+ alphas[2:end]) ./ 2)
        stylesubaxis!(axdiff)
        axdiff.set_xticks(shifts, [])
    end

    axes[1].set_ylabel(ylabel * " (a.u.)")
    axesdiff[1].set_ylabel("consecutive\ndifference (a.u.)")
    axesdiff[1].text(-0.25, 1.2, letter, transform=axesdiff[1].transAxes, fontweight="bold",
        va="top", ha="left", fontsize=10
    )
end

plot_panel!(1, 1, [:deltafit_sub, :deltafit_best, :deltafit_over, :deltafit_overover],
    "IBSpector log-likelihood,\ntest, fit - true", "a"
)
plot_panel!(1, 2, [:deltahmm_sub, :deltahmm_best, :deltahmm_over, :deltahmm_overover],
    "HMM log-likelihood,\ntest, fit - true", "b"; hmm=true
)
plot_panel!(4, 1, [:trainfit_sub, :trainfit_best, :trainfit_over, :trainfit_overover],
    "IBSpector log-likelihood,\ntrain, fit - true", "c"
)
plot_panel!(4, 2, [:trainhmm_sub, :trainhmm_best, :trainhmm_over, :trainhmm_overover],
    "HMM log-likelihood,\ntrain, fit - true", "d"; hmm=true
)
plot_panel!(7, 1, [:gapfit_sub, :gapfit_best, :gapfit_over, :gapfit_overover],
    "IBSpector log-likelihood,\ntrain - test", "e"
)
plot_panel!(7, 2, [:gaphmm_sub, :gaphmm_best, :gaphmm_over, :gaphmm_overover],
    "HMM log-likelihood,\ntrain - test", "f"; hmm=true
)

savefig("detectability-likelihoods.pdf", bbox_inches="tight")
close()
