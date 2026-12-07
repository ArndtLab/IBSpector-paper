# One random YRI sample: IBSpector fit (fit-modern-40on) vs. FitCoal (Hu et al. 2023, Fig. 3E),
# with residuals of the fit and of FitCoal-derived histories against its IBS histogram.
project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using DataFrames, Arrow
using IBSpector
using IBSpector.Spectra.CoalescentBase: getts, getns, Nt
using StatsBase: midpoints
using Serialization, Random
using PyPlot
using Logging

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));
out_path = "/project/minus3-simulation-data/fit-modern-40on"
pop = "YRI"
mu_fc = 1.2e-8 # mutation rate used by FitCoal
rho_fc = 0.8 * mu_fc # recombination rate of the ms command below (-r / -t = 0.8)

# FitCoal YRI history, from the supplementary materials of Hu et al. 2023 ("Simulation commands
# for determination of confidence intervals in figs. S34 – S44"). The caption of fig. S34 calls
# these the "true models (i.e., FitCoal-inferred population size histories shown in Fig. 3)".
#   ms 216 80000 -t 64.91088 -r 51.928704 10000 -G 4776.570655987927
#      -eN 3.3888995289779744E-4 0.19814983250881826
#      -eN 0.0625962626099122 0.007882807936050167
#      -eN 0.06835272805758985 0.4330589879539455
# -t is 4 N0 mu per 10 kb; times are in units of 4 N0 generations; N(t) = N0 exp(-G t) until the
# first -eN, and each -eN sets the size to x N0 with no further growth.
#
# Piecewise-constant TN of that history: the exponential phase is split into epochs of about
# `min_dur` generations, each taking the size at its midpoint.
function fitcoal_tn(L; min_dur = 1)
    N0 = 64.91088 / (4 * mu_fc * 10_000)
    G = 4776.570655987927 / (4N0) # per generation
    t1, t2, t3 = 4N0 .* (3.3888995289779744e-4, 0.0625962626099122, 0.06835272805758985)
    n1, n2, n3 = N0 .* (0.19814983250881826, 0.007882807936050167, 0.4330589879539455)
    k = floor(Int, t1 / min_dur)
    d = t1 / k
    TN = [L, n3, t3 - t2, n2, t2 - t1, n1]
    for i in k:-1:1
        append!(TN, [d, N0 * exp(-G * (i - 0.5) * d)])
    end
    return TN
end

epoch_starts(TN) = [getts(TN, i) for i in 1:length(TN)÷2]
epoch_sizes(TN) = [getns(TN, i) for i in 1:length(TN)÷2]

# TN with size `nb` in [t1, t2), and the history of `TN` elsewhere
function add_bottleneck(TN, t1, t2, nb)
    starts = sort(unique([filter(t -> t < t1 || t > t2, epoch_starts(TN)); t1; t2]))
    @assert minimum(diff(starts)) >= 1
    ns = [t1 <= s < t2 ? nb : Nt(s, TN) for s in starts]
    new = [TN[1], ns[end]]
    for i in length(starts)-1:-1:1
        append!(new, [starts[i+1] - starts[i], ns[i]])
    end
    return new
end

# as IBSpector.compute_residuals(...; naive=false), but exposing npicard
function residuals(h, mu, rho, TN; msub, nfin, ntail, npicard, finebins)
    eth = IBSpector.CustomEdgeVector(; lo = h.edges[1].edges[1], hi = h.edges[1].edges[end] - 1,
        nbins = finebins)
    bag = IBSpector.IntegralArrays(IBSpector.timegrid(length(TN) ÷ 2; msub, nfin, ntail),
        length(h.weights), midpoints(eth), eth, Val{length(TN)})
    IBSpector.mldsmcp!(bag, mu, rho, TN; npicard)
    IBSpector.map_fine_to_coarse!(bag, h.edges[1].edges, eltype(TN))
    w_th = IBSpector.get_tmp(bag.wcoarse, eltype(TN))
    return (h.weights .- w_th) ./ sqrt.(w_th)
end

Random.seed!(1)
rows = filter(r -> isfile(joinpath(out_path, pop, "result-j$(r.sample)")), eachrow(panel[panel.pop .== pop, :]))
row = rand(rows)
println("sample: ", row.sample)
res = deserialize(joinpath(out_path, pop, "result-j$(row.sample)"))
f = with_logger(ConsoleLogger(stdout, Logging.Error)) do
    compare_models(res.fits)
end
h, L, rho, lc = res.h_obs, res.job.L, res.fop.rho, res.fop.locut

dflt = (msub = 8, nfin = 12, ntail = 16, npicard = IBSpector.getnpicard(mu_fc, rho_fc), finebins = 800)
dbl = map(x -> 2x, dflt)
TN_fc = fitcoal_tn(L)
println("FitCoal: ", length(TN_fc) ÷ 2, " epochs, size at present ", TN_fc[end])
# FitCoal bottleneck, the epoch with the smallest size
i_b = argmin(epoch_sizes(TN_fc))
t_b1, t_b2 = epoch_starts(TN_fc)[i_b], epoch_starts(TN_fc)[i_b+1]
TN_fitb = add_bottleneck(f.para, t_b1, t_b2, epoch_sizes(TN_fc)[i_b])
# the same, with times and size rescaled from the mutation rate of FitCoal to that of the fit
s = mu_fc / res.fop.mu
TN_fitbs = add_bottleneck(f.para, s * t_b1, s * t_b2, s * epoch_sizes(TN_fc)[i_b])

cases = [
    ("FitCoal", TN_fc, mu_fc, rho_fc, dflt, "tab:blue"),
    ("FitCoal, 2× integration", TN_fc, mu_fc, rho_fc, dbl, "tab:orange"),
    ("IBSpector fit + FitCoal bottleneck", TN_fitb, res.fop.mu, rho, merge(dflt, (npicard = IBSpector.getnpicard(res.fop.mu, rho),)), "tab:red"),
    ("IBSpector fit + rescaled FitCoal bottleneck", TN_fitbs, res.fop.mu, rho, merge(dflt, (npicard = IBSpector.getnpicard(res.fop.mu, rho),)), "tab:green"),
]

fig, ax = subplots(1, 3; figsize=(10, 2.6), gridspec_kw=Dict("wspace"=>0.35))

x, _ = xy(h)
ax[2].scatter(x[lc:end], res.resid[f.nepochs][lc:end]; s=2, color="black", alpha=0.5)
ax[3].scatter(x[lc:end], res.resid[f.nepochs][lc:end]; s=2, color="black", alpha=0.15,
    label="IBSpector fit")
for (label, TN, mu, rho_c, opts, c) in cases
    @time r = residuals(h, mu, rho_c, TN; opts...)
    println(label, ": rms ", sqrt(sum(abs2, r[lc:end]) / length(r[lc:end])))
    ax[3].scatter(x[lc:end], r[lc:end]; s=2, color=c, alpha=0.5, label=label)
    label == cases[2][1] && continue # same history as the first case
    ax[1].step([epoch_starts(TN); 2e7], [epoch_sizes(TN); getns(TN, length(TN)÷2)];
        where="post", color=c, linewidth=1, alpha=0.8, label=label)
end
println("check vs compute_residuals: ", maximum(abs.(
    residuals(h, mu_fc, rho_fc, TN_fc; dflt...) .-
    IBSpector.compute_residuals(h, mu_fc, rho_fc, TN_fc; naive=false))))
plot_demography(f, ax[1]; g=1, max_t=2e8, color="black", linewidth=1, label="IBSpector fit")

ax[1].set_xlim(1, 2e7)
ax[1].set_ylim(1e1, 1e8)
ax[1].set_xscale("log")
ax[1].set_yscale("log")
ax[1].set_ylabel(L"N_e(t)")
ax[1].set_xlabel("time (generations in the past)")
ax[1].set_title("$pop $(row.sample)")
ax[1].legend(frameon=false, fontsize=5)

ax[2].set_title("IBSpector fit")
ax[3].set_title("alternative histories")
ax[3].legend(frameon=false, fontsize=5, loc="center left", bbox_to_anchor=(1.02, 0.5), markerscale=3)
for k in 2:3
    ax[k].set_xscale("log")
    ax[k].set_xlabel("IBS length (bp)")
    ax[k].set_ylabel("residuals z-scores")
end
for (k, l) in enumerate(["a", "b", "c"])
    ax[k].spines.top.set_visible(false)
    ax[k].spines.right.set_visible(false)
    ax[k].text(-0.2, 1.05, l, transform=ax[k].transAxes, fontweight="bold",
        va="top", ha="left", fontsize=9)
end

savefig(joinpath(@__DIR__, "yri-fitcoal.pdf"), bbox_inches="tight")
close()
