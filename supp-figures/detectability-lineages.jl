include("/project/minus3-simulation/code/fit-and-plot/detectability/params.jl")

Base.set_active_project(project)
using PyPlot
using IBSpector
using StatsBase, HistogramBinnings
using DataFrames, CSV
using Serialization
using Logging

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

# same colors as figures/detectability.jl
palette = Dict("30M" => "#d9b341", "3G" => "#a62d2d", "300G" => "#5483bf")
lnlabel = Dict("30M" => "30 Mb", "3G" => "3 Gb", "300G" => "300 Gb")

# expected number of lineages inferred from all the fitted replicates, from
# underfitting (best - 1 epoch) to overfitting (best + 2 epochs)
profiles = [(-1, "best - 1 epoch"), (0, "best"), (1, "best + 1 epoch"), (2, "best + 2 epochs")]

# true history as TN = [L, N_oldest, T, N, ..., T, N_present], T durations
truetn(L) = [L; vcat([[sizes[i], times[i+1] - times[i]] for i in length(sizes):-1:2]...); sizes[1]]

t = logrange(1, 1e6, 1000)

fig, ax = subplots(length(lnorder), length(profiles), figsize=(8, 6),
    gridspec_kw=Dict("wspace"=>0.4, "hspace"=>0.9))

x = 1:1e6
ht = Histogram(LinEdgeVector(lo=1, hi=1_000_000, nbins=1_000_000))

tbc = 0
# for each length, number of fits plotted and of models whose number of epochs was clamped
nfits = Dict(ln => 0 for ln in lnorder)
nclamped = Dict(ln => 0 for ln in lnorder)
for (r, ln) in enumerate(lnorder)
    # coalescence times of the first available replicate, plotted first in
    # grey so that the lines stay visible on top (as in figures/detectability.jl, panel a)
    i = findfirst(i -> isfile(out_path * "/sims-$ln/times$i.tsv"), fitreps)
    if isnothing(i)
        println("no coalescence times available for $ln")
    else
        println("coalescence times $ln: j$(fitreps[i])")
        coal = CSV.read(out_path * "/sims-$ln/times$(fitreps[i]).tsv", DataFrame; delim="\t", header=0)[:,1]
        ht.weights .= 0
        append!(ht, coal)
        for c in eachindex(profiles)
            ax[r, c].errorbar(x, ht.weights, sqrt.(ht.weights);
                color="grey", alpha=0.05, fmt="o", markersize=1, zorder=0)
        end
    end

    for i in fitreps
        resfile = out_path * "/inf-$ln/result-j$i"
        if !isfile(resfile)
            global tbc += 1
            continue
        end
        nfits[ln] += 1
        res = deserialize(resfile)
        logger = ConsoleLogger(stdout, Logging.Error)
        f = with_logger(logger) do
            compare_models(res.fits)
        end
        for (c, (shift, _)) in enumerate(profiles)
            n = f.nepochs + shift
            if !(1 <= n <= length(res.fits))
                println("$n epochs not available for $ln, j$i")
                nclamped[ln] += 1
                n = clamp(n, 1, length(res.fits))
            end
            lin = lineages(t, get_para(res.fits[n]), rho)
            ax[r, c].plot(t, lin; color=palette[ln], lw=1, alpha=0.2)
        end
    end

    lintrue = lineages(t, truetn(lengths[ln]), rho)
    # y range for 3 Gb, rescaled by length
    ylim = (1e-3, 1e3) .* (lengths[ln] / lengths["3G"])
    for (c, (_, title)) in enumerate(profiles)
        axis = ax[r, c]
        axis.plot(t, lintrue; color="black", lw=0.5, label="true history")
        axis.set_ylim(ylim...)
        axis.set_xlim(1, 1e6)
        axis.set_xscale("log")
        axis.set_yscale("log")
        r == length(lnorder) && axis.set_xlabel("time (generations ago)")
        c == 1 && axis.set_ylabel("number of coalescences")
        axis.set_title(title)
        axis.spines.top.set_visible(false)
        axis.spines.right.set_visible(false)
    end
end
println("to be computed (fit): $tbc")
for ln in lnorder
    println("clamped epochs, $ln: $(nclamped[ln])")
end
# without clamps every column shows a distinct model of each fit, so n is the same for all models
@assert all(nclamped[ln] == 0 for ln in lnorder) "clamped epochs: n is not the same for all models"

# row titles, centered above each row of panels
for (r, ln) in enumerate(lnorder)
    left = ax[r, 1].get_position().x0
    right = ax[r, end].get_position().x1
    top = ax[r, 1].get_position().y1
    fig.text((left + right) / 2, top + 0.045, "genome length $(lnlabel[ln]) (n = $(nfits[ln]))",
        ha="center", va="bottom", fontsize=8, fontweight="bold")
end

savefig("detectability-lineages.png", bbox_inches="tight", dpi=600)
close()
