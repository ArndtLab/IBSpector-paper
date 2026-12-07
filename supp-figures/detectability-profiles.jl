include("/project/minus3-simulation/code/fit-and-plot/detectability/params.jl")

Base.set_active_project(project)
using PyPlot
using IBSpector
using Serialization
using Logging

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

# same colors as figures/detectability.jl
palette = Dict("30M" => "#d9b341", "3G" => "#a62d2d", "300G" => "#5483bf")
lnlabel = Dict("30M" => "30 Mb", "3G" => "3 Gb", "300G" => "300 Gb")

# profiles inferred from all the fitted replicates, from underfitting
# (best - 1 epoch) to overfitting (best + 2 epochs)
profiles = [(-1, "best - 1 epoch"), (0, "best"), (1, "best + 1 epoch"), (2, "best + 2 epochs")]

fig, ax = subplots(length(lnorder), length(profiles), figsize=(8, 6),
    gridspec_kw=Dict("wspace"=>0.4, "hspace"=>0.9))

tbc = 0
# for each length, number of fits plotted and of models whose number of epochs was clamped
nfits = Dict(ln => 0 for ln in lnorder)
nclamped = Dict(ln => 0 for ln in lnorder)
for (r, ln) in enumerate(lnorder)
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
            plot_demography(res.fits[n], ax[r, c]; g=1, color=palette[ln], alphapatch=0.0, alpha=0.2)
        end
    end

    for (c, (_, title)) in enumerate(profiles)
        axis = ax[r, c]
        axis.step(times[1:end-1], sizes; where = "post", color="black", lw=0.5, label="true history")
        axis.set_ylim(1e2, 1e5)
        axis.set_xlim(1, 1e6)
        axis.set_xscale("log")
        axis.set_yscale("log")
        r == length(lnorder) && axis.set_xlabel("time (generations ago)")
        c == 1 && axis.set_ylabel(L"N_e(t)")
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

savefig("detectability-profiles.png", bbox_inches="tight", dpi=600)
close()
