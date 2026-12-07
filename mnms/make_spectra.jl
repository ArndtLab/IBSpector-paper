project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using DataFrames, CSV
using HistogramBinnings
using Serialization
using IBSpector: adapt_histogram
using PyPlot

include("../DemoPlots.jl")
using .DemoPlots

polsnps = "/project/HetDisterPublication/human/HG00097.pol.tsv"
df = CSV.read(polsnps, DataFrame; delim="\t")

# serialized Vector{String}, ordered from chr1 to chr22
masks = deserialize("/project/HetDisterPublication/human/masks.jls")

# SNPs outside the mask are skipped and non-callable positions are not counted.
function getseg(df, masks)
    segmat = [0]
    segpat = [0]
    segopp = [0]
    prevposmat = 0
    prevpospat = 0
    prevposopp = 0
    matpat = "1|0"
    patpat = "0|1"
    prevpat = ""
    chr = ""
    mask = ""
    pm = 0
    lastpos = 0
    for r in eachrow(df)
        @assert r.GT_polarized[1] != r.GT_polarized[3]
        if r.CHROM != chr
            chr = r.CHROM
            mask = masks[parse(Int, chr[4:end])]
            prevposmat = 0
            prevpospat = 0
            prevposopp = 0
            prevpat = ""
            pm = 0
            lastpos = 0
        end
        pm += count(==('P'), SubString(mask, lastpos+1, r.POS))
        lastpos = r.POS
        if mask[r.POS] != 'P'
            continue
        end
        if r.GT_polarized == matpat
            push!(segmat, pm-prevposmat)
            prevposmat = pm
        end
        if r.GT_polarized == patpat
            push!(segpat, pm-prevpospat)
            prevpospat = pm
        end
        if r.GT_polarized != prevpat
            push!(segopp, pm-prevposopp)
            prevposopp = pm
            prevpat = r.GT_polarized
        end
    end
    return segmat[segmat .> 0], segpat[segpat .> 0], segopp[segopp .> 0]
end

segmat, segpat, segopp = getseg(df, masks)
serialize("seg-mat", segmat)
serialize("seg-pat", segpat)
serialize("seg-opp", segopp)

hopp = adapt_histogram(segopp)
hmat = HistogramBinnings.Histogram(hopp.edges)
append!(hmat, segmat)
hpat = HistogramBinnings.Histogram(hopp.edges)
append!(hpat, segpat)

fig, ax = subplots(1,2,figsize=(8,3))

x, y = xy(hmat)
ax[1].scatter(x, y, s=4, label="maternal lineage", color="tab:blue")
x, y = xy(hpat)
ax[1].scatter(x, y, s=4, label="paternal lineage", color="tab:orange")
x, y = xy(hopp)
ax[1].scatter(x, y, s=4, label="opposite lineage", color="tab:red")
ax[1].set_ylabel("density of counts")
ax[1].set_xlabel("IBS segment length (bp)")
ax[1].set_xscale("log")
ax[1].set_yscale("log")
ax[1].legend()
ax[1].spines.top.set_visible(false)
ax[1].spines.right.set_visible(false)

vars = hmat.weights .+ hopp.weights
resid = (hmat.weights .- hopp.weights) ./ sqrt.(vars)
resid[(vars .== 0) .| (hopp.weights .== 0) .| (hmat.weights .== 0)] .= 0
ax[2].scatter(x, resid; s=4, color="tab:blue", alpha=0.5)
vars = hpat.weights .+ hopp.weights
resid = (hpat.weights .- hopp.weights) ./ sqrt.(vars)
resid[(vars .== 0) .| (hopp.weights .== 0) .| (hpat.weights .== 0)] .= 0
ax[2].scatter(x, resid; s=4, color="tab:orange", alpha=0.5)
ax[2].vlines(40, minimum(resid), maximum(resid); color="black", linestyle="--", lw=1)
ax[2].set_xscale("log")
ax[2].set_xlabel("IBS length (bp)")
ax[2].set_ylabel("distance from the mean (s.d.)")

savefig("mnms-spectra.pdf", bbox_inches="tight")
close()