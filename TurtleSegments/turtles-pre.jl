project = "/project/minus3-simulation/code/fit-and-plot/TurtleSegments"

Base.set_active_project(project)

using PyPlot
using StatsBase, HistogramBinnings
using DataFrames, Arrow
using FASTX, VariantCallFormat, CodecZlib

function get_ils(filtered_vcf::String)
    reader = VCF.Reader(GzipDecompressorStream(open(filtered_vcf, "r")))
    ils = Int[]
    p = 0
    chr = 0
    segstart = 0
    for r in reader
        if chr != VCF.chrom(r)
            p = 1
            segstart = 0
            chr = VCF.chrom(r)
        else
            g1, g2 = VCF.genotype(r, 1, "GT")[[1,3]]
            if g1 != "." && g2 != "."
                p += 1
                if g1 != g2
                    d = p - segstart
                    @assert d > 0
                    push!(ils, d)
                    segstart = p
                end
            end
        end
    end
    if p > segstart
        push!(ils, p - segstart)
    end
    return ils
end

path = "/project/minus3-data/Senckenberg"
samples = ["HLemySub1", "HLmesTub1", "HLpelCas1"];

intervallengths = map(samples) do sample
    get_ils(joinpath(path, "$sample.filtered.vcf.gz"))
end # takes 275 min

for i in intervallengths
    @assert all(i .> 0)
end

data = DataFrame(species = samples, intervallengths = intervallengths)
Arrow.write("/project/minus3-simulation-data/Turtles/panel.arrow", data)

# plot
function xy(h::Histogram{T, 1, E}; mode = :density) where {T, E}
    hn = StatsBase.normalize(h; mode)
    return midpoints(h.edges[1]), hn.weights
end
for (i, il) in enumerate(intervallengths)
    h = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 200))
    append!(h, il)
    x, y = xy(h)
    scatter(x, y; s = 4, label = samples[i])
end
xscale("log")
yscale("log")
legend()
savefig("spectra.pdf")