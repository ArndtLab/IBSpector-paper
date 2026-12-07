project = "/project/minus3-simulation/code/fit-and-plot/ArchaicSegments"

Base.set_active_project(project)

using StatsBase, HistogramBinnings
using DataFrames, Arrow, CSV
using FASTX, CodecZlib

function is_het(line::String)
    for i in eachindex(line)
        if line[i] == '\t' && (line[i+1:i+3] == "1/0" || line[i+1:i+3] == "0/1")
            return true
        end
    end
    return false
end

function is_hom(line::String)
    for i in eachindex(line)
        if line[i] == '\t' && (line[i+1:i+3] == "1/1" || line[i+1:i+3] == "0/0")
            return true
        end
    end
    return false
end

function get_pos(line::String)
    s = 1
    e = 0
    for i in eachindex(line)
        if line[i] == '\t' && e == 0
            s = i+1
            e = s
        elseif line[i] == '\t' && e > 0
            e = i-1
            return parse(Int, line[s:e])
        end
    end
end

function get_ils(filtered_vcf::String, mask_fasta::String)
    mask = FASTAReader(open(mask_fasta)) do reader
        for record in reader
            return sequence(record)
        end
    end
    ils = zeros(Int, 1_000_000)
    ilsm = zeros(Int, 1_000_000)
    p = 0
    pm = 0
    segstart = 0
    segstartm = 0
    c = 0
    cm = 0
    for line in eachline(GzipDecompressorStream(open(filtered_vcf, "r")))
        if startswith(line, "#")
            continue
        end
        if is_hom(line)
            p += 1
            pos = get_pos(line)
            if mask[pos] == 'P'
                pm += 1
            end
        elseif is_het(line)
            p += 1
            d = p - segstart
            @assert d > 0
            c += 1
            ils[c] = d
            segstart = p
            pos = get_pos(line)
            if mask[pos] == 'P'
                pm += 1
                d = pm - segstartm
                @assert d > 0
                cm += 1
                ilsm[cm] = d
                segstartm = pm
            end
        end
    end
    d = p - segstart
    @assert d > 0
    c += 1
    ils[c] = d
    if pm > 0
        d = pm - segstartm
        @assert d > 0
        cm += 1
        ilsm[cm] = d
    end
    return ils[1:c], ilsm[1:cm]
end

path = "/project/minus3-data/ArchaicHumans"
samples = ["Denisovan/filtered-positions", "AltaiNeandertal/filtered-positions"]
labels = ["DenisovaPinky.hg19_1000g", "AltaiNea.hg19_1000g"];
strictmask = "/project/minus3-data/genomes/hg19/LiftedOverStrictMask";
chrs = 1:22
intervals = []
intervalsMasked = []
for (smp,lb) in zip(samples,labels)
    for ch in chrs
        tmp = get_ils("$path/$smp/$lb.$ch.mod.vcf.gz", "$strictmask/chr$ch.mask.fasta")
        push!(intervals, tmp[1])
        push!(intervalsMasked, tmp[2])
    end
end

ilsD = vcat(intervals[1:22]...)
ilsA = vcat(intervals[23:end]...)
ilsDM = vcat(intervalsMasked[1:22]...)
ilsAM = vcat(intervalsMasked[23:end]...);
data = DataFrame(species = labels, intervallengths = [ilsD, ilsA], intervalsMasked = [ilsDM, ilsAM])
Arrow.write("/project/minus3-data/ArchaicHumans/panel.arrow", data)

using PyPlot

function xy(h::HistogramBinnings.Histogram{T, 1, E}; mode = :density) where {T, E}
    hn = StatsBase.normalize(h; mode)
    return midpoints(h.edges[1]), hn.weights
end

for (i,lab) in zip([ilsD, ilsA, ilsDM, ilsAM],["D","A","DM","AM"])
    h = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 200))
    append!(h, i)
    x, y = xy(h)
    scatter(x, y; s = 6, label=lab)
end
xscale("log")
yscale("log")
legend()
savefig("spectra.pdf")
close()