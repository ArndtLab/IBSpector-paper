using Interpolations
using Serialization
using PyPlot

boundaries(i, ω = 0.01, Tmax = 150, D = 64) = ω * exp(i/D * log(1+Tmax/ω) - 1)

function getN0(ts,Ns)
    T = 0
    sum = 1/(2*Ns[1])
    for i in 2:length(ts)
        sum += (ts[i]-ts[i-1])/(2*Ns[i])
        T += ts[i] * exp(-sum)/(2*Ns[i]) * (ts[i]-ts[i-1])
    end
    return T / 2
end

nodes = 0:2:14
c = [1e4,1e4,9e3,3e3,3e3,9e3,1e4,1e4]
spl_ = Interpolations.interpolate(c, Interpolations.BSpline(Cubic(Line(OnGrid()))))
spl = scale(spl_, nodes)
x_ = 0:1e-5:14
y = spl.(x_)
x = exp.(x_)
N0 = getN0(x, y)
times = [boundaries(i, 0.01, 150) for i in 0:63] .* 2N0; # 63 is Tmax, does not produce a change in size
pushfirst!(times, 0.0)
sizes = [spl(log(t)) for t in times[2:end-1]]
pushfirst!(sizes, spl(0))

serialize("truemodel", (times, sizes))

fig = figure()
ax = fig.add_subplot(1, 1, 1)
ax.plot(x, y)
ax.step(times[1:end-1], sizes; where = "post")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(1, 1e6)
ax.set_ylim(1, 1e6)
savefig("smooth-demo.pdf", bbox_inches="tight")
close()