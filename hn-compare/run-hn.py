import numpy as np
import ibs_spectrum as ibs

ts = [400, 2000, 10000, 70000]
sz = [10000, 2000, 16000, 8000, 20000]
mu = 1.25e-8
rho = 1e-8

# histogram.csv carries the bin EDGES.
#
# ibs.ibs_spectrum returns a SURVIVAL function S(L) = expected number of IBS
# tracts of length >= L per surveyed bp
edges = np.loadtxt("histogram.csv", delimiter=",", skiprows=1)

S = np.asarray(ibs.ibs_spectrum_grid(edges, ts, sz, mu, rho), dtype=float)
y = -np.diff(S) / np.diff(edges)  # per-bp density, one value per bin

np.savetxt("hn_ibs_spectrum.csv", y, delimiter=",")
