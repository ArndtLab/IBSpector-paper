# psmc_loglik.jl
#
# Standalone Julia script to compute the PSMC HMM log-likelihood.
# Include this file and call psmc_loglik() directly.
#
# Usage:
#   include("psmc_loglik.jl")
#   loglik = psmc_loglik(theta, rho, lambdas, times, "input.psmcfa")
#
# Parameters:
#   theta    - θ₀, population-scaled mutation rate (4 * N * μ * s where 
#              s is bin size, 100bp, and μ is per-base per gen)
#   rho      - ρ₀, population-scaled recombination rate (4 * N * r * s)
#   lambdas  - Vector{Float64} of length n; one λₖ per hidden state (> 0)
#              (population size in units of N0)
#   times    - Vector{Float64} of length n+1; the n+1 time boundaries
#              [t₀, t₁, …, tₙ] with 0 ≤ t₀ < t₁ < … < tₙ.
#              tau[k] = times[k+1] - times[k] is the width of interval k.
#              The last boundary tₙ is the upper edge of the final state's
#              interval; choose it large enough (e.g. 15 or 1000) that
#              coalescences beyond tₙ are negligible.
#              (in units of 2N0 generations)
#   filename - path to .psmcfa file (FASTA-like, one char per 100 bp window)
#
# Returns:
#   Float64 log-likelihood (natural log), summed over all sequences in the file.
#
# Memory use: O(n²) for the transition matrix (n = number of hidden states,
# typically ~25–64), O(L) per chromosome for the observation sequence, and
# O(n) working space for the forward pass.  The L×n forward matrix from the
# standard algorithm is never materialised.

using LinearAlgebra: mul!

# Character-to-observation lookup table, matching psmc's conv_table in cli.c.
#   T/t, A/a, C/c, G/g → 0x00  (homozygous window)
#   K/k, M/m, R/r, S/s, W/w, Y/y → 0x01  (heterozygous window)
#   everything else (including N/n) → 0x02  (masked / unknown)
const _PSMC_CONV = let
    tbl = fill(0x02, 256)
    for c in "AaCcGgTt";  tbl[Int(c)+1] = 0x00; end
    for c in "KkMmRrSsWwYy";  tbl[Int(c)+1] = 0x01; end
    tbl
end

# ---------------------------------------------------------------------------
# HMM parameter computation
# ---------------------------------------------------------------------------

"""
    compute_psmc_hmm_params(theta, rho, lambdas, times)
        -> (a0::Vector{Float64}, A::Matrix{Float64}, e::Matrix{Float64})

Compute the PSMC HMM parameters from population-genetic parameters.
This is a faithful Julia translation of `psmc_update_hmm` in `core.c`.

- `lambdas`: length n  — one λₖ per hidden state
- `times`:   length n+1 — the n+1 interval boundaries [t₀, …, tₙ];
             interval k spans [times[k], times[k+1]], so `diff(times)` gives
             the n interval widths τₖ.  Set times[end] large enough (e.g. 15.0
             or 1000.0) that α_{n+1} = α_n · exp(−τ_n/λ_n) ≈ 0.

Returned arrays (n = length(lambdas)):
- `a0[k]`   — initial distribution (stationary distribution σₖ)
- `A[k, l]` — transition probability from state k to state l
- `e[b, k]` — emission probability of symbol b in state k
              (b=1 → homozygous T, b=2 → heterozygous K, b=3 → masked N=1)

# Keyword arguments
- `emission`: `:avg_t` (default, faithful port of the original PSMC C code) or
  `:exact`.  The original approach represents each hidden state by a single
  "average" coalescence time `avg_t` and sets `e[1,k] = exp(-theta*avg_t)`.
  Since `exp(-theta*t)` is convex in `t`, this point estimate systematically
  *underestimates* the true homozygosity probability
  `E[exp(-theta*T) | state k]` (Jensen's inequality); the gap grows with
  `theta^2 * Var(T | state k)`, i.e. with the width of the state's time
  interval. This bias is negligible for the standard fine (~64-state) time
  discretisation but can become significant for coarse binning (few states,
  wide intervals).

  `:exact` instead computes `E[exp(-theta*T) | state k]` in closed form.
  Conditional on being in state k, `T - times[k]` follows the same truncated
  exponential distribution (rate `1/lambdas[k]`, truncated at `tau[k]`) that
  underlies the rest of the PSMC HMM derivation, so no extra modelling
  assumptions are introduced — this simply avoids the extra point-estimate
  approximation in the emission step.
"""
function compute_psmc_hmm_params(
        theta::Float64, rho::Float64,
        lambdas::Vector{Float64}, times::Vector{Float64};
        emission::Symbol = :avg_t)
    emission in (:avg_t, :exact) || throw(ArgumentError(
        "emission must be :avg_t or :exact, got $emission"))

    n = length(lambdas)
    length(times) == n + 1 || throw(ArgumentError(
        "times must have length length(lambdas)+1 = $(n+1), got $(length(times))"))

    tau = diff(times)   # tau[k] = times[k+1] - times[k], length n

    # alpha[k], k=1..n+1.  alpha[1]=1; recursion for k=2..n+1.
    # alpha[n+1] ≈ 0 when times[end] is large (mirrors PSMC's T_INF convention).
    alpha = Vector{Float64}(undef, n + 1)
    alpha[1] = 1.0
    for k in 2:n+1
        alpha[k] = alpha[k-1] * exp(-tau[k-1] / lambdas[k-1])
    end

    # beta[k], k=1..n.  beta[1]=0, recursion for k=2..n.
    beta = Vector{Float64}(undef, n)
    beta[1] = 0.0
    for k in 2:n
        beta[k] = beta[k-1] + lambdas[k-1] * (1.0/alpha[k] - 1.0/alpha[k-1])
    end

    # q_aux[l], l=1..n-1.  Used in the q_{kl} formula for l≠k.
    q_aux = Vector{Float64}(undef, max(n - 1, 0))
    for l in 1:n-1
        q_aux[l] = (alpha[l] - alpha[l+1]) * (beta[l] - lambdas[l]/alpha[l]) + tau[l]
    end

    # Normalisation constants
    C_pi = sum(lambdas[k] * (alpha[k] - alpha[k+1]) for k in 1:n)
    C_sigma = 1.0 / (C_pi * rho) + 0.5

    # Output arrays
    a0 = Vector{Float64}(undef, n)
    A  = Matrix{Float64}(undef, n, n)
    e  = Matrix{Float64}(undef, 3, n)
    e[3, :] .= 1.0              # masked positions carry no emission information

    q     = Vector{Float64}(undef, n)
    sum_t = 0.0

    for k in 1:n
        ak1  = alpha[k] - alpha[k+1]
        lak  = lambdas[k]
        cpik = ak1 * (sum_t + lak) - alpha[k+1] * tau[k]
        pik  = cpik / C_pi
        sig_k = (ak1 / (C_pi * rho) + pik / 2.0) / C_sigma
        a0[k] = sig_k

        if emission === :avg_t
            # Average coalescence time for this interval (used for emission).
            # Guard against ratio ≥ 1 before taking log to avoid DomainError;
            # the analytical fallback is used whenever the log formula is unstable.
            let ratio = pik / (C_sigma * sig_k)
                avg_t = (ratio < 1.0) ? -log(1.0 - ratio) / rho : NaN
            end
            if isnan(avg_t) || avg_t < sum_t || avg_t > sum_t + tau[k]
                # Fallback to analytical mean if the log formula is unstable
                avg_t = sum_t + (lak - tau[k] * alpha[k+1] / ak1)
            end
        end

        # q[l]: internal transition weights (sum to 1 over l)
        tmp = ak1 / cpik
        for l in 1:k-1
            q[l] = tmp * q_aux[l]
        end
        q[k] = (ak1^2 * (beta[k] - lak/alpha[k]) + 2*lak*ak1 -
                2*alpha[k+1]*tau[k]) / cpik
        if k < n
            tmp2 = q_aux[k] / cpik
            for l in k+1:n
                q[l] = (alpha[l] - alpha[l+1]) * tmp2
            end
        end

        # Transition row: mixture of q[l] and staying in state k
        mix = pik / (C_sigma * sig_k)
        for l in 1:n
            A[k, l] = mix * q[l]
        end
        A[k, k] += 1.0 - mix   # add self-transition probability

        # Emission probabilities
        if emission === :avg_t
            e[1, k] = exp(-theta * avg_t)   # symbol 0 → T (no het)
        else # :exact
            # Conditional on being in state k, T - times[k] is distributed as
            # a truncated Exponential(rate = 1/lak) on [0, tau[k]] (the same
            # distribution that underlies alpha/beta above). Compute
            # E[exp(-theta*T) | state k] in closed form rather than
            # approximating it by exp(-theta * avg_t):
            #
            #   E[exp(-theta*(T-t_k))] =
            #       (1/(1+theta*lak)) * (1 - exp(-(theta+1/lak)*tau[k])) /
            #                           (1 - exp(-tau[k]/lak))
            #
            # expm1 is used for both numerator and denominator to keep this
            # stable as tau[k]/lak -> 0 (narrow bin) or -> Inf (wide bin).
            denom = -expm1(-tau[k] / lak)
            numer = -expm1(-(theta + 1.0 / lak) * tau[k])
            cond_factor = numer / (denom * (1.0 + theta * lak))
            e[1, k] = exp(-theta * sum_t) * cond_factor
        end
        e[2, k] = 1.0 - e[1, k]         # symbol 1 → K (het)

        sum_t += tau[k]
    end

    return a0, A, e
end

# ---------------------------------------------------------------------------
# psmcfa reader
# ---------------------------------------------------------------------------

"""
    psmcfa_sequences(filename) -> Channel{Tuple{String, Vector{UInt8}}}

Yield `(name, obs)` for each sequence in a .psmcfa file.
`obs` is a `Vector{UInt8}` with values 0x00 (T), 0x01 (K), 0x02 (N).
Reads one line at a time; no whole-file buffering.
"""
function psmcfa_sequences(filename::String)
    Channel{Tuple{String,Vector{UInt8}}}(0) do ch
        open(filename, "r") do io
            name = ""
            buf  = UInt8[]
            for line in eachline(io)
                isempty(line) && continue
                if startswith(line, '>')
                    if !isempty(name)
                        put!(ch, (name, buf))
                    end
                    name = line[2:end]
                    buf  = UInt8[]
                else
                    for c in line
                        push!(buf, _PSMC_CONV[Int(c) + 1])
                    end
                end
            end
            !isempty(name) && put!(ch, (name, buf))
        end
    end
end

# ---------------------------------------------------------------------------
# Forward algorithm (memory-efficient)
# ---------------------------------------------------------------------------

"""
    forward_loglik(a0, A, e, obs) -> Float64

Log-likelihood of `obs` under an HMM with initial distribution `a0`,
row-stochastic transition matrix `A` (A[k,l] = P(l|k)), and emission
matrix `e` (e[b,k] = P(symbol b | state k)).

Uses O(n) working memory: only the current forward vector is kept.
Scaling factors are accumulated as a running log-sum, never stored as a vector.
Safe for sequences of length 10⁹ or more.
"""
function forward_loglik(
        a0::Vector{Float64},
        A::Matrix{Float64},
        e::Matrix{Float64},
        obs::Vector{UInt8})

    isempty(obs) && return 0.0
    n = length(a0)

    # Precompute the transpose so the forward step is a standard DGEMV call
    # (cache-friendly: contiguous reads of AT columns).
    AT   = Matrix{Float64}(undef, n, n)
    for k in 1:n, l in 1:n
        AT[l, k] = A[k, l]
    end

    f    = Vector{Float64}(undef, n)
    ftmp = Vector{Float64}(undef, n)

    # Initialise: f[k] = a0[k] * e[obs₁+1, k]
    ob1 = Int(obs[1]) + 1
    @inbounds for k in 1:n
        f[k] = a0[k] * e[ob1, k]
    end
    s = sum(f)
    @inbounds for k in 1:n; f[k] /= s; end
    loglik = log(s)

    # Core loop: stream through positions without storing the full matrix
    @inbounds for t in 2:length(obs)
        ob = Int(obs[t]) + 1          # emission row index (1, 2, or 3)

        # ftmp[l] = e[ob,l] * Σₖ A[k,l] * f[k]  =  e[ob,l] * (Aᵀ f)[l]
        mul!(ftmp, AT, f)
        for l in 1:n
            ftmp[l] *= e[ob, l]
        end

        s = sum(ftmp)
        for l in 1:n; ftmp[l] /= s; end
        loglik += log(s)

        f, ftmp = ftmp, f             # swap buffers (no allocation)
    end

    return loglik
end

# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

"""
    psmc_loglik(theta, rho, lambdas, times, filename) -> Float64

Compute the PSMC HMM log-likelihood for a .psmcfa file.

Arguments:
- `theta`    — θ₀, population-scaled mutation rate (> 0)
- `rho`      — ρ₀, population-scaled recombination rate (> 0)
- `lambdas`  — `Vector{Float64}` of length n; λₖ > 0 for each of the n hidden states
- `times`    — `Vector{Float64}` of length n+1; strictly increasing time boundaries
               [t₀, t₁, …, tₙ] with t₀ ≥ 0.  Interval k spans [times[k], times[k+1]].
               Set times[end] large enough (e.g. 15.0 or 1000.0) so that coalescences
               beyond the last boundary are negligible.
- `filename` — path to .psmcfa file

# Keyword arguments
- `emission`: `:avg_t` (default) or `:exact` — see
  [`compute_psmc_hmm_params`](@ref) for details. `:exact` computes the
  per-state homozygosity emission probability by exactly integrating
  `exp(-theta*T)` over the within-state coalescence-time distribution,
  instead of approximating it with a single representative time point. This
  matters most for coarse time discretisations (few hidden states / wide
  time intervals), where the point-estimate approximation can be
  systematically biased.

Returns the total log-likelihood (sum over all sequences / chromosomes).
"""
function psmc_loglik(
        theta::Float64, rho::Float64,
        lambdas::Vector{Float64}, times::Vector{Float64},
        filename::String;
        emission::Symbol = :avg_t)

    theta > 0 || throw(ArgumentError("theta must be positive"))
    rho   > 0 || throw(ArgumentError("rho must be positive"))
    n = length(lambdas)
    length(times) == n + 1 || throw(ArgumentError(
        "times must have length length(lambdas)+1 = $(n+1), got $(length(times))"))
    n >= 1 || throw(ArgumentError("need at least one hidden state"))
    all(>(0), lambdas) || throw(ArgumentError("all lambdas must be positive"))
    (times[1] >= 0 && all(times[i] < times[i+1] for i in 1:length(times)-1)) ||
        throw(ArgumentError("times must be strictly increasing and start at ≥ 0"))

    a0, A, e = compute_psmc_hmm_params(theta, rho, lambdas, times; emission=emission)

    loglik = 0.0
    for (_, obs) in psmcfa_sequences(filename)
        loglik += forward_loglik(a0, A, e, obs)
    end
    return loglik
end
