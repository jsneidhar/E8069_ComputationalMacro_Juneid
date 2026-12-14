struct Aggregates
    A::Float64                # mean assets A(r), the households' asset supply
    lam::Matrix{Float64}      # the stationary distribution, N_a x N_z
    X::Matrix{Float64}        # spending above subsistence
    G::Matrix{Float64}        # savings policy
    D::Float64                # emissions
    C::Float64                # mean clean consumption
end

"""
For given r, w, compute distribution and aggregate assets, spending, consumption of dirty and clean.
"""
function aggregate(par, mpar, gri, r, w, T; warm=nothing)
    X, c, d, G, _ = solve_household(r, w, T, par, mpar, gri; X0=warm === nothing ? nothing : warm.X)
    Q = transition_matrix(G, gri)
    lam, _ = stationary_dist(Q, mpar, gri; lam0=warm === nothing ? nothing : warm.lam)
    A, C, D = mean_acd(lam, X, gri, par)
    return Aggregates(A, lam, X, G, D, C), Q
end

"""
Bisection on excess supply to get market-clearing interest rate r*
"""
function stationary_eq(mpar, gri, par, T, D, lo, hi; warm=nothing)
    it_r = 0
    Q=0
    while hi - lo > mpar.crit_r
        mid = (lo + hi) / 2
        warm, Q = aggregate(par, mpar, gri, mid, wage(D, mid, par, gri), T; warm=warm)   # A(mid), started from the previous step's solution
        excess = warm.A - K_demand(D, mid, par, gri)
        # excess supply increases in r: if it is negative the root is above mid, keep [mid, hi], otherwise [lo, mid]
        lo, hi = excess < 0 ? (mid, hi) : (lo, mid)
        it_r += 1
    end
    return (lo + hi) / 2, warm, Q, it_r
end

"""
Equilibrium wrapper to get stable pollution stock.
    Iteration over D, updating via dampening.
"""
function eq(par, mpar; reports=false, D0=nothing, warm=nothing, lo=0.0, hi=1 / par.β - 1 - 1e-4)
    gri = make_grids(par, mpar)
    D = D0 === nothing ? par.d0 + 0.05 : D0
    for it in 1:mpar.maxiter_D
        T = transfer(par, D, gri)
        r, agg, Q, it_r = stationary_eq(mpar, gri, par, T, D, lo, hi; warm=warm)
        if abs(agg.D - D) < mpar.crit_D
            K, λ, X, G, D, C = agg.A, agg.lam, agg.X, agg.G, agg.D, agg.C
            w, L = wage(D, r, par, gri), labor(gri)
            P, Ω = pollution(D, par), damage(D, par)
            Y = output(par, agg.A, L, D)
            v, W = welfare(par, X, Q, λ)
            if reports == true
                @printf("r*=%.2f%%, K*=%.2f, Y*=%.2f, K/Y=%.2f\n", 100*r, K, Y, K/Y)
                @printf("Share at the limit %.3f%%\n", 100*sum(λ[1, :]))
                @printf("C=%.2f, D=%.2f, P=%.2f \n", C, D, P)
            end
            return (; r, w, K, λ, X, G, D, C, T, P, Ω, Y, Q, v, W, it, it_r, par, mpar, gri)
        end
        D = mpar.damp * agg.D + (1 - mpar.damp) * D
    end
    return error("Outer loop did not converge")
end

"""
Generate warm start from result
"""
ws(res) = (; X=res.X, lam=res.λ)
