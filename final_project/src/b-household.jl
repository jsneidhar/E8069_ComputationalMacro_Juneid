# The household problem: the endogenous grid method.

"""
The utility function (CRRA or log), it's first derivative and the inverse thereof.
First though: composite consumption
"""
composite_factor(par) = par.θ^par.θ * ((1 - par.θ) / consumer_price(par))^(1 - par.θ)   # h: H = h X

function util(X, par)
    # period utility of spending above subsistence X, via the composite H = h X
    H = composite_factor(par) .* X
    return par.γ == 1 ? log.(H) : H .^ (1 - par.γ) ./ (1 - par.γ)
end

uprime(X, par) = X .^ (-par.γ)
uprime_inv(m, par) = m .^ (-1 / par.γ)

"""
Linear interpolation of the points (xgrid, fgrid) at every query point in xq, flat outside the grid
"""
function interp1(xq, xgrid, fgrid)
    out = similar(xq)
    for (k, x) in enumerate(xq)
        i = clamp(searchsortedlast(xgrid, x), 1, length(xgrid) - 1)   # the interval [xgrid[i], xgrid[i+1]] around x
        w = clamp((x - xgrid[i]) / (xgrid[i + 1] - xgrid[i]), 0.0, 1.0) # weight on the right end point, flat outside
        out[k] = (1 - w) * fgrid[i] + w * fgrid[i + 1]
    end
    return out
end

"""
One EGM step.
"""

function egm_step(X, r, w, par, gri, T, pD)
    # One step of the endogenous grid method: from the policy X to the new policy on the grid
    R = 1 + r
    y = w .* gri.z' .+ T' .- pD * par.d0      # income net of subsistence cost
    EMU = uprime(X, par) * gri.Pi'
    Xtilde = uprime_inv(par.β * R .* EMU, par)
    atilde = (Xtilde .+ gri.a .- y) ./ R
    Xnew = similar(X)
    for m in 1:length(gri.z)
        Xnew[:, m] = interp1(gri.a, atilde[:, m], Xtilde[:, m])
        below = gri.a .< atilde[1, m]
        Xnew[below, m] = y[m] .+ R .* gri.a[below] .- gri.a[1]
    end
    return Xnew
end

"""
Division of clean and dirty consumption based on total spending X and price of dirty good pD.
"""

function cd_division(par, X, pD)
    c = X .* par.θ
    d = par.d0 .+ (1-par.θ)/pD .* X
    return c, d
end

"""
Iteration of EGM step to solve intertemporal problem.
Then allocate between c and d.
"""
function solve_household(r, w, T, par, mpar, gri; X0=nothing)
    # Intertemporal
    R = 1 + r
    pD = consumer_price(par)
    X = X0 === nothing ? max.(r .* gri.a .+ w .* gri.z' .+ T' .- pD .* par.d0, 1e-6) : copy(X0)
    @assert w * gri.z[1] + T[1] - pD * par.d0 > 0
    it = 0
    while it < mpar.maxiter
        it += 1
        Xnew = egm_step(X, r, w, par, gri, T, pD)
        dist = maximum(abs.(Xnew .- X))
        X = Xnew
        dist < mpar.crit_pol && break
    end

    # allocation between clean and dirty good
    c, d = cd_division(par, X, pD)

    # savings
    G = w .* gri.z' .+ T' .- pD * par.d0 .+ R .* gri.a .- X
    return X, c, d, G, it
end
