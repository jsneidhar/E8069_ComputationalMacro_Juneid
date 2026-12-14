# Everything related to the tax: compute the optimal tax, decompose the tax effect,

"""
Golden section search for finding maximum of function (from Week 3, except:)
    - tolerance at 1e-3 instead of 1e-10: W is only accurate up to EGM tol, so tax only accurate to sqrt of that
    - skip resolve of eq at the end and return better
"""
function golden_max(f, a, b, tol)
    φ = (sqrt(5) - 1) / 2                                 # the golden ratio, about 0.618
    c, d = b - φ * (b - a), a + φ * (b - a)               # two interior points, c < d
    fc, fd = f(c), f(d)
    while b - a > tol                                     # until the bracket is narrower than tol
        if fc > fd                                        # maximum in [a, d]: d becomes the new upper end
            b, d, fd = d, c, fc                           # three updates at once: d is the new upper end b, the old c becomes the new d, and its value fc comes along
            c = b - φ * (b - a)                           # the old c is reused as d, only c is new
            fc = f(c)                                     # the one new function evaluation of this step
        else                                              # maximum in [c, b]: c becomes the new lower end
            a, c, fc = c, d, fd
            d = a + φ * (b - a)                           # the old d is reused as c, only d is new
            fd = f(d)
        end
    end
    return fc > fd ? (c, fc) : (d, fd)
end

"""
Compute the tax that maximises welfare
"""
function tax_max(par, mpar; D0=nothing, warm=nothing, W=nothing, taxes=nothing)
    # Preparing parameters
    time_maxtax_ = time()
    names = fieldnames(EconomicParameters)
    base = NamedTuple{names}(getfield.(Ref(par), names))

    # Warm start
    if !isnothing(W)
        i = argmax(W)
        if i==1
            τ_lo, τ_hi = taxes[1], taxes[2]
        elseif i==length(taxes)
            τ_lo, τ_hi = taxes[end - 1], taxes[end]*1.5
        else
            τ_lo, τ_hi = taxes[i - 1], taxes[i + 1]
        end
    else
        τ_lo, τ_hi = 0, 2
    end

    # Building objective, find welfare-maximising tax rate
    obj(τ) = eq(EconomicParameters(; merge(base, (τ=τ,))...), mpar; D0=D0, warm=warm).W
    τstar, Wstar = golden_max(obj, τ_lo, τ_hi, mpar.crit_τ)
    return τstar, Wstar, time() - time_maxtax_
end

"""
Compute equilibrium along tax schedule
"""
function tax_analysis(t_up, t_length, mpar; par_extra...)
    τ_grid = t_up .* range(0.0, 1.0; length=t_length) .^ 2
    results_tax = []
    prev = nothing
    for tax in τ_grid
        res = if prev === nothing
            eq(EconomicParameters(; τ=tax, par_extra...), mpar)
        else
            eq(EconomicParameters(; τ=tax, par_extra...), mpar; D0=prev.D, warm=(; X=prev.X, lam=prev.λ))
        end
        push!(results_tax, res)
        prev = res
    end

    # Finding welfare-maximising tax rate
    W = getproperty.(results_tax, :W)
    i = argmax(W)       # warm start for finding welfare-maximising tax rate
    best = results_tax[i]
    τstar, Wstar, time_maxtax = tax_max(
        best.par, best.mpar; D0=best.D, warm=(; X=best.X, lam=best.λ), W=W, taxes=τ_grid
    )
    eqstar = eq(EconomicParameters(; τ=τstar, par_extra...), mpar; D0=best.D, warm=(; X=best.X, lam=best.λ))

    return results_tax, τ_grid, τstar, Wstar, eqstar, time_maxtax
end

"""
Consumption equivalent variation: By how what % would consumption every period have to rise to get the same welfare with no tax
"""

function CEV(W1, W0, par)
    return if par.γ == 1
        100 .* (exp.((1 - par.β) .* (W1 .- W0)) .- 1)
    else
        100 .* ((W1 ./ W0) .^ (1 / (1 - par.γ)) .- 1)
    end
end

"""
Decompose tax effect:
    - start at no tax scenario - calculate equilibrium for:
    - 1) welfare-maximising tax (given lump-sum rebate), without rebate, no change in P
    - 2) lumpsum rebate
    - 3) let P react
"""
function tax_decomposition(τ, mpar; par_extra...)
    base = values(par_extra)
    mk(; kw...) = EconomicParameters(; merge(base, values(kw))...)
    ws(res) = (; X=res.X, lam=res.λ)

    # A: no tax | B: tax, no rebate, damages fixed | C: lump-sum rebate, damages fixed | D: + endogenous damages
    resA = eq(mk(; τ=0.0, rebate=:lumpsum), mpar)
    resB = eq(mk(; τ=τ, rebate=:none, P_fix=resA.P), mpar; D0=resA.D, warm=ws(resA))
    resC = eq(mk(; τ=τ, rebate=:lumpsum, P_fix=resA.P), mpar; D0=resB.D, warm=ws(resB))
    resD = eq(mk(; τ=τ, rebate=:lumpsum), mpar; D0=resC.D, warm=ws(resC))

    steps = ["tax, no rebate", "+ lump-sum rebate", "+ lower damages (total)"]
    agg = [CEV(r.W, resA.W, resA.par) for r in (resB, resC, resD)]
    return (; τ, resA, resB, resC, resD, steps, agg, gri=resA.gri, par_extra=base)
end
