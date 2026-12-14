"""
Helper function to change parameter structs
"""
function with(par; kw...)
    names = fieldnames(EconomicParameters)
    base = NamedTuple{names}(getfield.(Ref(par), names))
    return EconomicParameters(; merge(base, values(kw))...)
end

"""
Calibrate subsistence level such that mean (=aggregate) expenditure on dirty good is 16.4%
Use Newton step for updating as d0 has no direct formula and x is very sensitive to d0
"""
function newton_d0(res, par, d0)
    p = consumer_price(par)
    x = res.X .+ p * d0         # total spending
    pd = p .* (d0 .+ (1 - par.θ) / p .* res.X)   # spending on dirty good
    s = sum(res.λ .* pd ./ x)               # share of dirty good in total spending
    ds = par.θ * p * sum(res.λ ./ x)        # derivative of s wrt d0 - for newton step
    d0_new = clamp(d0 + (par.cal_d0 - s) / ds, 0.0, 0.3)    # Newton-type step for the share
    return d0_new
end

"""
Calibrate all parameters together so they can influence each other, plus save on equilibrium solves
"""
function calibrate(par, mpar)
    d0, ω = par.d0, par.ω
    res = nothing
    for it in 1:mpar.maxiter_cal
        par2 = with(par; τ=0.0, d0=d0, ω=ω)
        res = res === nothing ? eq(par2, mpar) : eq(par2, mpar; D0=res.D, warm=(; X=res.X, lam=res.λ))

        d0_new = newton_d0(res, par2, d0)       # update d0 - newton step

        ω_new = -log(1 - par.cal_ω) / res.P     # update ω: doubling of SS P induces cal_ω change in output

        if abs(d0_new - d0) < mpar.crit_d0 && abs(ω_new - ω) < mpar.crit_ω
            print("Calibration converged in $it iterations")
            return with(par; d0=d0_new, ω=ω_new)
        end
        d0, ω = d0_new, ω_new
    end
    return error("Calibration of d0 and ω did not converge")
end
