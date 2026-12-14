# Everything in the model that is not the household:
# Production, emissions, government, welfare

########################################################
# Emissions
########################################################

"""
Stationary pollution stock
"""
pollution(D, par) = par.ψ * D / par.ϕ

"""
Damage function
"""
damage(D, par) = exp(-par.ω * (isnan(par.P_fix) ? pollution(D, par) : par.P_fix))

########################################################
# Production
########################################################
"""
Final goods production: labor, capital demand, wage and output function
"""
# Final goods production: labor, capital demand, wage and output function
labor(gri) = gri.lam_z' * gri.z
K_demand(D, r, par, gri) = labor(gri) * ((r + par.δ) / (par.α * damage(D, par)))^(1 / (par.α - 1))
wage(D, r, par, gri) = (1 - par.α) * damage(D, par) * (K_demand(D, r, par, gri) / labor(gri))^par.α
output(par, K, L, D) = damage(D, par) * K^par.α * L^(1-par.α)

########################################################
# Government
########################################################
"""
Calculation of transfers - can be lumpsum, zero oder proportional to labor income
"""
function transfer(par, D, gri) #different ways to rebate tax revenue: lumpsum, proportional to labor productivity, not (to isolate tax effect)
    revenue = par.τ * D
    if par.rebate == :lumpsum
        return fill(revenue, length(gri.z))              # same for everyone
    elseif par.rebate == :proportional
        return revenue .* gri.z ./ labor(gri)            # ∝ labour productivity
    elseif par.rebate == :none
        return zeros(length(gri.z))                      # revenue not rebated
    else
        error("Rebate type $(par.rebate) is not specified.")
    end
end
consumer_price(par) = par.p_D + par.τ
