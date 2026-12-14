# Value function, welfare and CEV to compute optimal tax and evaluate it.

"""
Recover value function from equilibrium total spending X and transition matrix Q
    via: v=(I-βQ)^(-1) u
"""

value_fct(par, X, Q) = reshape((I - par.β * Q) \ vec(util(X, par)), size(X))

"""
Welfare equals individual welfare function weighted by distribution.
"""
function welfare(par, X, Q, lam)
    v = value_fct(par, X, Q)
    W = sum(lam .* v)
    return v, W
end
