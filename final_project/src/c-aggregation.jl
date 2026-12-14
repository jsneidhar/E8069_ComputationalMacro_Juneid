# Aggregating from individual households to the distribution.
"""
Young's lottery: sending households to grid point based on distance to next grid points left and right.
"""

function lottery(G, gri)
    # For every policy value a'_im: the index l of the grid point just below it, and the weight w_im on the point above
    na = length(gri.a)
    l = clamp.(searchsortedlast.(Ref(gri.a), G), 1, na - 1)   # locate: a_l <= a'_im < a_{l+1}, l at most N_a - 1
    w = (G .- gri.a[l]) ./ (gri.a[l .+ 1] .- gri.a[l])
    w = clamp.(w, 0.0, 1.0)                     # exactly at the top of the grid, w would be 1 + 1e-16
    return l, w
end

"""
Policy chain Q as a sparse matrix.
"""

function transition_matrix(G, gri)
    # Q[(i, m), (l, n)] = Pi[m, n] (1 - w_im) and Q[(i, m), (l + 1, n)] = Pi[m, n] w_im: the policy chain as a sparse matrix
    na, nz = length(gri.a), length(gri.z)
    idx = reshape(1:(na * nz), na, nz)          # idx[i, m] = i + (m - 1) N_a: the row of state (a_i, z_m), the order of Howard's step (week 5)
    l, w = lottery(G, gri)                      # the lottery of every (i, m)
    rows, cols, vals = Int[], Int[], Float64[]  # the triplets, collected column block by column block
    for m in 1:nz                               # income today
        for n in 1:nz                           # income tomorrow
            # mass 1 - w_im goes to (a_l, z_n) ...
            append!(rows, idx[:, m])
            append!(cols, idx[l[:, m], n])
            append!(vals, gri.Pi[m, n] .* (1 .- w[:, m]))
            # ... and mass w_im to (a_{l+1}, z_n)
            append!(rows, idx[:, m])
            append!(cols, idx[l[:, m] .+ 1, n])
            append!(vals, gri.Pi[m, n] .* w[:, m])
        end
    end
    return sparse(rows, cols, vals, na * nz, na * nz)
end

"""
Compute stationary distribution by iterating over lam_{n+t} = Q' lam_n
"""
function stationary_dist(Q, mpar, gri; lam0=nothing)
    # Iterate lam_{n+1} = Q' lam_n from the uniform distribution (or from lam0). Returns lam as an N_a x N_z table, and the count
    n = size(Q, 1)
    lam = lam0 === nothing ? fill(1 / n, n) : vec(lam0)   # the start, as a vector in the order of idx
    QT = sparse(Q')                             # the transpose once, stored as its own sparse matrix
    it = 0
    while it < mpar.maxiter
        it += 1
        lam_new = QT * lam
        dist = maximum(abs.(lam_new .- lam))    # largest change
        lam = lam_new
        dist < mpar.crit_dist && break
    end
    return reshape(lam, length(gri.a), length(gri.z)), it   # back to the (a, z) table, the same order as idx
end

"""
Compute aggregate assets, consumption of clean and dirty good
"""
function mean_acd(lam, X, gri, par)
    # A = Σ_{i, m} lam_im a_i, with lam as an N_a x N_z table
    A = sum(lam .* gri.a)                           # total = mean assets
    C = par.θ * sum(lam .* X)                       # consumption of clean good
    pD = consumer_price(par)
    D = par.d0 + (1 - par.θ) / (pD) * sum(lam .* X)   # total = mean emissions
    return A, C, D
end
