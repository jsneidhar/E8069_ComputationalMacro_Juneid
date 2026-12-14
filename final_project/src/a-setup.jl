# Packages used
using Plots
using Printf
using LinearAlgebra
using SparseArrays
using Random
using QuantEcon

# Setting up parameters, grids,

Base.@kwdef struct EconomicParameters
    γ::Float64 = 2.0          # relative risk aversion
    β::Float64 = 0.96         # discount factor
    α::Float64 = 0.36         # capital share
    δ::Float64 = 0.08         # depreciation rate
    ρ::Float64 = 0.9          # persistence of ln z
    sig_eps::Float64 = 0.2    # standard deviation of the innovation to ln z
    τ::Float64 = 0            # emissions tax
    θ::Float64 = 0.9354       # preference on clean good, alternatively: 0.931
    cal_d0::Float64 = 0.164   # target for subsistence level: share of d in total expenditure
    d0::Float64 = 0.14668     # subsistence level of dirty good
    p_D::Float64 = 1          # price of dirty good
    ϕ::Float64 = 0.0023       # depreciation rate of pollution stock
    ψ::Float64 = 0.54         # share of emissions going into pollution stock
    ω::Float64 = 0.0004       # starting value for damage parameter
    cal_ω::Float64 = 0.025    # target for damage parameter calibration: output decrease from doubling of P in no-tax scenario
    rebate::Symbol = :lumpsum # how to rebate tax income: lumpsum, proportional, none
    P_fix::Float64 = NaN      # holding pollution fixed for comparative analysis
    amin::Float64 = 0.0       # borrowing limit
end

Base.@kwdef struct NumericalParameters          # the numerical choices: grid sizes, tolerances
    na::Int = 200             # asset grid points N_a
    nz::Int = 7               # income grid points N_z
    amax::Float64 = 100.0     # upper grid bound a_{N_a}
    crit_pol::Float64 = 1e-10  # tolerance EGM
    crit_dist::Float64 = 1e-12  # tolerance distribution
    maxiter::Int = 100_000    # iteration cap, the safety net
    crit_r::Float64 = 1e-8    # tolerance r
    crit_D::Float64 = 1e-6    # tolerance D
    crit_τ::Float64 = 1e-3    # tolerance for optimal tax
    damp::Float64 = 0.5       # dampening factor for updating D
    maxiter_D::Int = 200      # iteration cap for D
    crit_d0::Float64 = 1e-6   # tolerance d0
    crit_ω::Float64 = 1e-8    # tolerance ω
    maxiter_cal::Int = 50     # saftey net for calibration iteration
end

struct Grids                                    # a container for the grids, filled by make_grids
    a::Vector{Float64}        # asset grid, N_a
    z::Vector{Float64}        # income grid, N_z
    Pi::Matrix{Float64}       # transition matrix, N_z x N_z
    lam_z::Vector{Float64}    # stationary distribution of the income chain, N_z
end

"""
The income chain on N_z Rouwenhorst states.
"""
function make_grids(par, mpar)
    mc = rouwenhorst(mpar.nz, par.ρ, par.sig_eps)        # the chain for ln z, as in week 5
    z = exp.(mc.state_values)                            # income levels
    lam_z = vec(stationary_distributions(mc)[1])         # the stationary distribution of the chain, week 4
    s = collect(range(0.0, 1.0; length=mpar.na))       # N_a equidistant points on [0, 1]
    a = par.amin .+ (mpar.amax - par.amin) .* s .^ 2             # squared: dense near amin, sparse near amax
    return Grids(a, z, Matrix(mc.p), lam_z)
end
