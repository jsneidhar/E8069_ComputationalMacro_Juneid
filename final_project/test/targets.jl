"""
Benchmark: Aiyagari model from the lecture (session 6, slide 21)

| Parameter         | Value |
_______________________________
| alpha             | 0.36  |
| beta              | 0.96  |
| gamma             | 2.0   |
| delta             | 0.08  |
| rho               | 0.9   |
| sigma_varepsilon  | 0.2   |

Target: r*=2.53%, K*=7.6, K/Y=3.4, 2.6% of households at borrowing limit, unit mass of distribution
And how strict we want to be
"""

Base.@kwdef struct Targets
    r::Float64 = 0.0253
    K::Float64 = 7.57
    K_Y::Float64 = 3.42
    s_a0::Float64 = 0.026
    mass::Float64 = 1.0

    r_tol::Float64 = 2e-4    # absolute: within 0.02 percentage points
    K_tol::Float64 = 1e-3    # relative: target rounded to 7.57
    K_Y_tol::Float64 = 2e-3    # relative: target rounded to 3.42
    s_a0_tol::Float64 = 1e-3    # absolute: target rounded to 0.026
    mass_tol::Float64 = 1e-10   # absolute: λ sums to one up to rounding error
end
