# Smoke test
# Model has to reproduce the model from the lecture if dirty goods don't matter
# Also: without damages, only the decomposition of consumption expenditure changes

const SRC = joinpath(@__DIR__, "..", "src")
include(joinpath(SRC, "a-setup.jl"))
include(joinpath(SRC, "b-household.jl"))
include(joinpath(SRC, "c-aggregation.jl"))
include(joinpath(SRC, "d-model.jl"))
include(joinpath(SRC, "e-equilibrium.jl"))
include(joinpath(SRC, "f-welfare.jl"))
include(joinpath(@__DIR__, "targets.jl"))

"""
Benchmark against which to compare results
"""
tgts = Targets()

# Test number 1:
# Recover model from lecture by setting utility from dirty goods and subsistence level to zero: θ=1, d0=0

@testset "Replicating lecture 6" begin
    mpar = NumericalParameters()
    res = eq(EconomicParameters(θ=1, d0=0), mpar)
    @test isapprox(res.r, tgts.r; atol=tgts.r_tol)
    @test isapprox(res.K, tgts.K; rtol=tgts.K_tol)
    @test isapprox(res.K / res.Y, tgts.K_Y; rtol=tgts.K_Y_tol)
    @test isapprox(sum(res.λ[1, :]), tgts.s_a0; atol=tgts.s_a0_tol)
    @test isapprox(sum(res.λ), tgts.mass; atol=tgts.mass_tol)
end

# Test number 2:
# Without damages, targets should be met as well, only consumption division between
# clean and dirty good should change.

@testset "No damages" begin
    mpar = NumericalParameters()
    res = eq(EconomicParameters(d0=0, ω=0), mpar)
    @test isapprox(res.r, tgts.r; atol=tgts.r_tol)
    @test isapprox(res.K, tgts.K; rtol=tgts.K_tol)
    @test isapprox(res.K / res.Y, tgts.K_Y; rtol=tgts.K_Y_tol)
    @test isapprox(sum(res.λ[1, :]), tgts.s_a0; atol=tgts.s_a0_tol)
    @test isapprox(sum(res.λ), tgts.mass; atol=tgts.mass_tol)
end
