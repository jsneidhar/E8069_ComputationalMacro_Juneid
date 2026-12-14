using Pkg: Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

ENV["GKSwstype"] = "100"                        # Plots writes files without opening a window

# Including all files
const SRC = joinpath(@__DIR__, "src")
include("src/a-setup.jl")
include("src/b-household.jl")
include("src/c-aggregation.jl")
include("src/d-model.jl")
include("src/e-calibration.jl")
include("src/f-equilibrium.jl")
include("src/g-welfare.jl")
include("src/h-tax_analysis.jl")
include("src/i-figures.jl")
include("test/targets.jl")

# Specifying output paths
const OUT = joinpath(@__DIR__, "output")
const figpath = joinpath(OUT, "figures")
const tabpath = joinpath(OUT, "tables")
mkpath(figpath), mkpath(tabpath)

function main()
    report = String[]
    ## Parameters and calibration
    t_start = time()
    mpar = NumericalParameters()
    tgts = Targets()
    par = calibrate(EconomicParameters(), mpar)

    latex_macros(par, mpar, tgts)                   # saving parameters as latex macros for writeup

    ## EXTERNALITY: equilibria with and without damages / subsistence
    time_eq_ = time()
    nd0 = eq(with(par; d0=0.0, ω=0.0), mpar)                         # no subsistence, no damages
    time_eq = time() - time_eq_
    d0_ = eq(with(par; d0=0.0), mpar; D0=nd0.D, warm=ws(nd0))        # no subsistence, with damages
    nd1 = eq(with(par; ω=0.0), mpar)                                 # subsistence, no damages
    d1_ = eq(par, mpar; D0=nd1.D, warm=ws(nd1))                      # subsistence, with damages
    push!(
        report,
        @sprintf(
            "Time to calibrate = %1f, Calibration results: d0 = %.4f, ω = %.3e; energy share %.4f (target %.3f), Ω(P*) = %.4f (target %.3f)",
            time()-t_start,
            par.d0,
            par.ω,
            share(d1_),
            par.cal_d0,
            d1_.Ω,
            1 - par.cal_ω
        )
    )

    ## Welfare loss due to damages, with and without subsistence level
    plot_damage_cev(
        [(d0_, nd0), (d1_, nd1)],
        ["Welfare cost of damages, no subsistence", "Cost of damages, with subsistence"],
        d1_.gri;
        saveoutput=true,
        tag="damage_cev",
    )

    ## Effect of damages on aggregates, with and without subsistence level
    tab_compare(
        [nd0, d0_, nd1, d1_],
        ["dam=sub=0", "dam=1, sub=0", "dam=0, sub=1", "dam=sub=1"];
        saveoutput=true,
        tag="comp_sub01_dam01",
    )

    ## OPTIMAL TAX: equilibria along the tax grid
    time_tanalysis_ = time()
    res_taxes, tax_grid, τstar, Wstar, eqstar, time_maxtax = tax_analysis(2, 21, mpar; d0=par.d0, ω=par.ω) # solve eq along tax schedule 0 to 1 with 21 points
    time_tanalysis = time() - time_tanalysis_

    push!(report, @sprintf("Optimal tax: τ* = %.3f; Tax analysis in %.1f s", τstar, time_tanalysis))
    for (name, res) in [
        ("no dam., no sub.", nd0),
        ("dam., no sub.", d0_),
        ("no dam., sub.", nd1),
        ("dam., sub.", d1_),
        ("τ*", eqstar),
    ]
        push!(
            report,
            @sprintf(
                "%-18s r = %.3f%%, K = %.3f, D = %.4f, P = %.3f, Ω = %.4f, outer it = %d",
                name,
                100 * res.r,
                res.K,
                res.D,
                res.P,
                res.Ω,
                res.it
            )
        )
    end
    ## Aggregates along the tax grid
    plot_tax_agg(tax_grid, res_taxes, τstar, Wstar; relative=true, saveoutput=true, tag="tagg_opti_rel")

    ## Distribution and welfare change at the optimal tax
    plot_tax_distr(
        res_taxes[1].par.τ,
        τstar,
        res_taxes[1].λ,
        eqstar.λ,
        res_taxes[1].v,
        eqstar.v,
        "no tax",
        "τ*",
        res_taxes[1].par,
        res_taxes[1].gri,
        (0, 40);
        saveoutput=true,
        tag="tdistr_0tax_vs_opti",
    )

    ## TAX DECOMPOSITION
    tax_decomp = tax_decomposition(τstar, mpar; d0=par.d0, ω=par.ω)
    push!(
        report,
        "Decomposition (CEV %): " *
        join([@sprintf("%s %.2f", s, a) for (s, a) in zip(tax_decomp.steps, tax_decomp.agg)], ", "),
    )
    ##
    plot_tax_decomp(tax_decomp; saveoutput=true, tag="tax_decomp")
    ## REBATE COMPARISON: proportional rebate at the lump-sum optimal tax
    eqP = eq(with(eqstar.par; rebate=:proportional), mpar; D0=eqstar.D, warm=ws(eqstar))

    ##
    _, p2 = plot_tax_distr(
        τstar,
        τstar,
        eqstar.λ,
        eqP.λ,
        eqstar.v,
        eqP.v,
        "lumpsum",
        "proportional",
        eqstar.par,
        eqstar.gri,
        (0, 40);
        legend2=:topright,
    )
    savefig(p2, outfile(figpath, "tdistr_LS_vs_Lprop", "pdf"))

    ## Optimal tax with proportional rebate
    τ_P, W_P, _ = tax_max(eqP.par, mpar; D0=eqP.D, warm=ws(eqP))

    push!(report, @sprintf("Proportional rebate: τ*_P = %.3f", τ_P))

    ## numbers.tex
    vars = [
        ("r", :r), ("w", :w), ("K", :K), ("Y", :Y), ("C", :C), ("D", :D), ("P", :P), ("Omega", :Ω), ("W", :W)
    ]
    cases = [
        ("nn", nd0),
        ("yn", d0_),
        ("ny", nd1),
        ("yy", d1_),    # damages (y/n), subsistence (y/n)
        ("tau", eqstar),
    ]                                       # optimal tax, lump-sum rebate
    raw = [(v * c, getproperty(res, s), "%.8g") for (c, res) in cases for (v, s) in vars]

    numbers_file(
        vcat(
            raw,
            [
                ("taustar", τstar, "%.8g"),
                ("taustarP", τ_P, "%.8g"),
                ("teq", time_eq, "%.1f"),
                ("tmaxtax", time_maxtax, "%.1f"),
                ("tanalysis", time_tanalysis, "%.1f"),
            ],
        ),
        joinpath(tabpath, "numbers.tex");
        append=true,
    )

    ## Log
    push!(report, @sprintf("finished in %.1f s, Julia %s", time() - t_start, VERSION))
    write(joinpath(OUT, "log.txt"), join(report, "\n") * "\n")
    return println(join(report, "\n"))
end

main()
