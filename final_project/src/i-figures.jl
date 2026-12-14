# Figures and tables of the write-up, written to output/ by the launch file.

"""
Create safe file names
"""
function outfile(path, tag, typ)
    tag === nothing && error("saveoutput=true needs a tag, e.g. tag=\"tax_decomp\"")
    return joinpath(path, "$(tag).$(typ)")
end
"""
One LaTeX macro per number, so that the text of the write-up can cite results without retyping them.
"""
function numbers_file(numbers, path; append=false)
    # Write LaTeX macros \name{value}. numbers: vector of (name, value, format), where format is a
    # Printf string like "%.2f" or a function v -> string (e.g. pow10 for tolerances)
    fmtval(v, fmt::AbstractString) = Printf.format(Printf.Format(fmt), v)
    fmtval(v, fmt::Function) = fmt(v)
    clean(name) = replace(string(name), r"[^A-Za-z]" => "")       # LaTeX macro names: letters only

    names = clean.(first.(numbers))
    allunique(names) || error("Macro names clash after removing digits and underscores: $(names)")
    any(isempty, names) && error("A macro name has no letters left: $(first.(numbers))")

    lines = ["\\newcommand{\\$n}{" * fmtval(v, fmt) * "}" for (n, (_, v, fmt)) in zip(names, numbers)]
    mkpath(dirname(path))
    open(path, append ? "a" : "w") do io
        return write(io, join(lines, "\n") * "\n")
    end
    return nothing
end

pow10(v) = "\$10^{$(round(Int, log10(v)))}\$"     # 1e-10 -> $10^{-10}$, for tolerances

function latex_macros(par, mpar, tgts)
    # Preparing numbers
    numbers_par = [
        ("pargamma", par.γ, "%.1f"),
        ("parbeta", par.β, "%.2f"),
        ("paralpha", par.α, "%.2f"),
        ("pardelta", par.δ, "%.2f"),
        ("parrho", par.ρ, "%.1f"),
        ("parsigeps", par.sig_eps, "%.1f"),
        ("partheta", par.θ, "%.4f"),
        ("pardzero", par.d0, "%.2f"),
        ("caldzero", par.cal_d0, "%.3f"),
        ("parpD", par.p_D, "%.0f"),
        ("parphi", par.ϕ, "%.4f"),
        ("parpsi", par.ψ, "%.2f"),
        ("calomega", par.cal_ω, "%.5f"),
        ("paromega", par.ω, "%.5f"),
        ("paramin", par.amin, "%g"),
    ]
    numbers_num = [
        ("Na", mpar.na, "%d"),
        ("Nz", mpar.nz, "%d"),
        ("amax", mpar.amax, "%.0f"),
        ("critpol", mpar.crit_pol, pow10),
        ("critdist", mpar.crit_dist, pow10),
        ("critr", mpar.crit_r, pow10),
        ("crittau", mpar.crit_τ, pow10),
        ("critD", mpar.crit_D, pow10),
        ("damp", mpar.damp, "%.1f"),
        ("maxiterD", mpar.maxiter_D, "%d"),
        ("critomega", mpar.crit_ω, pow10),
        ("maxitercal", mpar.maxiter_cal, "%d"),
    ]

    numbers_tgts = [
        ("tgtsr", 100 * tgts.r, "%.2f"),
        ("tgtsK", tgts.K, "%.2f"),
        ("tgtsKY", tgts.K_Y, "%.2f"),
        ("tgtssazero", 100 * tgts.s_a0, "%.1f"),
    ]

    # Creating file and adding the three sets: economic parameters, numerical parameters, calibration targets
    file = joinpath(tabpath, "numbers.tex")
    numbers_file(numbers_par, file)
    numbers_file(numbers_num, file; append=true)
    return numbers_file(numbers_tgts, file; append=true)
end

"""
Report aggregates for different scenarios
"""

function tab_compare(results, names; saveoutput=false, path=tabpath, tag=nothing)
    vars = [
        ("Output \$Y\$", res -> res.Y),
        ("Capital \$K\$", res -> res.K),
        ("Clean consumption \$C\$", res -> res.C),
        ("Dirty consumption \$D\$", res -> res.D),
        ("Pollution stock \$P\$", res -> res.P),
        ("Damage factor \$\\Omega\$", res -> res.Ω),
        ("Interest rate \$r\$ (\\%)", res -> 100 * res.r),
        ("Wage \$w\$", res -> res.w),
    ]

    lines = [
        lab * " & " * join(string.(round.(get.(results); digits=3)), " & ") * " \\\\" for (lab, get) in vars
    ]

    tex = """
    \\begin{tabular}{l$(repeat("r", length(results)))}
    \\toprule
     & $(join(names, " & ")) \\\\
    \\midrule
    $(join(lines, "\n"))
    \\bottomrule
    \\end{tabular}
    """
    saveoutput && write(outfile(path, tag, "tex"), tex)
    return tex
end

"""
Show effect of externality:
    What damages vs no damages does to welfare on the distribution and what the subsistence level adds.
"""
function plot_damage_cev(pairs, titles, gri; grilims=(0, 40), saveoutput=false, tag=nothing, path=figpath)
    # pairs: vector of (res_new, res_base) with the same preferences; one panel per pair
    colrs = permutedims(get(cgrad([:limegreen, :navy]), range(0, 1; length=length(gri.z))))
    labels = permutedims(["z = $(round(z, digits = 2))" for z in gri.z])
    gs = [CEV(new.v, base.v, base.par) for (new, base) in pairs]
    ylim = (minimum(minimum.(gs)) * 1.05, max(0.0, maximum(maximum.(gs))) + 0.5)   # same scale in all panels
    panels = [
        begin
            p = plot(
                gri.a,
                g;
                label=labels,
                color=colrs,
                linewidth=2,
                xlims=grilims,
                ylims=ylim,
                xlabel="assets a",
                ylabel="CEV in %",
                title=t,
            )
            hline!(p, [0]; color=:gray, ls=:dot, label="")
        end for (g, t) in zip(gs, titles)
    ]
    fig = plot(panels...; layout=(1, length(panels)), size=(500 * length(panels), 400), margin=5Plots.mm)
    display(fig)
    saveoutput && savefig(fig, outfile(path, tag, "pdf"))
    return fig
end

"""
Plot aggregates for different tax levels
"""
function plot_tax_agg(
    τ_grid, results, τstar, Wstar; relative=true, saveoutput=false, tag=nothing, path=figpath
)
    taxes = collect(τ_grid)
    col(s) = getproperty.(results, s)
    rel(x) = 100 .* (x .- x[1]) ./ abs(x[1])      # % change vs. τ = 0, correct sign also for negative W
    tr(x) = relative ? rel(x) : x                  # relative change or level
    ylab(unit) = relative ? "% change vs. τ = 0" : unit

    # harmonised style: series 1, 2, 3 always look the same
    lw, cols, lss = 2, [:black, :gray, :blue], [:solid, :dash, :dashdot]
    sty = (linewidth=lw, color=permutedims(cols), ls=permutedims(lss))
    vsty = (color=:gray, ls=:dot, linewidth=1)

    r = 100 .* col(:r)
    Y, K, C, D, P, Ωs, W = col(:Y), col(:K), col(:C), col(:D), col(:P), col(:Ω), col(:W)

    p1 = plot(
        taxes,
        [tr(Y) tr(K)];
        label=["Y" "K"],
        title="Production and prices",
        xlabel="τ",
        ylabel=ylab("level"),
        legend=(0.9, 0.5),
        sty...,
    )
    plot!(p1, [NaN], [NaN]; label="r", color=cols[3], linewidth=lw) # dummy: legend entry
    plot!(
        twinx(p1), taxes, r; label="r", ylabel="r in %", legend=false, linewidth=lw, color=cols[3], ls=lss[3]
    )

    p2 = plot(
        taxes,
        tr(C);
        label="C",
        title="Household consumption",
        xlabel="τ",
        ylabel=ylab("C per household"),
        linewidth=lw,
        color=cols[1],
        ls=lss[1],
        legend=(0.9, 0.5),
    )
    if relative
        plot!(p2, taxes, tr(D); label="D", linewidth=lw, color=cols[2], ls=lss[2], legend=(0.9, 0.5))
    else
        plot!(
            twinx(p2),
            taxes,
            D;
            label="D (right axis)",
            ylabel="D per household",
            legend=(0.75, 0.3),
            linewidth=lw,
            color=cols[2],
            ls=lss[2],
        )
    end

    p3 = plot(
        taxes,
        tr(P);
        label="P",
        title="Environment",
        xlabel="τ",
        ylabel=ylab("pollution stock P"),
        linewidth=lw,
        color=cols[1],
        ls=lss[1],
        legend=(0.9, 0.5),
    )
    if relative
        plot!(p3, taxes, tr(Ωs); label="Ω", linewidth=lw, color=cols[2], ls=lss[2])
    else
        plot!(p3, [NaN], [NaN]; label="Ω", color=cols[2], linewidth=lw) # dummy: legend entry
        plot!(
            twinx(p3), taxes, Ωs; label="Ω", ylabel="Ω", legend=false, linewidth=lw, color=cols[2], ls=lss[2]
        )
    end

    p4 = plot(
        taxes,
        tr(W);
        label="W",
        title="Welfare",
        xlabel="τ",
        ylabel=ylab("W"),
        linewidth=lw,
        color=cols[1],
        ls=lss[1],
        legend=(0.9, 0.5),
    )
    Wpt = relative ? 100 * (Wstar - W[1]) / abs(W[1]) : Wstar
    scatter!(p4, [τstar], [Wpt]; label="optimum", color=cols[3])

    for p in (p1, p2, p3, p4)
        vline!(p, [τstar]; label="τ*", vsty...)
    end
    fig = plot(
        p1,
        p2,
        p3,
        p4;
        layout=(2, 2),
        size=(1000, 750),
        left_margin=6Plots.mm,
        right_margin=8Plots.mm,
        bottom_margin=8Plots.mm,
    )
    display(fig)
    saveoutput && savefig(fig, outfile(path, tag, "pdf"))
    return p1, p2, p3, p4
end

"""
Plot changes in distribution and welfare across distribution following from tax.
"""

function plot_tax_distr(
    tax1,
    tax2,
    lam1,
    lam2,
    v1,
    v2,
    name1,
    name2,
    par,
    gri,
    grilims;
    saveoutput=false,
    tag=nothing,
    path=figpath,
    legend2=:bottomright,
) # compare two wealth distributions
    F1 = cumsum(vec(sum(lam1; dims=2)))   # cumulative asset distribution of households with assets <= a
    F2 = cumsum(vec(sum(lam2; dims=2)))

    # Wealth distribution: levels (left axis) and difference (right axis)
    p1 = plot(
        gri.a,
        [F1 F2];
        xlabel="assets a",
        ylabel="share of households",
        title="Cumulative wealth distribution",
        label=["$name1: τ = $(round(tax1, digits = 2))" "$name2: τ = $(round(tax2, digits = 2))"],
        xlims=grilims,
        linewidth=2,
        ls=[:solid :dash],
        color=[:blue :black],
        legend=:right,
    )

    plot!(p1, [NaN], [NaN]; label="Δ: $name2 - $name1", color=:gray, linewidth=2)  # dummy: legend entry only
    ax2 = twinx(p1)
    plot!(
        ax2,
        gri.a,
        F2 .- F1;
        ylabel="Δ share of households",
        label="Δ: $name2 - $name1",
        xlims=grilims,
        linewidth=2,
        color=:gray,
        legend=:false,
    )
    hline!(ax2, [0.0]; color=:gray, ls=:dot, label="")

    # CEV - for each income state
    g = CEV(v2, v1, par)    # CEV for each state
    labels = permutedims(["z = $(round(z, digits = 2))" for z in gri.z])
    colrs = permutedims(get(cgrad([:limegreen, :navy]), range(0, 1; length=length(gri.z))))
    p2 = plot(
        gri.a,
        g;
        label=labels,
        xlabel="assets a",
        ylabel="CEV in %",
        title="CEV by income state",
        xlims=grilims,
        linewidth=2,
        color=colrs,
        legend=legend2,
    )
    hline!(p2, [0]; color=:gray, ls=:dot, label="")

    fig = plot(
        p1,
        p2;
        layout=(1, 2),
        size=(1000, 400),
        left_margin=6Plots.mm,
        right_margin=8Plots.mm,
        bottom_margin=8Plots.mm,
    )
    display(fig)
    saveoutput && savefig(fig, outfile(path, tag, "pdf"))
    return p1, p2
end

"""
Plot tax decomposition
"""
function plot_tax_decomp(dec; saveoutput=false, path=figpath, tag=nothing)
    fig = bar(
        dec.steps,
        dec.agg;
        color=[:black, :blue, :seagreen],
        legend=false,
        ylabel="aggregate CEV in %",
        xrotation=20,
        size=(500, 400),
        margin=5Plots.mm,
        title="Decomposition, τ = $(round(dec.τ, digits = 2))",
    )
    hline!(fig, [0]; color=:gray, ls=:dot, label="")
    saveoutput && savefig(fig, outfile(path, tag, "pdf"))
    return fig
end
