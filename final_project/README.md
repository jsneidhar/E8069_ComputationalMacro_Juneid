# Aiyagari meets climate change

*Computational Macro (HWS 2026), University of Mannheim. Final project of: Julia Neidhart.*

**What this project does.**
The project takes the Aiyagari economy with idiosyncratic risk from session 6 and adds a to consumption a dirty good that produces emissions. Emissions feed a pollution stock which reduces output. The division between clean and dirty consumption has an analytic solution, the compositve consumption vs savings decisions is solved as in the lecture using EGm and Young's method plus bisection on the interest rate. Plain updating is used to then find the equilibrium with a constant pollution stock. From that point, the externality is investigated, the optimal tax rate is determined, and the tax effects are dissected. The externality lowers welfare, which is corrected by the optimal tax. For a lumpsum rebate, the tax rate also redistributes towards low income and wealth households. Together with the increase in output from lower damages, this increases total welfare.


## How to run

From the root of the repository:

```
julia --project=final_project final_project/run_all.jl         # every figure and table, in roughly 20mins
```

1) Calibration - resolves eq until targets are hit, returns the calibrated parameter vector
2) Externality - plot the CEV of damages and build table comparing aggregates
3) Optimal tax - 1 plot with aggregates along tax schedule and 1 with CEV of optimal tax
4) Tax decomposition - 1 plot decomposition and 1 plot comparing lumpsum vs proportional rebate; + 1 eq solve for optimal tax under proportional rebate

One eq solve takes roughly 21s.
Tax analysis solves the equilibrium at 21 points on a grid.
The optimal tax resolves the equilibrium to maximize welfare - this is done 2, once for lumpsum rebate (in tax_analysis) and once for proportional rebate.

All parameters and results can be accessed via latex macros.

LATEX
The latex file needs to be run with Quick Build: pdflatex -> bilatex -> pdflatex (2) to make the bibliography complie.

TEST
The smoke test can be run separately from the test folder.

## Checklist before you submit

- [x] the check on GitHub is green for your last commit
- [x] `Manifest.toml` is committed
- [x] `writeup/project.pdf` is in the repository, compiled from the current `output/`, no retyped numbers
- [x] this README says what, how to run, how long, and what comes out where
- [x] the note on AI use below is filled in


## AI use

I have used Claude for literature search, checking my derivations of the household problem by hand, writing code (mostly plots) and checking my own code, as well as debugging both Julia and Latex code and proof-reading the write-up.
