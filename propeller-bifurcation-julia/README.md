# Propeller Bifurcation Analysis (Julia)

May to July 2026, research assistant role, University of Bristol.

To find the operating conditions where a propeller's stable behaviour turns unstable, so that safe operating limits can be judged. The two-tiered search was written to avoid slow exhaustive grid searches, it uses harmonic balance.

- `BifurKit.jl`, `PALC.jl`, `bifurcation.jl`, `model.jl`: bifurcation tools, including pseudo-arclength continuation (`model.jl` is the system used by `bifurcation.jl` and `plot-linear-stability.jl`)
- `WhirlFlutterPlot.jl`, `Overhang*.jl`, `whirl_flutter_overhang.jl`, `LinearPlot.jl`, `plot-linear-stability.jl`: whirl flutter stability analysis, including the linearly stable "overhang" region where a hidden limit cycle exists (based on Mair, Rezgui and Titurus, 2018)
- `figures/`: example outputs
