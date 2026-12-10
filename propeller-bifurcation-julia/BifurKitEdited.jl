using Accessors
using BifurcationKit
using LinearAlgebra
using Plots

# Choose one of:
#   :subcritical_pitchfork, :supercritical_pitchfork, :transcritical, :saddle_node
#
# Hopf bifurcations are intentionally not included here. A Hopf bifurcation needs 
# a complex conjugate pair of eigenvalues, so the state must be at least 2D. The
# scalar normal forms below can only have one real eigenvalue.
const bif_type = :subcritical_pitchfork

# Set this to true only when you want BifurcationKit to automatically switch
# branches and build the connected diagram. The basic continuation call below is
# the cleaner first diagnostic because it only follows the branch that contains
# the initial equilibrium.
const compute_full_diagram = true

function normal_form(kind)
    if kind == :subcritical_pitchfork
        # Equilibria: x = 0 for all r, and x = +/-sqrt(-r) for r <= 0.
        # Along the trivial branch x = 0, the Jacobian eigenvalue is lambda = r,
        # so the branch point is exactly at r = 0.
        return (x, par) -> [par.r * x[1] + x[1]^3]
    elseif kind == :supercritical_pitchfork
        return (x, par) -> [par.r * x[1] - x[1]^3]
    elseif kind == :transcritical
        return (x, par) -> [par.r * x[1] - x[1]^2]
    elseif kind == :saddle_node
        return (x, par) -> [par.r + x[1]^2]
    else
        error("Unknown bifurcation type: $kind")
    end
end

function read_float(prompt, default)
    print("$prompt [$default]: ")
    line = strip(readline())
    return isempty(line) ? default : parse(Float64, line)
end

F = normal_form(bif_type)

# Defaults reproduce the case mentioned in the question:
# subcritical pitchfork, p_min = -5, p_max = 5, init_guess = 0.
startpt = read_float("Enter p_min", -5.0)
endpt = read_float("Enter p_max", 5.0)
init_guess = read_float("Enter an initial equilibrium guess x0", 0.0)

params = (r = startpt,)
u0 = [init_guess]

# BifurcationKit continues equilibria of F(x, r) = 0, not arbitrary initial
# conditions. For example, x0 = 0 is valid for the pitchfork and transcritical
# normal forms for every r, but it is not valid for the saddle-node equation
# r + x^2 = 0 unless r <= 0 and x0 = +/-sqrt(-r).
initial_residual = norm(F(u0, params))
if initial_residual > 1e-8
    @warn "The initial guess is not close to an equilibrium at p_min." startpt init_guess initial_residual
end

# In these scalar examples the Jacobian is 1x1, hence there is only one
# eigenvalue. Increasing nev to 15 cannot improve detection here; it only asks
# the eigensolver for eigenvalues that do not exist in the mathematical problem.
#
# detect_bifurcation = 3 asks BifurcationKit to refine a detected stability
# change by bisection. The warning "eigenvalue is not close enough to Re = 0"
# means this refinement did not land as close to the zero eigenvalue as requested
# by tol_bisection_eigenvalue. Smaller dsmax / larger n_inversion are the
# relevant knobs; nev is not the relevant knob for a 1D normal form.
opts = ContinuationPar(
    p_min = startpt,
    p_max = endpt,
    ds = 0.01,
    dsmax = 0.05,
    dsmin = 1e-5,
    max_steps = 2_000,
    detect_bifurcation = 3,
    n_inversion = 8,
    tol_bisection_eigenvalue = 1e-8,
    nev = 1,
    newton_options = NewtonPar(tol = 1e-10, max_iterations = 20),
)

prob = BifurcationProblem(
    F,
    u0,
    params,
    (@optic _.r);
    record_from_solution = (x, r; kwargs...) -> x[1],
)

# First follow the branch containing the initial equilibrium. This is why
# continuation can run without the warning seen in bifurcationdiagram: it does
# not have to use the detected bifurcation point as a seed for branch switching.
branch = continuation(prob, PALC(), opts)
println(branch)

if compute_full_diagram
    # bifurcationdiagram recursively switches branches at detected bifurcation
    # points. That is a stricter task than plotting the original branch, because
    # the branch-switching predictor needs the bifurcation point and its zero
    # eigenvector to be localized accurately. For this simple pitchfork, a small
    # recursion depth is enough; using 5 just asks the code to keep looking for
    # branches of branches in a diagram that is already exhausted.
    diagram = bifurcationdiagram(prob, PALC(), 2, (args...) -> opts)
    plt = plot(diagram, linewidth = 2)
else
    plt = plot(branch, linewidth = 2)
end

display(plt)
