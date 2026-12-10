#types of bifurcations and corresponding equations
#transcritical, x_dot = rx -x^2
#subcritical hopf
#supercritical hopf
#supercritical pitchfork, x_dot = rx-x^3
#subcritical pitchfork, x_dot = rx+x^3
#saddle node, x_dot = r+x^2

using Accessors
using BifurcationKit
using Plots

bif_type = "test pitchfork"

if bif_type == "subcritical pitchfork" 
    F = (x,par) -> [par.r*x[1] + x[1]^3]
elseif bif_type == "supercritical pitchfork"
    F = (x,par) -> [par.r*x[1] - x[1]^3]
elseif bif_type == "transcritical"
    F = (x,par) -> [par.r*x[1] - x[1]^2]
elseif bif_type == "saddle"
    F = (x,par) -> [par.r + x[1]^2]
elseif bif_type == "quintic pitchfork"
    F = (x,par) -> [par.r*x[1] + x[1]^3 - x[1]^5]
elseif bif_type == "triple pitchfork"
    F = (x,par) -> [x[1] * (par.r + 1) * (par.r - 1) * (par.r - 2) - x[1]^3]
elseif bif_type == "test pitchfork"
    F = (x,par) -> [ 3.35 * x[1] * (par.r^3 - par.r) + (6.7 / 6.0) * x[1]^3 ]
end

#data values required
println("Enter p_min:")
startpt = parse(Float64, readline())
println("Enter p_max:")
endpt = parse(Float64, readline())
println("Enter Initial guess:")
init_guess = parse(Float64, readline())
println("startpt = ", startpt, " type: ", typeof(startpt))
println("endpt = ", endpt, " type: ", typeof(endpt))
println("init_guess = ", init_guess, " type: ", typeof(init_guess))

opts = ContinuationPar(p_min=startpt,p_max=endpt,detect_bifurcation=3, nev = 15, tol_bisection_eigenvalue = 1e-5) 
params = (r=startpt,)
prob = BifurcationProblem(F, [init_guess,], params, (@optic _.r); 
                        record_from_solution = (x, r; kwargs...) -> x[1])                         


diagram = bifurcationdiagram(prob, PALC(), 5, (args...) -> opts)
plot(diagram, linewidth=2)


br = continuation(prob,PALC(),opts)
get_normal_form(br,1)
get_normal_form(br,2)
get_normal_form(br,3)