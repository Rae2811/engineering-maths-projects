using Plots
using ForwardDiff
using LinearAlgebra
using BifurcationKit
include("model.jl")

function Fsl(X, p)
    (;r, μ, ν, c3) = p
    u, v = X
    ua = u^2 + v^2
    [
        r * u - ν * v - ua * (c3 * u - μ * v)
        r * v + ν * u - ua * (c3 * v + μ * u)
    ]
end

"""
	This function is a copy from the BifurcationKit.jl tutorial.
	It's used to plot the bifurcation diagram and the periodic orbit.
"""
function system_demo1()
	par_sl = (r = 0.1, μ = 0., ν = 1.0, c3 = 1.0)
	u0 = zeros(2)
	# set r as the bifurcation parameter
	prob = BifurcationProblem(Fsl, u0, par_sl, (@optic _.r))
	# Solve the equation and find bifurcation points.
	br = continuation(prob, PALC(), ContinuationPar(), bothside = true)
	# We thus provide the branch br, the index of the special point we want to branch from: 2 in this case
	br_po = continuation(br, 2, ContinuationPar(),
        PeriodicOrbitOCollProblem(20, 5); # this method is used to compute periodic orbits
		plot = true,
		plot_solution = (x, par; k...) -> begin
                # par is a Named tuple which contains
                # the problem for computing periodic orbits
                # and the value of the parameter at the current step
                sol = get_periodic_orbit(par.prob, x, par.p)
                plot!(sol.t, sol.u'; xlabel = "time", label="", k...)
        end
        )
	
	plt1 = plot(br, br_po, branchlabel = ["equilibria", "periodic orbits"])

	#=
	the 10th periodic orbit in the br_po:
	 max = 0.6590152645096533, min = -0.6590152645096536
	=#
	sol = get_periodic_orbit(br_po, 10)
	plot( sol.t, sol[1,:], label = "u", xlabel = "time")
	plt2 = plot!(sol.t, sol[2,:], label = "v", xlabel = "time")

	display(plt1)
	display(plt2)
end

"""
	This function is used to plot the bifurcation diagram when Kθ = 0.3, K2 = 10.0 (cubic hardening) shown in Fig.7.
	The vertical axis is converted from rad to degrees when plotting.
"""
function system_demo2()
	par_sl =  params_to_tuple(model_params(Kθ = 0.3, K1 = 0.01, K2 = 10.0, K3 = 0.0))
	y0 = zeros(4)
	# set K1 as the bifurcation parameter
	prob = BifurcationProblem(extract_system, y0, par_sl, (@optic _.K1); record_from_solution = (x, p; k...) -> x[1])
	# continuation options, we limit the parameter range for K1
	opts_br = ContinuationPar(p_min = -0.3, p_max = 0.5, dsmax = 0.001, dsmin = 0.0001, ds=0.001)
	# continuation of equilibria
	br = continuation(prob, PALC(), opts_br, bothside = true)
	# We thus provide the branch br, the index of the special point we want to branch from: 2 in this case

	# continuation options
	opts_br_po = ContinuationPar(dsmax = 0.001, ds = 0.001, dsmin = 0.0001, max_steps = 2550, detect_bifurcation = 0)
	opts_br_bp = ContinuationPar(dsmax = 0.001, ds = 0.001, dsmin = 0.0001, max_steps = 270)
	opts = ContinuationPar(dsmax = 0.001, ds = 0.001, dsmin = 0.0001, max_steps = 1500)

	# get the pitchfork bifurcation branch
	br_bp = continuation(br, 2, opts_br_bp, bothside = true)

	# get the periodic orbit branch
	br_po = continuation(br, 3, opts_br_po,
        PeriodicOrbitOCollProblem(20, 5))
	br_po_lower = continuation(br_bp, 2, opts, PeriodicOrbitOCollProblem(20, 5))
	br_po_upper = continuation(br_bp, 5, opts, PeriodicOrbitOCollProblem(20, 5))

	"""
	br_po = continuation(br, 3, ContinuationPar(dsmax = 0.01, max_steps = 270),
        PeriodicOrbitOCollProblem(20, 5); # this method is used to compute periodic orbits
		plot = true,
		plot_solution = (x, par; k...) -> begin
                # par is a Named tuple which contains
                # the problem for computing periodic orbits
                # and the value of the parameter at the current step
                sol = get_periodic_orbit(par.prob, x, par.p)
                plot!(sol.t, sol.u'; xlabel = "time", label="", k...)
        end
        )
	"""
	
	rad_to_deg(x) = x * 180 / π
	plt1 = plot(
		br_po,
		br,
		br_bp,
		br_po_upper,
		br_po_lower,
		branchlabel = ["periodic orbits", "equilibria", "equilibria", "periodic orbits", "periodic orbits"],
		plotfold = true,
		applytoY = rad_to_deg,
		ylabel = "Pitch θ [deg]",
		xlabel = "Linear yaw stiffness K₁ [N·m/rad]",
		xlims=(-0.3, 0.5),
        ylims=(-4.0, 12.0),
		yticks = -4.0:2.0:12.0,
		xticks = -0.3:0.1:0.5,
	)

	"""
	Used to plot the oscillation of θ and ψ at a specific point on periodic orbits.

		sol = get_periodic_orbit(br_po, 170)
		plt2 = plot( sol.t, sol[1,:] * 180 / pi, label = "θ", xlabel = "time")
		plot!(plt2, sol.t, sol[2,:] * 180 / pi, label = "ψ", xlabel = "time")
	"""
	display(plt1)
	#display(plt2)
	return br, br_po, br_bp, br_po_upper, br_po_lower
end

system_demo1()