using Plots
using ForwardDiff
using LinearAlgebra
include("model.jl")

"""
    used to plot the system response
    plot(sol[2,:], sol[1,:], xlabel="ψ", ylabel="θ", legend=false, grid=false, lw=2)
"""
function system_demo1()
    y0 = [10.0; 0.0; 0.0; 0.0]
    p =  params_to_tuple(model_params())
    tspan = (0.0, 30.0)
    prob = ODEProblem(ode_system!, y0, tspan, p)
    sol = solve(prob, Tsit5(); reltol=1e-8, abstol=1e-8)
    t = range(0.0, 30.0, length = 100001)
    sol = sol(t)
    plt = plot(sol[2,:], sol[1,:], xlabel="ψ", ylabel="θ", legend=false, grid=false, lw=2, aspect_ratio=:equal)
    return plt
end

"""
    Eigenvalue imaginary component vs Eigenvalue real component
"""
function plot_eigenvalues()
    # set the base parameters
    base_params = model_params()
    V_tip = base_params.R * base_params.Ω
    
    # define the range of freestream velocities
    V_values = range(0, 2.5 * V_tip, length=1000)
    
    # define the initial condition
    y0 = [0.0, 0.0, 0.0, 0.0]
    
    # store the real and imaginary parts of the eigenvalues
    λ_real = Float64[]
    λ_imag = Float64[]
    
    # loop over the freestream velocities
    for V in V_values
        # update the freestream velocity
        p = params_to_tuple(model_params(V=V))
        
        # calculate the Jacobian matrix
        J = ForwardDiff.jacobian(y -> extract_system(y, p), y0)
        λs = eigvals(J)
        
        append!(λ_real, real.(λs))
        append!(λ_imag, imag.(λs))
    end
    
    # create the plot
    plt = scatter(λ_real, λ_imag, 
                 markersize=1, 
                 color=:black, 
                 label="",
                 xlabel="Eigenvalue real component [rads⁻¹]", 
                 ylabel="Eigenvalue imaginary component [rads⁻¹]")
    
    # calculate and mark the eigenvalues for V/V_tip = 0
    p_zero = params_to_tuple(model_params(V=0.0))
    J = ForwardDiff.jacobian(y -> extract_system(y, p_zero), y0)
    λs = eigvals(J)
    scatter!(plt, real.(λs), imag.(λs), 
            markersize=5, 
            markershape=:star5, 
            color=:red, 
            label="V/V_tip = 0")
    
    # calculate and mark the eigenvalues for V/V_tip = 2.5
    p_max = params_to_tuple(model_params(V=V_tip * 2.5))
    J = ForwardDiff.jacobian(y -> extract_system(y, p_max), y0)
    λs = eigvals(J)
    scatter!(plt, real.(λs), imag.(λs), 
            markersize=5, 
            markershape=:circle, 
            color=:blue, 
            label="V/V_tip = 2.5")
    
    # set the plot limits and ticks
    xlims!(plt,-20,10)
    ylims!(plt,-80,80)
    xticks!(-20:5:10)
    yticks!(-80:20:80)

    return plt
end

"""
    Modal damping ratio
"""
function plot_modal_damping_ratio()
    # set the base parameters
    base_params = model_params()
    V_tip = base_params.R * base_params.Ω
    V_values = range(0, 2.5 * V_tip, length=1000)  # 0 - 2.5 V_tip
    V_ratio = V_values ./ V_tip

    # define the initial condition
    y0 = [0.0, 0.0, 0.0, 0.0]

    ζ_FW = Float64[]
    ζ_BW = Float64[]

    for V in V_values
        p = params_to_tuple(model_params(V=V))
        J = ForwardDiff.jacobian(y -> extract_system(y, p), y0)
        λs = eigvals(J)
        positive_imag_λs = sort(λs[imag.(λs) .> 0], by=λ -> imag(λ))
        ζ_BW_i, ζ_FW_i = -real.(positive_imag_λs) ./ abs.(positive_imag_λs)
        push!(ζ_BW, ζ_BW_i)
        push!(ζ_FW, ζ_FW_i)
    end

    plt = plot(
        V_ratio,
        zeros(length(V_ratio)),
        fillrange=fill(-0.4, length(V_ratio)),
        fillcolor=RGB(1.0, 0.35, 0.38),
        fillalpha=0.60,
        linealpha=0.0,
        label="",
        xlabel="V/Vₜᵢₚ",
        ylabel="Modal damping ratio [-]",
        legend=false,
        color=:black,
        framestyle=:box,
        grid=true,
        gridcolor=:gray,
        gridalpha=0.35,
        tick_direction=:in,
        size=(590, 650),
        xguidefontsize=20,
        yguidefontsize=20,
    )
    plot!(plt, [0, 2.5], [-0.4, 0.0], color=RGB(1.0, 0.70, 0.72), linewidth=0.8, label="")
    hline!(plt, [0.0], color=RGB(1.0, 0.55, 0.60), linewidth=1.8, label="")
    plot!(plt, V_ratio, ζ_FW, color=:black, linewidth=1.2, label="")
    plot!(plt, V_ratio, ζ_BW, color=:black, linewidth=1.2, label="")
    annotate!(plt, 1.28, 0.205, text("FW", :black, :center, 11))
    annotate!(plt, 1.28, 0.035, text("BW", :black, :center, 11))
    xlims!(plt, 0, 2.5)
    ylims!(plt, -0.4, 0.4)
    xticks!(plt, 0:0.5:2.5)
    yticks!(plt, -0.4:0.1:0.4)

    return plt
end

"""
    Modal frequency
"""
function plot_modal_frequency()
    # set the base parameters
    base_params = model_params()
    V_tip = base_params.R * base_params.Ω
    V_values = range(0, 2.5 * V_tip, length=1000)  # 0 - 2.5 V_tip

    # define the initial condition
    y0 = [0.0, 0.0, 0.0, 0.0]

    ω1 = Float64[]
    ω2 = Float64[]

    for V in V_values
        p = params_to_tuple(model_params(V=V))
        J = ForwardDiff.jacobian(y -> extract_system(y, p), y0)
        λs = eigvals(J)
        ω_in_Hz = abs.(λs) / (2π)
        append!(ω1, ω_in_Hz[1])
        append!(ω2, ω_in_Hz[3])
    end

    plt = plot(V_values/V_tip, ω1, xlabel="V/V_tip", ylabel="Modal frequency [Hz]", legend=false, color=:black)
    plot!(plt, V_values/V_tip, ω2, color=:black)
    xlims!(0, 2.5)
    ylims!(3, 10)
    xticks!(0:0.5:2.5)
    yticks!(3:1:10)

    return plt
end

"""
    Stability boundary
"""
function plot_stability_boundary(; n_points=1000)
    # define the initial condition
    y0 = [0.0, 0.0, 0.0, 0.0]
    base_params = model_params()

    # create the parameter ranges
    Kθ_values = range(0.001, 0.5, length=n_points)  # avoid zero to prevent singularity in the Jacobian
    Kψ_values = range(0.001, 0.5, length=n_points)
    
    # calculate the matrix of maximum real parts of eigenvalues
    max_real_eig = zeros(length(Kθ_values), length(Kψ_values))
    
    for (i, Kθ) in enumerate(Kθ_values)
        for (j, Kψ) in enumerate(Kψ_values)
            p = params_to_tuple(model_params(Kθ=Kθ, K1=Kψ))
            # calculate the Jacobian matrix
            J = ForwardDiff.jacobian(y -> extract_system(y, p), y0)
            λs = eigvals(J)
            max_real_eig[i, j] = maximum(real.(λs))
        end
    end
    
    plt = plot(
        xlabel="Yaw stiffness (Kψ) [N·m/rad]", 
        ylabel="Pitch stiffness (Kθ) [N·m/rad]",
        xlims=(0.0, 0.5),
        ylims=(0.0, 0.5),
        aspect_ratio=:equal,  # make the plot square
        legend = :bottomleft,
        size=(600, 600),
    )
    
    # plot the stability boundary
    contour!(plt, Kψ_values, Kθ_values, max_real_eig, 
             levels=[0.0], 
             linewidth=2,
             c=:grey, 
             label="",
             colorbar = false)
    
    # mark stable and unstable regions
    annotate!(plt, 0.13, 0.45, text("Stable", :green, :center, 12))
    annotate!(plt, 0.45, 0.13, text("Stable", :green, :center, 12))
    annotate!(plt, 0.15, 0.15, text("Unstable", :red, :center, 12))
    
    # add comparison situations
    # 1. +20% Free stream velocity
    for (i, Kθ) in enumerate(Kθ_values)
        for (j, Kψ) in enumerate(Kψ_values)
            p = params_to_tuple(model_params(Kθ=Kθ, K1=Kψ, V=1.2 * base_params.V))
            # calculate the Jacobian matrix
            J = ForwardDiff.jacobian(y -> extract_system(y, p), y0)
            λs = eigvals(J)
            max_real_eig[i, j] = maximum(real.(λs))
        end
    end

    contour!(plt, Kψ_values, Kθ_values, max_real_eig, 
             levels=[0.0], 
             linewidth=2,
             linestyle=:dash,
             c=:blue, 
             label="",
             colorbar = false)
    
    # 2. +20% Cθ, Cψ
    for (i, Kθ) in enumerate(Kθ_values)
        for (j, Kψ) in enumerate(Kψ_values)
            p = params_to_tuple(model_params(Kθ=Kθ, K1=Kψ, Cθ=1.2 * base_params.Cθ, Cψ=1.2 * base_params.Cψ))
            # calculate the Jacobian matrix
            J = ForwardDiff.jacobian(y -> extract_system(y, p), y0)
            λs = eigvals(J)
            max_real_eig[i, j] = maximum(real.(λs))
        end
    end

    contour!(plt, Kψ_values, Kθ_values, max_real_eig, 
             levels=[0.0], 
             linewidth=2,
             ls=:dashdot,
             c=:red, 
             label="",
             colorbar = false)

    # 3. +50% Cθ, -50% Cψ
    for (i, Kθ) in enumerate(Kθ_values)
        for (j, Kψ) in enumerate(Kψ_values)
            p = params_to_tuple(model_params(Kθ=Kθ, K1=Kψ, Cθ=1.5 * base_params.Cθ, Cψ=0.5 * base_params.Cψ))
            # calculate the Jacobian matrix
            J = ForwardDiff.jacobian(y -> extract_system(y, p), y0)
            λs = eigvals(J)
            max_real_eig[i, j] = maximum(real.(λs))
        end
    end

    contour!(plt, Kψ_values, Kθ_values, max_real_eig, 
             levels=[0.0], 
             linewidth=2,
             ls=:dashdot,
             c=:green, 
             label="", 
             colorbar = false)

    # 4. +20% Iₓ
    for (i, Kθ) in enumerate(Kθ_values)
        for (j, Kψ) in enumerate(Kψ_values)
            p = params_to_tuple(model_params(Kθ=Kθ, K1=Kψ, Iₓ=1.2 * base_params.Iₓ))
            # calculate the Jacobian matrix
            J = ForwardDiff.jacobian(y -> extract_system(y, p), y0)
            λs = eigvals(J)
            max_real_eig[i, j] = maximum(real.(λs))
        end
    end

    contour!(plt, Kψ_values, Kθ_values, max_real_eig, 
             levels=[0.0], 
             linewidth=2,
             ls=:dashdot,
             c=:pink, 
             label="",
             colorbar = false)

    # Plots.jl does not reliably create legend entries for single-level contour
    # series, so use invisible line samples for a stable legend.
    plot!(plt, [NaN], [NaN], linewidth=2, c=:grey, label="Datum")
    plot!(plt, [NaN], [NaN], linewidth=2, linestyle=:dash, c=:blue, label="+20% V")
    plot!(plt, [NaN], [NaN], linewidth=2, linestyle=:dashdot, c=:red, label="+20% Cθ, Cψ")
    plot!(plt, [NaN], [NaN], linewidth=2, linestyle=:dashdot, c=:green, label="+50% Cθ, -50% Cψ")
    plot!(plt, [NaN], [NaN], linewidth=2, linestyle=:dashdot, c=:pink, label="+20% Iₓ")

    return plt
end 

plot_stability_boundary()