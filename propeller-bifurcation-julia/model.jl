using DifferentialEquations
using StaticArrays
using ComponentArrays
using QuadGK

# define default model parameters
function default_model_params()
    return ComponentArray(
        R = 0.152,       # Rotor radius [m]
        Ω = 40.0,        # Rotor angular velocity [rad/s]
        V = 6.7,         # Freestream velocity [m/s]
        a = 0.25,        # Pivot length to rotor radius ratio
        Iₓ = 0.000103,   # Rotor moment of inertia [kg·m²]
        Iₙ = 0.000178,   # Nacelle moment of inertia [kg·m²]
        Cθ = 0.001,      # Structural pitch damping [N·m·s/rad]
        Kθ = 0.4,        # Structural pitch stiffness [N·m/rad]
        Cψ = 0.001,      # Structural yaw damping [N·m·s/rad]
        K1 = 0.4,        # Structural yaw stiffness coefficient [N·m/rad]
        K2 = 0.0,        # [N·m/rad³]
        K3 = 0.0,        # [N·m/rad⁵]
        NB = 4,          # Number of blades
        c = 0.026,       # Blade chord [m]
        cl_α = 2π,       # Blade lift slope [rad⁻¹]
        ρ = 1.225        # Air density [kg/m³]
    )
end

# used to update model parameters
function model_params(; kwargs...)
    params = deepcopy(default_model_params())
    for (key, value) in kwargs
        params[key] = value
    end
    return params
end

# transform model parameters to tuple
function params_to_tuple(p)
    return (;p.R, p.Ω, p.V, p.a, p.Iₓ, p.Iₙ, p.Cθ, p.Kθ, p.Cψ, p.K1, p.K2, p.K3, p.NB, p.c, p.cl_α, p.ρ)
end

# ODE
function ode_system!(dy, y, p, t)
    (;R, Ω, V, a, Iₓ, Iₙ, Cθ, Kθ, Cψ, K1, K2, K3, NB, c, cl_α, ρ) = p
    θ, ψ, θ̇, ψ̇ = y

    Kψ = K1 + K2 * ψ^2 + K3 * ψ^4
    Kₐ = 0.5 * ρ * cl_α * R^4 * Ω^2
    μ = V / (Ω * R)

    # Build Aᵢ terms
    A₁ = (c / R) * quadgk(η -> μ^2 / sqrt(μ^2 + η^2), 0, 1)[1]
    A₁′ = μ * A₁
    A₂′ = (c / R) * quadgk(η -> μ^2 * η^2 / sqrt(μ^2 + η^2), 0, 1)[1]
    A₃ = (c / R) * quadgk(η -> η^4 / sqrt(μ^2 + η^2), 0, 1)[1]

    # Build matrix terms
    M⁻¹ = @SMatrix [1/Iₙ 0
                    0    1/Iₙ]

    # define C matrix（damping matrix）
    C = @SMatrix [Cθ + (NB/2)*Kₐ*R*(A₃ + a^2*A₁)/Ω   -Iₓ*Ω
                Iₓ*Ω                               Cψ + (NB/2)*Kₐ*R*(A₃+a^2*A₁)/Ω]

    # define K matrix（stiffness matrix）
    K = @SMatrix [Kθ - (NB/2)*Kₐ*R*a*A₁′    (NB/2)*Kₐ*R*A₂′
                -(NB/2)*Kₐ*R*A₂′          Kψ - (NB/2)*Kₐ*R*a*A₁′]

    dy[1:2] = y[3:4]
    dy[3:4] = -M⁻¹ * K * y[1:2] - M⁻¹ * C * y[3:4]
    return dy
end

# define a function to extract the system from the ODE
function extract_system(y, p)
    dy = similar(y)
    ode_system!(dy, y, p, 0.0)  # time t is not used in the system
    return dy
end
