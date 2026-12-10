using LinearAlgebra
using Plots
using LaTeXStrings

const I_n       = 0.000178
const I_x       = 0.000103
const Ctheta    = 0.001
const Cphi      = 0.001
const AngSpeed  = 40.0
const RotorRadius = 0.152
const c         = 0.026
const a         = 0.25
const NoOfBlades = 4
const cl_alpha  = 2π
const rho       = 1.225
const V         = 6.0

const K2 = -10.0
const K3 = 350.0

const Ka = 0.5 * rho * cl_alpha * RotorRadius^4 * AngSpeed^2
const q  = (NoOfBlades / 2) * Ka * RotorRadius
const mu = V / (AngSpeed * RotorRadius)

const A1  = (c / RotorRadius) * mu^2 * asinh(1 / mu)
const dA1 = mu * A1
const dA2 = (c / RotorRadius) * mu^2 * 0.5 *
            (sqrt(1 + mu^2) - mu^2 * asinh(1 / mu))
const A3  = (c / RotorRadius) * 0.125 *
            ((2 - 3*mu^2)*sqrt(1 + mu^2) + 3*mu^4*asinh(1 / mu))

const m1 = [I_n 0.0; 0.0 I_n]
const m3 = [Ctheta  -I_x*AngSpeed;
            I_x*AngSpeed  Cphi]
const I_mat = Matrix(1.0I, 2, 2)
const Z_mat = zeros(2, 2)

const C_aero = [-q*(A3 + a^2*A1)/AngSpeed  0.0;
                 0.0  -q*(A3 + a^2*A1)/AngSpeed]
const K_aero = [ q*(a*dA1)   -q*dA2;
                 q*dA2        q*(a*dA1)]
const C_total = m3 - C_aero
const m1_inv  = inv(m1)

function jacobian(Ktheta::Float64, Kpsi::Float64)
    K_total = [Ktheta 0.0; 0.0 Kpsi] - K_aero
    top    = [Z_mat   I_mat]
    bottom = [-m1_inv*K_total   -m1_inv*C_total]
    [top; bottom]
end

function classify_eigenvalues(eigs)
    mf = -1e8;  md = -1e8
    for λ in eigs
        if abs(imag(λ)) > 1e-5
            mf = max(mf, real(λ))
        else
            md = max(md, real(λ))
        end
    end
    return mf, md
end

const N = 500

K_yaw_array   = range(0.0, 0.5, length=N)
K_pitch_array = range(0.0, 0.5, length=N)

hopf_array       = zeros(N, N)
divergence_array = zeros(N, N)
overhang_array   = zeros(N, N)

const A_vals = range(0.002, 0.20, length=150)

let
    for (i, Kphi) in enumerate(K_yaw_array)
        for (j, Ktheta) in enumerate(K_pitch_array)

            J   = jacobian(Float64(Ktheta), Float64(Kphi))
            evs = eigen(J).values
            mf, md = classify_eigenvalues(evs)

            hopf_array[j, i]       = mf
            divergence_array[j, i] = md

            if mf < 0.0 && md < 0.0
                for A in A_vals
                    K_eff = Float64(Kphi) + (3/4)*K2*A^2 + (5/8)*K3*A^4
                    K_eff > 0.0 || continue
                    J2 = jacobian(Float64(Ktheta), K_eff)
                    mf2, _ = classify_eigenvalues(eigen(J2).values)
                    if mf2 > 0.0
                        overhang_array[j, i] = 1.0
                        break
                    end
                end
            end
        end
        i % 50 == 0 && println("  $(round(Int, 100*i/N))% done")
    end
end

println("Grid complete. Plotting...")

p = plot(
    size=(750, 650), dpi=150,
    xlabel = L"Yaw Stiffness $K_\psi$ [Nm/rad]",
    ylabel = L"Pitch Stiffness $K_\theta$ [Nm/rad]",
    title  = "Whirl Flutter: Linear Boundary vs Nonlinear Overhang\n" *
             L"($K_2 = -10\ \mathrm{Nm/rad^3}$, $K_3 = 350\ \mathrm{Nm/rad^5}$, $V = 6\ \mathrm{m/s}$)",
    xlims  = (0, 0.5),
    ylims  = (0, 0.5),
    legend = :topright,
    background_color = :white,
    framestyle = :box,
    grid = true
)

contourf!(p, K_yaw_array, K_pitch_array, hopf_array,
    levels   = [-1e6, 0.0],
    color    = :grays,
    alpha    = 0.30,
    colorbar = false,
    label    = ""
)

contourf!(p, K_yaw_array, K_pitch_array, overhang_array,
    levels   = [0.5, 1.5],
    color    = cgrad([:firebrick, :firebrick]),
    alpha    = 0.35,
    colorbar = false,
    label    = ""
)

contour!(p, K_yaw_array, K_pitch_array, hopf_array,
    levels    = [0.0],
    color     = :black,
    linewidth = 2.5,
    linestyle = :solid,
    label     = "Linear flutter boundary (Hopf)"
)

contour!(p, K_yaw_array, K_pitch_array, divergence_array,
    levels    = [0.0],
    color     = :steelblue,
    linewidth = 2.0,
    linestyle = :dash,
    label     = "Linear divergence boundary"
)

contour!(p, K_yaw_array, K_pitch_array, overhang_array,
    levels    = [0.5],
    color     = :firebrick,
    linewidth = 2.5,
    linestyle = :solid,
    label     = "Nonlinear overhang boundary"
)

annotate!(p, 0.37, 0.44, text("Stable", 11, :black, :italic))
annotate!(p, 0.07, 0.07, text("Unstable\n(linear)", 9, :gray40, :center))
annotate!(p, 0.41, 0.10, text("Overhang\nregion",   9, :firebrick, :center))

display(p)
savefig(p, "whirl_flutter_overhang.png")
println("Saved: whirl_flutter_overhang.png")