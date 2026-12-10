using LinearAlgebra
using Plots
using LaTeXStrings

I_n       = 0.000178
I_x       = 0.000103
Ctheta    = 0.001
Cphi      = 0.001
AngSpeed  = 40.0
RotorRadius = 0.152
c         = 0.026
a         = 0.25
NoOfBlades = 4
cl_alpha  = 2π
rho       = 1.225
V         = 7.0

K2 = -10.0
K3 = 350.0

Ka = 0.5 * rho * cl_alpha * RotorRadius^4 * AngSpeed^2
q  = (NoOfBlades / 2) * Ka * RotorRadius
mu = V / (AngSpeed * RotorRadius)

A1  = (c / RotorRadius) * mu^2 * asinh(1 / mu)
dA1 = mu * A1
dA2 = (c / RotorRadius) * mu^2 * 0.5 *
            (sqrt(1 + mu^2) - mu^2 * asinh(1 / mu))
A3  = (c / RotorRadius) * 0.125 *
            ((2 - 3*mu^2)*sqrt(1 + mu^2) + 3*mu^4*asinh(1 / mu))

m1 = [I_n 0.0; 0.0 I_n]
m3 = [Ctheta  -I_x*AngSpeed;
        I_x*AngSpeed  Cphi]
I_mat = Matrix(1.0I, 2, 2)
Z_mat = zeros(2, 2)

C_aero = [-q*(A3 + a^2*A1)/AngSpeed  0.0;
                 0.0  -q*(A3 + a^2*A1)/AngSpeed]
K_aero = [ q*(a*dA1)   -q*dA2;
                 q*dA2        q*(a*dA1)]
C_total = m3 - C_aero
m1_inv  = inv(m1)

function jacobian(Ktheta, Kpsi)
    K_total = [Ktheta 0.0; 0.0 Kpsi] - K_aero
    # m5 - k_aero, need to put m5 in this form as ktheta and kpsi change
    top    = [Z_mat   I_mat]
    bottom = [-m1_inv*K_total   -m1_inv*C_total]
    [top; bottom]
end

function classify_eigenvalues(eigs)
    mf = -1e8;  md = -1e8
    for λ in eigs
        if abs(imag(λ)) > 1e-5
            mf = max(mf, real(λ)) #real eigen + imag eigen. 
        else
            md = max(md, real(λ)) #real eigen but no imag eigen.
            # if md > real eigen, means stable as real eigen < -1e8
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

A_vals = range(0.002, 0.20, length=150)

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
        i % 50 == 0 && println("  $(Int, 100*i/N)% done")
    end
end


p = plot(
size=(750, 650), dpi=150,
xlabel = L"Yaw Stiffness $K_\psi$ [Nm/rad]",
ylabel = L"Pitch Stiffness $K_\theta$ [Nm/rad]",
title  = "Whirl Flutter: Linear Boundary vs Nonlinear Overhang\n" *
L"($K_2 = -10\ \mathrm{Nm/rad^3}$, $K_3 = 350\ \mathrm{Nm/rad^5}$, $V = 6\ \mathrm{m/s}$)",
xlims  = (0, 0.5),
ylims  = (0, 0.5),
framestyle = :box,
grid = true,
)

contourf!(p, K_yaw_array, K_pitch_array, hopf_array,
    levels   = [-1e6, 0.0],
    color    = :grays,
    alpha    = 0.30,
    colorbar = false,
)

contourf!(p, K_yaw_array, K_pitch_array, overhang_array,
    levels   = [0.5, 1.5],
    color    = :red,
    alpha    = 0.35,
    colorbar = false,
)

contour!(p, K_yaw_array, K_pitch_array, hopf_array,
color = :black,
levels    = [0.0],
alpha = 1.0,
)

contour!(p, K_yaw_array, K_pitch_array, divergence_array,
alpha = 1.0,
levels = [0.0],
color = :blue,
)

contour!(p, K_yaw_array, K_pitch_array, overhang_array,
levels= [0.5],
alpha = 1.0,
color = :red
)


annotate!(p, 0.37, 0.44, text("Stable", 11,))
annotate!(p, 0.07, 0.07, text("Unstable\n(linear)", 9, ))
annotate!(p, 0.41, 0.10, text("Overhang\nregion",   9, ))

display(p)