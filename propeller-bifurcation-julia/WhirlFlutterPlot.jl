using LinearAlgebra
using Plots
using LaTeXStrings

### variable table
I_n = 0.000178
I_x = 0.000103 # inertia

# damping
Ctheta = 0.001
Cphi   = 0.001

# stiffness
Ktheta = 0.4
Kphi   = 0.4

# speed
AngSpeed = 40.0   

# rotor variables
RotorRadius = 0.152
c           = 0.026  # blade chord
a           = 0.25   # Pivot length to rotor radius ratio
NoOfBlades  = 4
cl_alpha = 2 * pi    # blade lift slope
rho      = 1.225     # density

real_eigs = zeros(100,4)
imag_eigs = zeros(100,4)
abs_eigs = zeros(100,4)
modal_damping = zeros(100,4)
mu_array = zeros(100)
modal_freq = zeros(100,4)


let     
    m1 = [I_n  0; 
    0  I_n]
    
    m3 = [Ctheta -I_x*AngSpeed;
    I_x*AngSpeed Cphi]
    
    m5 = [Ktheta 0; 
    0 Kphi]

    I_mat = [1.0 0.0; 0.0 1.0]
    Z_mat = [0.0 0.0; 0.0 0.0]
    
    q = (NoOfBlades / 2) * Ka * RotorRadius
        
    for (i, V) in enumerate(range(0.1, 30.0, length=100))
        mu = V / (AngSpeed * RotorRadius)
        mu_array[i] = mu #store mu for 2nd plot

        Ka = 0.5 * rho * cl_alpha * RotorRadius^4 * AngSpeed^2
        
        #solved integral of A1 
        A1 = (c / RotorRadius) * (mu^2) * asinh(1 / mu) 
        dA1 = mu * A1
        dA2 = (c / RotorRadius) * (mu^2) * 0.5 * (sqrt(1 + mu^2) - (mu^2 * asinh(1 / mu)))
        A3 = (c / RotorRadius) * 0.125 * (((2 - 3*mu^2) * sqrt(1 + mu^2)) + (3 * mu^4 * asinh(1 / mu)))
        
        C_aero = [ -q*(A3 + a^2*A1)/AngSpeed    0;
                    0     -q*(A3 + a^2*A1)/AngSpeed ]
                                    
        K_aero = [  q*(a*dA1)    -q*dA2;
                    q*dA2         q*(a*dA1) ]
                    
        C_total = m3 - C_aero
        K_total = m5 - K_aero

        top_half    = [Z_mat  I_mat]
        bottom_half = [-inv(m1)*K_total  -inv(m1)*C_total]
        A = [top_half; bottom_half]
    
        sys_eigenvalues = eigen(A).values
        #negative is stable, positive is whirl flutter

        sort!(sys_eigenvalues,by=imag)
        real_eigs[i,:]=real.(sys_eigenvalues)
        imag_eigs[i,:]=imag.(sys_eigenvalues)
        abs_eigs[i,:]=abs.(sys_eigenvalues)
        modal_damping[i,:]= -real_eigs[i,:]./abs_eigs[i,:] 
        # ./ necessary. / means divide by matrix, ./ divides by element
        modal_freq[i,:]= -imag_eigs[i,:]./(2*pi)
    end
end

#real eigs vs imag eigs
p = plot(real_eigs,imag_eigs,
title ="Real Eigenvalues vs Imaginary Eigenvalues",
xlabel = "Real Eigenvalues",
ylabel = "Imaginary Eigenvalues",
xlims = (-20,10),
ylims = (-80,80),
)
vspan!(p,[0,55]; color=:red, alpha = 0.3)


#velocity vs real eigs
V_array = range(0.1, 30.0, length=100)

v = plot(V_array,real_eigs,
title ="Velocity vs Real Eigenvalues",
xlabel = "Velocity",
ylabel = "Real Eigenvalues",
)
hspan!(v,[0,55];color=:red, alpha=0.3)


#adv ratio vs modal damping ratio
m = plot(mu_array, modal_damping,
title=L"$V/V_{tip}$ vs Modal Damping Ratio",
xlabel=L"$V/V_{tip}$",
ylabel = "Modal Damping ratio",
xlims=(0,2.5),
ylims = (-0.4,0.4),
)
hspan!(m,[-0.4,0]; color=:red, alpha=0.3, label = "vspan")

#adv ratio vs modal freq
f = plot(mu_array, modal_freq,
title=L"$V/V_{tip}$ vs Modal Frequency",
xlabel = L"$V/V_{tip}$",
ylabel = "Modal Frequency",
ylims = (3,10),
xlims= (0,2.5)
)

dashboard = plot(p, v, m, f, 
layout = (2, 2), 
size = (1050, 800), 
margin = 7Plots.mm,
)

#display all four plots together
display(dashboard)

# next plots

K_yaw_array = range(0.01,0.5, length = 100)
K_pitch_array = range(0.01,0.5, length = 100)


function model(V, I_x, Ctheta,Cphi)
    let
        Eigen_0_Array = zeros(100,100)
        V = V
        I_x = I_x 
        Ctheta = Ctheta
        Cphi   = Cphi

        mu = V / (AngSpeed * RotorRadius)
        Ka = 0.5 * rho * cl_alpha * RotorRadius^4 * AngSpeed^2
        
        #solved integral of A1 
        A1 = (c / RotorRadius) * (mu^2) * asinh(1 / mu) 
        dA1 = mu * A1
        dA2 = (c / RotorRadius) * (mu^2) * 0.5 * (sqrt(1 + mu^2) - (mu^2 * asinh(1 / mu)))
        A3 = (c / RotorRadius) * 0.125 * (((2 - 3*mu^2) * sqrt(1 + mu^2)) + (3 * mu^4 * asinh(1 / mu)))
        
        m1 = [I_n  0; 
        0  I_n]
        
        q = (NoOfBlades / 2) * Ka * RotorRadius

        C_aero = [ -q*(A3 + a^2*A1)/AngSpeed    0;
                0     -q*(A3 + a^2*A1)/AngSpeed ]
                                    
        K_aero = [  q*(a*dA1)    -q*dA2;
                    q*dA2         q*(a*dA1) ]
        
        m3 = [Ctheta -I_x*AngSpeed;
        I_x*AngSpeed Cphi]

        C_total = m3 - C_aero
        
        I_mat = [1.0 0.0; 0.0 1.0]
        Z_mat = [0.0 0.0; 0.0 0.0]
        top_half    = [Z_mat  I_mat]
        for (i, Kphi) in enumerate(range(0.01,0.5, length=100))
            for (j, Ktheta) in enumerate(range(0.01,0.5,length=100))
                            
                m5 = [Ktheta 0; 
                0 Kphi]

                K_total = m5 - K_aero
            
                bottom_half = [-inv(m1)*K_total  -inv(m1)*C_total]
                            
                A = [top_half; bottom_half]
                sys_eigenvalues = eigen(A).values
                #negative is stable, positive is whirl flutter
            
                Eigen_0_Array[j,i] = maximum(real.(sys_eigenvalues))
                
            end
        end
        return Eigen_0_Array
    end
end

A_values=model(6,0.000103,0.001,0.001)
B_values=model(6*1.2,0.000103,0.001,0.001)
C_values=model(6,0.000103, 0.001*1.2, 0.001*1.2)
D_values=model(6,0.000103,0.001*1.5,0.001*0.5)
E_values=model(6,0.000103*1.2,0.001,0.001)

contour(K_yaw_array, K_pitch_array, A_values, 
    levels = [0.0], 
    color = :black, 
    linewidth = 3,
    xlabel = "Yaw Stiffness",
    ylabel = "Pitch Stiffness",
    title = "Whirl Flutter Stability Envelope",
    label = "Datum"
)


contour!(K_yaw_array, K_pitch_array, B_values, 
    levels = [0.0], 
    color = :blue, 
    linewidth = 3,
    alpha=0.3,
    label = "+20% V"
)


contour!(K_yaw_array, K_pitch_array, C_values, 
    levels = [0.0], 
    color = :red, 
    linewidth = 3,
    alpha=0.3,
    label = "+20% Ct, Cp",
)


contour!(K_yaw_array, K_pitch_array, D_values, 
    levels = [0.0], 
    color = :yellow, 
    linewidth = 3,
    alpha=0.3,
    label = "+50% Ct, -50% Cp",
)


contour!(K_yaw_array, K_pitch_array, E_values, 
    levels = [0.0], 
    color = :cyan, 
    linewidth = 3,
    alpha=0.3,
    label = "+20% Ix",
)