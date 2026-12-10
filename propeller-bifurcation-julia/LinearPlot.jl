using LinearAlgebra
using Plots
using LaTeXStrings

### variable table
I_n = 0.000178
I_x = 0.000103 # inertia

# damping
Ctheta = 0.001
Cphi   = 0.001

# speed
AngSpeed = 40.0   

# rotor variables
RotorRadius = 0.152
c           = 0.026  # blade chord
a           = 0.25   # Pivot length to rotor radius ratio
NoOfBlades  = 4
cl_alpha = 2 * pi    # blade lift slope
rho      = 1.225     # density

hopf_array = zeros(1000,1000)
divergence_array = zeros(1000,1000)

let

    V = 6

    m1 = [I_n  0; 
    0  I_n]
    
    m3 = [Ctheta -I_x*AngSpeed;
    I_x*AngSpeed Cphi]

    I_mat = [1.0 0.0; 0.0 1.0]
    Z_mat = [0.0 0.0; 0.0 0.0]

    Ka = 0.5 * rho * cl_alpha * RotorRadius^4 * AngSpeed^2
            
    q = (NoOfBlades / 2) * Ka * RotorRadius

    mu = V / (AngSpeed * RotorRadius)
    A1 = (c / RotorRadius) * (mu^2) * asinh(1 / mu) 
    dA1 = mu * A1
    dA2 = (c / RotorRadius) * (mu^2) * 0.5 * (sqrt(1 + mu^2) - (mu^2 * asinh(1 / mu)))
    A3 = (c / RotorRadius) * 0.125 * (((2 - 3*mu^2) * sqrt(1 + mu^2)) + (3 * mu^4 * asinh(1 / mu)))
    
    C_aero = [ -q*(A3 + a^2*A1)/AngSpeed    0;
                0     -q*(A3 + a^2*A1)/AngSpeed ]
                                
    K_aero = [  q*(a*dA1)    -q*dA2;
                q*dA2         q*(a*dA1) ]
                
    C_total = m3 - C_aero

    for (i,Kphi) in enumerate(range(0,0.5,length=1000))
        for (j,Ktheta) in enumerate(range(0,0.5,length=1000))
            m5 = [Ktheta 0; 
                    0 Kphi]
            #solved integral of A1 
            K_total = m5 - K_aero

            top_half    = [Z_mat  I_mat]
            bottom_half = [-inv(m1)*K_total  -inv(m1)*C_total]
            A = [top_half; bottom_half]
        
            sys_eigenvalues = eigen(A).values
            #negative is stable, positive is whirl flutter

            sort!(sys_eigenvalues,by=imag)

            #real >0, w imag = 0 = divergence
            #real = 0, w imag =/= 0 = hopf

            max_flutter = -1e8
            max_div = -1e8

            for eigen in sys_eigenvalues
                if abs(imag(eigen)) > 1e-5 
                    max_flutter = max(max_flutter, real(eigen)) 
                    #compares the 4 eigen values and gets the highest
                else 
                    max_div = max(max_div, real(eigen))
                end
            end

            hopf_array[j, i] = max_flutter
            divergence_array[j, i] = max_div
        end
    end
end



K_yaw_array = range(0.01,0.5, length = 1000)
K_pitch_array = range(0.01,0.5, length = 1000)

h = contour(K_yaw_array, K_pitch_array, hopf_array,
levels = [0.0],
xlabel = "Yaw Stiffness",
ylabel = "Pitch Stiffness",
xlims = (0,0.5),
ylims = (0,0.5),
color =:red,
linewidth = 3,
alpha = 0.3,
)

d = contour!(K_yaw_array, K_pitch_array, divergence_array,
levels = [0.0],
xlims = (0,0.5),
ylims = (0,0.5),
color =:blue,
linewidth = 3,
alpha = 0.3,
)
