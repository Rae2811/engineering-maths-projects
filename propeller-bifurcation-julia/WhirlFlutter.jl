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
V        = 6.7    # freestream velocity

# rotor variables
RotorRadius = 0.152
c           = 0.026  # blade chord
a           = 0.25   # Pivot length to rotor radius ratio
NoOfBlades  = 4
cl_alpha = 2 * pi    # blade lift slope
rho      = 1.225     # density



###variable equations
mu = V / (AngSpeed * RotorRadius)
Ka = 0.5 * rho * cl_alpha * RotorRadius^4 * AngSpeed^2

#solved integral of A1 
A1 = (c / RotorRadius) * (mu^2) * asinh(1 / mu) 
dA1 = mu * A1
dA2 = (c / RotorRadius) * (mu^2) * 0.5 * (sqrt(1 + mu^2) - (mu^2 * asinh(1 / mu)))
A3 = (c / RotorRadius) * 0.125 * (((2 - 3*mu^2) * sqrt(1 + mu^2)) + (3 * mu^4 * asinh(1 / mu)))

### moment equations
#Mtheta = (NoOfBlades / 2 * Ka  * RotorRadius) * 
#         (-(A3 + a^2*A1)*dtheta/AngSpeed - dA2*phi + a*dA1*theta)
#Mphi   = (NoOfBlades / 2 * Ka * RotorRadius) * 
#         (-(A3 + a^2*A1)*dphi/AngSpeed + dA2*theta + a*dA1*phi)


m1 = [I_n  0; 
       0  I_n]
# m2 = [ddtheta;
#       ddphi]  # acceleration vector
m3 = [Ctheta -I_x*AngSpeed;
       I_x*AngSpeed Cphi]
# m4 = [dtheta; #velocity vector
#        dphi]
m5 = [Ktheta 0; 
      0 Kphi]
# m6 = [theta;
#       phi]
# m7 = [Mtheta;
#       Mphi]

# m1*m2 + m3*m4 + m5*m6 = m7

# m2 = inv(m1) * (m7 - m3*m4 - m5*m6)  #acceleration vector, inv(m1) means inverse of m1


q = (NoOfBlades / 2) * Ka * RotorRadius

C_aero = [ -q*(A3 + a^2*A1)/AngSpeed    0;
            0                           -q*(A3 + a^2*A1)/AngSpeed ]

K_aero = [  q*(a*dA1)    -q*dA2;
            q*dA2         q*(a*dA1) ]

C_total = m3 - C_aero
K_total = m5 - K_aero

I_mat = [1.0 0.0; 0.0 1.0]
Z_mat = [0.0 0.0; 0.0 0.0]

top_half    = [Z_mat  I_mat]
bottom_half = [-inv(m1)*K_total  -inv(m1)*C_total]

A = [top_half; bottom_half]

using LinearAlgebra
sys_eigenvalues = eigen(A).values
#negative is stable, positive is whirl flutter
display(sys_eigenvalues)
