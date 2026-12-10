import numpy as np
import matplotlib.pyplot as plt
import matplotlib.animation as animation


N_CARS = 50
DT = 0.1 
TOTAL_TIME = 60 
WARMUP_TIME = 10.0 #the stable phase
SPARK_TIME = 10.0 
V_TARGET = 15.0 

profiles = {
    'calm': {'tau': 1.1, 'T': 2.0, 'a': 1.5, 'b': 2.0, 's0': 2.0},
    'distracted': {'tau': 2.0, 'T': 2.0, 'a': 1.5, 'b': 2.0, 's0': 2.0},
    'rushing': {'tau': 1.1, 'T': 0.8, 'a': 2.0, 'b': 3.0, 's0': 1.0}
}


p_types = np.random.choice(['calm', 'distracted', 'rushing'], N_CARS, p=[0.80, 0.15, 0.05])

pos = np.zeros(N_CARS)
for i in range(1, N_CARS):
    gap = profiles[p_types[i]]['T'] * V_TARGET + 5 
    pos[i] = pos[i-1] - gap

vel = np.full(N_CARS, V_TARGET)

def get_idm_accel(i, current_pos, current_vel, t):
    p = profiles[p_types[i]]
    
    if i == 0:
        if SPARK_TIME < t < SPARK_TIME + 3.0:
            return -5.0 
        return 0.5 * (V_TARGET - current_vel[i]) 
    
    s = current_pos[i-1] - current_pos[i] 
    dv = current_vel[i-1] - current_vel[i]
    
    s_star = p['s0'] + current_vel[i]*p['T'] + (current_vel[i]*dv)/(2*np.sqrt(p['a']*p['b']))
    accel = p['a'] * (1 - (current_vel[i]/V_TARGET)**4 - (max(0, s_star)/max(0.1, s))**2)
    
    return accel

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 6), gridspec_kw={'height_ratios': [1, 2]})
ax1.set_xlim(-800, 200)
ax1.set_ylim(-1, 1)
ax1.set_title(f"M32 Phantom Jam: Stable (0-10s) -> Perturbation (10s+)")
ax1.set_yticks([])

scat = ax1.scatter(pos, np.zeros(N_CARS), c=vel, cmap='RdYlGn', vmin=0, vmax=V_TARGET, edgecolors='k')
energy_line, = ax2.plot([], [], 'r-', label='System Energy Debt ($S_n$)')
ax2.set_xlim(0, TOTAL_TIME)
ax2.set_ylim(0, 15000)
ax2.set_ylabel("Total Displacement (m)")
ax2.legend()

history_S = []

def animate(frame):
    global pos, vel
    t = frame * DT
    
    
    accels = [get_idm_accel(i, pos, vel, t) for i in range(N_CARS)]
    vel += np.array(accels) * DT
    vel = np.clip(vel, 0, 25) # no reverse
    pos += vel * DT
    
    for i in range(1, N_CARS):
        if pos[i] >= pos[i-1] - 1.5: 
            pos[i] = pos[i-1] - 1.5
            vel[i] = min(vel[i], vel[i-1])

    #calc
    current_S = np.sum(np.abs(V_TARGET - vel)) * DT
    history_S.append(np.sum(history_S[-1:] + [current_S]))

    scat.set_offsets(np.column_stack((pos, np.zeros(N_CARS))))
    scat.set_array(vel)
    energy_line.set_data(np.linspace(0, t, len(history_S)), history_S)
    
    return scat, energy_line

ani = animation.FuncAnimation(fig, animate, frames=int(TOTAL_TIME/DT), interval=20, blit=True)
plt.show()