import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import fsolve

initial_shock = 5
threshold = 10000

n_cars_range = np.linspace(10, 900, 500)
gammas_range = np.linspace(0.95, 1.45, 500)
Z = np.zeros((len(gammas_range), len(n_cars_range)))

for i, g in enumerate(gammas_range):
    if abs(g - 1.0) < 1e-4:
        sn_values = initial_shock * n_cars_range
    else:
        sn_values = initial_shock * (g**n_cars_range - 1) / (g - 1)
    Z[i, :] = np.log10(sn_values + 1)

def find_boundary_gamma(n):
    def func(g):
        if abs(g - 1.0) < 1e-7:
            return initial_shock * n - threshold
        return initial_shock * (g**n - 1) / (g - 1) - threshold
    return fsolve(func, 1.1)[0]

boundary_line = [find_boundary_gamma(n) for n in n_cars_range]

fig, ax = plt.subplots(figsize=(12, 8))
im = ax.imshow(Z, aspect='auto', origin='lower',
                extent=[n_cars_range.min(), n_cars_range.max(), gammas_range.min(), gammas_range.max()],
                cmap='magma')

fig.colorbar(im, label='Logarithmic Energy Debt ($log_{10} S_n$)')
ax.set_xlabel('Volume (Vehicles passing through the bottleneck)')
ax.set_ylabel('Panic Factor ($\gamma$)')
ax.set_title('M32 Stability Boundary: The "Cliff Edge" of Phantom Jams')

ax.plot(n_cars_range, boundary_line, color='cyan', linestyle='-', linewidth=2, 
        label='Stability Boundary ($S_n = 10,000$)')

ax.fill_between(n_cars_range, 0.95, boundary_line, color='cyan', alpha=0.1)
ax.text(100, 1.05, 'SAFE ZONE', color='cyan', fontweight='bold', fontsize=12)
ax.text(600, 1.35, 'DANGER ZONE', color='red', fontweight='bold', fontsize=12)

ax.legend(loc='upper right')
plt.show()