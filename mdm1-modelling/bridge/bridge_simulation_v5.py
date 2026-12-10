import random
import matplotlib.pyplot as plt
import numpy as np
from collections import deque


def run_bridge_simulation(strategy_name, arrival_rate, bridge_len=100, speed=10):

    sim_duration = 3600  
    arrival_prob = arrival_rate / 3600
    cross_time = int(bridge_len / speed) + 1
    


    queue_n, queue_s = 0, 0
    total_cars = 0
    wait_times_record = []
    cars_crossed_s = 0
    cars_crossed_n = 0
    bridge_busy_until = 0
    light = "RED"
    n_red_time = 0
    s_red_time = 0


    south_approach = deque()
    north_approach = deque()
    approach_distance=100    
    approach_time = approach_distance/speed
    north_red_time=0
    south_red_time=0
    

    CONTENT_WINDOW_MIN = 4
    CONTENT_WINDOW_MAX = 64
    contention_window_north = CONTENT_WINDOW_MIN
    contention_window_south = CONTENT_WINDOW_MIN
    backoff_counter_north = None
    backoff_counter_south = None
    transmission_opportunity_remaining = 0
    MAX_TRANSMISSION_OPPORTUNITY = 50
    MAX_RED_TIME_GUARD = 120
    #collision_count = 0


    for t in range(sim_duration):
        # random spawning
        if random.random() < arrival_prob: queue_n += 1; total_cars +=1
        if random.random() < arrival_prob: queue_s += 1; total_cars +=1
        

        if strategy_name == "RANDOM_RELEASE":

            medium_is_idle = (light == "RED" and t >= bridge_busy_until)

            if light == "NORTH":
                south_red_time += 1
                north_red_time = 0
            elif light == "SOUTH":
                north_red_time += 1
                south_red_time = 0

            # starvation guard to prevent one side waiting too long
            if medium_is_idle:
                if north_red_time >= MAX_RED_TIME_GUARD and queue_n > 0:
                    light = "NORTH"
                    transmission_opportunity_remaining = min(
                        MAX_TRANSMISSION_OPPORTUNITY,
                        max(1, queue_n // 3)
                    )
                    backoff_counter_north = None
                    backoff_counter_south = None
                    contention_window_north = CONTENT_WINDOW_MIN

                elif south_red_time >= MAX_RED_TIME_GUARD and queue_s > 0:
                    light = "SOUTH"
                    transmission_opportunity_remaining = min(
                        MAX_TRANSMISSION_OPPORTUNITY,
                        max(1, queue_s // 3)
                    )
                    backoff_counter_north = None
                    backoff_counter_south = None
                    contention_window_south = CONTENT_WINDOW_MIN

            # contention phase
            if medium_is_idle and light == "RED":

                if queue_n > 0 and queue_s > 0:

                    if backoff_counter_north is None:
                        backoff_counter_north = random.randint(
                            0, contention_window_north - 1
                        )
                    if backoff_counter_south is None:
                        backoff_counter_south = random.randint(
                            0, contention_window_south - 1
                        )

                    backoff_counter_north = max(0, backoff_counter_north - 1)
                    backoff_counter_south = max(0, backoff_counter_south - 1)

                    # collision, both attempt simultaneously
                    if backoff_counter_north == 0 and backoff_counter_south == 0:
                        contention_window_north = min(
                            CONTENT_WINDOW_MAX, contention_window_north * 2
                        )
                        contention_window_south = min(
                            CONTENT_WINDOW_MAX, contention_window_south * 2
                        )
                        backoff_counter_north = None
                        backoff_counter_south = None
                        #collision_count += 1
                        #neither side can cross and collision count goes up

                    # north goes first
                    elif backoff_counter_north == 0:
                        light = "NORTH"
                        transmission_opportunity_remaining = min(
                            MAX_TRANSMISSION_OPPORTUNITY,
                            max(1, queue_n // 3)
                        )
                        contention_window_north = CONTENT_WINDOW_MIN
                        contention_window_south = min(
                            CONTENT_WINDOW_MAX, contention_window_south * 2
                        )
                        backoff_counter_north = None
                        backoff_counter_south = None

                    # south goes first
                    elif backoff_counter_south == 0:
                        light = "SOUTH"
                        transmission_opportunity_remaining = min(
                            MAX_TRANSMISSION_OPPORTUNITY,
                            max(1, queue_s // 3)
                        )
                        contention_window_south = CONTENT_WINDOW_MIN
                        contention_window_north = min(
                            CONTENT_WINDOW_MAX, contention_window_north * 2
                        )
                        backoff_counter_north = None
                        backoff_counter_south = None

                elif queue_n > 0:
                    light = "NORTH"
                    transmission_opportunity_remaining = min(
                        MAX_TRANSMISSION_OPPORTUNITY,
                        max(1, queue_n // 3)
                    )
                    contention_window_north = CONTENT_WINDOW_MIN
                    backoff_counter_north = None
                    backoff_counter_south = None

                elif queue_s > 0:
                    light = "SOUTH"
                    transmission_opportunity_remaining = min(
                        MAX_TRANSMISSION_OPPORTUNITY,
                        max(1, queue_s // 3)
                    )
                    contention_window_south = CONTENT_WINDOW_MIN
                    backoff_counter_north = None
                    backoff_counter_south = None

            # transmission window
            if t >= bridge_busy_until and light in ("NORTH", "SOUTH"):

                if light == "NORTH":
                    if queue_n > 0:
                        transmission_opportunity_remaining -= 1

                    if transmission_opportunity_remaining <= 0 or queue_n == 0:
                        light = "RED"
                        bridge_busy_until = t + cross_time

                elif light == "SOUTH":
                    if queue_s > 0:
                        transmission_opportunity_remaining -= 1

                    if transmission_opportunity_remaining <= 0 or queue_s == 0:
                        light = "RED"
                        bridge_busy_until = t + cross_time

#######################################################

        elif strategy_name == "DEMAND_FAIR":
            MAX_RED_TIME = 90
            SWITCH_THRESHOLD=25
            north_demand = queue_n + len(north_approach)
            south_demand = queue_s + len(south_approach)
            
            if light == "NORTH":
                south_red_time += 1
                north_red_time = 0
            elif light == "SOUTH":
                north_red_time += 1
                south_red_time = 0
            
            new_light = light
            if north_red_time >= MAX_RED_TIME and north_demand > 0:
                new_light = "NORTH"
            elif south_red_time >= MAX_RED_TIME and south_demand > 0:
                new_light = "SOUTH"
            elif north_demand == 0 and south_demand > 0:
                new_light = "SOUTH"
            elif south_demand == 0 and north_demand > 0:
                new_light = "NORTH"
            elif north_demand - south_demand > SWITCH_THRESHOLD:
                new_light = "NORTH"
            elif south_demand - north_demand > SWITCH_THRESHOLD:
                new_light = "SOUTH"

            if new_light != light and light != "RED":
                light = "RED"
                bridge_busy_until = t + cross_time
                
            if t >= bridge_busy_until and light == "RED":
                light = new_light

#######################################################


        elif strategy_name == "DEMAND_EFF":
            SWITCH_THRESHOLD=25
            north_demand = queue_n + len(north_approach)
            south_demand = queue_s + len(south_approach)
            
            if light == "NORTH":
                south_red_time += 1
                north_red_time = 0
            elif light == "SOUTH":
                north_red_time += 1
                south_red_time = 0
            
            new_light = light
            if north_demand == 0 and south_demand > 0:
                new_light = "SOUTH"
            elif south_demand == 0 and north_demand > 0:
                new_light = "NORTH"
            elif north_demand - south_demand > SWITCH_THRESHOLD:
                new_light = "NORTH"
            elif south_demand - north_demand > SWITCH_THRESHOLD:
                new_light = "SOUTH"

            if new_light != light and light != "RED":
                light = "RED"
                bridge_busy_until = t + cross_time
                
            if t >= bridge_busy_until and light == "RED":
                light = new_light

############################################################################

        elif strategy_name == "SELF_REG":
            MAX_RED_TIME = 25
            if light == "SOUTH":
                n_red_time +=1
                s_red_time = 0
            if light == "NORTH":
                s_red_time +=1
                n_red_time = 0
            if light == "NORTH" and (s_red_time > MAX_RED_TIME or queue_s > queue_n + 3):
                light = "RED"
                bridge_busy_until = t + cross_time
            elif light == "SOUTH" and (n_red_time > MAX_RED_TIME or queue_n > queue_s + 3):
                light = "RED"
                bridge_busy_until = t + cross_time
            if t > bridge_busy_until:
                if s_red_time > MAX_RED_TIME and queue_n > 0:
                    light = "NORTH"
                elif n_red_time > MAX_RED_TIME and queue_s > 0:
                    light = "SOUTH"
                elif queue_n > 0 and light == "NORTH" or light == "RED":
                    light = "NORTH"
                elif queue_s > 0 and light == "SOUTH" or light == "RED":
                    light = "SOUTH"

############################################################################

        # movement calc
        if t >= bridge_busy_until:
            if light == "NORTH" and queue_n > 0:
                wait_times_record.append(queue_n + cross_time)
                queue_n -= 1
                cars_crossed_n += 1
                t += 1 #(1 second space distancing between cars)
            if light == "SOUTH" and queue_s > 0:
                wait_times_record.append(queue_s + cross_time)
                queue_s -= 1
                cars_crossed_s += 1
                t += 1 #(1 second space distancing between cars)
                
    if not wait_times_record: return 0, 0, 0
    return np.mean(wait_times_record), np.median(wait_times_record), np.max(wait_times_record)


test_rates = range(10, 1000, 100) # run from 10-1000, 10 times 
num_samples = 10 # monte carlo simulation run how many times
strategies = ["RANDOM_RELEASE", "DEMAND_FAIR", "DEMAND_EFF", "SELF_REG"]
all_means = {s: [] for s in strategies}
all_medians = {s: [] for s in strategies}
all_peaks = {s: [] for s in strategies}

for strategy in strategies:
    for i in range(num_samples):
        m_list, med_list, p_list = [], [], []
        for rate in test_rates:
            m, med, p = run_bridge_simulation(strategy, rate)
            m_list.append(m)
            med_list.append(med)
            p_list.append(p)
        all_means[strategy].append(m_list)
        all_medians[strategy].append(med_list)
        all_peaks[strategy].append(p_list)

# monte carlo plots
fig1, axs1 = plt.subplots(2, 2, figsize=(12, 8))
colors = {"RANDOM_RELEASE": "orange", "DEMAND_FAIR": "green", "DEMAND_EFF": "red", "SELF_REG": "blue"}

for idx, strategy in enumerate(strategies):
    row = idx // 2
    col = idx % 2
    ax = axs1[row, col]
    runs = np.array(all_means[strategy])
    
    for run in runs[::10]:
        ax.plot(test_rates, run, color=colors[strategy], alpha=0.1)
    
    mean_val = np.mean(runs, axis=0)
    ax.plot(test_rates, mean_val, color=colors[strategy], linewidth=3, label=f"Mean {strategy}")
    ax.set_title(f"Monte Carlo Variance: {strategy}")
    ax.set_xlabel("Cars/Hour")
    ax.set_ylabel("Wait Time (s)")
    ax.legend()
    ax.grid(True, alpha=0.3)
fig1.tight_layout()

# comparison graph
fig_comp, ax_comp = plt.subplots(figsize=(10, 6))
for strategy in strategies:
    mean_val = np.mean(all_means[strategy], axis=0)
    ax_comp.plot(test_rates, mean_val, color=colors[strategy], marker='o', label=strategy)

ax_comp.set_title("Strategy Comparison (Mean Averages)")
ax_comp.set_xlabel("Cars/Hour")
ax_comp.set_ylabel("Wait Time (s)")
ax_comp.legend()
ax_comp.grid(True, alpha=0.3)
fig_comp.tight_layout()

# reliaiblity plot
fig2, axs2 = plt.subplots(2, 2, figsize=(12, 8))
for idx, strategy in enumerate(strategies):
    row = idx // 2
    col = idx % 2
    ax = axs2[row, col]
    
    means = np.array(all_means[strategy])
    medians = np.array(all_medians[strategy])
    peaks = np.array(all_peaks[strategy])
    
    # average case over all runs
    avg_median = np.mean(medians, axis=0)
    avg_peak = np.mean(peaks, axis=0)
    
    # worst case, the run with the highest wait time
    worst_run_idx = np.argmax(np.mean(means, axis=1))
    worst_median = medians[worst_run_idx]
    worst_peak = peaks[worst_run_idx]
    
    ax.plot(test_rates, avg_median, color=colors[strategy], lw=2, label="Median (Mean Case)")
    ax.plot(test_rates, avg_peak, '--', color=colors[strategy], alpha=0.6, label="Peak (Mean Case)")
    ax.plot(test_rates, worst_median, color="black", lw=2, label="Median (Worst Case)")
    ax.plot(test_rates, worst_peak, ':', color="black", alpha=0.6, label="Peak (Worst Case)")
    
    ax.set_title(f"Reliability Analysis: {strategy}")
    ax.set_xlabel("Cars/Hour")
    ax.set_ylabel("Wait Time (s)")
    ax.legend(fontsize='x-small')
    ax.grid(True, alpha=0.3)
fig2.tight_layout()

plt.show()