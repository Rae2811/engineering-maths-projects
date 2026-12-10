import random
import matplotlib.pyplot as plt


def run_bridge_simulation(strategy_name, arrival_rate, bridge_len=100, speed=10):

    sim_duration = 3600  
    arrival_prob = arrival_rate / 3600
    cross_time = int(bridge_len / speed) + 1
    
    queue_n, queue_s = 0, 0
    total_cars = 0
    total_time_waited = 0
    cars_crossed_s = 0
    cars_crossed_n = 0
    bridge_busy_until = 0
    light = "NORTH"
    
    for t in range(sim_duration):
        # random spawning
        if random.random() < arrival_prob: queue_n += 1; total_cars +=1
        if random.random() < arrival_prob: queue_s += 1; total_cars +=1
        

        if strategy_name == "TIMED":
            pass
            # bobbys code

        elif strategy_name == "SENSOR":
            pass
            # arthurs code


        elif strategy_name == "SELF_REG":
            if light == "SOUTH" and queue_n > queue_s + 10:
                light = "RED"
                bridge_busy_until = t + cross_time
            if light == "NORTH" and queue_s > queue_n + 10:
                light = "RED"
                bridge_busy_until = t + cross_time
            if t > bridge_busy_until:
                if queue_n > 0 and light == "NORTH" or light == "RED":
                    light = "NORTH"
                elif queue_s > 0 and light == "SOUTH" or light == "RED":
                    light = "SOUTH"

        # movement calc
        if t >= bridge_busy_until:
            if light == "NORTH" and queue_n > 0:
                queue_n -= 1
                cars_crossed_n += 1
                t += 1 #(1 second space distancing between cars)
                total_time_waited += queue_n + cross_time 
            if light == "SOUTH" and queue_s > 0:
                queue_s -= 1
                cars_crossed_s += 1
                t += 1 #(1 second space distancing between cars)
                total_time_waited += queue_s + cross_time
            

        
        # find total wait time (every second the car is waiting/in q, add to this)

    return total_time_waited / total_cars


# testing each arrival rate from 10-1000 with each step 5
test_rates = range(10, 1000, 5)
results = {"TIMED": [], "SENSOR": [], "SELF_REG": []}

for rate in test_rates:
    for strategy in results.keys():
        # run it 10 times for every rate 100-1000 just to get a good average
        avg = sum(run_bridge_simulation(strategy, rate) for ii in range(10)) / 10
        results[strategy].append(avg)

# plot code
plt.figure(figsize=(10, 6))
for strategy, waits in results.items():
    plt.plot(test_rates, waits, label=strategy, marker='o')

plt.title('performance comparison')
plt.xlabel('cars/hour')
plt.ylabel('average wait time (in seconds)')
plt.legend()
plt.grid(True, linestyle='--', alpha=0.6)
plt.show()
