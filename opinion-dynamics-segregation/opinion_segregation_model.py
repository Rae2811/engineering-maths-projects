import copy
from argparse import ArgumentParser, BooleanOptionalAction

import matplotlib.cm as cm
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
import random


plt.ion()

GRID_SIZE = (10,10)
FRACTION_EMPTY = 0.1
NUM_STEPS = 50
STEPS_PER_PLOT = 1
DELAY_PER_PLOT = 1 / 12

# Similarity threshold is D in the brief.
SIMILARITY_THRESHOLD = 0.2
# Segregation threshold is T_segregation in the brief
SEGREGATION_THRESHOLD = 0.5
# Consensus threshold is T_consensus in the brief
CONSENSUS_THRESHOLD = 0.3 #np.clip(2 * SIMILARITY_THRESHOLD, 0, 1)
# Consensus weight is "alpha" in the brief
CONSENSUS_WEIGHT = 0.5
# empty point represented by value of 0 exactly
EMPTY = 0



PARAMS = dict()
"""Dictionary to store DEFAULT parameters — these may later be replaced by values read from the command line"""
PARAMS["num_steps"] = NUM_STEPS
PARAMS["grid_size"] = GRID_SIZE
PARAMS["fraction_empty"] = FRACTION_EMPTY
PARAMS["steps_per_plot"] = STEPS_PER_PLOT
PARAMS["delay_per_plot"] = DELAY_PER_PLOT
PARAMS["use_consensus"] = True
PARAMS["use_segregation"] = True
PARAMS["use_floodfill"] = True
PARAMS["similarity_threshold"] = SIMILARITY_THRESHOLD
PARAMS["segregation_threshold"] = SEGREGATION_THRESHOLD
PARAMS["consensus_threshold"] = CONSENSUS_THRESHOLD
PARAMS["consensus_weight"] = CONSENSUS_WEIGHT
PARAMS["filename"] = None
PARAMS["outfile"] = None


def load_grid_from_file(filename):
    """
    This function loads a grid of values from a file.

    :param filename: string representing the file path of the grid to be loaded.
    """

    grid = []

    with open(filename, "r") as f:
        for line_count, line in enumerate(f):
            values = line.split(",")
            grid.append([float(val) for val in values])

    return np.array(grid)


def write_grid_to_file(grid, filename):

    np.savetxt(filename, grid, delimiter=",", fmt="%.2f")


def plot_grid(ax, grid, delay=0):
    cmap = cm.get_cmap("plasma") 
    cmap = ListedColormap(cmap(np.linspace(0,1,1000)))
    cmap.set_under("black") # we just set the background as like black so like whatever (using vmin)
                              # is not filled will just be black instead of assigning "empty black cells"

    ax.clear()                          
    ax.imshow(grid, cmap=cmap, vmin=1e-8, vmax=1)
    ax.set_xticks([]) 
    ax.set_yticks([])


    if delay > 0:
        plt.pause(delay)
    else:
        plt.show()


def make_random_grid(params):
    grid_size = params["grid_size"]
    fraction_empty = params["fraction_empty"]

    grid = np.random.random(grid_size)

    total_cells = grid.size

    #find number of empty cells and then randomly choose what cells to be empty
    num_empty = int(fraction_empty * total_cells)
    empty_indices = np.random.choice(total_cells, num_empty, replace=False)

    grid_flat = grid.flatten()
    grid_flat[empty_indices] = 0

    grid = grid_flat.reshape(grid_size)

    return grid


def consensus_update(grid, params):

    grid_updated = grid.copy()

    rows, cols = grid.shape
    alpha = params["consensus_weight"]
    threshold = params["consensus_threshold"]

    for i in range(rows):
        for j in range(cols):

            if grid[i, j] == 0:
                continue

            for di in [-1, 0, 1]:
                for dj in [-1, 0, 1]:
                    if di == 0 and dj == 0:
                        continue
                    
                    ni = (i + di) % rows
                    nj = (j + dj) % cols

                    if grid[ni, nj] == 0:
                        continue

                    diff = abs(grid[i, j] - grid[ni, nj])
                    
                    if diff < threshold:
                        o1 = grid[i, j]
                        o2 = grid[ni, nj]
                    
                        grid_updated[i, j] = o1 + alpha * (o2 - o1)
                        grid_updated[ni, nj] = o2 + alpha * (o1 - o2)

    return grid_updated


def segregation_update(grid, params):

    grid_updated = grid.copy()

    rows, cols = grid.shape
    similarity_threshold = params["similarity_threshold"]
    segregation_threshold = params["segregation_threshold"]

    empty_positions = list(zip(*np.where(grid == 0)))

    for i in range(rows):
        for j in range(cols):

            if grid[i, j] == 0:
                continue

            neighbors = [ 
                ((i-1) % rows, (j-1) % cols),  # top left
                ((i-1) % rows, j),             # top middle
                ((i-1) % rows, (j+1) % cols),  # top right
                (i, (j-1) % cols),             # left middle
                (i, (j+1) % cols),             # right midle
                ((i+1) % rows, (j-1) % cols),  # bottom left
                ((i+1) % rows, j),             # bottom middlelh
                ((i+1) % rows, (j+1) % cols)   # bottom right 
                ]

            similar = 0
            total = 0

            for ni, nj in neighbors:

                if grid[ni, nj] == 0:
                    continue

                total += 1

                if abs(grid[i, j] - grid[ni, nj]) <= similarity_threshold:
                    similar += 1

            if total == 0:
                continue

            similarity = similar / total

            if similarity < segregation_threshold and len(empty_positions) > 0:


                #new_pos = empty_positions.pop(0) # move to a new space (but empty)
                #it seems like theres some sort of bias when i run this? most of the black
                #empty squares at the the bottom, so it makes me thinks theres bias?
                #when i randomnised it, it fixed it, i'm not sure what caused the issue though
                new_pos = empty_positions.pop(random.randrange(len(empty_positions)))
                grid_updated[new_pos] = grid[i, j]
                grid_updated[i, j] = 0
                empty_positions.append((i, j))
                

    return grid_updated


def update(grid, params):
    """Apply one timesteps worth of updates to the grid.

    :param grid: A NumPy ndarray representing a grid of values in the range (0, 1).
    :param params: A dictionary storing all model parameters.
    """

    if params["use_consensus"]:
        grid = consensus_update(grid, params)

    if params["use_segregation"]:
        grid = segregation_update(grid, params)

    return grid


def calculate_mean_similarity(grid, params):

    rows, cols = grid.shape
    similarity_threshold = params["similarity_threshold"]

    similarities = []

    for i in range(rows):
        for j in range(cols):

            if grid[i, j] == 0:
                continue

            neighbors = [ 
                ((i-1) % rows, (j-1) % cols),  # top left
                ((i-1) % rows, j),             # top middle
                ((i-1) % rows, (j+1) % cols),  # top right
                (i, (j-1) % cols),             # left middle
                (i, (j+1) % cols),             # right midle
                ((i+1) % rows, (j-1) % cols),  # bottom left
                ((i+1) % rows, j),             # bottom middle
                ((i+1) % rows, (j+1) % cols)   # bottom right 
                ]

            similar = 0
            total = 0

            for ni, nj in neighbors:

                if grid[ni, nj] == 0:
                    continue

                total += 1

                if abs(grid[i, j] - grid[ni, nj]) <= similarity_threshold:
                    similar += 1

            if total > 0:
                similarities.append(similar / total)

    if len(similarities) == 0:
        return 0.0

    return float(np.mean(similarities))

def flood_fill(grid, visited, i, j, params):
    rows, cols = grid.shape
    similarity_threshold = params["similarity_threshold"]

    stack = [(i, j)]
    visited[i, j] = True
    size = 1

    while stack:
        ci, cj = stack.pop()

        for di in [-1, 0, 1]:
            for dj in [-1, 0, 1]:

                if di == 0 and dj == 0:
                    continue

                ni = (ci + di) % rows
                nj = (cj + dj) % cols

                if visited[ni, nj]:
                    continue

                if grid[ni, nj] == 0:
                    continue

                if abs(grid[ci, cj] - grid[ni, nj]) <= similarity_threshold:
                    visited[ni, nj] = True
                    stack.append((ni, nj))
                    size += 1

    return size

def find_clusters(grid, params):

    rows, cols = grid.shape
    visited = np.zeros_like(grid, dtype=bool)
    clusters = []

    for i in range(rows):
        for j in range(cols):

            if visited[i, j]:
                continue

            if grid[i, j] == 0:
                continue

            cluster_size = flood_fill(grid, visited, i, j, params)
            clusters.append(cluster_size)

    return clusters

# TEST FUNCTIONS — BELOW #####################################################


def test_make_random_grid():
    params = copy.deepcopy(PARAMS)

    params["grid_size"] = (3, 3)
    params["fraction_empty"] = 0
    grid = make_random_grid(params)

    assert isinstance(grid, (np.ndarray)), "Error: grid is not numpy array"
    assert np.shape(grid) == params["grid_size"], "Grid shape doesn't match"

    params["grid_size"] = (20, 10)
    params["fraction_empty"] = 0
    grid = make_random_grid(params)

    assert isinstance(grid, (np.ndarray)), "Error: grid is not numpy array"
    assert np.shape(grid) == params["grid_size"], "Grid shape doesn't match"

    params["grid_size"] = (10, 10)
    params["fraction_empty"] = 0
    grid = make_random_grid(params)

    any_are_zero = np.equal(grid, 0).any()
    assert (
        not any_are_zero
    ), "Grid with fraction_empty of 0 should have no zeros"

    params["grid_size"] = (10, 10)
    params["fraction_empty"] = 1
    grid = make_random_grid(params)

    all_are_zero = np.equal(grid, 0).all()
    assert all_are_zero, "Grid with fraction_empty of 1 should be all zeros"

    params["grid_size"] = (10, 10)
    params["fraction_empty"] = 0.5
    grid = make_random_grid(params)

    zero_count = np.equal(grid, 0).sum()
    expected_zero_count = params["fraction_empty"] * np.size(grid)
    assert (
        abs(zero_count - expected_zero_count) < 5
    ), f"Grid with fraction_empty = 0.5 should have close to 50 zeros, got zero_count = {zero_count}."


def test_consensus_update():
    params = copy.deepcopy(PARAMS)

    shape_3x3 = (3, 3)
    params["grid_size"] = shape_3x3
    grid = 0.4 * np.ones(shape_3x3)
    updated_grid = consensus_update(grid, params)
    zero_count = np.equal(updated_grid, 0).sum()

    assert np.array_equal(
        np.shape(updated_grid), shape_3x3
    ), "Consensus update should not change grid size"
    assert np.array_equal(
        grid, updated_grid
    ), "Grid with all values the same should not be changed"
    assert (
        zero_count == 0
    ), "Consensus update should not change number of zero cells"

    params["consensus_weight"] = 0.5
    params["grid_size"] = shape_3x3
    grid = np.array([[0.4, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.6]])
    updated_grid = consensus_update(grid, params)
    zero_count = np.equal(updated_grid, 0).sum()

    assert np.array_equal(
        np.shape(updated_grid), shape_3x3
    ), "Consensus update should not change grid size"
    assert (
        zero_count == 7
    ), "Consensus update should not change number of zero cells"
    assert (
        updated_grid[0, 0] == 0.5
    ), "Cell (0, 0) should equal 0.5 after update with weight of 0.5 — do you have circular boundary conditions?"
    assert (
        updated_grid[2, 2] == 0.5
    ), "Cell (2, 2) should equal 0.5 after update with weight of 0.5 — do you have circular boundary conditions?"


def test_segregation_update():
    params = copy.deepcopy(PARAMS)

    shape_3x3 = (3, 3)
    params["grid_size"] = shape_3x3
    grid = np.array([[0.4, 0.0, 0.0], [0.0, 0.4, 0.0], [0.0, 0.0, 0.0]])
    updated_grid = segregation_update(grid, params)
    zero_count = np.equal(updated_grid, 0).sum()

    assert np.array_equal(
        np.shape(updated_grid), shape_3x3
    ), "Segregation update should not change grid size"
    assert (
        zero_count == 7
    ), "Segregation update should not change number of zero cells"
    assert (
        updated_grid[0, 0] == 0.4
    ), "Cell (0, 0) should equal 0.4 after segregation update"
    assert (
        updated_grid[1, 1] == 0.4
    ), "Cell (1, 1) should equal 0.4 after segregation update"

    params["segregation_threshold"] = 1.0
    grid = np.array([[0.1, 0.0, 0.0], [0.0, 0.9, 0.0], [0.0, 0.0, 0.0]])
    updated_grid = segregation_update(grid, params)
    zero_count = np.equal(updated_grid, 0).sum()

    assert np.array_equal(
        np.shape(updated_grid), shape_3x3
    ), "Segregation update should not change grid size"
    assert (
        zero_count == 7
    ), "Segregation update should not change number of zero cells"
    assert (
        updated_grid[0, 0] != 0.1
    ), "Cell (0, 0) should not equal 0.1 after a segregation update"
    assert updated_grid[1, 1] != 0.9, "Cell (1, 1) should not equal 0.9"

    # You may wish to add additional tests to confirm your segregation update is working.


def test_calculate_mean_similarity():
    params = copy.deepcopy(PARAMS)

    grid = np.array([[0.1, 0.1, 0.1], [0.1, 0.1, 0.1], [0.1, 0.1, 0.1]])

    mean_similarity = calculate_mean_similarity(grid, params)
    assert (
        calculate_mean_similarity(grid, params) == 1.0
    ), "Mean similarity should be 1.0, but is actually {mean_similarity}"

    grid = np.array([[0.0, 0.1, 0.0], [0.1, 0.1, 0.1], [0.0, 0.1, 0.0]])

    mean_similarity = calculate_mean_similarity(grid, params)
    assert (
        calculate_mean_similarity(grid, params) == 1.0
    ), "Mean similarity should be 1.0, but is actually {mean_similarity}"

    params["similarity_threshold"] = 0.5
    grid = np.array([[0.0, 0.1, 0.0], [0.1, 0.9, 0.1], [0.0, 0.1, 0.0]])

    mean_similarity = calculate_mean_similarity(grid, params)
    assert (
        mean_similarity == 0.6
    ), "Mean similarity should be 0.5625, but is actually {mean_similarity}"

    params["similarity_threshold"] = 0.01
    grid = np.array([[0.0, 0.2, 0.0], [0.3, 0.4, 0.5], [0.0, 0.6, 0.0]])

    mean_similarity = calculate_mean_similarity(grid, params)
    assert (
        mean_similarity == 0.0
    ), "Mean similarity should be 0.0, but is actually {mean_similarity}"


def run_model_tests():
    test_make_random_grid()
    print("Make random grid tests passed")
    test_consensus_update()
    print("Consensus update tests passed")
    test_segregation_update()
    print("Segregation update tests passed")
    test_calculate_mean_similarity()
    print("Calculate mean similarity tests passed")
    print("All tests passed — well done!")


def run_floodfill_tests():

    params = copy.deepcopy(PARAMS)

    grid = np.array([
        [0.1, 0.1, 0.0],
        [0.1, 0.9, 0.9],
        [0.0, 0.9, 0.9]
    ])

    clusters = find_clusters(grid, params)

    assert len(clusters) == 2 


# FUNCTIONS FOR RUNNING CODE — BELOW #########################################


def get_parameters(params):
    params = copy.deepcopy(PARAMS)  # DO NOT overwrite default PARAMS

    parser = ArgumentParser(
        description=" Individual Programming Project for CPA 2025/26"
    )
    parser.add_argument(
        "--consensus",
        action=BooleanOptionalAction,
        default=PARAMS["use_consensus"],
    )
    parser.add_argument(
        "--segregation",
        action=BooleanOptionalAction,
        default=PARAMS["use_segregation"],
    )
    parser.add_argument(
        "--floodfill",
        action=BooleanOptionalAction,
        default=PARAMS["use_floodfill"],
    )
    parser.add_argument("--test_model", action="store_true")
    parser.add_argument("--test_floodfill", action="store_true")
    parser.add_argument("-num_steps", type=int)
    parser.add_argument("-steps_per_plot", type=int)
    parser.add_argument("-delay_per_plot", type=float)
    parser.add_argument("-grid_size", nargs=2, type=int)
    parser.add_argument("-similarity_threshold", type=float)
    parser.add_argument("-segregation_threshold", type=float)
    parser.add_argument("-consensus_threshold", type=float)
    parser.add_argument("-consensus_weight", type=float)
    parser.add_argument("-file", type=str)
    parser.add_argument("-outfile", type=str)

    args = parser.parse_args()

    params["use_consensus"] = args.consensus
    params["use_segregation"] = args.segregation
    params["use_floodfill"] = args.floodfill

    if args.test_model:
        run_model_tests()

    if args.test_floodfill:
        run_floodfill_tests()

    if args.num_steps:
        params["num_steps"] = args.num_steps

    if args.steps_per_plot:
        params["steps_per_plot"] = args.steps_per_plot

    if args.delay_per_plot:
        params["delay_per_plot"] = args.delay_per_plot

    if args.grid_size:
        params["grid_size"] = args.grid_size

    if args.similarity_threshold:
        if 0 <= args.similarity_threshold <= 1:
            params["similarity_threshold"] = args.similarity_threshold
        else:
            print("Error: similarity threshold must be between 0 and 1")
            exit()

    if args.segregation_threshold:
        if 0 <= args.segregation_threshold <= 1:
            params["segregation_threshold"] = args.segregation_threshold
        else:
            print("Error: segregation threshold must be between 0 and 1")
            exit()

    if args.consensus_threshold:
        if args.consensus_threshold >= 0 and args.consensus_threshold <= 1:
            params["consensus_threshold"] = args.consensus_threshold
        else:
            print("Error: consensus threshold must be between 0 and 1")
            exit()

    if args.consensus_weight:
        if args.consensus_weight >= 0 and args.consensus_weight <= 1:
            params["consensus_weight"] = args.consensus_weight
        else:
            print("Error: consensus weight must be between 0 and 1")
            exit()

    if args.file:
        params["filename"] = args.file

    if args.outfile:
        params["outfile"] = args.outfile

    return params


def main(params):
    # Either load a grid file or generate a grid randomly.
    if params["filename"]:
        grid = load_grid_from_file(params["filename"])
        # Edit the lines below to update the parameter settings.
        grid_size = np.shape(grid)
        params["grid_size"] = grid_size
        params["fraction_empty"] = np.mean(grid==0)
        print("Grid of size ", grid_size, " loaded from file")
    else:
        grid_size = params["grid_size"]
        grid = make_random_grid(params)
        print("Created grid of size", grid_size)

    # Create a figure and plot the initial grid
    fig = plt.figure()
    ax = fig.add_subplot(121)
    plot_grid(ax, grid, 1)
    ax.set_title("Initial grid")

    # Update model repeatedly
    print("Running model updates")
    ax2 = fig.add_subplot(122)
    for i in range(params["num_steps"]):
        grid = update(grid, params)
        # Only show every nth (n = 1 by default) update.
        if i % params["steps_per_plot"] == 0:
            plot_grid(ax2, grid, params["delay_per_plot"])
            ax2.set_title("Updated grid")
            print("Simulated upto step: ", i)

    print("Simulation complete after ", i, " steps")

    mean_similarity = calculate_mean_similarity(grid, params)
    print("Mean similarity is", mean_similarity)

    if params["outfile"]:
        write_grid_to_file(grid, params["outfile"])
        print("Output grid written to ", params["outfile"])

    plot_grid(ax2, grid, 0)
    ax2.set_title("Final grid")
    return grid


if __name__ == "__main__":
    params = get_parameters(PARAMS)
    main(params)
    run_model_tests()
    run_floodfill_tests()

