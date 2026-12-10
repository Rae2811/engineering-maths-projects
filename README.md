# Engineering Mathematics Projects

Coursework and research code by **Rae Huan** (MEng Engineering Mathematics, University of Bristol). All projects were created in 2026 (the research work between May and July). Each project's README says when and why it was made. Python and Julia, covering machine learning, simulation, optimisation and nonlinear dynamics.

| Project | Summary | Tools |
|---|---|---|
| [handwriting-classification](handwriting-classification) | Classifying handwritten "8" vs "S" on a self-collected dataset of 600 images. Compares bagged decision trees, SVC and k-NN, then denoises with PCA and ridge regression. | Python, scikit-learn, NumPy |
| [phantom-traffic-simulation](phantom-traffic-simulation) | Agent-based traffic model (Intelligent Driver Model, 50 vehicles, calm / distracted / rushing drivers) showing how a brief braking event grows into a stop-and-go jam. | Python, NumPy, Matplotlib |
| [opinion-dynamics-segregation](opinion-dynamics-segregation) | Grid-based consensus and segregation model with flood-fill cluster detection, using only NumPy, Matplotlib and the standard library. Also a 1D cellular automaton. | Python, NumPy, Matplotlib |
| [propeller-bifurcation-julia](propeller-bifurcation-julia) | Research assistant work: Julia framework for bifurcation and whirl-flutter analysis of propellers. | Julia |
| [mdm1-modelling](mdm1-modelling) | Mathematical modelling projects: single-lane bridge traffic strategies and a thermal (heating) model. | Python |

Each folder has its own README. Scripts are standalone; install dependencies with `pip install numpy scipy matplotlib scikit-learn` (plus `torch` for the substrate notebooks). Julia code needs `Plots`, `LaTeXStrings` and `LinearAlgebra`.
