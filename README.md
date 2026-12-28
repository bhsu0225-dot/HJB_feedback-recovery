# Value Approximation and Feedback Recovery for Fully Controlled Hamilton–Jacobi–Bellman Equations
MATLAB experiments accompanying the manuscript by **Bihao Su and Haibian Xie**, School of Mathematics and Statistics, Hainan University.

How much does an accurate value function tell us about the feedback we recover from it? The experiments distinguish three questions:
1. **Value accuracy.** How close is the computed value $\widehat V(t,x)$ to $V(t,x)$?
2. **Near-optimality.** How much extra cost $J(t,x;\widehat\alpha)-V(t,x)$ do we incur when we implement the policy?
3. **Feedback recovery.** At a fixed $(t,x)$, does the computed control approach the set of optimal controls?

The manuscript gives a counterexample in which the value error and excess cost both tend to zero, yet the control fails to converge at a point with a unique minimizer. When the control affects the drift and diffusion, minimizing the Hamiltonian generally requires both the gradient and the Hessian of the value function. For uniformly parabolic equations on the circle, the manuscript gives joint refinement conditions under which these derivatives converge. As the minimization tolerance vanishes, the distance to the minimizing set then converges to zero in probability at each fixed point. A unique minimizer gives convergence of the control itself.
## Quick start

Tested with **MATLAB R2025b** using base MATLAB. No external data or additional toolboxes are required. Set the MATLAB current folder to the repository root, where this README is located. Start with the coupled linear–quadratic problem:

```matlab
addpath('matlab/example1')
example1_convergence()
```

Compare the last row of `matlab/example1/outputs/convergence/convergence.csv` with the [reference run](reference/example1/convergence/convergence.csv). From 160 to 320 steps, the observed orders are **0.998** for the value and **0.997** for the policy. The first row has no coarser grid, so its orders are `NaN`.

To run all six programs in sequence, use [`run_all`](matlab/run_all.m):

```matlab
addpath('matlab')
run_all()
```

**Memory.** Run the examples sequentially. During joint refinement in Example 2, the two reference histories alone occupy about **6.9 GB** in double precision, before MATLAB and temporary arrays. You can inspect the [reference results](reference/) without running the solvers.

## Experiments

Each entry point solves the entire terminal-value problem from $T=2$ back to $t=0$. The two programs for each example run independently. To run one, add its folder to the MATLAB path and call the function by name.

| Example | State / control dimensions | Convergence study | Solutions and error plots |
| :--- | :---: | :--- | :--- |
| 1. Coupled linear–quadratic control | 100 / 100 | [`example1_convergence`](matlab/example1/example1_convergence.m) | [`example1_solution_errors`](matlab/example1/example1_solution_errors.m) |
| 2. Controlled drift and variance | 1000 / 1000 | [`example2_convergence`](matlab/example2/example2_convergence.m) | [`example2_solution_errors`](matlab/example2/example2_solution_errors.m) |
| 3. Double-well control and switching | 1000 / 1000 | [`example3_convergence`](matlab/example3/example3_convergence.m) | [`example3_solution_errors`](matlab/example3/example3_solution_errors.m) |

Example 1 uses Euler time stepping for the coupled Riccati system and an `ode113` reference. Examples 2 and 3 use exact additive separation: Example 2 advances 1,000 distinct scalar equations; Example 3 advances eight classes, each repeated over 125 coordinates. These computations do not establish a method for arbitrary coupled 1,000-dimensional diffusions.

In the particle runs, [Example 2](matlab/example2/e2_particles.m) and [Example 3](matlab/example3/e3_solve.m) fit the right-hand side of the HJB equation in a Fourier basis by regularized least squares. Each time step has three Runge–Kutta stages, each with a fresh sample. The [feedback angles](matlab/example2/e2_policy.m) and [double-well minimizers](matlab/example3/e3_minimum.m) are computed from spatial derivatives of the resulting approximation.

### Example 2: How much does more frequent observation reduce cost?

The [closed-loop simulation](matlab/example2/e2_closed_loop.m) keeps the fitted policy fixed and changes how often the state is observed. Between observations, the control is held constant. All seven decision grids use the same 96 antithetic pairs of Brownian paths.

![Estimated cost relative to the numerical reference and paired cost differences](reference/example2/solution_errors/closed_loop.png)

As the number of decisions increases from 200 to 800, the [estimated cost minus the numerical reference value](reference/example2/solution_errors/held_policy.csv) falls from $7.596\times10^{-4}$ to $1.888\times10^{-4}$. The number of HJB time steps stays at 2,400. The [paired cost differences](reference/example2/solution_errors/paired_gains.csv) compare two implemented policies directly, without subtracting a reference value.

### Example 3: Why can a random sample miss a policy error?

A small displacement of a switching point can cause two policies to choose opposite wells on a narrow interval. Within that interval their controls differ by about two, even though the two minima have almost equal costs.

![Displaced switching points and the difference between integrated and sampled policy errors](reference/example3/convergence/switches.png)

At 800 time steps, neither of the two independent samples of 16,384 full states detected a disagreement in the choice of well. The first sample gave a policy RMS error of $4.603\times10^{-10}$. [Splitting the integral at the switches of both policies](matlab/example3/e3_split_rms.m) gave $1.970\times10^{-4}$ against the same 25,600-step reference. Compare `policy_rms` and `integrated_policy_rms` in the [time study](reference/example3/convergence/time_convergence.csv).

## Reproducing the results

- **Time refinement.** In Examples 2 and 3, the time studies fix the Fourier degree and midpoint quadrature rule. Their orders describe the time discretization of the projected equations. The solution programs instead draw fresh particles at each Runge–Kutta stage. Example 2 also reports a separate [joint refinement study](reference/example2/convergence/joint_derivatives.csv) for the value and its first two spatial derivatives.
- **Test states.** The time studies reuse the same states across resolutions and repeat the comparison on an independent sample. The solution programs use 4,096 further full-dimensional states. One-dimensional slices illustrate the solutions; they are not used for the reported orders.
- **Files.** Settings and random seeds appear near the start of the entry functions. Reruns replace files in `matlab/exampleN/outputs/convergence/` or `matlab/exampleN/outputs/solution_errors/`. CSV files contain the comparisons, MAT files store named arrays, and figures are written as PDF and PNG. The [reference directory](reference/) keeps the original CSV and PNG files separate. Timings and the last few digits can vary across machines.

## Citation and contact

Haibian Xie and Bihao Su. *Value Approximation and Feedback Recovery for Fully Controlled Hamilton–Jacobi–Bellman Equations*. Manuscript.

Corresponding author: [Bihao Su](mailto:bihaosu@hainanu.edu.cn).
