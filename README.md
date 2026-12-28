# Value Approximation and Feedback Recovery for Fully Controlled Hamilton–Jacobi–Bellman Equations


This repository contains the MATLAB programs accompanying the paper *Value Approximation and Feedback Recovery for Fully Controlled Hamilton–Jacobi–Bellman Equations*, by Bihao Su and Haibian Xie.

The programs solve finite-horizon Hamilton–Jacobi–Bellman (HJB) equations and recover feedback controls by minimizing the Hamiltonian. The examples include a coupled linear–quadratic problem, a periodic diffusion with controlled drift and variance, and a nonconvex problem in which the minimizing control switches between two wells.

The first example uses a matrix Riccati equation. The other two use Fourier expansions and a three-stage Runge–Kutta method. Their 1,000-dimensional value functions are exactly additive, so the programs advance scalar HJB equations and assemble the full value and feedback from the coordinate solutions.

## Requirements

- MATLAB with support for implicit array expansion, `tiledlayout`, and `exportgraphics`. The programs were tested with MATLAB R2025b.
- Sufficient memory for the reference solutions in Example 2. The two arrays of Fourier coefficients stored by `e2_joint.m` together occupy about 6.9 GB in double precision, in addition to MATLAB and temporary arrays.

No external datasets, third-party numerical packages, or additional MATLAB toolboxes are required.

## Files and numerical examples

Each example has two independent programs, one for convergence studies and one for numerical solutions and error plots. Keep the helper functions in the same folder as the two programs. All six programs start from the terminal condition at $T=2$ and advance in reverse time $\tau=T-t$ to $t=0$.

### Example 1: a coupled linear–quadratic problem in 100 dimensions

The state and control dimensions are both 100. The dynamics, running cost, and terminal cost are

$$
\begin{aligned}
dX_t &= (AX_t+a+Bu_t)\,dt+\Sigma\,dW_t,\\
\ell(x,u) &= \tfrac12 x^\top Qx+q^\top x+\tfrac12 u^\top Ru,\\
g(x) &= \tfrac12 x^\top Sx+s^\top x+0.3.
\end{aligned}
$$

The coefficients are specified in [`e1_data.m`](matlab/example1/e1_data.m). The value function is quadratic and the feedback is affine:

$$
\begin{aligned}
V(t,x)&=\tfrac12 x^\top P(\tau)x+p(\tau)^\top x+c(\tau),\\
\pi(t,x)&=-R^{-1}B^\top\bigl(P(\tau)x+p(\tau)\bigr).
\end{aligned}
$$

- **[`example1_convergence.m`](matlab/example1/example1_convergence.m)** applies explicit Euler to the Riccati system with `N = [20;40;80;160;320]`. It compares the values and all 100 control components at $t=0$ with an `ode113` reference and plots a first-order reference line.
- **[`example1_solution_errors.m`](matlab/example1/example1_solution_errors.m)** uses 320 steps. It plots the value and first control component along $x=z\zeta$, where $\zeta$ is the normalized vector with entries $\sin(i\pi/100)$. It also plots the errors on this slice over time and reports the relative errors on 4,096 Gaussian states at every time level.

The quadratic representation is exact. The reference coefficients are computed numerically with relative tolerance $2\times10^{-12}$.

### Example 2: feedback angles and the cost of discrete observations

The state is periodic in each of the $d=1000$ coordinates. The controls are angles in $[-\pi,\pi]$ with the endpoints identified. For coordinate $i$, the dynamics and costs are

$$
\begin{aligned}
dX_i &= \sin u_i\,dt+\sqrt{\beta_i+0.06(1-\cos u_i)}\,dW_i,\\
\ell_i(u)&=\rho_i(1-\cos u),\\
g_i(x)&=A_i\cos x+0.2\sin(2x)-0.1\cos(3x).
\end{aligned}
$$

Both costs are averaged over the coordinates. Write $i-1=100a_i+10b_i+c_i$ in decimal digits. The coefficients in [`e2_model.m`](matlab/example2/e2_model.m) are $\beta_i=0.2+0.01a_i$, $\rho_i=0.8+0.01b_i$, and $A_i=0.5+0.01c_i$.

The programs advance 1,000 distinct scalar equations. If $v_i(\tau,x_i)$ is the value for coordinate $i$ before averaging, then

$$
V(t,x)=\frac1d\sum_{i=1}^d v_i(\tau,x_i),\qquad
\pi_i(t,x)=\operatorname{atan2}\bigl(-\partial_x v_i,\rho_i+0.03\,\partial_{xx}v_i\bigr).
$$

- **[`example2_convergence.m`](matlab/example2/example2_convergence.m)** studies time discretization at a fixed Fourier degree `K = 12` with `Q = 128` midpoint nodes. It doubles the step count from 100 to 1,600 and compares with a 25,600-step reference. It then calls `e2_joint.m` for a separate comparison of the value and its first two spatial derivatives under simultaneous refinement of the Fourier space, time grid, and sample size.
- **[`example2_solution_errors.m`](matlab/example2/example2_solution_errors.m)** computes four particle approximations. It reports errors in the value and feedback angles, estimates the HJB residual, and plots a slice through $x_0=(0.4,\ldots,0.4)$. It uses the last approximation, with $(K,M,N)=(12,640,2400)$, for the closed-loop simulation.

Starting at $x_0$, [`e2_closed_loop.m`](matlab/example2/e2_closed_loop.m) evaluates the feedback at $n=200,300,\ldots,800$ equally spaced decision times and holds each control until the next observation. All seven grids share 96 antithetic pairs of Brownian paths. The program sums increments on nested grids and uses Brownian bridges to sample the path at the remaining observation times.

### Example 3: a nonconvex problem with two potential wells

The state and control dimensions are both 1,000. Coordinate $i$ belongs to class $j=1+((i-1)\bmod 8)$. Each class occurs 125 times. The state is periodic, $|u_i|\leq 1.6$, and

$$
\begin{aligned}
dX_i &= u_i\,dt+\sqrt{0.2+0.04u_i^2}\,dW_i,\\
\ell_j(x,u)&=0.1(1-\cos x)+0.8(u^2-1)^2+0.01j u,\\
g(x)&=0.05\cos x+0.02\sin(2x).
\end{aligned}
$$

The costs are again averaged over the coordinates. Let $p=\partial_x v_j$ and $r=\partial_{xx}v_j$ for the scalar value in class $j$. The feedback is a minimizer of the following problem:

$$
\min_{|u|\leq 1.6}
\left\{0.8u^4+(0.02r-1.6)u^2+(p+0.01j)u+0.8\right\}.
$$

- **[`example3_convergence.m`](matlab/example3/example3_convergence.m)** doubles the step count from 200 to 3,200 at `K = 20` and `Q = 512`. It compares sampled and integrated policy errors against a 25,600-step reference and plots the largest displacement of a switching point for the 800-step solution.
- **[`example3_solution_errors.m`](matlab/example3/example3_solution_errors.m)** uses $(K,M,N)=(20,1536,2800)$. It reports value and policy errors, the frequency with which the numerical and reference policies choose different wells, and the difference between global minimization and 500 projected gradient steps starting from $u=1.05$.

For $p+0.01j\ne 0$, the minimizing control has the opposite sign to $p+0.01j$. [`e3_minimum.m`](matlab/example3/e3_minimum.m) checks the endpoint and uses Newton iteration for an interior minimum, with bisection when the residual test is inconclusive. At a tie it returns the nonpositive minimizer.

## Running the programs

Download the repository and set the MATLAB current folder to the directory containing this README. Add the three example folders to the MATLAB path. To run one experiment, execute the `addpath` line followed by the corresponding function call.

```matlab
addpath('matlab/example1','matlab/example2','matlab/example3')

% Coupled linear–quadratic control
example1_convergence()
example1_solution_errors()

% Feedback angles and closed-loop costs
example2_convergence()
example2_solution_errors()

% Double-well control and switching
example3_convergence()
example3_solution_errors()
```

No other experiment needs to be run first. For an initial check, run `example1_convergence()`. On the last two grids the observed orders are approximately 0.998 for the value and 0.997 for the policy.

To run all six programs in sequence, use

```matlab
addpath('matlab')
run_all()
```

 

## Parameters and implementation details

Most numerical settings are near the beginning of the corresponding program. Model coefficients are given in `e1_data.m`, `e2_model.m`, and `e3_model.m`.

- `d`: state dimension, equal to the control dimension in all three examples. Example 2 requires `d = 1000`. In Example 3, `d` must be a multiple of eight.
- `T`, `N`: terminal time and number of HJB time steps. The step size is $T/N$. Example 1 reads `T` from `e1_data.m`.
- `steps`: HJB step counts in `example2_convergence.m` and `example3_convergence.m`. The analogous vector in Example 1 is `N`. Use successive doublings for the order calculation. Keep 800 in the list for the switch plot in Example 3.
- `K`: Fourier degree in Examples 2 and 3. The real basis has $2K+1$ functions. The terminal expansions require $K\geq 3$ and $K\geq 2$, respectively.
- `Q`: number of midpoint nodes used for deterministic projection in Examples 2 and 3.
- `M`, `lambda`: number of particles per stage and regularization parameter for the least-squares fit. Each Runge–Kutta stage draws a fresh uniform sample, shared across the scalar equations. The default is `lambda = 1e-10`.
- `referenceSteps`: number of time steps in the reference solution for the time studies in Examples 2 and 3. The particle runs use separate numerical references with $(K,N,Q)=(24,4800,160)$ and $(48,10000,768)$, respectively.
- `testCount`: number of full-dimensional test states. In `example1_solution_errors.m` the count is set directly in `randn(4096,d)`.
- `seed`, `validationSeed`, `testSeed`: seeds for test states. `seeds` in Example 2 and `trainingSeed` in Example 3 control the regression samples in the solution programs. `loopSeed` controls the Brownian paths in Example 2.

In `example2_solution_errors.m`, keep `K`, `M`, `N`, and `seeds` as column vectors of equal length. Each row defines one run. Here `steps` specifies the number of decisions, not the HJB time grid. Keep `pairs = 96` and `steps = (200:100:800)'` for the supplied plotting and cost comparison routines.

## Error measurements

All three examples use numerical reference solutions. Each time study uses two independent samples of 16,384 full-dimensional states. Within each sample the test states are fixed across time grids. The solution programs use a separate sample of 4,096 states. These states are standard Gaussian in Example 1 and uniform on $[-\pi,\pi)^d$ in Examples 2 and 3. The one-dimensional slices are used for plotting only.

Example 1 measures the relative Euclidean error of the value vector and the relative Frobenius error of the policy matrix. In Examples 2 and 3, the sampled root-mean-square errors at $t=0$ over $L$ states are

$$
E_V=\left(\frac1L\sum_{k=1}^L
\left|\widehat V(0,x_k)-V_{\rm ref}(0,x_k)\right|^2\right)^{1/2},
\qquad
E_\pi=\left(\frac1{Ld}\sum_{k=1}^L\sum_{i=1}^d
|\delta_{ki}|^2\right)^{1/2}.
$$

Here $\delta_{ki}$ is the difference between the computed and reference controls in component $i$ at state $x_k$. Example 2 wraps the angular difference $z$ to $[-\pi,\pi]$ using $\operatorname{atan2}(\sin z,\cos z)$.

In Example 3, `policy_rms` is the sample error and `policy_rms_away` uses only components with $|p_{\rm ref}+0.01j|\geq 0.01$. A sample can miss a narrow interval on which the two policies choose opposite wells. For the overall policy error, `e3_split_rms.m` splits the integral at the switching points of both policies and reports `integrated_policy_rms`:

$$
E_{\rm int}=\left[
\frac18\sum_{j=1}^8\frac1{2\pi}
\int_{-\pi}^{\pi}
|\widehat\pi_j(0,x)-\pi_{j,\rm ref}(0,x)|^2\,dx
\right]^{1/2}.
$$

The observed order is $\log_2(E_N/E_{2N})$. The first row has `NaN` in the order columns because there is no coarser grid. Examples 2 and 3 use fixed `K` and `Q` for this comparison. The resulting orders apply to the time discretization of the projected equations, not to joint refinement of the particle method.

The closed-loop comparison in Example 2 measures cost rather than control error. The column `gapReference` in [`held_policy.csv`](reference/example2/solution_errors/held_policy.csv) gives $\widehat J_n-V_{\rm ref}(0,x_0)$, where $\widehat J_n$ is the estimated cost of the policy with $n$ decisions. The column `difference` subtracts the coarse cost from the fine cost. [`paired_gains.csv`](reference/example2/solution_errors/paired_gains.csv) uses the reverse sign to report savings. The Hamiltonian differences in Example 3 are evaluated at test states, not along closed-loop trajectories.

## Output files

Each program creates its output folder beside the corresponding `.m` file. The paths below are relative to `matlab/`. All six programs save CSV tables, a MAT file, and figures in PDF and PNG formats.

| Program | Output folder | Main CSV file | MAT file |
| --- | --- | --- | --- |
| `example1_convergence.m` | `example1/outputs/convergence/` | [`convergence.csv`](reference/example1/convergence/convergence.csv) | `convergence.mat` |
| `example1_solution_errors.m` | `example1/outputs/solution_errors/` | [`errors.csv`](reference/example1/solution_errors/errors.csv) | `solution.mat` |
| `example2_convergence.m` | `example2/outputs/convergence/` | [`time_convergence.csv`](reference/example2/convergence/time_convergence.csv) | `convergence_data.mat` |
| `example2_solution_errors.m` | `example2/outputs/solution_errors/` | [`particle_refinement.csv`](reference/example2/solution_errors/particle_refinement.csv) | `solution_error_data.mat` |
| `example3_convergence.m` | `example3/outputs/convergence/` | [`time_convergence.csv`](reference/example3/convergence/time_convergence.csv) | `time_convergence.mat` |
| `example3_solution_errors.m` | `example3/outputs/solution_errors/` | [`solution_errors.csv`](reference/example3/solution_errors/solution_errors.csv) | `solution_errors.mat` |

The [`reference/`](reference/) folder contains the CSV tables and PNG figures from the default runs. Rerunning a program replaces files in its own `outputs/` folder and leaves `reference/` unchanged.
