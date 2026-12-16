# Exact Finite-Probe Noise Thresholds and Odd-Site Multipartite Simulation Gaps for Local Classical-Gravity Discriminators

**PC-000004 · Observable and discriminator.** How little momentum noise can a classical simulation add while reproducing a calibrated impulse? For three equal masses in an equilateral triangle, the answer depends on which parties may act jointly.

| Model | Minimum mean excess momentum variance in units of $\hbar Gm^2\tau/d^3$ |
|---|---:|
| Ideal coherent gravitational shear | $0$ |
| A separate two-group simulation for every split, same target | $4/3$ |
| One simulation local at all three sites | $\sqrt{2}$ |

Here $d$ is the side length, $m$ the mass and $\tau$ the duration of a frozen-position, quadratic Newtonian pulse normal to the plane. The measured quantity is $\operatorname{tr}(N)/n$, with $N=\operatorname{Cov}(p-Kx)-(\hbar/2)^2S^{-1}$ after checking the joint calibration in (1). A value below a threshold excludes the corresponding simulation class. The full covariance carries more information than this scalar.

## Results

[Proofs, protocols and prior work](PROOF.md) give three linked results:

1. A fully separable realization of one finite product probe's output moments exists exactly when the specified Gaussian shear with added noise admits a one-round local implementation on every input.
2. Each positive definite weight, including correlated weights, selects a unique minimizing noise matrix. A tilted variance witness independently gives the sharp lower bound.
3. For equal cross gains, the ratio of the all-cut minimum to the sitewise minimum is $\sqrt{1-1/n^2}$ for odd $n\ge3$ and one for even $n$.

This is a conditional low-energy discriminator. Constructing a full quantum theory of gravity recovering four-dimensional classical general relativity and flat-space matter quantum field theory remains open.

## Offline reproduction

Use Python 3.13 with SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.9.4 and Clarabel 0.11.1 installed in the selected interpreter. From this directory run:

```sh
python3 -I certify_quantum_gravity.py
shasum -a 256 -c SHA256SUMS
```

The verifier writes [sorted JSON](results/certificate.json) and prints `ALL CHECKS PASSED`. The digest checks exact reproduction in the reference environment; numerical libraries can affect the last digits.

- Exact algebra checks the channel kernel, Schur elimination, optimizer, witness, Newtonian derivatives, two-group protocol, limiting cases and parity through 15 sites.
- Unrestricted semidefinite programs impose all 3, 7, 15 and 31 inequivalent signed partial-transpose constraints for 3–6 sites. Both these and a separate permutation-averaged cone solve must match (4) within $10^{-10}$.
- Twenty-five seeded optimizations use local uncertainty cones directly in (1), including isolated sites. Scaled objective errors and feasibility deficits must be below $10^{-8}$.
- Site-coordinate reconstruction checks all 56 cuts for each gain sign. Direct quadrature checks 32 kernel elements to absolute error below $10^{-14}$.

The analytic protocols establish attainment; the numerical margins record solver precision.
