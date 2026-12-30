# Global Dynamical Scaling for Smoluchowski's Coagulation Equation with the Brownian Kernel

Qian Peng and Peiwei Wu · v1.0.1 · December 30, 2026

[Repository](https://github.com/zxcipo753/brownian-smoluchowski-dynamical-scaling) · [Manuscript](main.tex) · [Citation](CITATION.cff) · [Original preprint archive (v1.0.0)](https://doi.org/10.5281/zenodo.25784465)

For the Brownian kernel $K(x,y)=2+(x/y)^{1/3}+(y/x)^{1/3}$, we prove existence from any nonnegative Radon initial measure of finite positive mass $M$. For **every mass-conserving weak solution** in the stated class, dividing sizes by $1+Mt$ gives narrow convergence of the normalized mass law on $(0,\infty)$ to the same stationary probability law. We assume neither smoothness nor compact support and make no uniqueness claim for the initial value problem.

[Kaiwen Jin](https://github.com/yuiyuiui/AI4MResearch/blob/59fa4c525e3a8839935c8d82badc28d2aa6d45ab/papers/brownian-coagulation-profile-and-convergence/paper.pdf) previously reported dynamical convergence for smooth compactly supported unit-mass densities. Both arguments differentiate the Bernstein equation and use positivity on ordered pairs of frequencies. Here we first obtain a uniform second moment bound on entire limiting paths, then compare their mass Laplace transforms. The exponential contraction concerns the squared weighted distance on these paths and gives no uniform rate over the original data.

[Haoyuan Wu and Zechen Wang](https://doi.org/10.5281/zenodo.25706818) reported stationary uniqueness for the full kernel, including measures satisfying the compact-test identity with finite Lebesgue collision integrals. We derive this conclusion within the proof. [Sean Litsey](https://hexagonmath.org/abs/2612.11411v1) treats a symmetric pair of powers and explicitly excludes the full Brownian sum and convergence of the evolution.

## Checking the finite inequalities

From the repository root, run the following command with Python 3.8 or later and assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

[`verify.py`](verify.py) uses only the Python standard library. It checks the moment constant in Section 2, the scalar bounds in Section 7 and the generator signs in Appendix A. In Section 7.2 it reproduces all nine middle-range bounds by exact rational arithmetic and outward enclosures. The smallest lower bound, rounded down to six decimals, is $0.001782$ on $[0.44,0.46)$, exceeding $1/1000$ by $0.000782$.

A successful run prints five `PASS` messages and exits with status 0. The manuscript proves the integral identities, compactness and passage to the weak limit analytically.

## Author contributions and AI disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
