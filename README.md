# Global Dynamical Scaling for Smoluchowski's Coagulation Equation with the Brownian Kernel

Qian Peng and Peiwei Wu · v1.0.0 · December 30, 2026

[Repository](https://github.com/zxcipo753/brownian-smoluchowski-dynamical-scaling) · [Manuscript](main.tex) · [Citation](CITATION.cff)

For the Brownian kernel $K(x,y)=2+(x/y)^{1/3}+(y/x)^{1/3}$, every mass-conserving weak solution with finite positive mass $M$ has the same scaling limit. Dividing sizes by $1+Mt$ gives narrow convergence of the normalized mass law on $(0,\infty)$ to a unique stationary probability law.

The proof obtains a second moment bound on entire limiting paths and compares their mass Laplace transforms in a weighted integral. The contraction applies to these limiting paths. It gives no uniform rate over the original finite-mass data.

## Checking the finite inequalities

From the repository root, run the following command with Python 3.8 or later and assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

The script uses only the Python standard library. It checks the moment constant in Section 2, the scalar bounds and rounding in Section 7, and the generator signs in Appendix A. A successful run prints `PASS` messages and exits with status 0. The integral identities, compactness argument and passage to the weak limit are proved in the manuscript.

## Author contributions and AI disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
