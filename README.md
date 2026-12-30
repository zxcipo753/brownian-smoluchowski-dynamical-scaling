# Global Dynamical Scaling for Smoluchowski's Coagulation Equation with the Brownian Kernel

Qian Peng and Peiwei Wu · December 30, 2026 · v1.1.1

Qian Peng (qianpeng@student.unimelb.edu.au) is the corresponding author.

[Repository](https://github.com/zxcipo753/brownian-smoluchowski-dynamical-scaling) · [PDF](main.pdf) · [Manuscript](main.tex) · [Citation](CITATION.cff) · [Zenodo record for all versions](https://doi.org/10.5281/zenodo.25784464) · [Original preprint archive](https://doi.org/10.5281/zenodo.25784465)

For the Brownian kernel $K(x,y)=2+(x/y)^{1/3}+(y/x)^{1/3}$, we prove existence and uniqueness from any nonnegative Radon initial measure of finite positive mass $M$. For **every mass-conserving weak solution** in the stated class, dividing sizes by $1+Mt$ gives narrow convergence of the normalized mass law on $(0,\infty)$ to the same stationary probability law. The rescaled number measures also converge narrowly with every weight $x^b$ for $b\le 1$. For $b>1$ this holds precisely when the initial number measure has finite moment of order $b$. With unit mass initially concentrated at zero in the sense of a mass trace, the only positive-time solution is self-similar. Every probability on $[0,\infty)$ determines a unique unit-mass evolution from that trace, with narrow continuous dependence. The comparison in Section 8 adapts the moving weight of our [work on infinite-mass scaling](https://doi.org/10.5281/zenodo.25786866) and also gives qualitative scaling for a range of ratio powers.

For $s=1+Mt$, let $T(s)$ be the initial fraction of mass in $[s,\infty)$. The error of the rescaled mass Laplace transform in $L^2(q^{-1/2}\,dq)$ is $O(R(s))$ if and only if $T(s)=O(R(s))$, for positive rates tending to zero with $R(v)\le C(s/v)^{1/60}R(s)$ for $1\le v\le s$. The same criterion holds for little $o$ and for two-sided comparability. This includes $R(s)=s^{-\beta}$ for $0<\beta\le 1/60$. For a regularly varying mass tail of index $-\beta$ with $0\le\beta\le 1/60$, dividing the transform error by $T(s)$ gives a nonzero limit in the same space, depending only on $\beta$. Conversely, a nonzero limit after division by an admissible $R(s)$ forces regular variation of the mass tail and a positive finite limit of $T(s)/R(s)$. These results also cover traces with an atom at zero. The exponent is a sufficient bound. A time shift of the stationary solution rules out the full equivalence at exponent one. Arbitrarily slow convergence is possible.

[Kaiwen Jin](https://github.com/yuiyuiui/AI4MResearch/blob/59fa4c525e3a8839935c8d82badc28d2aa6d45ab/papers/brownian-coagulation-profile-and-convergence/paper.pdf) previously reported dynamical convergence for smooth compactly supported unit-mass densities. Both arguments differentiate the Bernstein equation and use positivity on ordered pairs of frequencies. Here we first obtain a uniform second moment bound on entire limiting paths, then compare their mass Laplace transforms. On the original solutions, separating the transported initial transform yields the rate criterion in Section 9.

[Haoyuan Wu and Zechen Wang](https://doi.org/10.5281/zenodo.25706818) reported stationary uniqueness for the full kernel, including measures satisfying the compact-test identity with finite Lebesgue collision integrals. We derive this conclusion within the proof. [Sean Litsey](https://hexagonmath.org/2612.11411v1) treats a symmetric pair of powers and explicitly excludes the full Brownian sum and convergence of the evolution.

## Stage-1 formalization in Lean 4

The companion archive `Brownian-lean4-stage1-v111.tar.gz` contains the `Brownian` library with 44 named theorems and 29 definitions or abbreviations in eight modules. It proves both ordered-pair inequalities of Lemma 4.1. The proofs for Propositions 1.1, 3.1 and 8.1 cover intermediate steps only. In particular, the comparison of entire paths assumes the energy identity and coercivity, and the scaling argument assumes continuity at the dust trace and the dilation identity.

Both main theorems remain open in Lean, including well-posedness, stationarity, global attraction and rates. The finite certificates checked by [the Python script](verify.py) also remain outside Lean. See `SCOPE.md` inside the archive for the hypotheses of each result. To check the archive and its correspondence with this source, run `python3 -IB -W error check_scope.py --deep --source /path/to/main.tex` in the extracted directory, supplying the path to this manuscript.

## Checking the finite inequalities

From the repository root, run the following command with Python 3.8 or later and assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

[`verify.py`](verify.py) uses only the Python standard library. It checks the moment constants in Section 2, the scalar bounds in Section 7 and the generator signs in Appendix A. Section 7.2 gives a rational hand proof on all nine middle intervals. The independent 64-term calculation reproduces the nine tabulated floors, with minimum $0.001782$ on $[0.44,0.46)$. A 192-term calculation also verifies the tighter integral bounds. Using the sharper cap on that interval gives a uniform form bound of $1/400$ for second moment at most $4.7$. The second moment bound $17/4$ on entire limiting paths gives a strict margin above $1/60$.

A successful run prints five `PASS` messages and exits with status 0. The manuscript proves the integral identities, compactness and passage to the weak limit analytically.

## Author contributions and AI disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
