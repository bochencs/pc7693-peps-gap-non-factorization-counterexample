# PC-7693: A Uniform Open PEPS Parent Gap Does Not Force Relative Boundary Factorization

Complete counterexample resolving OpenPhysics Commons problem **PC-7693** (*Does a bulk PEPS gap force approximate factorization of its boundary states?*) in the negative under its stated site-dependent PEPS assumptions.

## Main Result

We construct a fixed inhomogeneous PEPS tensor field on the infinite square lattice $\mathbb{Z}^2$ (bond dimension $2$, physical dimension $16$, uniform site-map norm bound, allowing arbitrary small four-leg perturbations $\|F_v - I\| \le 1/256$ including strictly positive nondiagonal boundary Gram matrices) satisfying:
1. Every site map $T_v = F_v D_i$ is invertible and every finite rectangle is injective without blocking.
2. Every positive eigenvalue of the canonical open-rectangle frustration-free parent Hamiltonian $H_R = \sum_{e \subset R} h_e$ is at least $7/16$, uniformly over all rectangle sizes, shapes, and positions.
3. On arbitrarily large squares with the required $A|B|C$ decomposition and arbitrary invertible (possibly non-Hermitian) overlapping boundary factors $L_{\mathrm{out}}, R_{\mathrm{out}}$,
$$
\left\|\rho_{ABC}^{1/2}(R_{\mathrm{out}} L_{\mathrm{out}})^{-1}\rho_{ABC}^{1/2} - I\right\| \ge \frac{480}{481} \quad\text{and in fact }\ge \frac{961^H - 1}{961^H + 1} \to 1.
$$
We also prove that both the factorization obstruction and the unbounded site condition numbers are invariant under all invertible virtual bond gauges.

## Repository Contents

- `paper.pdf` and `paper/main.pdf` (`paper/main.tex`): Complete self-contained proof (§§1–5).
- `PROOF-7693.md`: Markdown source.
- `scripts/check_7693.py` and `scripts/review_7693.py`: Independent standard-library Python verification scripts checking constants, bond projections, transfer matrices, coupled rows, four-compression inequalities, 3-site kernel rank 256, 80 non-normal shear row identities, and 496 accretive non-normal singular/determinant bounds.
- `AI_TRAJECTORY.md` and `trace/session_trace.jsonl`: Sanitized AI-assisted research and verification record.
- `CITATION.cff` and `SHA256SUMS`: Citation metadata and SHA-256 checksums.

## Verification

```bash
python3 -B scripts/check_7693.py
python3 -B scripts/review_7693.py
shasum -a 256 -c SHA256SUMS
```
