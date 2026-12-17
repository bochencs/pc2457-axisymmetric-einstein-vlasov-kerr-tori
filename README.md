# PC-2457: Non-Perturbative Axisymmetric Self-Gravitating Einstein–Vlasov Equilibria Around a Central Black Hole

Full constructive existence proof and machine-checked verification package for **PC-2457** (*Non-perturbative axisymmetric self-gravitating Einstein-Vlasov equilibria around a central black hole*).

## Main Result

In geometric units $G = c = 1$ with unit particle rest mass and $G_{ab} = 8\pi T_{ab}$, for every sufficiently small positive horizon angular velocity $\Omega_H = \epsilon > 0$, there exists a smooth, asymptotically flat, stationary, genuinely nonspherical axisymmetric four-dimensional solution of the coupled Einstein–Vlasov system containing:

1. **A regular rotating central black hole**: a connected, nondegenerate bifurcating Killing horizon with constant surface gravity $\kappa = \frac{1}{4} + O(\epsilon) > 0$, area $|S_H| = 16\pi + O(\epsilon)$, angular velocity $\Omega_H = \epsilon > 0$, nonzero horizon Komar angular momentum $J_H = 4\epsilon + O(\epsilon^2) > 0$, smooth vacuum Killing initial-data extension across the horizon, and a complete vacuum asymptotic end admitting future null infinity $\mathscr I^+$ with total angular momentum $J_{\mathrm{end}} = 4\epsilon + O(\epsilon^{3/2}) \neq 0$ (ruling out spherical symmetry even locally on the exterior vacuum end).
2. **A self-consistent compactly supported massive Vlasov distribution outside the horizon**: a smooth nonnegative distribution $f \ge 0$ supported on finitely many disjoint axisymmetric toroidal regions strictly separated from the horizon, symmetry axes, and spatial infinity, constructed from the Killing integrals $(E, L)$ of the same metric $(N, X, W, e^q)$ that its stress-energy tensor sources, multiplied on each ring by a spatial annulus selector isolating the trapped component (matching `PROOF.md` Eq. (9), where the $(E, L)$ support vanishes identically on the cutoff transition bands).
3. **Strong-backreaction Komar mass fraction exceeding $10\%$**: for the trace-adjusted exterior Komar matter integral
   $$M_{\mathrm{mat}} = 2\int_\Sigma \left(T_{ab} - \frac{1}{2} T g_{ab}\right) n^a t^b\,dV = \int_\Sigma \left[N(\rho + 2p + P) + 2 W\sqrt{X}\,j\right] dV,$$
   the stationary Smarr–Komar balance $M_{\mathrm{ADM}} = \frac{\kappa |S_H|}{4\pi} + 2\Omega_H J_H + M_{\mathrm{mat}}$ satisfies
   $$M_{\mathrm{mat}} = \frac{3}{20} + O(\epsilon), \qquad M_{\mathrm{ADM}} = \frac{23}{20} + O(\epsilon), \qquad \lim_{\epsilon \downarrow 0} \frac{M_{\mathrm{mat}}}{M_{\mathrm{ADM}}} = \frac{3}{23} \approx 13.04\% > 10\%,$$
   and at explicit finite parameter tolerances ($|M_{\mathrm{mat}} - 3/20| \le 1/50$, $|\frac{\kappa |S_H|}{4\pi} + 2\Omega_H J_H - 1| \le 1/50$),
   $$\frac{M_{\mathrm{mat}}}{M_{\mathrm{ADM}}} \ge \frac{13}{115} \approx 11.30\% > \frac{1}{10}.$$

## Repository Contents

- [`PROOF.md`](PROOF.md): Complete self-contained mathematical existence proof (§§1–9).
- [`PC2457.lean`](PC2457.lean): Auxiliary Lean 4.35.0 / Mathlib formalization of 10 quantitative trapping, scale-selection, pointwise trace-reversed Komar integrand, measure-theoretic Lebesgue density integration, and filter-limit theorems (`inner_gap`, `outer_gap`, `phase_room`, `select_scales`, `shell_invariance`, `komar_integrand`, `komar_bound`, `limiting_fraction`, `density_comparison`, `integrated_benchmark`), verified with standard axioms `[propext, Classical.choice, Quot.sound]` only.
- [`verify_pc2457.py`](verify_pc2457.py): Pure Python standard-library exact rational Laurent-polynomial verifier for the 4D metric inverse, Ricci tensor block decomposition, strip background subtraction, trace-free constraint poles, rotation potential factorization, Keplerian trapping margins, and Komar mass fraction bounds.
- [`verify_komar_bianchi_kid.py`](verify_komar_bianchi_kid.py): Full 4D coordinate SymPy/NumPy verifier computing all 64 Christoffel symbols and 16 Ricci/Einstein components from scratch, verifying the contracted-Bianchi Cauchy–Riemann divergence (Eq. (14)) with arbitrary frame dragging $W$, maximal-slice ADM constraints, Beig–Chruściel Killing initial data equations, spatial Komar mass and spin flux divergences, sphere-lift asymptotics ($H D^2 \sim 9 y^3$), 96 finite phase-space inversions, and exact Kerr Smarr–Komar calibration.
- [`check_lean.sh`](check_lean.sh), [`lakefile.toml`](lakefile.toml), [`lean-toolchain`](lean-toolchain), [`lake-manifest.json`](lake-manifest.json): Portable Lean 4.35.0 build configuration.
- [`outputs/verification_output.txt`](outputs/verification_output.txt): Recorded verification output.
- [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) & [`trace/session_trace.jsonl`](trace/session_trace.jsonl): Chronological session overview and redacted UTC event trajectory.
- [`SHA256SUMS.txt`](SHA256SUMS.txt): SHA-256 integrity manifest.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc2457.py
python3 -I -B verify_komar_bianchi_kid.py
shasum -a 256 -c SHA256SUMS.txt
```
