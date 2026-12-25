# PC-5811 — Infrared Spectral Structure of Acoustic Gravitational Waves from Deflagrations (Partial Result)

Audited, machine-verified **partial computational result** for [`PC-5811`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5811) (`PC-005811`): *Infrared spectral structure of acoustic gravitational waves from deflagrations under realistic equations of state*.

> **Scope honesty:** This submission does **not** claim to resolve `PC-5811` in full. All 8 production `N = 192` 3D Higgsless relativistic hydrodynamics runs use the **constant bag equation of state** ($c_s^2 = 1/3$, $\alpha_{\mathrm{in}} = \alpha_{\bar{\theta}} = 0.08$, $H R_* = 0$, zero wall acceleration) with $L/R_* \in [4.38, 8.40]$ and subsonic $v_w \in \{0.25, 0.42\}$. They probe finite-volume convergence, discrete shell-binning bias, wall/shock resolution, and the *approach* toward the peak/infrared transition down to $k_{1,\mathrm{eff}} R_* \simeq 0.954$ — they do **not** reach the far-infrared $k R_* \ll 1$ causal $k^3$ regime, nor do they simulate temperature-dependent particle-physics ($x$SM) equations of state.

## Relation to other submissions & shared solver lineage

- Distinct from accepted `#6191` (`PC-6059`, coupled scalar+fluid thin-shell supercooled transitions), `#7280` (`PC-5502`, bag-EoS direct vorticity at `N = 512`), `#7294` (`PC-3816`, constant-$c_s^2$ vs. bag-EoS benchmark across `cs2 in {0.20, 0.25, 0.30, 1/3}` and `vw in {0.45, 0.75}`), and `#7297` (`PC-5808`, GW amplitude turnover, decaying-source scaling, and radiation-era suppression).
- **Shared solver lineage:** `data/solve.cpp.gz` (SHA-256 `632c9f72a5ac9ec6641d0b401dfb6a1af5a9d70b69c0e2780b85adde7e9a63e6`) is byte-identical to the generalized constant-$c_s^2$ Higgsless solver used in `#7294` (`PC-3816`) and `#7297` (`PC-5808`), extending `#7280` (`PC-5502`) with `cs2`, `slow`, `growth`, and `HR` parameters.

## Key verified findings

| Group (2 seeds) | $v_w$ | $L/R_*$ | $R_*/d_w$ | $k_{1,\mathrm{eff}} R_*$ | $Q_{\mathrm{GW}}^{\mathrm{int}}$ | $k_{p,\mathrm{eff}} R_*$ | $P_{\mathrm{cont}}$ slope ($b=1\to2$) | $\Delta S_{\mathrm{last}\,R_*}/S$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Shards 0–1 (`Nb = 94, 84`) | 0.25 | 4.463 | 43.03 | 1.797 | `0.14895 ± 0.00166` | 2.457 | `−0.364` | 8.2% |
| Shards 2–3 (`Nb = 581, 593`) | 0.25 | 8.373 | 22.93 | 0.958 | `0.19374 ± 0.00514` | 2.352 | `+2.084` | 10.0% |
| Shards 4–5 (`Nb = 94, 84`) | 0.42 | 4.463 | 43.03 | 1.797 | `0.09353 ± 0.00978` | 4.414 | `+1.184` | 18.9% |
| Shards 6–7 (`Nb = 581, 593`) | 0.42 | 8.373 | 22.93 | 0.958 | `0.10557 ± 0.00074` | 4.208 | `+2.164` | 15.2% |

Here $Q_{\mathrm{GW}}^{\mathrm{int}} \equiv \frac{3}{4} \frac{\sum_b \mathrm{FULL}[b]}{R_* \int K(t)^2\,dt} = \Omega_{\mathrm{GW}}^{\mathrm{int}} / [(H R_*)\, H \int K_{\mathrm{frac}}(t)^2\,dt]$ and $P_{\mathrm{cont}}(b) \equiv \frac{4\pi b_{\mathrm{eff}}^3}{n_b} \mathrm{FULL}[b]$ corrects for discrete lattice shell occupancy.

1. **Discrete bin-1 rounding bias (`+43.2%` mode inflation, `+27.6%` radius shift):** `lround(sqrt(a^2+b^2+c^2)) == 1` merges `r = 1` (6 modes) and `r = sqrt(2)` (12 modes) into `b = 1` ($n_1 = 18$, $n_1 / 4\pi = 1.4324$, $b_{\mathrm{mean},1} = 1.2761$).
2. **Approach to IR — below $k^3$ with strong cosmic variance:** At $L/R_* \simeq 8.37$, the lowest bin ($k_{1,\mathrm{eff}} R_* \simeq 0.958$) has only 18 weighted modes (9 independent complex DOF); at $v_w = 0.25$ its amplitude varies by **`1.98×`** between the two seeds (`b = 1 -> 2` slope `+2.79` vs. `+1.38`), while at $v_w = 0.42$ both seeds agree within `5.3%` and exhibit a broad knee/shoulder bending smoothly from `+2.1`–`+2.2` ($k_{\mathrm{eff}} R_* \simeq 0.96$–$1.68$) to `+1.9` ($1.68$–$2.35$) to `+0.9` ($2.35$–$3.05$) to a broad peak at `3.84`–`4.58`.
3. **Solver audit & differential bounds (`data/solve_fixed.cpp.gz`):** Line-by-line audit found (a) a real Nyquist-plane Hermitian-symmetry defect in `projL()`/`LTspec()` and axial `k = pi` inclusion in GW sums, (b) an omitted odd-final-step GW accumulation (6/8 shards have odd `steps`), (c) a missing final `gw_history` push in the exit path (not triggered in these 8 runs because `snap` fired on the final step), (d) duplicate final `ts`/`snapshots` rows, and (e) an outdated bag-EoS comment on line 5. Local differential tests show Nyquist impact $|\Delta S_{\mathrm{GW}}/S_{\mathrm{GW}}| \le 2.17 \times 10^{-12}$ (`0.000` across non-Nyquist bins `b = 1..31`, $\le 2.89 \times 10^{-4}$ on `TT`, $\le 9.79 \times 10^{-5}$ on `fT_v_end`), odd-step flush `−0.25%` at `N = 48` (593 steps), and `dt`-halving convergence $|\Delta S_{\mathrm{GW}}/S_{\mathrm{GW}}| \le 0.24\%$.
4. **Wall/shock-shell resolution separated from volume:** Exact 1D self-similar deflagration ODE solutions give shock-shell thickness $\Delta_{\mathrm{sh}} = 0.3273$ ($v_w = 0.25$) and $0.1594$ ($v_w = 0.42$). At $N = 192, N_b \sim 587$, $\Delta_{\mathrm{sh}} R_*$ shrinks to `3.65` cells at $v_w = 0.42$, driving `K_max` down `21%` (`0.779–0.755 × K_1D`). Controlled `N = 48` tests isolate pure wall-width tightening (`dQ = −8.1% to −8.8%`) from pure volume expansion (`dQ = +14.8% to +30.9%`).

## Contents & reproduction

- `proof.md` — full technical report, derivations, tables, literature comparison, and scope limits.
- `summary.json` — machine-computed metrics from `data/`.
- `verify.py` / `verify.sh` — pure Python 3 standard-library verifier (`7/7` real-observable tamper tests rejected).
- `check_output.txt` — deterministic verifier output (byte-identical across consecutive runs).
- `data/` — lossless `gzip -9 -n` archive of `results_0.json`–`results_7.json`, `solve.cpp`, `solve_fixed.cpp`, `problem.json`, `auxiliary_checks.json`, and `data/manifest.json`.
- `log.md`, `manifest.json` — audit log and SHA-256 index.

```bash
./verify.sh
```
