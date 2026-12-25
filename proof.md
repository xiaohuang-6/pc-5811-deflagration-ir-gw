# Technical Audit Report: PC-5811 (Partial Result)

## 1. Posed Problem & Honest Scope Gap

`PC-5811` (`PC-005811`) — *Infrared spectral structure of acoustic gravitational waves from deflagrations under realistic equations of state*:

> In a thermal first-order cosmological transition with subsonic bubble-wall propagation, compression waves can continue to generate gravitational radiation after bubbles collide. Simulations of the real-singlet extension of the Standard Model use fluid equations of state derived from the finite-temperature potential and suggest additional spectral structure at frequencies below the main acoustic peak. Finite boxes limit the wavelengths that were sampled. For the deflagration benchmarks and a stated nucleation history, determine the fluid-sourced gravitational-wave energy density per logarithmic wavenumber at wavelengths comparable to or longer than the mean bubble separation, with controlled volume and resolution. Resolve the approach to the far-infrared scaling and test whether there are additional knees, where they occur relative to the mean bubble-separation scale, and how they depend on the evolving flow and the equation of state.

**What this partial result covers vs. does not cover:**

- **Covered:** 8 completed $N = 192$ 3D periodic Higgsless relativistic hydrodynamics simulations (`results_0`–`results_7`) forming a paired $2 \times 2 \times 2$ design: 2 nucleation realizations (`seed = 152, 321`, yielding identical bubble centers `(bx, by, bz)` and counts $N_b \in \{94, 84, 581, 593\}$ across wall speeds), 2 box-to-bubble ratios ($L/R_* \in \{4.380\text{–}4.547,\; 8.344\text{–}8.401\}$), and 2 subsonic deflagration wall speeds ($v_w \in \{0.25, 0.42\}$), evolved to $t_{\mathrm{end}} = t_c + 4 R_*$ with `final = true`, zero NaN/Inf, energy drift $\le 1.85 \times 10^{-12}$, and momentum drift $\le 6.54 \times 10^{-17}$. Includes a complete line-by-line solver audit, patched `solve_fixed.cpp`, local differential verification (Nyquist, timestep/quadrature, odd-step flush, wall-width vs. volume separation), exact 1D self-similar deflagration benchmarks, discrete shell-occupancy correction, and an exploratory non-bag constant-$c_s^2$ check.
- **Not covered (why this is partial):**
  1. **EoS gap:** All 8 $N = 192$ runs set `cs2 = 1/3` (exact bag EoS, $\alpha_{\mathrm{in}} = \alpha_{\bar{\theta}} = 0.08$, $H R_* = 0$, `slow = growth = 0`). They do **not** simulate realistic temperature-dependent $x$SM equations of state or asymmetric $c_{s,s}^2 \ne c_{s,b}^2$.
  2. **Far-IR gap & transient end-time slopes:** Even at $L/R_{*,\mathrm{sim}} \simeq 8.40$ ($L/R_{*,\mathrm{2409}} = 3.464$ at $v_w=0.25$ and $5.820$ at $v_w=0.42$ using `arXiv:2409.03651`'s $R_* \beta = (8\pi)^{1/3}\max(v_w, c_s)$), the lowest modes (`b = 1, 2`) **straddle the knee** $k_1 R_{*,\mathrm{2409}}/(2\pi) \simeq 0.39 \pm 0.1$ rather than sampling $k R_* \ll 1$. All reported `b = 1 → 2` slopes and seed ratios are **end-time snapshots** at $t_{\mathrm{end}} = t_c + 4 R_{*,\mathrm{sim}}$ that are still actively evolving and do **not** constrain the asymptotic $k^3$ tail.
  3. **Duration, cosmic-variance & resolution-confounding gap:** $t_{\mathrm{after}} = 4 R_{*,\mathrm{sim}}$ corresponds to only `0.28` (`Nb ≈ 587`) or `0.51–0.53` (`Nb ≈ 89`) acoustic oscillation periods of the fundamental mode $b = 1$ ($\tau_{\mathrm{sw}}/R_{*,\mathrm{sim}} \approx 10.5\text{–}17.2$), only 2 seeds are available per configuration, and increasing $L/R_{*,\mathrm{sim}}$ at fixed $N = 192$ simultaneously **halves $R_*$ in cells** (`42.2–43.8 → 22.9–23.0` cells), confounding volume and grid-resolution effects.

**Explicit distinction & shared solver lineage:** This submission is distinct from accepted `#6191` (`PC-6059`, coupled scalar+fluid thin-shell supercooled transitions), `#7280` (`PC-5502`, bag-EoS direct vorticity at $N = 512$), `#7294` (`PC-3816`, constant-$c_s^2$ vs. bag-EoS benchmark for $c_s^2 \in \{0.20, 0.25, 0.30, 1/3\}$, $v_w \in \{0.45, 0.75\}$), and `#7297` (`PC-5808`, GW amplitude turnover and radiation-era suppression). Its solver `solve.cpp` (SHA-256 `632c9f72a5ac9ec6641d0b401dfb6a1af5a9d70b69c0e2780b85adde7e9a63e6`) is byte-identical to the generalized constant-$c_s^2$ Higgsless solver used in `#7294` and `#7297` (extending `#7280`'s `PC-5502` codebase with `cs2`, `slow`, `growth`, `HR`).

---

## 2. Line-by-Line Solver Audit (`solve.cpp` → `solve_fixed.cpp`)

The solver evolves conserved relativistic fluid variables $(E, S_i) = (w \gamma^2 - p_{\mathrm{th}} + \varepsilon,\; w \gamma^2 v_i)$ with $w = (1 + c_s^2) e_{\mathrm{th}}$, $p = c_s^2 e_{\mathrm{th}} - \varepsilon$, and smooth wall profile $\varepsilon(x, t) = \alpha e_{\mathrm{th},0} \cdot \frac{1}{2}[1 + \tanh((D(x) - v_w t)/d_{\mathrm{wall}})]$ using 2nd-order finite volumes (MC limiter, Rusanov flux, face-shared $\varepsilon$ giving exact telescopic conservation of $E$ and $S_i$), SSP-RK2, $\Delta x = 1$, $\Delta t = 0.25$ (3D CFL $= 0.75$), and `d_wall = 1.0`.

| Item | Lines | Audit finding | Status in `PC-5811` shards | Differential bound (`auxiliary_checks.json.gz`) |
|---|---|---|---|---|
| Outdated EoS comment | 5–6 | Comment states `p = e_th/3 - eps` while code uses `s2e = cs2` | Cosmetic (`cs2 = 1/3` here) | Fixed in `solve_fixed.cpp` comment |
| Nyquist-plane Hermitian symmetry | 133–163, 196, 209, 227 | `kvec()` maps `N/2 -> +pi` without antisymmetry on Nyquist planes (`nx, ny, nz = ±N/2`), breaking Hermitian symmetry of `projL()` before `fft_c2r()`; `k > M_PI` retains 6 axial Nyquist modes at `k = pi` | **Real defect, negligible on IR** | Test A (`N=64, Nb=64`): `orig` vs `fix(nyq=0,flush=0)` matches bit-for-bit (`max|ΔFULL| = 0`); enabling `nyq_fix=1` shifts `|ΔS/S| ≤ 2.17e−12`, **`0.000` on all bins `b = 1..31`**, `≤ 4.81e−5` at axial Nyquist `b = 32`, `|ΔLL/LL| ≤ 1.36e−6`, `|ΔMIX/MIX| ≤ 3.38e−6`, `|ΔTT/TT| ≤ 2.89e−4`, `|ΔfT_v/fT_v| ≤ 9.79e−5` |
| Omitted odd final GW step | 386 | `gw_accumulate` runs only when `nstep % gw_every == 0` (`gw_every = 2`) | **Active in 6/8 shards** (`S0, S1, S3, S5, S6, S7` have odd `steps` `1031..2579`) | Test B (`N=48, vw=0.25, steps=593`): flushing the final `dt=0.25` step shifts `S_GW` by `−0.251%` (phase interference; scales as `~1/steps`, so `≲ 0.05%–0.15%` on `N=192`) |
| Missing final `gw_history` push | 396, 400 | Exit path calls `diag(t, true)` + `write_json(..., true)` without pushing final `{t, g[3]}` to `hist` | Latent only here (`snap` fired on final step in all 8 shards; `gh_last.FULL == gw.FULL` identically) | Fixed in `solve_fixed.cpp` |
| Duplicate final `ts`/`snaps` row & `%.6g` `t_now` | 303, 400 | Final `diag(t, true)` duplicates the last step when `snap` fired; `t_now` printed to `%.6g` vs `%.8g` for `gw_history.t` | Active in all 8 shards (`dup_ts = dup_snap = True`; `|t_now − gh_last.t| ≤ 0.00014` in `S4–S7`) | Fixed in `solve_fixed.cpp` (`last_diag_step`, `%.8g`) |
| Timestep / GW quadrature | 379, 386 | Right-endpoint Riemann sum every `gw_every * dt = 0.5` | Controlled | Test B (`N=48`): halving `dt: 0.25→0.125`, `gw_every: 2→1` shifts `|ΔS/S| ≤ 0.24%`, `|ΔK_max/K_max| < 0.1%`, `max|ΔFULL_b/FULL_b| ≤ 1.71%` (`b = 1..8`) |
| Polarization / Parseval / `H` / clock | 42–44, 193–243 | `e^+, e^x` orthonormal (`sum e^+_{ij} e^+_{ij} = 1`), `sym = 1` (diag) / `2` (off-diag), `wr2c` exact; `slow=growth=HR=0` so clock & expansion terms are inactive | Verified | All 8 shards pass Cauchy–Schwarz and Parseval (`max_rel_K ≤ 2.66e−5`, `max_fT_rel ≤ 3.38e−7`) |
| `alpha_thetabar` confound | 50, 333 | `alpha_in = eps0 / e_th0` implies pseudotrace strength $\alpha_{\bar{\theta}} = \alpha_{\mathrm{in}} / (3 c_s^2)$ (Giese–Konstandin–van de Vis 2020) | Inactive in `N=192` shards (`cs2 = 1/3 ⇒ alpha_thetabar = 0.08`) | Crucial for realistic-EoS follow-ups (Sec. 6) |

`solve_fixed.cpp` (SHA-256 in `summary.json`) adds backward-compatible CLI toggles `(dt, gw_every, nyq_fix, dwall, flush_gw)` and reproduces `solve.cpp` bit-for-bit when `(nyq_fix=0, flush_gw=0)`.

---

## 3. Normalization & Discrete Lattice Shell-Occupancy Bias

### 3.1 Exact first-principles mapping to $\Omega_{\mathrm{GW}}(k)$

In TT gauge, $\ddot{h}_{ij}(k,t) + k^2 h_{ij}(k,t) = 16\pi G\,\Pi_{ij}^{TT}(k,t)$ with $\Pi_{ij} = T_{ij}$ computed from $q = \sqrt{w}\,\gamma \mathbf{v}$ (`e_th0 = 1`, $\Delta x = 1$, $V = N^3$). Writing $\dot{h}(k,t) = 8\pi G\,[e^{ikt} A_-(k) + e^{-ikt} A_+(k)]$ and averaging over oscillations gives $\langle |\dot{h}|^2\rangle = (8\pi G)^2(|A_+|^2 + |A_-|^2)$, so $\rho_{\mathrm{GW}} = \frac{1}{32\pi G}\langle \dot{h}_{ij}\dot{h}_{ij}\rangle = 2\pi G e_{\mathrm{th},0}^2 \sum_b \mathrm{FULL}[b]$. Dividing by $\rho_c = 3H^2/(8\pi G) = (1+\alpha_{\mathrm{in}})e_{\mathrm{th},0}$ and defining $K_{\mathrm{frac}} = K/(1+\alpha_{\mathrm{in}})$ yields:

$$Q_{\mathrm{GW}}^{\mathrm{int}} \equiv \frac{\Omega_{\mathrm{GW}}^{\mathrm{int}}}{(H R_*)\, H \int K_{\mathrm{frac}}(t)^2\,dt} = \frac{3}{4}\,\frac{\sum_b \mathrm{FULL}[b]}{R_* \int K(t)^2\,dt}.$$

### 3.2 Discrete shell-occupancy bias at low $b$

`solve.cpp` assigns modes to integer bins via `bin = lround(sqrt(a^2+b^2+c^2))` with half-space weight `wr2c(c) ∈ {1, 2}` and cutoff `k ≤ pi`. At low $b$ this produces large non-monotonic occupancy oscillations and shifts the mean wavenumber upward:

| Bin $b$ | $n_b$ (`k ≤ pi`) | $n_b / (4\pi b^2)$ | $b_{\mathrm{mean}}$ | $b_{\mathrm{rms}}$ | $b_{\mathrm{mean}}/b$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 18 | **1.4324** | **1.2761** | 1.2910 | **1.2761** |
| 2 | 62 | 1.2335 | 2.2308 | 2.2433 | 1.1154 |
| 3 | 98 | **0.8665** | 3.1342 | 3.1396 | 1.0447 |
| 4 | 210 | 1.0445 | 4.0606 | 4.0708 | 1.0151 |
| 5 | 350 | 1.1141 | 5.0976 | 5.1063 | 1.0195 |
| 6 | 450 | 0.9947 | 6.1219 | 6.1275 | 1.0203 |

Bin `b = 1` merges the 6 axial modes ($r = 1$) with the 12 face-diagonal modes ($r = \sqrt{2}$, since `lround(1.414) = 1`), inflating shell mode count by **`+43.2%`** and shifting the effective wavenumber from $k_1 R_* = 0.75$ to $k_{1,\mathrm{eff}} R_* = 0.96$ (`+27.6%`). We therefore compute the shell-occupancy-corrected continuum proxy for $\mathrm{d}\Omega_{\mathrm{GW}}/\mathrm{d}\ln k$:

$$P_{\mathrm{cont}}(b) = \frac{4\pi b_{\mathrm{mean}}(b)^3}{n_b}\,\mathrm{FULL}[b], \qquad \Omega_{\mathrm{cont}}(b) = \frac{3}{4}\,\frac{P_{\mathrm{cont}}(b)}{R_* \int K(t)^2\,dt},$$

evaluated at $k_{\mathrm{eff}}(b) R_* = (2\pi R_*/L)\,b_{\mathrm{mean}}(b)$. For a white-noise causal source ($|A|^2/V \to \mathrm{const}$), $P_{\mathrm{cont}}(b) \propto k_{\mathrm{eff}}^3$ (whereas raw $\mathrm{FULL}[b] \propto k^2$ in the continuum).

---

## 4. Complete 8-Shard Results (`N = 192`, `cs2 = 1/3`, `alpha = 0.08`)

| Shard | $v_w$ | $N_b$ | $R_*$ | $L/R_*$ | $\Delta_{\mathrm{sh}} R_*$ (cells) | $t_c/R_*$ | Steps (odd) | $K_{\max}$ ($/K_{1\mathrm{D}}$) | $\max|\Delta E|/E$ | $f_{T,v}^{\mathrm{end}}$ | $S_{\mathrm{GW}}$ | $Q_{\mathrm{GW}}^{\mathrm{int}}$ | $Q_{\mathrm{peak}}/3$ | `LL/F` | `TT/F` | `MIX/F` | $k_{p,\mathrm{eff}} R_*$ (`b`) | $k_{\mathrm{gm}} R_*$ | $s_{1\to2}^{\mathrm{cont}}$ | $s_{10\text{–}24}^{\mathrm{cont}}$ | $\Delta S_{\mathrm{last}\,R_*}/S$ | $N_{\mathrm{ac},1}^{\mathrm{post}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.25 | 94 | 42.227 | 4.547 | 13.82 | 9.04 | 2251 (Y) | 5.681e-3 (0.913) | 1.85e-12 | 4.454e-3 | 5.191e-2 | 0.15061 | 0.04145 | 0.99380 | 2.62e-6 | 0.00407 | 3.083 (`b2`) | 2.810 | +0.149 | −8.77 | 0.050 | 0.508 |
| 1 | 0.25 | 84 | 43.840 | 4.380 | 14.35 | 10.43 | 2579 (Y) | 6.416e-3 (1.031) | 9.26e-13 | 3.535e-3 | 5.738e-2 | 0.14730 | 0.04712 | 1.01356 | 1.64e-6 | 0.00401 | 1.831 (`b1`) | 2.624 | −0.877 | −8.85 | 0.113 | 0.528 |
| 2 | 0.25 | 581 | 23.010 | 8.344 | 7.53 | 11.57 | 1482 (N) | 5.570e-3 (0.895) | 1.85e-12 | 4.329e-3 | 2.240e-2 | 0.18859 | 0.05778 | 1.00569 | 1.67e-6 | 0.00306 | 2.360 (`b3`) | 2.354 | +2.792 | −8.83 | 0.097 | 0.277 |
| 3 | 0.25 | 593 | 22.853 | 8.401 | 7.48 | 13.53 | 1651 (Y) | 5.887e-3 (0.946) | 9.26e-13 | 3.706e-3 | 2.703e-2 | 0.19888 | 0.05421 | 0.99832 | 1.79e-6 | 0.00303 | 2.344 (`b3`) | 2.223 | +1.377 | −8.91 | 0.104 | 0.275 |
| 4 | 0.42 | 94 | 42.227 | 4.547 | 6.73 | 5.38 | 1614 (N) | 1.343e-2 (0.960) | 1.85e-12 | 4.460e-3 | 1.575e-1 | 0.08375 | 0.02148 | 0.99327 | 4.61e-6 | 0.00566 | 4.331 (`b3`) | 5.491 | +2.217 | −6.33 | 0.215 | 0.508 |
| 5 | 0.42 | 84 | 43.840 | 4.380 | 6.99 | 6.21 | 1819 (Y) | 1.369e-2 (0.979) | 9.26e-13 | 3.772e-3 | 2.031e-1 | 0.10331 | 0.01976 | 0.99139 | 2.88e-6 | 0.00424 | 4.496 (`b3`) | 4.696 | +0.151 | −6.36 | 0.163 | 0.528 |
| 6 | 0.42 | 581 | 23.010 | 8.344 | 3.67 | 6.89 | 1031 (Y) | 1.090e-2 (0.779) | 1.85e-12 | 3.635e-3 | 4.784e-2 | 0.10631 | 0.02798 | 0.99403 | 3.52e-6 | 0.00503 | 3.838 (`b5`) | 4.512 | +2.082 | −6.04 | 0.155 | 0.277 |
| 7 | 0.42 | 593 | 22.853 | 8.401 | 3.64 | 8.06 | 1131 (Y) | 1.056e-2 (0.755) | 9.26e-13 | 3.519e-3 | 4.475e-2 | 0.10483 | 0.02427 | 0.99254 | 4.17e-6 | 0.00462 | 4.578 (`b6`) | 4.495 | +2.246 | −5.84 | 0.149 | 0.275 |

Notes:
- Shards `0–3` and `4–7` share identical bubble centers `(bx, by, bz)` and `Nb` pairwise (`(0,4),(1,5),(2,6),(3,7)`); only `bt` rescales as `1/v_w`.
- `LL/FULL > 1` in `S1` (`1.01356`) and `S2` (`1.00569`) reflects physical destructive interference between `LL` and `MIX_LT` amplitudes inside `FULL = |A_LL + A_TT + A_MIX|^2`; pure `TT/FULL ≤ 4.61e−6` and `MIX/FULL ≤ 5.66e−3` across all 8 runs (strongly acoustic/longitudinal-dominated weak deflagrations, $f_{T,v}^{\mathrm{end}} \approx 3.5\text{–}4.5 \times 10^{-3}$).
- `max|⟨S_x⟩| ≤ 6.54e−17` across all 8 shards; `fv(t)` is strictly non-increasing and reaches `0` in every shard.
- Acoustic GW sourcing is still actively growing at $t_{\mathrm{end}} = t_c + 4 R_*$, adding `5.0%–11.3%` (`v_w = 0.25`) and `14.9%–21.5%` (`v_w = 0.42`) in the final $1 R_*$ (consistent with $\tau_{\mathrm{sw}}/R_* = R_*/(U_f R_*) = 15.8\text{–}17.2$ for $v_w=0.25$ and $10.5\text{–}11.4$ for $v_w=0.42$).
- Normalized peak spectral density proxy $Q_{\mathrm{peak}}/3$ is `0.041–0.058` ($v_w = 0.25$) and `0.020–0.028` ($v_w = 0.42$) in `solve.cpp`'s $R_{*,\mathrm{sim}}$ units (distinct from the *integrated* efficiency $\tilde{\Omega}_{\mathrm{GW}}$). Converting the **integrated** efficiency to `arXiv:2409.03651`'s Eq. (60)–(61) convention $R_{*,\mathrm{2409}} \beta = (8\pi)^{1/3}\max(v_w, c_s)$ gives $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{tot}} = Q_{\mathrm{GW}}^{\mathrm{int}}(R_{*,\mathrm{2409}})/3 = \frac{1}{4} S_{\mathrm{GW}} / (R_{*,\mathrm{2409}} \int K^2 dt) \in [0.0179, 0.0229]$ (post-completion $[0.0166, 0.0239]$) for the better-resolved `Nb = 84–94` runs (`S0, S1, S4, S5`), aligning closely with `arXiv:2409.03651` Eq. (62)'s intermediate-PT ($\alpha = 0.05$) value $0.0164^{+0.0029}_{-0.0013}$ (while the coarser `Nb = 581–593` runs give `0.0242–0.0279`, reflecting the resolution shift documented in Sec. 5.4).

---

## 5. Infrared Spectral Structure, Time Evolution, `arXiv:2409.03651` Comparison, and Combined Volume/Resolution Effects

### 5.1 End-time shell-corrected spectrum $P_{\mathrm{cont}}(b) / (R_{*,\mathrm{sim}} \int K^2 dt)$ in the largest boxes ($L/R_{*,\mathrm{sim}} \simeq 8.37$)

| Bin | $k_{\mathrm{eff}} R_{*,\mathrm{sim}}$ (`S2`/`S3`) | `S2` ($v_w=0.25$) | `S3` ($v_w=0.25$) | `S6` ($v_w=0.42$) | `S7` ($v_w=0.42$) | Local slope `S6` / `S7` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.961 / 0.954 | 0.0478 | 0.0945 | 0.0116 | 0.0110 | — |
| 2 | 1.680 / 1.668 | 0.2272 | 0.2040 | 0.0371 | 0.0386 | `+2.08` / `+2.25` |
| 3 | 2.360 / 2.344 | **0.2311** | **0.2168** | 0.0706 | 0.0750 | `+1.89` / `+1.95` |
| 4 | 3.058 / 3.037 | 0.1506 | 0.1339 | 0.0903 | 0.0939 | `+0.95` / `+0.87` |
| 5 | 3.838 / 3.812 | 0.0631 | 0.0604 | **0.1119** | 0.0970 | `+0.94` / `+0.14` |
| 6 | 4.610 / 4.578 | 0.0277 | 0.0284 | 0.1011 | **0.0971** | `−0.55` / `+0.01` |
| 7 | 5.325 / 5.289 | 0.0145 | 0.0146 | 0.0858 | 0.0805 | `−1.13` / `−1.30` |
| 8 | 6.043 / 6.002 | 0.0078 | 0.0079 | 0.0719 | 0.0685 | `−1.40` / `−1.28` |
| 9 | 6.820 / 6.774 | 0.0041 | 0.0044 | 0.0528 | 0.0539 | `−2.56` / `−1.98` |

Key end-time observations (see Secs. 5.2–5.4 for the decisive caveats on time evolution, `arXiv:2409.03651` comparison, and resolution confounding):

1. **No asymptotic $k^3$ tail reached:** At $t_{\mathrm{end}} = t_c + 4 R_{*,\mathrm{sim}}$, all large-box `b = 1 → 2` slopes stay strictly below `+3`: `+2.792` (`S2`), `+1.377` (`S3`), `+2.082` (`S6`), `+2.246` (`S7`), and per-mode tensor power `FULL[b] / n_b` is still monotonically decreasing across `b = 1..15`.
2. **Large seed scatter on `b = 1` (only 9 independent complex modes):** At $t_{\mathrm{end}}$ and $v_w = 0.25$, `P_cont(b=1)/(R_* int K^2 dt)` differs by **`1.978×`** (`0.0478` vs. `0.0945`; raw `FULL[1]` ratio **`2.263×`**) between the two seeds, shifting `s_{1->2}` from `+2.792` to `+1.377`. At $v_w = 0.42$, the end-time normalized `b = 1` values agree to **`5.3%`** (`1.053×`; raw `FULL[1]` ratio **`1.110×`**), **but this is purely an end-time coincidence** — see Sec. 5.2.

### 5.2 Time evolution of `b = 1 → 2` slopes and bin-1 seed ratios in `gw_history`

Extracting the full post-completion time series (`gw_history` indices `9..25`, with `int K(t)^2 dt` integrated cumulatively up to each snapshot time `t`) reveals that both the `b = 1 → 2` slopes and the bin-1 seed ratios are **actively evolving and unsettled at $t_{\mathrm{end}} = t_c + 4 R_{*,\mathrm{sim}}$** (which spans only `0.275–0.277` acoustic periods of mode `b = 1`). All 17 post-completion rows for `S6` and `S7` ($v_w = 0.42$, large box):

| $(t - t_c)/R_{*,\mathrm{sim}}$ (`S6` / `S7`) | $s_{1\to2}^{\mathrm{cont}}$ (`S6`) | $s_{1\to2}^{\mathrm{cont}}$ (`S7`) | $P_{1,\mathrm{norm}}$ (`S6`) | $P_{1,\mathrm{norm}}$ (`S7`) | $P_{1,\mathrm{norm}}$ ratio `S6/S7` | Raw `FULL[1]` ratio `S6/S7` | $s_{2\to3}^{\mathrm{cont}}$ (`S6` / `S7`) | Peak bin (`S6` / `S7`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.00 / 0.01 | +0.176 | +0.476 | 0.03353 | 0.02271 | 1.477 | 1.508 | +1.041 / +1.615 | `b6` / `b6` |
| 0.25 / 0.25 | −0.013 | +0.512 | 0.03533 | 0.02219 | 1.593 | 1.650 | +1.271 / +1.886 | `b7` / `b6` |
| 0.50 / 0.50 | −0.135 | +0.657 | 0.03646 | 0.02094 | 1.741 | 1.816 | +1.487 / +1.930 | `b6` / `b6` |
| 0.75 / 0.75 | −0.168 | +0.881 | 0.03778 | 0.01951 | 1.936 | 2.029 | +1.617 / +1.880 | `b6` / `b6` |
| 1.00 / 1.01 | −0.120 | +1.083 | 0.03778 | 0.01814 | 2.083 | 2.186 | +1.594 / +1.813 | `b6` / `b6` |
| 1.25 / 1.26 | −0.056 | +1.268 | 0.03690 | 0.01711 | 2.156 | 2.253 | +1.570 / +1.730 | `b5` / `b6` |
| 1.50 / 1.51 | −0.042 | +1.360 | 0.03519 | 0.01658 | 2.122 | 2.202 | +1.648 / +1.755 | `b5` / `b6` |
| 1.75 / 1.76 | −0.049 | +1.371 | 0.03340 | 0.01663 | 2.009 | 2.069 | +1.822 / +1.865 | `b5` / `b6` |
| **2.00 / 2.00** | **−0.036** | **+1.340** | **0.03164** | **0.01658** | **1.908** | **1.965** | +2.017 / +2.006 | `b5` / `b6` |
| 2.25 / 2.25 | +0.018 | +1.305 | 0.02968 | 0.01633 | 1.817 | 1.870 | +2.266 / +2.142 | `b5` / `b6` |
| 2.50 / 2.50 | +0.132 | +1.319 | 0.02715 | 0.01600 | 1.696 | 1.744 | +2.437 / +2.183 | `b5` / `b6` |
| 2.75 / 2.76 | +0.360 | +1.429 | 0.02379 | 0.01538 | 1.547 | 1.589 | +2.469 / +2.124 | `b5` / `b6` |
| 3.00 / 3.01 | +0.657 | +1.627 | 0.02046 | 0.01452 | 1.409 | 1.450 | +2.447 / +2.016 | `b5` / `b6` |
| 3.25 / 3.26 | +1.061 | +1.812 | 0.01732 | 0.01359 | 1.275 | 1.320 | +2.359 / +1.941 | `b5` / `b6` |
| 3.50 / 3.50 | +1.462 | +1.969 | 0.01490 | 0.01270 | 1.174 | 1.227 | +2.174 / +1.915 | `b5` / `b6` |
| 3.75 / 3.75 | +1.835 | +2.122 | 0.01294 | 0.01175 | 1.101 | 1.157 | +1.968 / +1.928 | `b5` / `b6` |
| **4.00 / 4.00** | **+2.082** | **+2.246** | **0.01159** | **0.01101** | **1.053** | **1.110** | +1.894 / +1.954 | `b5` / `b6` |

For comparison, the $v_w = 0.25$ large-box pair (`S2` / `S3`) shows comparable transient evolution (full 17-row series stored in `summary.json`):

| $(t - t_c)/R_{*,\mathrm{sim}}$ (`S2` / `S3`) | $s_{1\to2}^{\mathrm{cont}}$ (`S2`) | $s_{1\to2}^{\mathrm{cont}}$ (`S3`) | $P_{1,\mathrm{norm}}$ (`S2`) | $P_{1,\mathrm{norm}}$ (`S3`) | $P_{1,\mathrm{norm}}$ ratio `S3/S2` | Raw `FULL[1]` ratio `S3/S2` |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 / 0.01 | +2.060 | +2.132 | 0.07334 | 0.06580 | 0.897 | 1.065 |
| 1.01 / 1.00 | +2.067 | +1.257 | 0.07381 | 0.10111 | 1.370 | 1.665 |
| 2.01 / 2.01 | +2.586 | +1.222 | 0.05721 | 0.10706 | 1.871 | 2.153 |
| 3.01 / 3.01 | +2.802 | +1.057 | 0.05103 | 0.11206 | 2.196 | 2.451 |
| 4.01 / 4.00 | +2.792 | +1.377 | 0.04778 | 0.09453 | 1.978 | 2.263 |

**Explicit conclusion:** Between `2 R_*` and `4 R_*` after completion in `S6` and `S7`, $s_{1\to2}^{\mathrm{cont}}$ jumps from **`−0.036` and `+1.340`** to **`+2.082` and `+2.246`**, and is **still rising rapidly** at $t_{\mathrm{end}}$ (`+0.247` / `+0.124` over the last `0.25 R_*`, i.e., slopes `ds_{1->2}/d(t/R_*) ≈ +0.99` and `+0.49`), while the normalized bin-1 seed ratio drops monotonically from **`2.156`** (`1.25 R_*`) and **`1.908`** (`2.00 R_*`) to **`1.053`** (`4.00 R_*`; raw `FULL[1]` ratio `1.965 → 1.110`). We do **not** extend the frozen `N = 192` archive shards here; accordingly, **the `+2.082` / `+2.246` slopes and the `5.3%` normalized (`11.0%` raw) seed agreement are strictly end-time values at $t_{\mathrm{end}} = t_c + 4 R_{*,\mathrm{sim}}$ that do NOT constrain the asymptotic approach to $k^3$ or the converged cosmic variance of `b = 1`.**

### 5.3 Direct comparison with `arXiv:2409.03651v2` (*JHEP* **07** (2025) 217)

In `solve.cpp`, lines 350 and 363 define $\beta = v_w (8\pi N_{\mathrm{target}})^{1/3}/L$ (with $N_{\mathrm{target}} = 64$ or $512$) and $R_{*,\mathrm{sim}} = L / N_b^{1/3}$. By contrast, Caprini et al. (`arXiv:2409.03651v2`, Eq. (61)) define the mean bubble/sound-front separation using $\max(v_w, c_s)$:

$$R_{*,\mathrm{2409}}\,\beta = (8\pi)^{1/3}\max(v_w, c_s) \quad \Longrightarrow \quad \frac{R_{*,\mathrm{2409}}}{R_{*,\mathrm{sim}}} = \left(\frac{N_b}{N_{\mathrm{target}}}\right)^{1/3}\frac{\max(v_w, c_s)}{v_w}.$$

Because our subsonic deflagrations have $v_w < c_s = 1/\sqrt{3} = 0.5774$, $R_{*,\mathrm{2409}}$ is **`2.41–2.63×` larger** than $R_{*,\mathrm{sim}}$ at $v_w = 0.25$ and **`1.43–1.56×` larger** at $v_w = 0.42$. Converting all 8 shards into `arXiv:2409.03651` units ($\Delta_w = \Delta_{\mathrm{sh}} / \max(v_w, c_s)$, $\tilde{\Omega}_{\mathrm{GW}} = \frac{1}{4} S_{\mathrm{GW}} / (R_{*,\mathrm{2409}} \int K^2 dt)$):

| Shard | $v_w$ | $N_b$ | $R_{*,\mathrm{sim}}$ | $R_{*,\mathrm{2409}}$ | Ratio | $L/R_{*,\mathrm{2409}}$ | $t_{\mathrm{post}}/R_{*,\mathrm{2409}}$ | $\Delta_w$ | $k_{1,\mathrm{eff}} R_{*,\mathrm{2409}}/(2\pi)$ | $k_{p,\mathrm{eff}} R_{*,\mathrm{2409}}/(2\pi)$ (`b`) | $k_{\mathrm{gm}} R_{*,\mathrm{2409}}/(2\pi)$ | $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{tot}}$ | $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{post}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.25 | 94 | 42.227 | 110.85 | 2.63 | 1.732 | 1.52 | 0.5669 | 0.737 | 1.288 (`b2`) | 1.174 | 0.0191 | 0.0185 |
| 1 | 0.25 | 84 | 43.840 | 110.85 | 2.53 | 1.732 | 1.58 | 0.5669 | 0.737 | 0.737 (`b1`) | 1.056 | 0.0194 | 0.0166 |
| 2 | 0.25 | 581 | 23.010 | 55.43 | 2.41 | 3.464 | 1.66 | 0.5669 | **0.368** | 0.905 (`b3`) | 0.902 | 0.0261 | 0.0253 |
| 3 | 0.25 | 593 | 22.853 | 55.43 | 2.43 | 3.464 | 1.65 | 0.5669 | **0.368** | 0.905 (`b3`) | 0.858 | 0.0273 | 0.0279 |
| 4 | 0.42 | 94 | 42.227 | 65.98 | 1.56 | 2.910 | 2.56 | 0.2761 | 0.439 | 1.077 (`b3`) | 1.365 | 0.0179 | 0.0166 |
| 5 | 0.42 | 84 | 43.840 | 65.98 | 1.51 | 2.910 | 2.66 | 0.2761 | 0.439 | 1.077 (`b3`) | 1.125 | 0.0229 | 0.0239 |
| 6 | 0.42 | 581 | 23.010 | 32.99 | 1.43 | 5.820 | 2.79 | 0.2761 | **0.219** | 0.876 (`b5`) | 1.030 | 0.0247 | 0.0242 |
| 7 | 0.42 | 593 | 22.853 | 32.99 | 1.44 | 5.820 | 2.77 | 0.2761 | **0.219** | 1.052 (`b6`) | 1.033 | 0.0242 | 0.0245 |

`arXiv:2409.03651v2` fits its $N = 512$ runs ($\tilde{L}/v_w \in \{20, 40\}$, discarding the first 1 or 2 bins and integrating post-completion over $\tilde{t}_{\mathrm{end}} - \tilde{t}_{\mathrm{init}} = 16$, i.e., $\tau_{\mathrm{end}}/R_{*,\mathrm{2409}} = 16/[(8\pi)^{1/3} c_s] = 9.461$ for subsonic walls) with the double broken power law Eq. (53) ($n_1 = 3$, $n_2 = 1$, $n_3 = -3$ fixed for weak PTs, $a_1 = 3.6$, $a_2 = 2.4$), reporting:
- Knee (Eq. 59): $k_1 R_{*,\mathrm{2409}} / (2\pi) \simeq 0.39 \pm 0.1$.
- Upper break (Eq. 58): $k_2 R_{*,\mathrm{2409}} / (2\pi) \simeq (0.49 \pm 0.024)/\Delta_w$ **only for weak transitions** ($\alpha = 0.0046$), vs. $0.93 \pm 0.13$ (intermediate, $\alpha = 0.05$) and $0.45 \pm 0.042$ (strong, $\alpha = 0.5$) — explicitly stating *"for intermediate and strong PTs, we do not find any evidence for $k_2$ to be determined by $\xi_{\mathrm{shell}}$"*.
- Integrated efficiency (Eq. 62): $10^2 \tilde{\Omega}_{\mathrm{GW}} = 1.04^{+0.81}_{-0.67}$ ($\alpha=0.0046$), $1.64^{+0.29}_{-0.13}$ ($\alpha=0.05$), $3.11^{+0.25}_{-0.19}$ ($\alpha=0.5$).

Evaluating `arXiv:2409.03651` Eq. (53) directly at our exact $k_{\mathrm{eff}} R_{*,\mathrm{2409}}/(2\pi)$ bin centers explains both the slopes below `3` and the shoulder behavior:

| Pair & chord | $x_a \to x_b$ ($k_{\mathrm{eff}} R_{*,\mathrm{2409}}/(2\pi)$) | Data (`S2`/`S3` or `S6`/`S7`) | Eq. (53) int. ($k_1=0.39, k_2=0.93$) [`k_1=0.29..0.49`] | Eq. (53) weak ($k_1=0.39, k_2=0.49/\Delta_w$) |
|---|---:|---:|---:|---:|
| `S2`/`S3` (`b1→2`) | `0.368 → 0.644` | `+2.792` / `+1.377` | **`+0.919`** [`+0.569..+1.283`] | `+0.811` ($k_2 = 0.86$) |
| `S2`/`S3` (`b2→3`) | `0.644 → 0.905` | `+0.050` / `+0.180` | `−0.369` | `−0.536` |
| `S2`/`S3` (`b3→4`) | `0.905 → 1.172` | `−1.654` / `−1.860` | `−1.181` | `−1.350` |
| `S6`/`S7` (`b1→2`) | `0.219 → 0.383` | **`+2.082` / `+2.246`** | **`+2.215`** [`+1.756..+2.465`] | `+2.404` ($k_2 = 1.77$) |
| `S6`/`S7` (`b2→3`) | `0.383 → 0.539` | `+1.894` / `+1.954` | `+1.122` | `+1.589` |
| `S6`/`S7` (`b3→4`) | `0.539 → 0.698` | `+0.949` / `+0.868` | `+0.254` | `+1.042` |
| `S6`/`S7` (`b4→5`) | `0.698 → 0.876` | `+0.945` / `+0.144` | `−0.437` | `+0.660` |
| `S6`/`S7` (`b5→6`) | `0.876 → 1.052` | `−0.554` / `+0.005` | `−0.999` | `+0.329` |
| `S6`/`S7` (`b9→10`) | `1.556 → 1.734` | `−2.845` / `−3.010` | `−2.174` | `−0.804` |

1. **Why our slopes are below `3`:** In `arXiv:2409.03651`'s convention, our lowest bins do **not** lie deep in the causal $k \ll k_1$ regime! In `S6–S7` ($v_w = 0.42$), `b = 1` ($0.219$) is only $0.56\,k_1$ and `b = 2` ($0.383$) sits **directly on the knee** ($0.39 \pm 0.1$), so even an exact `k^3` far-IR template produces a `b = 1 → 2` chord slope of **`+2.215`** (`+1.756` to `+2.465`), right on top of our end-time `+2.082 / +2.246`. In `S2–S3` ($v_w = 0.25$), `b = 1` ($0.368$) is already on the knee and `b = 2` ($0.644$) sits near the peak ($k_{\mathrm{peak}} = 0.669$), giving an expected chord slope of only **`+0.919`** (`+0.569` to `+1.283`, near `S3`'s `+1.377`, with `S2`'s `+2.792` displaced upward by `b = 1` cosmic variance). Discrete `lround` binning, short post-completion duration ($t_{\mathrm{post}}/R_{*,\mathrm{2409}} = 1.65\text{–}2.79$ vs. $9.46$ in `arXiv:2409.03651`), and inclusion of pre-completion GW sourcing (`22.8%–48.2%` of total $S_{\mathrm{GW}}$) further prevent clean extraction of the asymptotic $k^3$ tail.
2. **Softening the shell-thickness claim at $\alpha = 0.08$:** Once rescaled from $R_{*,\mathrm{sim}}$ to $R_{*,\mathrm{2409}}$, **most of the apparent `1.79×` peak shift between $v_w = 0.25$ and $0.42$ disappears** — it came from $c_s / v_w$ (`2.31` vs. `1.37`, ratio `1.68×`) rather than the `2.05×` change in $\Delta_w$ (`0.5669 → 0.2761`). In `R_*,2409` units, the peak shifts only from `0.905` (`S2–S3`) to `0.876–1.052` (`S6–S7`, and `1.077` in `S4–S5`; $k_{\mathrm{gm}}: 0.858\text{–}0.902 \to 1.030\text{–}1.033$), and both pairs peak near `2409.03651`'s intermediate-PT $k_2 = 0.93 \pm 0.13$ (noting $k_2$ is a break parameter, not identically $k_{\mathrm{peak}}$). Because the `S6–S7` shoulder slopes (`b = 2 → 6`: `+1.89..+1.95 → +0.95/+0.87 → +0.94/+0.14 → −0.55/+0.01`) lie **between** `2409.03651`'s intermediate-PT ($k_2 = 0.93$, $k_{\mathrm{peak}} = 0.669$) and weak-PT ($k_2 = 1.77$, $k_{\mathrm{peak}} = 1.147$) Eq. (53) templates, and because we sample only 2 subsonic wall speeds at a single strength ($\alpha = 0.08$, close to intermediate $\alpha = 0.05$), without an $\alpha$ scan, fitted $k_e$, or well-resolved shock ($\Delta_{\mathrm{sh}} R_* = 3.65$ cells in `S6–S7`), **our data do NOT establish that shell thickness controls the shoulder or $k_2$ at $\alpha = 0.08$.** (The steeper `b = 10–24` slope at $v_w = 0.25$, `−8.8` vs. `−5.9`, also largely reflects higher $x = k R_{*,\mathrm{2409}}/(2\pi)$ where numerical viscosity acts; at $b = 9 \to 10$, `S6–S7` have slope `−2.85 / −3.01`, matching $n_3 = -3$, while `S2–S3` are already at `x = 2.66` with slope `−5.50 / −6.20`.)

### 5.4 Combined volume and resolution effects (correcting earlier volume-convergence claims)

Because $N = 192$ is fixed across all 8 production shards, increasing $L/R_{*,\mathrm{sim}}$ from `4.38–4.55` (`Nb = 84, 94`) to `8.34–8.40` (`Nb = 581, 593`) **simultaneously halves grid resolution per bubble** from **`R_* = 42.23–43.84` cells** to **`22.85–23.01` cells** (and halves $\Delta_{\mathrm{sh}} R_*$ from `6.73–6.99` to `3.64–3.67` cells at $v_w = 0.42$, driving `K_max/K_1D` from `0.96–0.98` down to `0.76–0.78`). Therefore, the observed shifts between small and large boxes — at $v_w = 0.42$: **`+12.9%`** in mean $Q_{\mathrm{GW}}^{\mathrm{int}}$ (`0.09353 ± 0.00978 → 0.10557 ± 0.00074`) and **`13.3×`** (`13.27×`) reduction in the two-seed half-range; at $v_w = 0.25$: **`+30.1%`** (`0.14895 ± 0.00166 → 0.19374 ± 0.00514`, where the two-seed half-range **increases `3.1×`**, `0.32×` drop factor) — are **combined volume and resolution effects from two seeds**, NOT pure volume convergence.

Our own runs at **fixed $L/R_{*,\mathrm{sim}}$** (`Nb = 94, dw = 1.0`, identical bubble geometry, varying only $N$) confirm a strong systematic resolution trend in $Q_{\mathrm{GW}}^{\mathrm{int}}$ (coarser $R_*$ in cells suppresses $K_{\max}$ and inflates $Q_{\mathrm{GW}}^{\mathrm{int}}$):

| Fixed $L/R_{*,\mathrm{sim}}$ | $v_w$ | Run | $N$ | $R_*$ (cells) | $R_*/d_w$ | $\Delta_{\mathrm{sh}} R_*$ (cells) | $K_{\max}$ | $Q_{\mathrm{GW}}^{\mathrm{int}}$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 4.547 | 0.42 | `S4` | 192 | 42.227 | 42.23 | 6.73 | 1.343e-2 | **0.08375** |
| 4.547 | 0.42 | `Test A orig` | 64 | 14.076 | 14.08 | 2.24 | 9.371e-3 | **0.11800** |
| 4.547 | 0.42 | `Test C Nb64_dw1.0` | 48 | 10.557 | 10.56 | 1.68 | 7.802e-3 | **0.13418** |
| 4.547 | 0.25 | `S0` | 192 | 42.227 | 42.23 | 13.82 | 5.681e-3 | **0.15061** |
| 4.547 | 0.25 | `Test A orig` | 64 | 14.076 | 14.08 | 4.61 | 4.637e-3 | **0.18896** |
| 4.547 | 0.25 | `Test C Nb64_dw1.0` | 48 | 10.557 | 10.56 | 3.46 | 4.136e-3 | **0.20687** |
| 8.344 | 0.42 | `S6` | 192 | 23.010 | 23.01 | 3.67 | 1.090e-2 | 0.10631 |
| 8.344 | 0.42 | `Test C Nb512_dw1.0` | 48 | 5.752 | 5.75 | 0.92 | 4.570e-3 | 0.19651 |
| 8.344 | 0.25 | `S2` | 192 | 23.010 | 23.01 | 7.53 | 5.570e-3 | 0.18859 |
| 8.344 | 0.25 | `Test C Nb512_dw1.0` | 48 | 5.752 | 5.75 | 1.88 | 3.098e-3 | 0.26035 |

A true pure-volume test requires holding $R_*$ in cells (and $d_w$, $\Delta_{\mathrm{sh}} R_*$) fixed while growing $N$ and $L$ together; no such matched-$R_*$ pair is included in this archive.

---

## 6. Exact 1D Self-Similar Hydrodynamics, Wall/Shock Resolution, and the $\alpha_{\bar{\theta}}$ Confound

Integrating the exact 1D self-similar relativistic fluid ODEs ($\partial_\mu T^{\mu\nu} = 0$) for constant $c_s^2$ (Rankine–Hugoniot residuals $\le 1.11 \times 10^{-16}$ at the wall and $\le 1.22 \times 10^{-5}$ at the shock due to `dxi = 1e-4` RK4 stopping step):

| $c_s^2$ | $\alpha_{\mathrm{in}}$ | $\alpha_{\bar{\theta}} = \alpha_{\mathrm{in}}/(3c_s^2)$ | $v_w$ | $v_f(\text{wall})$ | $\xi_{\mathrm{sh}}$ | $\Delta_{\mathrm{sh}} = \xi_{\mathrm{sh}}-v_w$ | $2\pi v_w/\Delta_{\mathrm{sh}}$ | $K_{1\mathrm{D}}$ | $\kappa_{1\mathrm{D}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/3 | 0.080 | 0.080 | 0.25 | 0.0650 | 0.5773 | 0.3273 | 4.80 | 0.00622 | 0.0778 |
| 1/3 | 0.080 | 0.080 | 0.42 | 0.1334 | 0.5794 | 0.1594 | 16.56 | 0.01399 | 0.1749 |
| 0.25 | 0.060 | 0.080 | 0.42 | 0.1491 | 0.5135 | 0.0935 | 28.22 | 0.01313 | 0.2189 |
| 0.20 | 0.048 | 0.080 | 0.42 | 0.1661 | 0.4786 | 0.0586 | 45.03 | 0.01294 | 0.2695 |
| 0.20 | 0.080 | 0.133 | 0.42 | 0.2098 | 0.4886 | 0.0686 | 38.47 | 0.02724 | 0.3405 |

**Wall-width tightening vs. combined volume+resolution test (Test C, `N = 48`):**
- At fixed `Nb = 94` (`R_* = 10.557` cells, `L/R_* = 4.547`), halving `d_wall: 1.0 → 0.5` ($R_*/d_w: 10.56 \to 21.11$ at **fixed $R_*$ in cells**) boosts $K_{\max}$ by **`+18.6%` / `+12.5%`** and lowers $Q_{\mathrm{GW}}^{\mathrm{int}}$ by **`−8.8%` / `−8.1%`** for $v_w = 0.25 / 0.42$. (At fixed `Nb = 581`, `R_* = 5.752` cells, halving `d_wall: 1.0 → 0.5` gives `dK_max = +32.9% / +26.2%` and `dQ = −8.8% / −10.6%`.)
- Comparing `Nb64_dw1.0` (`R_* = 10.557` cells, `dw = 1.0`, `R_*/dw = 10.56`, `L/R_* = 4.547`) to `Nb512_dw0.5` (`R_* = 5.752` cells, `dw = 0.5`, `R_*/dw = 11.50`, `L/R_* = 8.344`) holds $R_*/d_w$ roughly fixed **but halves $R_*$ in cells** (and $\Delta_{\mathrm{sh}} R_*$: `3.46 → 1.88` cells at $v_w = 0.25$, `1.68 → 0.92` cells at $v_w = 0.42$). The resulting **`+14.8%` ($v_w = 0.25$) and `+30.9%` ($v_w = 0.42$)** increases in $Q_{\mathrm{GW}}^{\mathrm{int}}$ (`dK_max = −0.5% / −26.1%`) are therefore **combined volume and grid-resolution effects**, NOT pure volume expansion. *(In archived `data/auxiliary_checks.json.gz`, these are stored under the legacy key names `pure_vol_dQ` and `pure_vol_dKmax`; `summary.json` relabels them `combined_vol_res_N48_*`.)*
- In the $N = 192$ `PC-5811` production runs, `Nb ≈ 89` ($R_* \approx 43$ cells) gives $\Delta_{\mathrm{sh}} R_* = 14.1$ ($v_w=0.25$) and $6.9$ ($v_w=0.42$) cells, matching $K_{1\mathrm{D}}$ within `0.91–1.03×` (`v_w=0.25`) and `0.96–0.98×` (`v_w=0.42`). At `Nb ≈ 587` ($R_* \approx 22.9$ cells), $\Delta_{\mathrm{sh}} R_*$ drops to **`3.65` cells** at $v_w = 0.42$, suppressing $K_{\max}$ to `0.755–0.779 × K_1D`.

**Implications for realistic non-bag EoS (Test D caveat):** Softening $c_s^2: 1/3 \to 0.20$ at matched $\alpha_{\bar{\theta}} = 0.08$ leaves exact $K_{1\mathrm{D}}$ nearly unchanged (`0.01399 → 0.01294`, `−7.5%`), whereas fixed $\alpha_{\mathrm{in}} = 0.08$ inflates $\alpha_{\bar{\theta}} \to 0.133$ and jumps $K_{1\mathrm{D}}$ by **`+94.7%`** (`0.02724`). Simultaneously, $\Delta_{\mathrm{sh}}$ collapses **`2.72×`** (`0.1594 → 0.0586`), pushing $2\pi v_w/\Delta_{\mathrm{sh}}$ from `16.6` to `45.0` — widening the scale separation where an intermediate Sound Shell plateau can form. In our small exploratory `N = 48, Nb = 512, dw = 0.5` probe (`auxiliary_checks.json.gz`, Test D), $\Delta_{\mathrm{sh}} R_*$ falls to **`0.34` cells** at $c_s^2 = 0.20$, severely under-resolving the shell ($K_{\max}$ drops `−49.2%` vs. `−7.5%` in 1D exact; fixed $\alpha_{\mathrm{in}}=0.08$ rises `+30.2%`). Resolving realistic-EoS deflagration IR knees at $L/R_* \ge 16$ with $\Delta_{\mathrm{sh}} R_* \ge 8$ cells will require $N \gtrsim 512$–$1024$ 3D grids at matched $\alpha_{\bar{\theta}}$ and $\Delta t_{\mathrm{after}} \gtrsim \text{few}\,L/c_s$.

---

## 7. Comparison with Verified Literature

| Reference | Relevance & comparison to `PC-5811` |
|---|---|
| C. Tian, X. Wang, C. Balázs, *Eur. Phys. J. C* **85**, 1091 (2025), [arXiv:2409.14505](https://arxiv.org/abs/2409.14505) | Posed-problem source computing GW spectra from cosmological FOPTs using precise effective-potential hydrodynamics (xSM) beyond bag approximations. |
| F. Hajkarim, G. White, Y. Xiao, *JCAP*, [arXiv:2512.20141](https://arxiv.org/abs/2512.20141) | Higher-diligence Sound Shell Model study restoring causal $k^3$ IR scaling; our `N=192` shards stop at $k_{\mathrm{eff}} R_* \simeq 0.954$ with slopes `+1.38`–`+2.79`, not yet reaching $k^3$. |
| J. Correia, M. Hindmarsh, K. Rummukainen, D. J. Weir, *Phys. Rev. D*, [arXiv:2505.17824](https://arxiv.org/abs/2505.17824) | Large-scale scalar-fluid simulations of strong FOPTs contrasting deflagrations and detonations (velocity UETCs, kinetic decay, and low-frequency evolution). |
| C. Tian, X. Wang, C. Balázs, [arXiv:2501.10244](https://arxiv.org/abs/2501.10244) | *DeepSSM* emulator trained on an expanding-universe Sound Shell Model; highlights sensitivity of sub-peak structure to shell thickness and expansion. |
| Linton & Searle, [arXiv:2606.27775](https://arxiv.org/abs/2606.27775) | *HydroGrav* C++ tool constructing exact-$V_{\mathrm{eff}}$ self-similar profiles and SSM GW spectra beyond bag/$\mu\nu$ models (linear, infinite-volume continuum baseline). |
| M. Hindmarsh, [arXiv:1608.04735](https://arxiv.org/abs/1608.04735); M. Hindmarsh & M. Hijazi, *JCAP* (2019), [arXiv:1909.10040](https://arxiv.org/abs/1909.10040) | Original Sound Shell Model predicting two characteristic scales ($R_*$ and shell thickness $\Delta_{\mathrm{sh}} R_*$) and intermediate/UV spectral breaks (see Sec. 5.3 caveats on testing shell-thickness control at $\alpha = 0.08$). |
| M. Hindmarsh, S. J. Huber, K. Rummukainen, D. J. Weir, *Phys. Rev. D* **96**, 103520 (2017); Erratum *PRD* **101**, 089902, [arXiv:1704.05871](https://arxiv.org/abs/1704.05871) | Acoustic GW spectrum shape and integrated efficiency $\tilde{\Omega}_{\mathrm{gw}} = 0.012$ (corrected from typo `0.12` in erratum); our integrated $\tilde{\Omega}_{\mathrm{GW}}^{\mathrm{tot}}(R_{*,\mathrm{2409}}) \in [0.0179, 0.0273]$ shares the $\mathcal{O}(10^{-2})$ scale (see Sec. 5.3 for direct comparison to `arXiv:2409.03651` Eq. (62)). |
| R.-G. Cai, S. Pi, M. Sasaki, [arXiv:1909.13728](https://arxiv.org/abs/1909.13728) | Universal $\Omega_{\mathrm{GW}} \propto k^3$ IR scaling when $k$ is smaller than all physical scales (peak, shell width, and inverse duration) — not yet reached here since `b=1–2` straddle the `arXiv:2409.03651` knee $k_1 R_{*,\mathrm{2409}}/(2\pi) = 0.39 \pm 0.1$. |
| A. Roper Pol, S. Procacci, C. Caprini, [arXiv:2308.12943](https://arxiv.org/abs/2308.12943) | Sound-shell GW characterization predicting causal $\Omega_{\mathrm{GW}} \sim k^3$ at small $k$, possibly followed by linear $\sim k$ at intermediate $k$ (cf. our unsettled end-time bending from `+2.1–+2.2` toward `+0.9` in `S6–S7`, Secs. 5.2–5.3). |
| C. Caprini, R. Jinno, T. Konstandin, A. Roper Pol, H. Rubira, I. Stomberg, *JHEP* **07** (2025) 217, [arXiv:2409.03651](https://arxiv.org/abs/2409.03651) | Direct benchmark for our Sec. 5.3 comparison: defines $R_* \beta = (8\pi)^{1/3}\max(v_w, c_s)$ (Eq. 61), reports $\tilde{\Omega}_{\mathrm{GW}} = 1.64^{+0.29}_{-0.13}\times10^{-2}$ at $\alpha = 0.05$ (Eq. 62; cf. our `0.0166–0.0239` at `Nb = 84–94`), $k^3$ IR scaling with knee $k_1 R_*/(2\pi) = 0.39 \pm 0.1$ (Eq. 59; our `b=1–2` straddle this knee), and $k_2 R_*/(2\pi) \propto 1/\Delta_w$ *only* for weak transitions ($\alpha = 0.0046$, Eq. 58), finding no shell-thickness control at $\alpha = 0.05$ or $0.5$. |
| C. Caprini, R. Durrer, T. Konstandin, G. Servant, [arXiv:0901.1661](https://arxiv.org/abs/0901.1661) | Foundational properties of phase-transition GW spectra and causal IR behavior. |
| F. Giese, T. Konstandin, J. van de Vis, *JCAP* (2020), [arXiv:2004.06995](https://arxiv.org/abs/2004.06995) | Pseudotrace strength $\alpha_{\bar{\theta}}$ and broken-phase $c_s$ energy budget explaining the hidden $\alpha_{\mathrm{in}}/(3 c_s^2)$ confound. |
| R. Jinno, T. Konstandin, H. Rubira, I. Stomberg, [arXiv:2209.04369](https://arxiv.org/abs/2209.04369) | Higgsless 3D hydro + projected-stress simulation methodology used by `solve.cpp`. |
| J. R. Espinosa, T. Konstandin, J. M. No, G. Servant, *JCAP* **1006**, 028 (2010), [arXiv:1004.4187](https://arxiv.org/abs/1004.4187) | Self-similar relativistic bubble hydrodynamics framework used for our exact 1D ODE benchmark. |
| P. Athron, C. Balázs, A. Fowlie, L. Morris, L. Wu, *Prog. Part. Nucl. Phys.*, [arXiv:2305.02357](https://arxiv.org/abs/2305.02357) | Review of cosmological phase transitions from perturbative potentials to GW spectra. |

---

## 8. Limitations & Path to Full Resolution

1. **Far-IR sampling:** Reaching $k R_* \le 0.2$ requires $L/R_* \gtrsim 32$ (4× larger box ratio than Shards 2–3/6–7) and $\ge 8$–$16$ seeds to control cosmic variance on the lowest bins.
2. **Realistic EoS with resolved shells:** Replace constant $c_s^2 = 1/3$ with $x$SM finite-temperature $(e_{\mathrm{th}}(T), p(T))$ tables (or asymmetric $c_{s,s}^2 \ne c_{s,b}^2$ matched at fixed $\alpha_{\bar{\theta}}$) while keeping $\Delta_{\mathrm{sh}} R_* \gtrsim 8$ cells (requiring $N \gtrsim 512\text{–}1024$ at $L/R_* \gtrsim 16$).
3. **Duration & expansion:** Evolve past $t_{\mathrm{after}} \gtrsim L/c_s$ (multiple acoustic periods of the longest mode) with nonzero $H R_*$, using `solve_fixed.cpp` (Nyquist fix, odd-step GW flush, deduplicated diagnostics).
