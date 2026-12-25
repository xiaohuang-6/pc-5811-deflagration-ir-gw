# Technical Audit Report: PC-5811 (Partial Result)

## 1. Posed Problem & Honest Scope Gap

`PC-5811` (`PC-005811`) — *Infrared spectral structure of acoustic gravitational waves from deflagrations under realistic equations of state*:

> In a thermal first-order cosmological transition with subsonic bubble-wall propagation, compression waves can continue to generate gravitational radiation after bubbles collide. Simulations of the real-singlet extension of the Standard Model use fluid equations of state derived from the finite-temperature potential and suggest additional spectral structure at frequencies below the main acoustic peak. Finite boxes limit the wavelengths that were sampled. For the deflagration benchmarks and a stated nucleation history, determine the fluid-sourced gravitational-wave energy density per logarithmic wavenumber at wavelengths comparable to or longer than the mean bubble separation, with controlled volume and resolution. Resolve the approach to the far-infrared scaling and test whether there are additional knees, where they occur relative to the mean bubble-separation scale, and how they depend on the evolving flow and the equation of state.

**What this partial result covers vs. does not cover:**

- **Covered:** 8 completed $N = 192$ 3D periodic Higgsless relativistic hydrodynamics simulations (`results_0`–`results_7`) forming a paired $2 \times 2 \times 2$ design: 2 nucleation realizations (`seed = 152, 321`, yielding identical bubble centers `(bx, by, bz)` and counts $N_b \in \{94, 84, 581, 593\}$ across wall speeds), 2 box-to-bubble ratios ($L/R_* \in \{4.380\text{–}4.547,\; 8.344\text{–}8.401\}$), and 2 subsonic deflagration wall speeds ($v_w \in \{0.25, 0.42\}$), evolved to $t_{\mathrm{end}} = t_c + 4 R_*$ with `final = true`, zero NaN/Inf, energy drift $\le 1.85 \times 10^{-12}$, and momentum drift $\le 6.54 \times 10^{-17}$. Includes a complete line-by-line solver audit, patched `solve_fixed.cpp`, local differential verification (Nyquist, timestep/quadrature, odd-step flush, wall-width vs. volume separation), exact 1D self-similar deflagration benchmarks, discrete shell-occupancy correction, and an exploratory non-bag constant-$c_s^2$ check.
- **Not covered (why this is partial):**
  1. **EoS gap:** All 8 $N = 192$ runs set `cs2 = 1/3` (exact bag EoS, $\alpha_{\mathrm{in}} = \alpha_{\bar{\theta}} = 0.08$, $H R_* = 0$, `slow = growth = 0`). They do **not** simulate realistic temperature-dependent $x$SM equations of state or asymmetric $c_{s,s}^2 \ne c_{s,b}^2$.
  2. **Far-IR gap:** Even at $L/R_* \simeq 8.40$, the fundamental box mode is $k_1 R_* = 0.748$ (and its bin-1 effective mean is $k_{1,\mathrm{eff}} R_* = 0.954$). Thus the dataset does **not** sample $k R_* \ll 1$ and cannot measure the asymptotic causal $k^3$ tail directly.
  3. **Duration & cosmic-variance gap:** $t_{\mathrm{after}} = 4 R_*$ corresponds to only `0.28` (`Nb ≈ 587`) or `0.51–0.53` (`Nb ≈ 89`) acoustic oscillation periods of the fundamental mode $b = 1$ ($\tau_{\mathrm{sw}}/R_* \approx 10.5\text{–}17.2$), and only 2 seeds are available per configuration.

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
- Normalized peak amplitude $Q_{\mathrm{peak}}/3$ is `0.041–0.058` ($v_w = 0.25$) and `0.020–0.028` ($v_w = 0.42$), compatible in order of magnitude with Hindmarsh et al. (2017) Erratum's $\tilde{\Omega}_{\mathrm{gw}} = 0.012$ (noting $v_w=0.25$ is still actively sourcing with thick overlapping shells and $40\%\text{–}48\%$ pre-completion power, and our $Q_{\mathrm{GW}}$ uses $\int K^2 dt$ over the full run rather than asymptotic stationary $\tau_{\mathrm{sw}}$).

---

## 5. Infrared Spectral Structure, Knee/Shoulder, and Volume Convergence

### 5.1 Shell-corrected spectrum $P_{\mathrm{cont}}(b) / (R_* \int K^2 dt)$ in the largest boxes ($L/R_* \simeq 8.37$)

| Bin | $k_{\mathrm{eff}} R_*$ (`S2`/`S3`) | `S2` ($v_w=0.25$) | `S3` ($v_w=0.25$) | `S6` ($v_w=0.42$) | `S7` ($v_w=0.42$) | Local slope `S6` / `S7` |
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

Key spectral findings:

1. **No asymptotic $k^3$ tail yet reached:** Across `b = 1 → 2` ($k_{\mathrm{eff}} R_* \simeq 0.96 \to 1.67$), all large-box slopes remain strictly below `+3`: `+2.79` (`S2`), `+1.38` (`S3`), `+2.08` (`S6`), `+2.25` (`S7`). Moreover, the per-mode tensor power `FULL[b] / n_b` is still monotonically decreasing across `b = 1..15` (it has not yet reached a white-noise plateau).
2. **Cosmic variance dominates `b = 1` at $v_w = 0.25$:** Between the two seeds at $L/R_* \simeq 8.37$, `P_cont(b=1)` jumps by **`1.98×`** (`0.0478` vs. `0.0945`) because `b = 1` contains only 18 weighted (9 independent complex) Fourier modes, shifting the local `b = 1→2` slope from `+2.79` to `+1.38`. At $v_w = 0.42$, the two seeds agree to **`5.3%`** at `b = 1`.
3. **Clear shell-thickness-controlled shoulder/knee between $v_w = 0.25$ and $0.42$:** At $v_w = 0.25$, the compressed shell is thick ($\Delta_{\mathrm{sh}} = \xi_{\mathrm{sh}} - v_w = 0.3273$), merging the $R_*$ and shell-thickness scales into a single narrow peak at $k_{\mathrm{eff}} R_* \simeq 2.35$, followed by a steep falloff (`slope −8.8` over `b = 10–24`). At $v_w = 0.42$, the shell is **`2.05×` thinner** ($\Delta_{\mathrm{sh}} = 0.1594$), shifting the broad peak to $k_{\mathrm{eff}} R_* \simeq 3.84\text{–}4.58$ and producing a smooth sub-peak shoulder/knee where the local slope bends from `+2.1–2.2` (`0.96–1.68`) → `+1.9` (`1.68–2.35`) → `+0.9` (`2.35–3.05`) → plateau (`3.05–4.6`), consistent with the two-scale Sound Shell Model transition between $R_*^{-1}$ and $(\Delta_{\mathrm{sh}} R_*)^{-1}$ (Hindmarsh 2018; Hindmarsh & Hijazi 2019; Roper Pol, Procacci & Caprini 2023). No sharp secondary peak below $R_*^{-1}$ is resolved inside $k_{\mathrm{eff}} R_* \ge 0.95$.
4. **Volume convergence (`L/R*: 4.46 → 8.37`):** At $v_w = 0.42$, the seed half-range in $Q_{\mathrm{GW}}^{\mathrm{int}}$ drops **`13.3×`** (`0.00978 → 0.00074`) when box volume increases **`6.6×`**, and $Q_{\mathrm{GW}}^{\mathrm{int}}$ rises **`+12.9%`** (`0.09353 → 0.10557`). At $v_w = 0.25$, $Q_{\mathrm{GW}}^{\mathrm{int}}$ rises **`+30.1%`** (`0.14895 → 0.19374`).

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

**Isolating wall-width resolution vs. box volume (Test C, `N = 48`):**
- At $v_w = 0.25$ and $0.42$, halving `d_wall: 1.0 → 0.5` at fixed `Nb = 64` ($R_*/d_w: 10.6 \to 21.1$) boosts $K_{\max}$ by **`+18.6%` / `+12.5%`** and lowers $Q_{\mathrm{GW}}^{\mathrm{int}}$ by **`−8.8%` / `−8.1%`**.
- Conversely, increasing volume $L/R_*: 4.55 \to 8.34$ at fixed $R_*/d_w \approx 11$ raises $Q_{\mathrm{GW}}^{\mathrm{int}}$ by **`+14.8%` (`v_w = 0.25`) and `+30.9%` (`v_w = 0.42`)**.
- In the $N = 192$ `PC-5811` production runs, `Nb ≈ 89` ($R_* \approx 43$) gives $\Delta_{\mathrm{sh}} R_* = 14.1$ ($v_w=0.25$) and $6.9$ ($v_w=0.42$) cells, matching $K_{1\mathrm{D}}$ within `0.91–1.03×` (`v_w=0.25`) and `0.96–0.98×` (`v_w=0.42`). At `Nb ≈ 587` ($R_* \approx 22.9$), $\Delta_{\mathrm{sh}} R_*$ drops to **`3.65` cells** at $v_w = 0.42$, suppressing $K_{\max}$ to `0.755–0.779 × K_1D`.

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
| M. Hindmarsh, [arXiv:1608.04735](https://arxiv.org/abs/1608.04735); M. Hindmarsh & M. Hijazi, *JCAP* (2019), [arXiv:1909.10040](https://arxiv.org/abs/1909.10040) | Original Sound Shell Model predicting two characteristic scales ($R_*$ and shell thickness $\Delta_{\mathrm{sh}} R_*$) and intermediate/UV spectral breaks matching the `v_w = 0.25 → 0.42` shoulder shift seen here. |
| M. Hindmarsh, S. J. Huber, K. Rummukainen, D. J. Weir, *Phys. Rev. D* **96**, 103520 (2017); Erratum *PRD* **101**, 089902, [arXiv:1704.05871](https://arxiv.org/abs/1704.05871) | Acoustic GW spectrum shape and peak efficiency $\tilde{\Omega}_{\mathrm{gw}} = 0.012$ (corrected from typo `0.12` in erratum); our $Q_{\mathrm{peak}}/3 \in [0.020, 0.058]$ shares the $\mathcal{O}(10^{-2})$ scale while noting shorter sourcing duration and active growth. |
| R.-G. Cai, S. Pi, M. Sasaki, [arXiv:1909.13728](https://arxiv.org/abs/1909.13728) | Universal $\Omega_{\mathrm{GW}} \propto k^3$ IR scaling when $k$ is smaller than all physical scales (peak, shell width, and inverse duration) — violated at $k_{\mathrm{eff}} R_* \simeq 0.96$ in these finite boxes. |
| A. Roper Pol, S. Procacci, C. Caprini, [arXiv:2308.12943](https://arxiv.org/abs/2308.12943) | Sound-shell GW characterization predicting causal $\Omega_{\mathrm{GW}} \sim k^3$ at small $k$, possibly followed by linear $\sim k$ at intermediate $k$ — matching our smooth flattening from `+2.2` toward `+0.9` between $k_{\mathrm{eff}} R_* \simeq 1$ and $3$ at $v_w = 0.42$. |
| C. Caprini, R. Jinno, T. Konstandin, A. Roper Pol, H. Rubira, I. Stomberg, [arXiv:2409.03651](https://arxiv.org/abs/2409.03651) | Weak-to-strong fluid GW framework motivating our $\int K(t)^2\,dt$ normalization. |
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
