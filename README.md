# PC-015532: Small-$x$ Effective-Diffusivity Audit, Energy-Budget Closure, and Weak-to-Strong Braiding Scaling in Line-Tied 3D Reduced MHD

Partial, machine-verified contribution to Physics Commons problem **`PC-015532`** (*How much of the closed solar corona's heating comes from magnetic braiding?*).

## Summary of Verified Results

1. **Proposition 1 (Line-tied RMHD energy-budget identity):** Exact derivation of $\frac{d}{dt}(E_k + E_m) = S_{\mathrm{in}} - (Q_\nu + Q_\eta)$ with consistent Poynting-flux sign convention $S_z(z) = -B_0 \sum_{\mathbf{k}} k_\perp^2 \mathrm{Re}(\hat{\phi}_{\mathbf{k}}\hat{A}_{\mathbf{k}}^*)$ matching `solve.cpp.gz`.
2. **Theorem 2 (Small-$x$ $\frac{7}{6}$ effective-diffusivity limit of the archived code):** Proved in exact rational arithmetic (`fractions.Fraction`) that the 3-stage SSP-RK3 integrating-factor update *as implemented in `solve.cpp.gz`* (inconsistent stage-2 factor $E(+\Delta t/2)$ instead of $E(-\Delta t/2)$) has amplification factor $G(x) = \frac{5}{6}e^{-x} + \frac{1}{6}e^{-2x} = 1 - \frac{7}{6}x + \frac{3}{4}x^2 - \frac{13}{36}x^3 + O(x^4)$. Hence $-\ln G(x)/x \to \frac{7}{6}$ **only as $x = k_\perp^2 \nu \Delta t \to 0$** (spanning $[1.075, 1.167]$ over $x \in [5.3\times 10^{-4}, 2.11]$ in the 8 runs, with low-$k_\perp$ leading values $\nu_{\mathrm{eff}} \approx \frac{7}{6}\nu$, $\eta_{\mathrm{eff}} \approx \frac{7}{6}\eta$, $R_{m,\mathrm{eff}} \approx \frac{30000}{7} \approx 4285.71$, $\mathrm{Pm}_{\mathrm{eff}} = 1$). A consistent IF-SSP-RK3 step yields exact $G(x) = e^{-x}$.
3. **Audited 8-run 3D RMHD dataset (`results_0.json.gz`–`results_7.json.gz`):**
   - Verified SHA-256 digests of all 10 compressed artifacts in `data/manifest.json` and audited all **2,568** time-series rows (**2,008** stationary-window rows, $t_{\mathrm{end}} = 160.0$ reached in all 8 runs, exact `stats` and `q_per_slab` consistency, exponential spectral resolution $\mathrm{tail}_{E_m} \le 1.27\times 10^{-9}$).
   - Applying the low-$k_\perp$ $\frac{7}{6}$ multiplier collapses the global energy-balance residual from **16.66%–17.30%** to **0.002%–0.540%** (a **32.1×–7,321.6×** reduction).
   - Quantified weak-to-strong braiding saturation: $\tau_c = 20$ gives $\alpha(Q_{\mathrm{eff}}) = 2.0061, \alpha(S_{\mathrm{in}}) = 1.9820$ ($S_{\mathrm{in}}/v_p^2$ change $-6.5\%$); $\tau_c = 60$ gives $\alpha(Q_{\mathrm{eff}}) = 1.8865, \alpha(S_{\mathrm{in}}) = 1.8713$ ($S_{\mathrm{in}}/v_p^2$ change $-30.1\%$, $Q_{\mathrm{eff}}/v_p^2$ change $-26.9\%$, $f_{\mathrm{ohm}}: 0.8961 \to 0.7938$, $E_m/E_k: 12.04 \to 4.44$, $K_J: 2.566 \to 3.153$).
4. **Honest scope boundary & illustrative dimensional conversion:** See `proof.md` Section 4 for illustrative order-of-magnitude $S_{\mathrm{braid}}^{\mathrm{phys}}$ and $f_{\mathrm{braid}} = S_{\mathrm{braid}}^{\mathrm{phys}}/P_{\mathrm{loss}}$ estimates for active-region loops and diffuse closed corona using our archived dimensionless $\hat{S}_{\mathrm{in}}/\hat{v}_p^2 \in [2.48, 3.55]$, together with explicit caveats ($R_{m,\mathrm{eff}} \approx 4.29\times 10^3 \ll 10^{12}\text{--}10^{14}$, fixed $\mathrm{Pm}=1$, unstratified box, single seed per point).

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `0a468295427284fcb60ea6478ebd946eafc16f9045da94fd2e42be97ce128dc6`

## Repository Contents

- `proof.md` — full analytical derivations, Theorem 2, dataset audit tables, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `bash verify.sh`
- `candidate.json` — machine-readable summary of verified results
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized verification/derivation trace
