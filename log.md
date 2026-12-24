# Verification Log — PC-015532

- Compressed 10 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_7.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, compiled binary, and stdout/stderr logs from the repository.
- Derived Proposition 1 (exact line-tied RMHD energy conservation and Poynting-flux sign convention matching `solve.cpp.gz`).
- Discovered and proved Theorem 2 (`x -> 0` limit `7/6` effective-diffusivity multiplier arising from the inconsistent stage-2 `E(+dt/2)` factor in this specific `solve.cpp.gz`, with `G(x) = (5/6)e^(-x) + (1/6)e^(-2x)` giving `-ln G(x)/x in [1.075, 1.167]` across `x in [5.3e-4, 2.11]` in the 8 runs; consistent IF-SSP-RK3 gives `G(x) = e^(-x)`), collapsing the reported global energy-balance residual across all 8 runs from `16.66%–17.30%` to `0.002%–0.540%` (`32.1x–7,321.6x` reduction).
- Audited all 8 completed RMHD runs (`t_end = 160.0`, `2,568` time-series rows, `2,008` stationary-window rows, `q_per_slab` sums, exponential spectral resolution `tail_Em <= 1.27e-9`), quantifying weak-to-strong braiding saturation across `v_p in {0.005, 0.015, 0.030, 0.050}` and `tau_c in {20, 60}`.
- Verified all cited references via web search (Parker 1972; Pontin & Hornig 2020; Chitta et al. 2022; Johnston et al. 2025; Chen et al. 2025).
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256 `0a468295427284fcb60ea6478ebd946eafc16f9045da94fd2e42be97ce128dc6`) and `12/12` fail-closed tamper tests rejected.
