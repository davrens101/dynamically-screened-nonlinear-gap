# Replay and proof binding

Run from the repository root, with `uv` installed. These commands use the same entrypoints, packages and thread settings as the recorded macOS/arm64 runs, but write separate local receipts instead of replacing the deposited ones.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --python 3.12 --with numpy==2.2.6 --with scipy==1.14.1 --with mpmath==1.4.1 python -B negative/replay.py --out negative/replay-local.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --no-project --python 3.12 --with numpy==2.2.6 --with scipy==1.14.1 --with mpmath==1.4.1 python -B zero/replay.py --out zero/replay-local.json
```

| Run | Exit | Evidence |
|---|---:|---|
| Negative strength, `publish-gap-negative-final-20261130` | 0 | `negative/replay-receipt.json`: `all_checks_passed` is true; all serialized numeric values are finite. Comparison to the preceding run excluding `wall_seconds`: exit 0. |
| Zero strength, `publish-gap-zero-repair-20261130` | 0 | `zero/replay-receipt-R2.json`: proof assertions and separate float64 diagnostic assertions passed. Mac output manifest verification exited 0. |

The recorded runs emitted NumPy `matmul` runtime warnings (divide-by-zero, overflow and invalid) in the float64 matrix calculations. Those calculations are not proof certificates; neither the analytic negative-strength exclusion nor the zero-strength interval path depends on them. Floating diagnostics may vary between platforms. Negative-strength sampled Ritz values are not certified spectral ranks, and the samples do not certify a continuum crossing or its absence.

## Exact zero-strength R2 certificate binding

The corrected R2 proof integrates a pointwise envelope before taking differences of energy-dependent widths, raises the lowest coordinate weight by 15%, and uses the affine-space embedding for differences. Its fresh run encloses the dimensionless derivative-envelope integral near 1.65940506 (below 5/3) and the finite-core weighted row upper bounds near 0.97194608, 0.85717252 and 0.44711657. The finite-$j$ matrix outputs are power-iteration Rayleigh estimates and an estimated bisection midpoint, not eigenpair, width-convergence or crossing certificates.

```text
950df9df5f4cf789b716f5a84d53e4e4ed9a40054d50ee644599916b09830fe4  zero/PROOF-R2.md
a312a97aa6d5669b732b57f88cae7cdb01d5f79544371dcd1aa90f07cc2ba586  zero/replay.py
2a32df5a96636db6217bf9bae192729e6cc4732c2b0d2f98fe948afeab033e94  zero/replay-receipt-R2.json
```

`dependency/main-R2.tex` is a line-stable mathematical reference snapshot. Its attribution block, declarations and companion bibliography entry were prepared for distribution; the mathematical text and line numbers used by the proofs are unchanged. The citable full-band preprint is linked from the report.

The final report was built with Tectonic (`tectonic --keep-logs --outdir <directory> main.tex` from `paper/`, Mac run `publish-gap-paper-repair-20261130`, exit 0). The collected build-output manifest verification also exited 0.
