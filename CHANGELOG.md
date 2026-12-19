# Changelog

## 19 December 2026

**Measured data:** unchanged. All 206 typed cells were moved by circuit, Bell state, k, readout and repeat, then compared with `lab/originals/SpinQ_lab_results_ORIGINAL.xlsx`. Hand-inserted rows with no repeat number were placed in repeat 1.

### Workbook
- Every circuit type now uses every k from 0 to `K_MAX` (6).
- New Bell-state task: Φ−, Ψ+ and Ψ− on CNOT pairs and X·X pairs, for every k.
- New columns: Run order (shuffled, fixed seed), Bell state, Ideal E, Ideal F. Time of run is required for new runs.
- **Run numbers have changed.** Notes that use the old run numbers need the old workbook.
- Blank cells count as 0 once a row has a value. Rows whose total is not about 1, 100 or at least 200 are no longer used in Results.
- On the Density matrix sheet the off-diagonal value must be typed. A blank there is not taken as 0.
- New sheets: Oscillation, By CNOT count, Bell states, Data issues, Chart data.
- Results finds rows by circuit, Bell state, k and repeat, so adding rows does not break it. Fits now show error per CNOT, R² and residuals.
- The SWAP k = 1 YY row had a damaged formula and was shown as "Missing value". It now works.

### Oscillation test
The even/odd test needs 3 standard errors, not 2. In simulations with no oscillation, 2 was crossed in about 8–25% of tests and 3 in about 1–7%, depending on the size of the repeat spread.

### PDF
- 73 pages: summary, clickable contents, checks, then one page per circuit with its run numbers. Bookmarks by section and k.

### Rz angle
- The YY readout gate is now written as Rz 270° instead of −90°, because SpinQ accepts only 0–720°. The two give identical measurement results.

### Rebuilding
1. Close the workbook in Excel.
2. Change `K_MAX` or `BELL_STATE_BLOCKS` at the top of `scripts/build_workbook.py` if needed.
3. Run `python scripts/build_workbook.py`, then `python scripts/build_diagrams.py`.

The script reads everything typed in the current workbook, saves a dated backup, and stops without replacing the file if any value would be lost. Run-order numbers already given are kept.
Other commands: `python scripts/build_workbook.py --check` repeats the data check, and `--analyse` prints the damped-cosine fit.
