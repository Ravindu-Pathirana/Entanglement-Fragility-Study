# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

Research on how Bell-state entanglement degrades with circuit depth on the SpinQ Gemini Mini Pro (a two-qubit desktop NMR machine). Identity-equivalent blocks are appended after preparing |Φ+⟩, so any fidelity loss is attributable to noise.

- `docs/Topic1_Entanglement_Fragility_Proposal.pdf`: the research plan (sweeps A–F, metrics, timeline). It is the reference for what the study is meant to measure.
- `notebooks/Topic1_SpinQ_Gate_Design_Lab.ipynb`: main notebook. Pure NumPy toolkit and simulator, hardware job list, SpinQit runner and post-lab analysis.
- `notebooks/prog1.ipynb`: a teammate's self-contained Qiskit Aer simulation of five padding circuits. It shares no code with the lab notebook.
- `scripts/build_workbook.py`: defines the circuits and the run grid, and generates `lab/SpinQ_lab_results.xlsx`. `scripts/build_diagrams.py` imports it and draws `lab/circuit_diagrams.pdf`.
- `lab/`: the workbook people type measurements into, the printable circuits, and `originals/` (read-only, never edit).

There is no package, test suite or linter.

## Commands

Set up (Python 3.12):

```
python3.12 -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt
```

Rebuild the workbook and PDF (close Excel first), or only check the measured data:

```
python scripts/build_workbook.py && python scripts/build_diagrams.py
python scripts/build_workbook.py --check
```

Execute the lab notebook headlessly (works without SpinQit). This writes a copy, leaving the original's saved outputs alone:

```
python -m nbconvert --to notebook --execute notebooks/Topic1_SpinQ_Gate_Design_Lab.ipynb --output-dir <scratch dir>
```

The notebook's tests are inline `assert`s (native rewrites, gate targets, KAK circuit, ladders), so a clean run is the test pass. Cells depend on earlier ones; run top to bottom.

`prog1.ipynb` writes `counts.csv`, `fidelity_results.csv`, `fidelity_vs_depth.png` and `circuit_<c>_k<k>.png` to the working directory.

## Lab notebook architecture

Circuits are plain lists of `(name, qubits, params)` tuples built with `g(...)`. Everything operates on that representation:

1. `unitary()` gives the exact matrix; `to_native()` rewrites to the SpinQ set `{H, X, Y, Z, Rx, Ry, Rz, CX}`. A new gate type needs support in `op_matrix`/`_two_q`, a rule in `to_native`, and a case in `inverse` if used in ladders. `CRx` currently has a matrix but no native rewrite.
2. `register()` verifies a design against its target matrix and stores the native circuit in `LIB`.
3. `run_density()` and `probs()` simulate with the `NOISE` dict.
4. `build_jobs()` builds `JOBS`, one entry per circuit and readout basis. `run_jobs(prefixes)` runs them through SpinQit into `RESULTS`.
5. Section 8 fits `F = 1/4 + A f^n` (n = CNOT count) to the `P1_ladderA_k{k}_{ZZ,XX,YY}` entries.

Job names are the interface between steps 4 and 5: the prefix (`check`, `P1`–`P4`) selects the lab priority, and the analysis looks results up by exact name. The k list `[0, 1, 2, 3, 4, 6, 8]` is hardcoded in both places, so change them together.

## Workbook generation

- Change the workbook or diagrams through the scripts, never by patching the `.xlsx` or PDF: both are overwritten on rebuild. `K_MAX` and `BELL_STATE_BLOCKS` are at the top of `build_workbook.py`.
- Measured data lives only in the yellow cells of the workbook. A rebuild reads them back by (repeat, circuit, Bell state, k, readout), saves a dated backup, and aborts if any value would be lost. Column positions in `read_data()`, `build()` and `preservation_check()` must stay in step.
- `circuit()` is the single definition used for simulation, CNOT counts and drawings.
- Simulated values come from executing functions out of the lab notebook (`load_simulator()`), so renaming those functions breaks the build.
- Excel repairs or refuses charts whose error bars have `<minus>` before `<plus>`, which is openpyxl's default. The override in `build()` fixes this.

## Conventions that are easy to break

- **Bit order:** the lab notebook uses `|q0 q1>` with q0 on the left, and probabilities ordered 00, 01, 10, 11. Qiskit count strings in `prog1.ipynb` put q0 on the right. The correlators used are symmetric, but any per-qubit quantity is not. On hardware, confirm with the `check_bitorder_Xq0` job and set `BIT_ORDER`.
- **Compare unitaries up to global phase** with `same_up_to_phase`, not `allclose`.
- **Never let a compiler optimise depth circuits.** Compile SpinQit at level 0; `prog1.ipynb` uses barriers for the same reason. Otherwise the identity pairs are cancelled.
- **Bell fidelity** is `F = (1 + <XX> - <YY> + <ZZ>) / 4` for |Φ+⟩, from three readout settings. F > 0.5 certifies entanglement.
- **`p1` differs between notebooks:** the lab's `depol_1q` applies each Pauli with probability p/3, while Qiskit's `depolarizing_error(p, 1)` mixes toward I/2 with weight p. The values are not interchangeable. The lab also adds dephasing per CNOT and readout error, which `prog1.ipynb` does not.

## Data status

- Hardware data is in `lab/SpinQ_lab_results.xlsx`, entered by hand. Some values are suspect and listed on its Data issues sheet; do not correct them without asking. The notebooks contain no hardware data. Noise parameters in both notebooks are placeholders, and the proposal uses a third set (1q 1%, 2q 2%). Section 8 falls back to simulated data when `RESULTS` has no `P1` entries. Never present these numbers as measurements.
- `save_results()` writes `topic1_results.json`, but no code loads it back; `RESULTS` must be repopulated manually in a new session.
- Describe measured entanglement as *pseudo-entanglement* of the normalised pseudo-pure state, as the proposal does, since the NMR ensemble itself is separable.
- The proposal's single-qubit H·H, Rz, idle-delay and ZNE sweeps are not implemented in either notebook or the workbook.
- `NMR_SETTINGS` holds the machine login; keep the real password out of the saved notebook.
