# Entanglement Fragility Study

How quickly does a Bell state lose its entanglement as a circuit gets deeper? This project measures that on the SpinQ Gemini Mini Pro, a two-qubit desktop NMR quantum computer.

Each circuit prepares a Bell state, then adds *k* blocks of gates that should change nothing. Any drop in fidelity therefore comes from noise. Comparing different blocks shows which gates do the most damage.

**Status:** measurements are in progress. The simulated values use placeholder noise settings and are not a prediction for the machine.

## What is here

| Path | Contents |
|---|---|
| `docs/` | Research proposal |
| `notebooks/Topic1_SpinQ_Gate_Design_Lab.ipynb` | Gate design toolkit, noisy simulator and analysis |
| `notebooks/prog1.ipynb` | Separate Qiskit simulation of five circuit types |
| `lab/SpinQ_lab_results.xlsx` | Run list, measured values, results and graphs |
| `lab/circuit_diagrams.pdf` | Every circuit to build on the machine |
| `lab/circuits/` | The same diagrams as images |
| `lab/originals/` | First versions of the workbook and PDF, kept unchanged |
| `scripts/` | Python scripts that build the workbook and diagrams |
| `CHANGELOG.md` | What changed and when |

## Setup

Needs Python 3.12.

```bash
git clone https://github.com/Ravindu-Pathirana/Entanglement-Fragility-Study.git
cd Entanglement-Fragility-Study
python3.12 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Open the notebooks with `jupyter lab`. SpinQit is needed only to run circuits from code on the SpinQ machine; install it on the lab PC.

## Taking measurements

1. Open `lab/SpinQ_lab_results.xlsx` and read the **Start here** sheet.
2. Follow the **Run order** column and build each circuit from `lab/circuit_diagrams.pdf`.
3. Type the results and the time in the yellow cells. The results and graphs update by themselves.

## Rebuilding the workbook and diagrams

Close the workbook in Excel, then run:

```bash
python scripts/build_workbook.py
python scripts/build_diagrams.py
```

Measured values are kept, and a dated backup is saved first. To use more blocks, change `K_MAX` at the top of `scripts/build_workbook.py`.

## Circuits

| Circuit | One block |
|---|---|
| CNOT pairs | CNOT, CNOT |
| X·X pairs | X, X on q0 |
| Ry rotations | Ry(60°) on both qubits |
| SWAP | three alternating CNOTs |
| Bell echo | CNOT, H, H, CNOT |

Fidelity comes from three readouts. For Φ+, F = (1 + ⟨XX⟩ − ⟨YY⟩ + ⟨ZZ⟩) / 4, and F > 0.5 shows entanglement. Because the machine works with a large ensemble of molecules, this is *pseudo-entanglement* of the pseudo-pure state.
