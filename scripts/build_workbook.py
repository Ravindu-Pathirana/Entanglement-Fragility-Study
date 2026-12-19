#!/usr/bin/env python3
"""Build SpinQ_lab_results.xlsx (and the diagram images) from one circuit definition.

    python scripts/build_workbook.py             rebuild the workbook, keeping all measured data
    python scripts/build_workbook.py --analyse   only print the oscillation analysis
    python scripts/build_workbook.py --check     only re-run the measured-data check

Then run scripts/build_diagrams.py for the PDF. Needs the packages in requirements.txt.

Measured data: the first build reads SpinQ_lab_results_ORIGINAL.xlsx. Later builds read the
current workbook, after saving a time-stamped backup, so nothing typed since is lost.
"""
# ===================== SETTINGS =====================
K_MAX = 6                                        # every circuit type uses k = 0..K_MAX
BELL_STATE_BLOCKS = ["CNOT pairs", "X·X pairs"]  # block types that also get Φ−, Ψ+, Ψ−
SEED = 20261219                                  # seed for the shuffled run order
NOISE = dict(p1=0.005, p2=0.04, pphi=0.02, pm=0.01)   # placeholder noise
CNOT_LIMIT = 10                                  # more CNOTs than this = optional
# ====================================================
import contextlib, io, json, math, random, shutil, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "lab"
NOTEBOOK = ROOT / "notebooks" / "Topic1_SpinQ_Gate_Design_Lab.ipynb"
TARGET = HERE / "SpinQ_lab_results.xlsx"
ORIGINAL = HERE / "originals" / "SpinQ_lab_results_ORIGINAL.xlsx"
PNG_DIR = HERE / "circuits"
BASES = ("ZZ", "XX", "YY")

# ---------------- the one circuit definition ----------------
H = lambda q: ("H", (q,), ())
X = lambda q: ("X", (q,), ())
RY = lambda q: ("Ry", (q,), (math.pi / 3,))
RZ = lambda q: ("Rz", (q,), (3 * math.pi / 2,))   # 270° = −90° up to a global phase; SpinQ accepts only 0–720°
CX = lambda c, t: ("CX", (c, t), ())

BLOCKS = {
    "CNOT pairs": dict(ops=[CX(0, 1), CX(0, 1)], slug="cnot", short="CNOT, CNOT", text="CNOT, CNOT (control q0)",
                       source="Both: your G9 ladder = teammate circuit 3"),
    "X·X pairs": dict(ops=[X(0), X(0)], slug="xx", short="X, X on q0", text="X on q0, X on q0", source="Teammate circuit 1"),
    "Ry rotations": dict(ops=[RY(0), RY(1)], slug="ry", short="Ry(60°) on both qubits", text="Ry(60°) on q0 and q1 together",
                         source="Teammate circuit 2"),
    "SWAP": dict(ops=[CX(0, 1), CX(1, 0), CX(0, 1)], slug="swap", short="CNOT q0→q1, q1→q0, q0→q1",
                 text="CNOT (control q0), CNOT (control q1), CNOT (control q0)", source="Teammate circuit 4"),
    "Bell echo": dict(ops=[CX(0, 1), H(0), H(0), CX(0, 1)], slug="echo", short="CNOT, H, H, CNOT",
                      text="CNOT (control q0), H on q0, H on q0, CNOT (control q0)", source="Teammate circuit 5"),
}
# s = ideal (XX, YY, ZZ); off = density-matrix entry that carries the coherence
STATES = {
    "Φ+": dict(prep=[H(0), CX(0, 1)], s=(1, -1, 1), off=(0, 3), slug="", text="H q0, CNOT"),
    "Φ−": dict(prep=[X(0), H(0), CX(0, 1)], s=(-1, 1, 1), off=(0, 3), slug="phi-minus", text="X q0, H q0, CNOT"),
    "Ψ+": dict(prep=[X(1), H(0), CX(0, 1)], s=(1, 1, -1), off=(1, 2), slug="psi-plus", text="X q1, H q0, CNOT"),
    "Ψ−": dict(prep=[X(0), X(1), H(0), CX(0, 1)], s=(-1, -1, -1), off=(1, 2), slug="psi-minus", text="X q0, X q1, H q0, CNOT"),
}
READOUT = {"ZZ": [], "XX": [H(0), H(1)], "YY": [RZ(0), H(0), RZ(1), H(1)]}
BASE = "Baseline"


def circuit(cfg):
    """Gate list for (circuit type, Bell state, k), without readout gates."""
    name, st, k = cfg
    return STATES[st]["prep"] + (BLOCKS[name]["ops"] * k if name != BASE else [])


def cnots(cfg): return sum(len(o[1]) == 2 for o in circuit(cfg))
def block_cnots(name): return sum(len(o[1]) == 2 for o in BLOCKS[name]["ops"])
def optional(cfg): return cnots(cfg) > CNOT_LIMIT
def sign(st, basis): return dict(zip(("XX", "YY", "ZZ"), STATES[st]["s"]))[basis]
def ideal_text(st, basis): return "00 and 11" if sign(st, basis) > 0 else "01 and 10"
def off_label(st): return "ρ 00,11" if STATES[st]["off"] == (0, 3) else "ρ 01,10"


def title(cfg):
    name, st, k = cfg
    if name == BASE:
        return "Baseline Bell state (k = 0)" if st == "Φ+" else f"Baseline {st} (k = 0)"
    return f"{name}, k = {k}" if st == "Φ+" else f"{name}, {st}, k = {k}"


def cid(cfg, basis):
    name, st, k = cfg
    return "_".join(x for x in ("baseline" if name == BASE else BLOCKS[name]["slug"], STATES[st]["slug"], f"k{k}", basis) if x)


# ---------------- simulator: the notebook's own code ----------------
def load_simulator():
    nb = json.load(open(NOTEBOOK)); ns = {}
    want = ("def op_matrix", "NATIVE = {", "def concurrence", "def run_density", "def readout_suffix")
    with contextlib.redirect_stdout(io.StringIO()):
        for c in nb["cells"]:
            src = "".join(c["source"])
            if c["cell_type"] == "code" and any(w in src for w in want):
                exec(src, ns)
    return ns


SIM = load_simulator()
IDEAL = dict(p1=0, p2=0, pphi=0, pm=0)


def density(cfg, noise=NOISE): return SIM["run_density"](circuit(cfg), noise)


def probabilities(cfg, basis, noise=NOISE):
    return [float(x) for x in SIM["probs"](SIM["run_density"](circuit(cfg) + READOUT[basis], noise), noise["pm"])]


def corr(p): return (p[0] - p[1] - p[2] + p[3]) / sum(p)


def fidelity_dm(rho, st):
    a, b = STATES[st]["off"]
    return float(((rho[a, a] + rho[b, b]).real / 2 + STATES[st]["s"][0] * rho[a, b].real))


def state_vector(cfg): return SIM["unitary"](circuit(cfg))[:, 0]


def target(st):
    v = np.zeros(4, complex); a, b = STATES[st]["off"]; v[a] = 1; v[b] = STATES[st]["s"][0]
    return v / math.sqrt(2)


def block_check():
    """{(block, state): list of k that change the ideal state}; empty list = pass."""
    out = {}
    for name in BLOCKS:
        for st in STATES:
            out[name, st] = [k for k in range(K_MAX + 1)
                             if abs(abs(np.vdot(target(st), state_vector((name, st, k)))) - 1) > 1e-9]
    return out


# ---------------- grid and runs ----------------
BLOCK_CHECK = block_check()
BELL_PAIRS = [(b, st) for st in STATES if st != "Φ+" for b in BELL_STATE_BLOCKS if not BLOCK_CHECK[b, st]]
assert all(not BLOCK_CHECK[b, "Φ+"] for b in BLOCKS)
PHI_GRID = [(BASE, "Φ+", 0)] + [(b, "Φ+", k) for b in BLOCKS for k in range(1, K_MAX + 1)]
BELL_GRID = []
for _st in STATES:
    _bl = [b for b, s in BELL_PAIRS if s == _st]
    if _bl:
        BELL_GRID += [(BASE, _st, 0)] + [(b, _st, k) for b in _bl for k in range(1, K_MAX + 1)]
GRID = PHI_GRID + BELL_GRID
GROUPS = [(b, "Φ+") for b in BLOCKS] + [(b, st) for b in BELL_STATE_BLOCKS for st in STATES if (b, st) in BELL_PAIRS]
PLAN = [(1, c) for c in GRID] + [(r, c) for r in (2, 3) for c in PHI_GRID] + [(r, (BASE, "Φ+", 0)) for r in (4, 5)]
PROB_RUNS = [(r, c, b) for r, c in PLAN for b in BASES]           # key = (repeat, config, readout)
DM_RUNS = [(r, c, "ZZ") for r, c in PLAN]
RUN_NO = {k: i + 1 for i, k in enumerate(PROB_RUNS)}
DM_NO = {k: i + 1 for i, k in enumerate(DM_RUNS)}


def run_order(runs, measured, previous):
    """Shuffled order inside blocks: repeat 1, 2 (+4), 3 (+5), then optional runs. Keeps numbers already given."""
    rng = random.Random(SEED); stage = {1: 0, 2: 1, 4: 1, 3: 2, 5: 2}
    groups = {}
    for key in runs:
        groups.setdefault((optional(key[1]), stage[key[0]]), []).append(key)
    order = dict(previous); n = max([v for v in previous.values() if isinstance(v, int)], default=0)
    for g in sorted(groups):
        rng.shuffle(groups[g])
        for key in groups[g]:
            if key in order: continue
            if key in measured: order[key] = "done"
            else: n += 1; order[key] = n
    return order


# ---------------- reading measured data ----------------
def clean(v): return None if v is None or v == "" else v


def read_data(path):
    """All typed cells, keyed. Raises rather than dropping a row it cannot place."""
    import openpyxl
    wb = openpyxl.load_workbook(path); d = dict(prob={}, dm={}, checks={}, issues={}, order={}, dm_order={}, method="Probabilities", where={})
    new = wb["Probabilities"]["E5"].value == "Bell state"
    for sheet, store, order, runs, nval in (("Probabilities", "prob", "order", PROB_RUNS, 4), ("Density matrix", "dm", "dm_order", DM_RUNS, 5)):
        ws = wb[sheet]
        if new: c_rep, c_circ, c_bell, c_k, c_rd, c_v, c_t = (3, 4, 5, 6, 8, 14, 22) if store == "prob" else (3, 4, 5, 6, None, 15, 24)
        else: c_rep, c_circ, c_bell, c_k, c_rd, c_v, c_t = (2, 3, None, 4, 6, 12, 19) if store == "prob" else (2, 3, None, 4, None, 12, 19)
        valid = set(runs)
        for r in range(6, ws.max_row + 1):
            cell = lambda c: clean(ws.cell(r, c).value)
            vals = [cell(c_v + j) for j in range(nval)]; tm, note = cell(c_t), cell(c_t + 1)
            if new and isinstance(cell(2), int) or (new and cell(2) == "done"): od = cell(2)
            else: od = None
            if all(v is None for v in vals) and tm is None and note is None and od is None: continue
            rep, circ, k = cell(c_rep), cell(c_circ), cell(c_k)
            if circ is None or k is None: raise SystemExit(f"{sheet} row {r} has typed data but no circuit or k")
            rep = 1 if rep is None else int(rep)          # hand-inserted rows sit in the repeat 1 section
            key = (rep, (circ, cell(c_bell) if c_bell else "Φ+", int(k)), cell(c_rd) if c_rd else "ZZ")
            if key not in valid: raise SystemExit(f"{sheet} row {r}: {key} is not in the grid (K_MAX too small?). Nothing was changed.")
            if key in d[store]: raise SystemExit(f"{sheet} row {r}: {key} appears twice. Nothing was changed.")
            d[store][key] = dict(vals=vals, time=tm, note=note); d["where"][store, key] = r
            if od is not None: d[order][key] = od
    ck = wb["Checks"]
    for a in [f"B{r}" for r in range(3, 11)] + [f"{c}{r}" for r in (15, 16) for c in "FGHI"]:
        if clean(ck[a].value) is not None: d["checks"][a] = ck[a].value
    d["method"] = wb["Results"]["B3"].value or "Probabilities"
    if "Data issues" in wb.sheetnames:
        ws = wb["Data issues"]
        for r in range(6, ws.max_row + 1):
            row = [clean(ws.cell(r, c).value) for c in range(1, 12)]
            if row[9] is not None or row[10] is not None or (row[0] is None and row[2] is not None):
                d["issues"][(row[1], row[2], row[8])] = (row[9], row[10], row[0] is None)
    return d


def has_values(e): return any(v is not None for v in e["vals"])


def row_valid(vals):
    if any(isinstance(v, str) for v in vals) or all(v is None for v in vals): return False
    s = sum(v or 0 for v in vals)
    return abs(s - 1) <= 0.03 or abs(s - 100) <= 3 or s >= 200


def measured_F(data, excluded=()):
    """{config: [F per repeat]} by the same rules as the workbook (probability method)."""
    out = {}
    for rep, cfg in PLAN:
        tot = 0
        for b in BASES:
            e = data["prob"].get((rep, cfg, b))
            if e is None or not row_valid(e["vals"]) or RUN_NO[rep, cfg, b] in excluded: break
            tot += sign(cfg[1], b) * corr([v or 0 for v in e["vals"]])
        else: out.setdefault(cfg, []).append((1 + tot) / 4)
    return out


# ---------------- suspicious values ----------------
def find_issues(data):
    out = []; cols = "LMNO"
    def add(key, reason, val=None):
        v = data["prob"][key]["vals"]
        out.append((("Probabilities", RUN_NO[key], reason), key, val or ", ".join("blank" if x is None else str(x) for x in v)))
    exact = []
    for key in PROB_RUNS:
        e = data["prob"].get(key)
        if not e or not has_values(e): continue
        rep, cfg, b = key; v = e["vals"]
        if any(isinstance(x, str) for x in v):
            t = next(x for x in v if isinstance(x, str))
            add(key, f'Text "{t}" in {("P00", "P01", "P10", "P11")[v.index(t)]}. It is ignored until you correct it, so this fidelity stays empty.'); continue
        n = [x or 0 for x in v]; s = sum(n)
        if not row_valid(v): add(key, f"Sum is {s:.3f}, not about 1.")
        good = (n[0] + n[3] if sign(cfg[1], b) > 0 else n[1] + n[2]) / s if s else 0
        if len(set(n)) == 1 and s: add(key, "All four values are exactly equal. Is this a placeholder or a failed run?")
        elif good <= 0.5:
            extra = " Possibly typed in the wrong column." if good <= 0.5 and max(n) / s >= 0.4 else ""
            add(key, f"Expected mostly {ideal_text(cfg[1], b)}, but they hold only {good:.0%} of the total.{extra}")
        elif good == 1: exact.append(key)
    for key in exact:
        b = key[2]
        add(key, f"⟨{b}⟩ is exactly {'+1.000' if sign(key[1][1], b) > 0 else '−1.000'}, with no noise at all. Please confirm this readout was really measured.")
    return out


# ---------------- oscillation analysis (Python only) ----------------
def analyse(F):
    from scipy.optimize import least_squares
    ks = np.arange(K_MAX + 1); rows = []
    for name, st in GROUPS:
        reps = [F.get((BASE, st, 0) if k == 0 else (name, st, int(k)), []) for k in ks]
        have = sum(bool(r) for r in reps)
        if have < len(ks): rows.append((name, st, f"incomplete: {have} of {len(ks)} k values")); continue
        y = np.array([np.mean(r) for r in reps]); n = len(y)
        exp_ = lambda q: 0.25 + q[0] * np.exp(q[1] * ks)
        fe = min((least_squares(lambda q: exp_(q) - y, [a, s]) for a in (.3, .7) for s in (-.2, -.01)), key=lambda r: r.cost)
        osc = lambda q: 0.25 + q[0] * np.exp(q[1] * ks) * (1 + q[2] * np.cos(q[3] * ks + q[4]))
        fo = min((least_squares(lambda q: osc(q) - y, [*fe.x, .1, w, ph], bounds=([0, -3, -1, .3, -2 * math.pi], [2, 1, 1, math.pi, 2 * math.pi]))
                  for w in (.8, 1.5, 2.2, 3.0) for ph in (-2, 0, 2) if 0 < fe.x[0] < 2 and -3 < fe.x[1] < 1), key=lambda r: r.cost)
        aic = lambda r, p: n * math.log(max(2 * r.cost / n, 1e-12)) + 2 * (p + 1)
        d = aic(fe, 2) - aic(fo, 5); amp = float(np.max(np.abs(exp_(fe.x) - osc(fo.x))))
        sds = [np.std(r, ddof=1) for r in reps if len(r) > 1]
        if len(sds) < len(ks): verdict = "cannot judge: no repeats at every k, so the repeat-to-repeat spread is unknown"
        elif amp <= 2 * np.sqrt(np.mean(np.square(sds))): verdict = "no oscillation: within the repeat-to-repeat spread"
        elif d > 2: verdict = "weak evidence for an oscillation" + (f" (only {n} points)" if n < 15 else "")
        else: verdict = "no evidence: the plain exponential is as good"
        rows.append((name, st, f"AIC(exponential) − AIC(damped cosine) = {d:+.1f}; largest departure {amp:.3f}; ω = {fo.x[3]:.2f} rad/block; {verdict}"))
    print("\nOscillation analysis (positive AIC difference favours the cosine, which has 3 extra parameters):")
    for r in rows: print(f"  {r[0]:13s} {r[1]}  {r[2]}")


# ---------------- workbook ----------------
def build(data, path, with_images=True):
    from openpyxl import Workbook
    from openpyxl.chart import Reference, ScatterChart, Series
    from openpyxl.chart.data_source import NumDataSource, NumRef
    from openpyxl.chart.error_bar import ErrorBars
    from openpyxl.chart.shapes import GraphicalProperties
    from openpyxl.drawing.image import Image
    from openpyxl.formatting.rule import FormulaRule
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter as L
    from openpyxl.worksheet.datavalidation import DataValidation
    from openpyxl.worksheet.hyperlink import Hyperlink

    # openpyxl writes <minus> before <plus>; the file format requires plus first, or Excel asks to repair the file
    ErrorBars.__elements__ = ("errDir", "errBarType", "errValType", "noEndCap", "plus", "minus", "val", "spPr")
    wb = Workbook(); wb.remove(wb.active); wb.calculation.fullCalcOnLoad = True
    names = ("Start here", "Circuit list", "Circuits", "Checks", "Probabilities", "Density matrix", "Results", "Oscillation",
             "By CNOT count", "Bell states", "Data issues", "Fit working", "Chart data")
    S = {n: wb.create_sheet(n) for n in names}
    for ws in S.values():
        ws.sheet_view.showGridLines = False; ws.page_setup.orientation = "landscape"; ws.page_setup.paperSize = 9
        ws.sheet_properties.pageSetUpPr.fitToPage = True; ws.page_setup.fitToWidth = 1; ws.page_setup.fitToHeight = 0
    thin = Side(style="thin", color="000000"); box = Border(thin, thin, thin, thin)
    def sty(size=10, bold=False, color="000000", fill=None, border=False, center=False, wrap=False, fmt=None, under=None):
        return (Font("Arial", size, bold=bold, color=color, underline=under), PatternFill("solid", fgColor=fill) if fill else None,
                box if border else None, Alignment(horizontal="center" if center else None, vertical="center", wrap_text=wrap), fmt)
    T, H2, TX, NT, BD = sty(15, True), sty(12, True), sty(wrap=True), sty(color="555555"), sty(bold=True)
    HD = sty(bold=True, color="FFFFFF", fill="1F3B57", border=True, center=True, wrap=True)
    HY = sty(bold=True, fill="FFE066", border=True, center=True, wrap=True)
    C0, CL = sty(border=True, center=True), sty(border=True, wrap=True)
    LN = sty(border=True, center=True, color="0563C1", under="single")
    SM = sty(border=True, center=True, color="0000FF", fill="EDEDED", fmt="0.000")
    Y3 = sty(border=True, center=True, color="0000FF", fill="FFFF99", fmt="0.000")
    YT = sty(border=True, color="0000FF", fill="FFFF99", wrap=True)
    FM, F4, F1 = (sty(border=True, center=True, fmt=f) for f in ("0.000", "0.0000", "0.0"))
    GR = sty(border=True, center=True, fill="D9D9D9", fmt="0.000")
    def put(ws, a, v, s):
        c = ws[a]; c.value = v; c.font, c.alignment = s[0], s[3]
        if s[1]: c.fill = s[1]
        if s[2]: c.border = s[2]
        if s[4]: c.number_format = s[4]
        return c
    def merge(ws, rng, v, s):
        for row in ws[rng]:
            for c in row:
                if s[1]: c.fill = s[1]
                if s[2]: c.border = s[2]
        put(ws, rng.split(":")[0], v, s)
        if len(set(rng.split(":"))) > 1: ws.merge_cells(rng)
    def widths(ws, **kw):
        for rng, w in kw.items():
            a, _, b = rng.partition("_"); from openpyxl.utils import column_index_from_string as ci
            for i in range(ci(a), ci(b or a) + 1): ws.column_dimensions[L(i)].width = w

    order = run_order(PROB_RUNS, {k for k, e in data["prob"].items() if has_values(e)}, data["order"])
    dm_order = run_order(DM_RUNS, {k for k, e in data["dm"].items() if has_values(e)}, data["dm_order"])
    count = lambda runs, f: sum(1 for k in runs if f(k))
    done = {k for k, e in data["prob"].items() if has_values(e)}
    per = {r: count(PROB_RUNS, lambda k: k[0] == r) for r in range(1, 6)}
    krange = f"0–{K_MAX} (all)"

    # ---- Start here
    A = S["Start here"]; widths(A, A=5, B=34, C_G=13)
    put(A, "A1", "SpinQ lab: Bell-state fidelity vs circuit depth", T); put(A, "A3", "What to do", H2)
    bell3 = count(PROB_RUNS, lambda k: k[1][1] != "Φ+")
    steps = ["Checks sheet: fill in the session details, then run the two check circuits.",
        "If the machine shows only probabilities, use the Probabilities sheet. If it shows a density matrix, use the Density matrix sheet. You need only one of them. Choose that method in the yellow cell on the Results sheet.",
        f"Do the runs in the order of the Run order column: 1, 2, 3 and so on. The order is shuffled (random seed {SEED}) so that slow drift of the machine does not look like a change with k. \"done\" marks runs measured before the order was made. Do not sort the sheet; use Find, or the filter, to reach the next number.",
        "Click the link in the Diagram column to see the circuit. Type the measured values and the Time of run in that row. The time is required for all new runs.",
        "Blank means 0: once a row has at least one value, its empty cells count as 0. The row is used only if the total is about 1 (fractions), about 100 (percentages) or at least 200 (counts).",
        "Data issues sheet: check each suspicious value. Correct it in the measurement sheet, or set Exclude? to yes so that Results skips that run.",
        "Open Results, Oscillation, By CNOT count and Bell states. They fill in by themselves."]
    r = 4
    for i, s in enumerate(steps):
        put(A, f"A{r}", i + 1, C0); merge(A, f"B{r}:G{r}", s, TX); A.row_dimensions[r].height = 16 * math.ceil(len(s) / 92) + 4; r += 1
    r += 1; put(A, f"A{r}", "How many runs", H2); r += 1
    for j, t in enumerate(("Probabilities sheet", "Total", "Measured", "To do", "Of which optional")): put(A, f"{L(2 + j)}{r}", t, HD)
    for lab, f in [("Repeat 1, Φ+ circuits", lambda k: k[0] == 1 and k[1][1] == "Φ+"), ("Repeat 1, other Bell states", lambda k: k[0] == 1 and k[1][1] != "Φ+"),
                   ("Repeat 2", lambda k: k[0] == 2), ("Repeat 3", lambda k: k[0] == 3), ("Repeats 4 and 5 (baseline only)", lambda k: k[0] > 3), ("All", lambda k: True)]:
        r += 1; put(A, f"B{r}", lab, CL); n = count(PROB_RUNS, f); m = count(done, f)
        for j, v in enumerate((n, m, n - m, count(PROB_RUNS, lambda k: f(k) and k not in done and optional(k[1])))): put(A, f"{L(3 + j)}{r}", v, C0)
    r += 1; merge(A, f"B{r}:G{r}", f"Counts as of the last build. The Density matrix method needs one run instead of three: {len(DM_RUNS)} in total.", TX); A.row_dimensions[r].height = 28
    r += 2; put(A, f"A{r}", "Cell colours", H2)
    for t, s in (("Yellow: type your measured value", YT), ("Grey: simulated value, do not edit", SM), ("White: calculated, do not edit", CL)): r += 1; put(A, f"B{r}", t, s); A[f"B{r}"].alignment = Alignment(vertical="center")
    r += 2; put(A, f"A{r}", "Example of one filled row (made-up numbers)", H2); r += 1
    for j, t in enumerate(("Circuit", "P00", "P01", "P10", "P11")): put(A, f"{L(2 + j)}{r}", t, HY if j else HD)
    r += 1; put(A, f"B{r}", "Baseline, ZZ readout", CL)
    for j, v in enumerate((.47, .04, .03, .46)): put(A, f"{L(3 + j)}{r}", v, Y3)
    r += 1; merge(A, f"B{r}:G{r}", "Type all four as fractions (0.47), percentages without the % sign (47), or counts. Do not mix them within a row.", TX); A.row_dimensions[r].height = 28
    r += 2; put(A, f"A{r}", "The grid", H2)
    grid = [f"Every circuit type uses every whole number k from 0 to K_MAX = {K_MAX}. To change it, edit K_MAX at the top of build_workbook.py and run the two scripts again. Data already typed is kept.",
        f"Bell-state task: Φ−, Ψ+ and Ψ− are run on {' and '.join(BELL_STATE_BLOCKS)} for every k ({bell3} runs, repeat 1 only). Φ+ is the main set. X·X pairs add no CNOTs, so they act as the control.",
        f"Optional runs have more than {CNOT_LIMIT} CNOTs, about the most the vendor guarantees. Their run-order numbers come last."]
    for s in grid: r += 1; merge(A, f"B{r}:G{r}", s, TX); A.row_dimensions[r].height = 44
    r += 2; put(A, f"A{r}", "Where the simulated values come from", H2); r += 1
    merge(A, f"B{r}:G{r}", f"All circuits use the noisy simulator in Topic1_SpinQ_Gate_Design_Lab.ipynb with its placeholder noise: p1 = {NOISE['p1']}, p2 = {NOISE['p2']}, pphi = {NOISE['pphi']}, pm = {NOISE['pm']}. prog1.ipynb uses different noise settings, so its printed values differ. These values show the expected trend and are not a prediction for your machine. The Density matrix sheet leaves out readout error (pm), so its simulated F is slightly higher.", TX); A.row_dimensions[r].height = 84
    r += 2; put(A, f"A{r}", "Circuit notes", H2)
    for s in ("q0 is the first (left) digit: 10 means q0 = 1 and q1 = 0.", "Turn off circuit optimisation if the machine offers it. Otherwise it may delete blocks that cancel out.",
              'Ry 60° = 1.0472 rad. Rz 270° = 4.7124 rad (the same as −90°). If Rz is not available, replace "Rz(270°) then H" with a single Rx(90°) on both qubits.',
              "For the density matrix method, use the ZZ diagrams only: one run per row."):
        r += 1; merge(A, f"B{r}:G{r}", s, TX); A.row_dimensions[r].height = 28

    # ---- Circuit list
    W = S["Circuit list"]; widths(W, A=18, B=44, C=16, D=24, E=40, F=52)
    put(W, "A1", "Circuit list: both designs merged", T); put(W, "A2", "Every circuit prepares a Bell state, adds k blocks that should change nothing, then reads both qubits.", NT)
    for j, t in enumerate(("Circuit", "One block", "k values", "CNOTs", "Source", "What was merged")): put(W, f"{L(1 + j)}4", t, HD)
    rows = [(BASE, "none", "0", "1", "Both (k = 0 of every circuit)", "k = 0 is the same circuit for every type. Measured once per repeat and shared.")]
    for b, v in BLOCKS.items():
        cs = [cnots((b, "Φ+", k)) for k in range(1, K_MAX + 1)]
        rows.append((b, v["text"], krange, ", ".join(f"{c}{'*' if c > CNOT_LIMIT else ''}" for c in cs) if len(set(cs)) > 1 else "1", v["source"],
                     "Your ladder and the teammate's circuit 3 are identical." if b == "CNOT pairs" else "Nothing: new circuits"))
    r = 5
    for row in rows:
        for j, v in enumerate(row): put(W, f"{L(1 + j)}{r}", v, CL)
        W.row_dimensions[r].height = 30; r += 1
    put(W, f"A{r}", f"* Optional: more than {CNOT_LIMIT} CNOTs. CNOT counts are for k = 1 to {K_MAX}, including the one that prepares the Bell state.", NT)
    r += 2; put(W, f"A{r}", "Bell states", H2); r += 1
    for j, t in enumerate(("Bell state", "Preparation", "Ideal ZZ", "Ideal XX", "Ideal YY", "Runs on")): put(W, f"{L(1 + j)}{r}", t, HD)
    for st, v in STATES.items():
        r += 1; on = ", ".join(BLOCKS) if st == "Φ+" else ", ".join(b for b, s in BELL_PAIRS if s == st) or "none"
        for j, t in enumerate((st, v["text"], *(ideal_text(st, b) for b in BASES), on)): put(W, f"{L(1 + j)}{r}", t, CL)
    r += 2; put(W, f"A{r}", "Does the block leave the Bell state unchanged?", H2); r += 1
    put(W, f"A{r}", f"Checked without noise for every k from 0 to {K_MAX}, ignoring a global phase. Only pairs that pass can be used.", NT); r += 1
    for j, t in enumerate(("Circuit", *STATES)): put(W, f"{L(1 + j)}{r}", t, HD)
    for b in BLOCKS:
        r += 1; put(W, f"A{r}", b, CL)
        for j, st in enumerate(STATES):
            bad = BLOCK_CHECK[b, st]; put(W, f"{L(2 + j)}{r}", "Pass" if not bad else "FAIL at k = " + ", ".join(map(str, bad)), CL)

    # ---- Circuits (images)
    C = S["Circuits"]; widths(C, A=125); link = {}
    put(C, "A1", "Circuits to build", T); put(C, "A2", "Add gates left to right by step number. Gates with the same step number go in the same column.", NT)
    r = 4
    items = [("check1_no_gates", "Check 1: no gates (expect 00)"), ("check2_X_on_q0", "Check 2: X on q0 (expect 10)")]
    items += [(cid(c, b), f"{title(c)}, {b} readout (ideal: {ideal_text(c[1], b)})") for c in GRID for b in BASES]
    for id_, ti in items:
        link[id_] = r; put(C, f"A{r}", ti, H2)
        if with_images:
            im = Image(str(PNG_DIR / f"{id_}.png")); f = 0.75 * 96 / 130; im.width, im.height = im.width * f, im.height * f
            C.row_dimensions[r + 1].height = min(409, im.height * .75 + 6); C.add_image(im, f"A{r + 1}")
        r += 3

    # ---- Checks
    K = S["Checks"]; widths(K, A=32, B_I=10, J=40); put(K, "A1", "Session details and machine checks", T)
    for i, a in enumerate(("Date", "Start time", "End time", "Room temperature (°C)", "Calibration done (time)", "Shots / acquisition settings", "Optimisation turned off? (yes / no)", "Time for one run")):
        put(K, f"A{3 + i}", a, CL); merge(K, f"B{3 + i}:E{3 + i}", data["checks"].get(f"B{3 + i}"), YT)
    merge(K, "B13:E13", "Simulated", HD); merge(K, "F13:I13", "MEASURED: type here", HY); put(K, "A14", "Check circuit", HD); put(K, "J14", "Result", HD)
    for j, p in enumerate(("P00", "P01", "P10", "P11")): put(K, f"{L(2 + j)}14", p, HD); put(K, f"{L(6 + j)}14", p, HY)
    for rr, lab, ops in ((15, "1. No gates: expect 00", []), (16, "2. X on q0: expect 10", [X(0)])):
        put(K, f"A{rr}", lab, CL); K.row_dimensions[rr].height = 28; p = SIM["probs"](SIM["run_density"](ops, NOISE), NOISE["pm"])
        for j in range(4): put(K, f"{L(2 + j)}{rr}", float(p[j]), SM); put(K, f"{L(6 + j)}{rr}", data["checks"].get(f"{L(6 + j)}{rr}"), Y3)
    blank0 = "IF(COUNT(F{0}:I{0})=0,\"To do\",IF(COUNTA(F{0}:I{0})>COUNT(F{0}:I{0}),\"Error: text in cell\","
    put(K, "J15", "=" + blank0.format(15) + 'IF(F15=MAX(F15:I15),"OK: 00 is largest","Problem: 00 should be largest. Ask staff.")))', CL)
    put(K, "J16", "=" + blank0.format(16) + 'IF(H16=MAX(F16:I16),"OK: q0 is the left digit",IF(G16=MAX(F16:I16),"Reversed: swap P01 and P10 when typing","Problem: 10 should be largest. Ask staff."))))', CL)

    # ---- Data issues positions (needed by the formulas below)
    ISS = "'Data issues'!"; IR = lambda c: f"{ISS}${c}$6:${c}$400"
    excl = lambda sheet, n: f'COUNTIFS({IR("B")},"{sheet}",{IR("C")},A{n},{IR("J")},"yes")>0'

    # ---- Probabilities
    P = S["Probabilities"]; pl = 5 + len(PROB_RUNS)
    put(P, "A1", "Probability measurements (use if the machine shows only probabilities)", T)
    put(P, "A2", "Follow the Run order column. Type P00, P01, P10, P11 and the time in the yellow cells. Blank cells count as 0 once a row has a value.", NT)
    for rng, t, s in (("A4:I4", "Circuit", HD), ("J4:M4", "Simulated", HD), ("N4:Q4", "MEASURED: type here", HY), ("R4:U4", "Calculated", HD), ("V4:W4", "Notes: type here", HY), ("X4:X4", "Check", HD), ("Y4:Z4", "For Results", HD)): merge(P, rng, t, s)
    pp = ["P00", "P01", "P10", "P11"]
    heads = ["Run", "Run order", "Repeat", "Circuit", "Bell state", "k", "CNOTs", "Readout", "Diagram"] + pp + pp + ["Ideal E", "Ideal F", "E simulated", "E measured", "Time of run (required)", "Notes", "Status", "Sign × E measured"]
    # columns: A-I circuit, J-M sim, N-Q measured, R ideal E, S ideal F, T E sim, U E meas, V time, W notes, X status, Y signed E, Z signed sim
    for j, t in enumerate(heads + ["Sign × E simulated"]): put(P, f"{L(1 + j)}5", t, HY if 14 <= j + 1 <= 17 or j + 1 in (22, 23) else HD)
    P.row_dimensions[5].height = 42
    widths(P, A=7, B=8, C=8, D=14, E_H=8, I=9, J_Q=8, R_S=8, T_U=11, V=12, W=30, X=27, Y_Z=12)
    for i, key in enumerate(PROB_RUNS):
        n = 6 + i; rep, cfg, b = key; st = cfg[1]; e = data["prob"].get(key, dict(vals=[None] * 4, time=None, note=None)); opt = optional(cfg)
        for c, v in zip("ABCDEFGH", (i + 1, order[key], rep, cfg[0], st, cfg[2], cnots(cfg), b)): put(P, f"{c}{n}", v, C0)
        put(P, f"I{n}", "open", LN); P[f"I{n}"].hyperlink = Hyperlink(ref=f"I{n}", location=f"'Circuits'!A{link[cid(cfg, b)]}", display="open"); put(P, f"I{n}", "open", LN)
        for j, v in enumerate(probabilities(cfg, b)): put(P, f"{L(10 + j)}{n}", v, SM)
        for j, v in enumerate(e["vals"]): put(P, f"{L(14 + j)}{n}", v, Y3)
        ide = corr(probabilities(cfg, b, IDEAL)); put(P, f"R{n}", round(ide), C0)
        put(P, f"S{n}", round(fidelity_dm(density(cfg, IDEAL), st), 9), FM)
        put(P, f"T{n}", f"=(J{n}-K{n}-L{n}+M{n})/SUM(J{n}:M{n})", FM)
        m = f"N{n}:Q{n}"; ok = f"OR(ABS(SUM({m})-1)<=0.03,ABS(SUM({m})-100)<=3,SUM({m})>=200)"
        put(P, f"U{n}", f'=IF({excl("Probabilities", n)},"",IF(COUNT({m})=0,"",IF(COUNTA({m})>COUNT({m}),"",IF({ok},(N{n}-O{n}-P{n}+Q{n})/SUM({m}),""))))', FM)
        put(P, f"V{n}", e["time"], YT); put(P, f"W{n}", e["note"] if e["note"] or not opt or has_values(e) else "Optional, do last", YT)
        put(P, f"X{n}", f'=IF({excl("Probabilities", n)},"Excluded",IF(COUNTA({m})=0,"{"Optional" if opt else "To do"}",IF(COUNTA({m})>COUNT({m}),"Error: text in cell",IF(NOT({ok}),"Check: sum is not 1",'
                        f'IF(AND(ISNUMBER(B{n}),V{n}=""),"Add the time of run",IF(COUNT({m})<4,"Done (blanks taken as 0)","Done"))))))', C0)
        put(P, f"Y{n}", f'=IF(ISNUMBER(U{n}),R{n}*U{n},"")', FM); put(P, f"Z{n}", f"=R{n}*T{n}", FM)
    P.freeze_panes = "J6"; P.print_title_rows = "4:5"; P.auto_filter.ref = f"A5:Z{pl}"

    # ---- Density matrix
    Q = S["Density matrix"]; ql = 5 + len(DM_RUNS); en = ["ρ 00,00", "ρ 01,01", "ρ 10,10", "ρ 11,11"]
    put(Q, "A1", "Density matrix measurements (use if the machine shows a density matrix)", T)
    put(Q, "A2", "Build the ZZ circuit, follow the Run order column, and type these entries of the matrix. Also save or photograph the full matrix, real and imaginary parts.", NT)
    for rng, t, s in (("A4:I4", "Circuit", HD), ("J4:N4", "Simulated", HD), ("O4:S4", "MEASURED: type here", HY), ("T4:W4", "Calculated", HD), ("X4:Y4", "Notes: type here", HY)): merge(Q, rng, t, s)
    for j, t in enumerate(["Run", "Run order", "Repeat", "Circuit", "Bell state", "k", "CNOTs", "Diagram", "Off-diagonal entry to read"] + (en + ["Real part, off-diagonal"]) * 2 + ["Ideal F", "F simulated", "F measured", "Status", "Time of run (required)", "Notes"]):
        put(Q, f"{L(1 + j)}5", t, HY if 15 <= j + 1 <= 19 or j + 1 > 23 else HD)
    Q.row_dimensions[5].height = 42; widths(Q, A=7, B_C=8, D=14, E_G=8, H=9, I=13, J_S=9.5, T_V=11, W=27, X=12, Y=30)
    for i, key in enumerate(DM_RUNS):
        n = 6 + i; rep, cfg, b = key; st = cfg[1]; e = data["dm"].get(key, dict(vals=[None] * 5, time=None, note=None)); opt = optional(cfg); rho = density(cfg)
        for c, v in zip("ABCDEFG", (i + 1, dm_order[key], rep, cfg[0], st, cfg[2], cnots(cfg))): put(Q, f"{c}{n}", v, C0)
        Q[f"H{n}"].hyperlink = Hyperlink(ref=f"H{n}", location=f"'Circuits'!A{link[cid(cfg, 'ZZ')]}", display="open"); put(Q, f"H{n}", "open", LN); put(Q, f"I{n}", off_label(st), C0)
        for j, v in enumerate([rho[a, a].real for a in range(4)] + [rho[STATES[st]["off"]].real]): put(Q, f"{L(10 + j)}{n}", float(v), SM)
        for j, v in enumerate(e["vals"]): put(Q, f"{L(15 + j)}{n}", v, Y3)
        phi = STATES[st]["off"] == (0, 3); sg = "+" if STATES[st]["s"][0] > 0 else "-"; dg = lambda a, c: f"({a}{n}+{c}{n})/2{sg}"
        m = f"O{n}:R{n}"; al = f"O{n}:S{n}"; ok = f"ABS(SUM({m})-1)<=0.03"
        put(Q, f"T{n}", round(fidelity_dm(density(cfg, IDEAL), st), 9), FM)
        put(Q, f"U{n}", "=" + (dg("J", "M") if phi else dg("K", "L")) + f"N{n}", FM)
        put(Q, f"V{n}", f'=IF({excl("Density matrix", n)},"",IF(OR(COUNT({m})=0,COUNT(S{n})=0,COUNTA({al})>COUNT({al})),"",IF({ok},({dg("O", "R") if phi else dg("P", "Q")}S{n})/SUM({m}),"")))', FM)
        put(Q, f"W{n}", f'=IF({excl("Density matrix", n)},"Excluded",IF(COUNTA({al})=0,"{"Optional" if opt else "To do"}",IF(COUNTA({al})>COUNT({al}),"Error: text in cell",IF(COUNT(S{n})=0,"Missing off-diagonal value",IF(NOT({ok}),"Check: diagonal sum not 1",'
                        f'IF(AND(ISNUMBER(B{n}),X{n}=""),"Add the time of run",IF(COUNT({al})<5,"Done (blanks taken as 0)","Done")))))))', C0)
        put(Q, f"X{n}", e["time"], YT); put(Q, f"Y{n}", e["note"] if e["note"] or not opt or has_values(e) else "Optional, do last", YT)
    Q.freeze_panes = "J6"; Q.print_title_rows = "4:5"; Q.auto_filter.ref = f"A5:Y{ql}"

    # ranges run past the last row so that rows added later are still found
    PR = lambda c: f"Probabilities!${c}$6:${c}${pl + 200}"
    QR = lambda c: f"'Density matrix'!${c}$6:${c}${ql + 200}"

    # ---- Results
    Z = S["Results"]; zl = 5 + len(GRID); RR = lambda c: f"Results!${c}$6:${c}${zl + 100}"
    widths(Z, A=16, B=14, C_D=8, E_N=10.5, O=11, P=3, Q=14, R_AH=10.5)
    put(Z, "A1", "Results: fidelity vs added blocks", T); put(Z, "A2", "Fits and graphs are to the right, from column Q.", NT)
    put(Z, "A3", "Method used", BD); merge(Z, "B3:C3", data["method"], YT)
    dv = DataValidation(type="list", formula1='"Probabilities,Density matrix"'); Z.add_data_validation(dv); dv.add("B3")
    for j, t in enumerate(("Circuit", "Bell state", "k (blocks)", "CNOTs", "Ideal F", "Simulated F", *(f"Repeat {i}" for i in range(1, 6)), "Mean measured F", "Std dev", "Measured − simulated", "F > 0.5?")): put(Z, f"{L(1 + j)}5", t, HD)
    Z.row_dimensions[5].height = 42
    for i, cfg in enumerate(GRID):
        n = 6 + i
        for c, v in zip("ABCD", (cfg[0], cfg[1], cfg[2], cnots(cfg))): put(Z, f"{c}{n}", v, C0)
        kp = f"{PR('D')},$A{n},{PR('E')},$B{n},{PR('F')},$C{n}"; kq = f"{QR('D')},$A{n},{QR('E')},$B{n},{QR('F')},$C{n}"
        put(Z, f"E{n}", f"=AVERAGEIFS({PR('S')},{kp})", FM)
        put(Z, f"F{n}", f"=IF($B$3=\"Probabilities\",(1+SUMIFS({PR('Z')},{kp},{PR('C')},1))/4,SUMIFS({QR('U')},{kq},{QR('C')},1))", FM)
        for rep in range(1, 6):
            put(Z, f"{L(6 + rep)}{n}", f"=IF($B$3=\"Probabilities\",IF(COUNTIFS({kp},{PR('C')},{rep},{PR('Y')},\">-9\")=3,(1+SUMIFS({PR('Y')},{kp},{PR('C')},{rep}))/4,\"\"),"
                f"IF(COUNTIFS({kq},{QR('C')},{rep},{QR('V')},\">-9\")=1,SUMIFS({QR('V')},{kq},{QR('C')},{rep}),\"\"))", FM if (rep, cfg) in PLAN else GR)
        put(Z, f"L{n}", f'=IF(COUNT(G{n}:K{n})=0,"",AVERAGE(G{n}:K{n}))', FM); put(Z, f"M{n}", f'=IF(COUNT(G{n}:K{n})<2,"",STDEV(G{n}:K{n}))', FM)
        put(Z, f"N{n}", f'=IF(COUNT(L{n})=0,"",L{n}-F{n})', FM); put(Z, f"O{n}", f'=IF(COUNT(L{n})=0,"{"Optional" if optional(cfg) else "To do"}",IF(L{n}>0.5,"Yes","No"))', C0)
    Z.freeze_panes = "D6"

    # ---- Fit working: one row per (group, k)
    G = S["Fit working"]; gl = 5 + len(GROUPS) * (K_MAX + 1); GRR = lambda c: f"'Fit working'!${c}$6:${c}${gl}"
    put(G, "A1", "Fit working (do not edit)", T); put(G, "A2", "Straight-line fit of ln(F − 1/4) = ln A + k × ln p, using every k with F > 0.26. The k = 0 point is the baseline of that Bell state.", NT)
    merge(G, "A4:D4", "Circuit", HD); merge(G, "E4:K4", "Simulated", HD); merge(G, "L4:R4", "Measured", HD); merge(G, "S4:X4", "Fitted curve and residuals", HD)
    hh = ["F", "Use", "ln(F−¼)", "k × use", "k² × use", "k × ln", "ln²"]
    for j, t in enumerate(["Circuit", "Bell state", "k", "Looked up as"] + hh + hh + ["Fitted F", "Residual", "Repeats", "Std dev", "Variance of mean", "Even or odd k"]): put(G, f"{L(1 + j)}5", t, HD)
    widths(G, A=14, B_C=9, D=14, E_X=10); G.row_dimensions[5].height = 30; G.freeze_panes = "E6"
    ZF = lambda c: f"Results!${c}$6:${c}${5 + len(GROUPS)}"     # fit table in Results
    n = 5
    for name, st in GROUPS:
        for k in range(K_MAX + 1):
            n += 1
            for c, v in zip("ABCD", (name, st, k, BASE if k == 0 else name)): put(G, f"{c}{n}", v, C0)
            kz = f"{RR('A')},$D{n},{RR('B')},$B{n},{RR('C')},$C{n}"; kf = f"{ZF('Q')},$A{n},{ZF('R')},$B{n}"
            for c0, src in (("E", "F"), ("L", "L")):
                c = [L(ord(c0) - 64 + i) for i in range(7)]
                put(G, f"{c[0]}{n}", f'=IF(COUNTIFS({kz},{RR(src)},">-9")=0,"",SUMIFS({RR(src)},{kz}))', FM)
                put(G, f"{c[1]}{n}", f'=IF(COUNT({c[0]}{n})=0,0,IF({c[0]}{n}>0.26,1,0))', C0)
                put(G, f"{c[2]}{n}", f"=IF({c[1]}{n}=1,LN({c[0]}{n}-0.25),0)", FM)
                put(G, f"{c[3]}{n}", f"=C{n}*{c[1]}{n}", C0); put(G, f"{c[4]}{n}", f"=C{n}^2*{c[1]}{n}", C0)
                put(G, f"{c[5]}{n}", f"=C{n}*{c[2]}{n}", FM); put(G, f"{c[6]}{n}", f"={c[2]}{n}^2", FM)
            put(G, f"S{n}", f'=IF(SUMIFS({ZF("AA")},{kf})<3,"",0.25+EXP(SUMIFS({ZF("AC")},{kf})+C{n}*SUMIFS({ZF("AB")},{kf})))', FM)
            put(G, f"T{n}", f'=IF(OR(COUNT(L{n})=0,COUNT(S{n})=0),"",L{n}-S{n})', FM)
            put(G, f"U{n}", "=" + "+".join(f'COUNTIFS({kz},{RR(c)},">-9")' for c in "GHIJK"), C0)
            put(G, f"V{n}", f'=IF(U{n}<2,"",SUMIFS({RR("M")},{kz}))', FM); put(G, f"W{n}", f'=IF(U{n}<2,"",V{n}^2/U{n})', sty(border=True, center=True, fmt="0.00E+00"))
            put(G, f"X{n}", "odd" if k % 2 else "even", C0)

    # fit table, on Results from column Q
    put(Z, "Q3", "Fits: F = 1/4 + A × p^k", H2); merge(Z, "Q4:S4", "Circuit", HD); merge(Z, "T4:Z4", "Simulated", HD); merge(Z, "AA4:AH4", "Measured", HD)
    fh = ["Points used", "ln p (slope)", "ln A", "Error per block", "Error per CNOT", "k where F = 0.5", "R²"]
    for j, t in enumerate(["Circuit", "Bell state", "CNOTs per block"] + fh + fh + ["Note"]): put(Z, f"{L(17 + j)}5", t, HD)
    Z.column_dimensions["AH"].width = 34
    for i, (name, st) in enumerate(GROUPS):
        n = 6 + i; put(Z, f"Q{n}", name, C0); put(Z, f"R{n}", st, C0); put(Z, f"S{n}", block_cnots(name), C0)
        for c1, w in ((20, "FGHIJK"), (27, "MNOPQR")):
            cN, cS, cA, cE, cX, cK, cR = (L(c1 + j) for j in range(7)); SU = lambda c: f"SUMIFS({GRR(c)},{GRR('A')},$Q{n},{GRR('B')},$R{n})"
            u, y, kk, k2, ky, y2 = (SU(c) for c in w)
            put(Z, f"{cN}{n}", "=" + u, C0); put(Z, f"{cS}{n}", f'=IF({cN}{n}<2,"",({cN}{n}*{ky}-{kk}*{y})/({cN}{n}*{k2}-{kk}^2))', F4)
            put(Z, f"{cA}{n}", f'=IF({cN}{n}<2,"",({y}-{cS}{n}*{kk})/{cN}{n})', F4); put(Z, f"{cE}{n}", f'=IF({cN}{n}<2,"",1-EXP({cS}{n}))', F4)
            put(Z, f"{cX}{n}", f'=IF(S{n}=0,"no CNOTs",IF({cN}{n}<2,"",1-EXP({cS}{n}/S{n})))', F4)
            put(Z, f"{cK}{n}", f'=IF({cN}{n}<2,"",IF({cS}{n}>=0,"no decay",(LN(0.25)-{cA}{n})/{cS}{n}))', F1)
            put(Z, f"{cR}{n}", f'=IF({cN}{n}<3,"",IF({cN}{n}*{y2}-{y}^2<0.000000001,"",({cN}{n}*{ky}-{kk}*{y})^2/(({cN}{n}*{k2}-{kk}^2)*({cN}{n}*{y2}-{y}^2))))', FM)
        put(Z, f"AH{n}", f'=IF(AA{n}<2,"Not enough data",IF(AB{n}>=0,"F does not fall with k",IF(AF{n}>{K_MAX},"Extrapolation: beyond k = {K_MAX}",IF(AF{n}<0,"Fit is below 0.5 at k = 0","Within the measured range"))))', CL)
    fn = 7 + len(GROUPS)
    merge(Z, f"Q{fn}:AH{fn}", "The k = 0 baseline is part of every fit for that Bell state, so a wrong baseline value distorts all of them. Ry rotations all turn the same way, so a small angle error adds up and may not follow this curve. If F stays flat as k grows, the machine may be deleting the blocks.", TX); Z.row_dimensions[fn].height = 30

    # ---- Chart data
    D = S["Chart data"]; put(D, "A1", "Graph data (do not edit)", T); put(D, "A2", "Cells showing #N/A are on purpose: that means no data yet, and it keeps the point off the graph.", NT); widths(D, A=10, B_Z=13)
    dr = [4]
    def block(head, series, kind):
        """kind: F sim, F measured, SD, residual, CNOT count. Returns (header row, first row, last row)."""
        r0 = dr[0]; put(D, f"A{r0}", head, H2); put(D, f"A{r0 + 1}", "k", HD)
        for j, (lab, name, st) in enumerate(series):
            c = L(2 + j); put(D, f"{c}{r0 + 1}", lab, HD)
            for k in range(K_MAX + 1):
                n = r0 + 2 + k; put(D, f"A{n}", k, C0); key = f'"{name}",{GRR("B")},"{st}",{GRR("C")},$A{n}'
                look = lambda col: (f'COUNTIFS({GRR("A")},{key},{GRR(col)},">-9")', f'SUMIFS({GRR(col)},{GRR("A")},{key})')
                if kind == "half": f = 0.5
                elif kind == "zero": f = 0
                elif kind == "cx": f = f'=SUMIFS({RR("D")},{RR("A")},IF($A{n}=0,"{BASE}","{name}"),{RR("B")},"{st}",{RR("C")},$A{n})'
                else:
                    a, s = look(dict(sim="E", meas="L", sd="V", res="T")[kind]); f = f"=IF({a}=0,{0 if kind == 'sd' else 'NA()'},{s})"
                put(D, f"{c}{n}", f, FM if kind != "cx" else C0)
        dr[0] = r0 + K_MAX + 5; return r0 + 1, r0 + 2, r0 + 2 + K_MAX
    colr = ["B8510D", "1F5FA8", "1D7A4C", "8E3B8C", "555555"]; mark = ["circle", "square", "triangle", "diamond", "x"]
    def chart(ws, at, ttl, rng, n, xt, yt, sd=None, xr=None, xmax=None, half=None, lo=.2, hi=1.05, unit=.1, pts=(), w=17, h=9.5):
        ch = ScatterChart(); ch.style = 2; ch.scatterStyle = "lineMarker"; ch.title = ttl; ch.width, ch.height = w, h; ch.roundedCorners = False; ch.display_blanks = "span"
        for j in range(n):
            xs = Reference(D, min_col=(2 + j if xr else 1), min_row=(xr or rng)[1], max_row=(xr or rng)[2]); ys = Reference(D, min_col=2 + j, min_row=rng[0], max_row=rng[2])
            s = Series(ys, xs, title_from_data=True); s.smooth = False; s.marker.symbol = mark[j % 5]; s.marker.size = 7
            s.marker.graphicalProperties = GraphicalProperties(solidFill=colr[j % 5]); s.marker.graphicalProperties.line.solidFill = colr[j % 5]
            if j in pts: s.graphicalProperties = GraphicalProperties(); s.graphicalProperties.line.noFill = True
            else: s.graphicalProperties = GraphicalProperties(); s.graphicalProperties.line.solidFill = colr[j % 5]; s.graphicalProperties.line.width = 19050
            if sd:
                ref = f"'Chart data'!${L(2 + j)}${sd[1]}:${L(2 + j)}${sd[2]}"; src = lambda: NumDataSource(numRef=NumRef(f=ref))
                eb = ErrorBars(errDir="y", errBarType="both", errValType="cust", noEndCap=False, plus=src(), minus=src()); eb.spPr = GraphicalProperties(); eb.spPr.line.solidFill = colr[j % 5]; s.errBars = eb
            ch.series.append(s)
        if half:
            s = Series(Reference(D, min_col=2, min_row=half[0], max_row=half[2]), Reference(D, min_col=1 if not xr else 3, min_row=half[1], max_row=half[2]), title_from_data=True); s.smooth = False; s.marker.symbol = "none"
            s.graphicalProperties = GraphicalProperties(); s.graphicalProperties.line.solidFill = "999999"; s.graphicalProperties.line.dashStyle = "dash"; s.graphicalProperties.line.width = 15875; ch.series.append(s)
        ch.x_axis.title, ch.y_axis.title = xt, yt; ch.x_axis.scaling.min = 0; ch.x_axis.scaling.max = xmax or K_MAX; ch.x_axis.majorUnit = 1 if not xr else 2
        if lo is not None: ch.y_axis.scaling.min, ch.y_axis.scaling.max, ch.y_axis.majorUnit = lo, hi, unit
        ch.x_axis.number_format = "0"; ch.y_axis.number_format = "0.0" if lo is not None else "0.000"; ch.x_axis.majorGridlines = None
        ch.y_axis.majorGridlines.spPr = GraphicalProperties(); ch.y_axis.majorGridlines.spPr.line.solidFill = "E3E3E3"
        ch.x_axis.delete = ch.y_axis.delete = False; ch.x_axis.tickLblPos = "low"; ch.legend.position = "b"; ch.legend.overlay = False
        for tt in (ch.title, ch.x_axis.title, ch.y_axis.title): tt.overlay = False
        ws.add_chart(ch, at); return ch
    phi = [(b, b, "Φ+") for b in BLOCKS]
    d_sim, d_meas, d_sd = block("Simulated F, Φ+", phi, "sim"), block("Mean measured F, Φ+", phi, "meas"), block("Std dev of measured F, Φ+", phi, "sd")
    d_res = block("Residuals, Φ+", phi, "res"); d_cx = block("Total CNOTs, Φ+", phi, "cx"); d_half = block("Reference lines", [("F = 0.5", BASE, "Φ+")], "half")
    top = fn + 2
    chart(Z, f"Q{top}", "Simulated (placeholder noise), Φ+", d_sim, 5, "Blocks added (k)", "Fidelity F", half=d_half)
    chart(Z, f"Z{top}", "Measured (mean of repeats), Φ+", d_meas, 5, "Blocks added (k)", "Fidelity F", sd=d_sd, half=d_half)

    # ---- Oscillation
    O = S["Oscillation"]; kc = [L(4 + k) for k in range(K_MAX + 1)]; e0 = 5 + K_MAX
    cE, cO, cD, cS, cR, cV = (L(e0 + j) for j in range(6)); widths(O, A=14, B=10, C=10, **{f"D_{cR}": 9.5}, **{cV: 48})
    put(O, "A1", "Oscillation: is there a pattern left after the smooth decay?", T)
    put(O, "A2", "Residual = measured F minus the fitted curve. A circuit appears only when every k has been measured.", NT)
    merge(O, "A4:C4", "Circuit", HD); merge(O, f"D4:{kc[-1]}4", "Residual at each k", HD); merge(O, f"{cE}4:{cV}4", "Even/odd test", HD)
    for j, t in enumerate(["Circuit", "Bell state", "k values measured"] + list(range(K_MAX + 1)) + ["Mean, even k", "Mean, odd k", "Even − odd", "Std error", "Size in std errors", "Reading"]): put(O, f"{L(1 + j)}5", t, HD)
    O.row_dimensions[5].height = 42
    for i, (name, st) in enumerate(GROUPS):
        n = 6 + i; put(O, f"A{n}", name, C0); put(O, f"B{n}", st, C0); kg = f"{GRR('A')},$A{n},{GRR('B')},$B{n}"
        put(O, f"C{n}", f'=COUNTIFS({kg},{GRR("T")},">-9")', C0); full = f"$C{n}<{K_MAX + 1}"
        for c in kc: put(O, f"{c}{n}", f'=IF({full},"",SUMIFS({GRR("T")},{kg},{GRR("C")},{c}$5))', FM)
        for c, p in ((cE, "even"), (cO, "odd")): put(O, f"{c}{n}", f'=IF({full},"",AVERAGEIFS({GRR("T")},{kg},{GRR("X")},"{p}"))', FM)
        ne, no = K_MAX // 2 + 1, (K_MAX + 1) // 2
        put(O, f"{cD}{n}", f'=IF({full},"",{cE}{n}-{cO}{n})', FM)
        put(O, f"{cS}{n}", f'=IF({full},"",IF(COUNTIFS({kg},{GRR("W")},">-9")<{K_MAX + 1},"",SQRT(SUMIFS({GRR("W")},{kg},{GRR("X")},"even")/{ne}^2+SUMIFS({GRR("W")},{kg},{GRR("X")},"odd")/{no}^2)))', FM)
        put(O, f"{cR}{n}", f'=IF(COUNT({cS}{n})=0,"",IF({cS}{n}=0,"",ABS({cD}{n})/{cS}{n}))', F1)
        put(O, f"{cV}{n}", f'=IF({full},"Incomplete",IF(COUNT({cR}{n})=0,"Cannot judge: needs at least 2 repeats at every k",IF({cR}{n}<3,"Within the repeat spread: no even/odd effect","Above 3 std errors: weak evidence only, {K_MAX + 1} points")))', CL)
    n = 7 + len(GROUPS); O.row_dimensions[n].height = 58
    merge(O, f"A{n}:{cV}{n}", f"The standard error comes from the spread between repeats at each k. With {K_MAX + 1} points even a real effect is only weak evidence. The bar is 3 standard errors, not 2, because pure noise crosses 2 in about 1 test in 10 with so few repeats. One bad k = 0 value bends the fitted curve and leaves a false pattern in the residuals, so settle the Data issues first. The damped-cosine fit is in build_workbook.py (run it with --analyse).", TX)
    chart(O, f"A{n + 2}", "Residuals, Φ+, all circuit types", d_res, 5, "Blocks added (k)", "Measured F − fitted F", lo=None, w=17)
    bell_blocks = [b for b in BELL_STATE_BLOCKS if any(p[0] == b for p in BELL_PAIRS)]; bsets = {b: [(st, b, st) for st in STATES if st == "Φ+" or (b, st) in BELL_PAIRS] for b in bell_blocks}
    for i, b in enumerate(bell_blocks):
        rg = block(f"Residuals, {b}, Bell states", bsets[b], "res"); chart(O, f"{L(10 if i % 2 == 0 else 1)}{n + 2 + 21 * ((i + 1) // 2)}", f"Residuals, {b}, by Bell state", rg, len(bsets[b]), "Blocks added (k)", "Measured F − fitted F", lo=None, w=17)

    # ---- By CNOT count
    N = S["By CNOT count"]; put(N, "A1", "Same number of CNOTs, different blocks (Φ+)", T); put(N, "A2", "If only the number of CNOTs matters, circuits on the same row should have the same F.", NT)
    cxb = [b for b in BLOCKS if block_cnots(b)]; at = {b: {cnots((b, "Φ+", k)): k for k in range(1, K_MAX + 1)} for b in cxb}
    counts = sorted(c for c in set().union(*at.values()) if sum(c in at[b] for b in cxb) > 1)
    put(N, "A5", "Total CNOTs", HD); put(N, "A4", "", HD); widths(N, A=11, B_Z=10.5); N.row_dimensions[5].height = 30; pos = {}
    for j, b in enumerate(cxb):
        c = 2 + 5 * j; pos[b] = c; merge(N, f"{L(c)}4:{L(c + 4)}4", b, HD)
        for m, t in enumerate(("k", "Simulated F", "Measured F", "Std dev", "Repeats")): put(N, f"{L(c + m)}5", t, HD)
    dc = 2 + 5 * len(cxb); others = cxb[1:]
    for j, b in enumerate(others):
        merge(N, f"{L(dc + 2 * j)}4:{L(dc + 2 * j + 1)}4", f"{b} − {cxb[0]}", HD); put(N, f"{L(dc + 2 * j)}5", "Difference", HD); put(N, f"{L(dc + 2 * j + 1)}5", "Std error", HD)
    for i, cc in enumerate(counts):
        n = 6 + i; put(N, f"A{n}", cc, C0)
        for b in cxb:
            c = pos[b]
            if cc not in at[b]:
                for m in range(5): put(N, f"{L(c + m)}{n}", None, GR)
                continue
            put(N, f"{L(c)}{n}", at[b][cc], C0); kg = f'{GRR("A")},"{b}",{GRR("B")},"Φ+",{GRR("C")},${L(c)}{n}'
            for m, col in ((1, "E"), (2, "L"), (3, "V")): put(N, f"{L(c + m)}{n}", f'=IF(COUNTIFS({kg},{GRR(col)},">-9")=0,"",SUMIFS({GRR(col)},{kg}))', FM)
            put(N, f"{L(c + 4)}{n}", f"=SUMIFS({GRR('U')},{kg})", C0)
        a = pos[cxb[0]]
        for j, b in enumerate(others):
            c = pos[b]; o = dc + 2 * j
            if cc not in at[b] or cc not in at[cxb[0]]: put(N, f"{L(o)}{n}", None, GR); put(N, f"{L(o + 1)}{n}", None, GR); continue
            put(N, f"{L(o)}{n}", f'=IF(OR(COUNT({L(a + 2)}{n})=0,COUNT({L(c + 2)}{n})=0),"",{L(c + 2)}{n}-{L(a + 2)}{n})', FM)
            put(N, f"{L(o + 1)}{n}", f'=IF(OR(COUNT({L(a + 3)}{n})=0,COUNT({L(c + 3)}{n})=0),"",SQRT({L(a + 3)}{n}^2/{L(a + 4)}{n}+{L(c + 3)}{n}^2/{L(c + 4)}{n}))', FM)
    n = 7 + len(counts); merge(N, f"A{n}:{L(dc + 2 * len(others) - 1)}{n}", "A difference smaller than about 2 standard errors is not significant. The standard error needs at least 2 repeats of both circuits. Bell echo also has 2 extra H gates per block. X·X pairs and Ry rotations always have 1 CNOT, so on the graph they form a column of points at 1.", TX); N.row_dimensions[n].height = 30
    xm = max(cnots(c) for c in PHI_GRID) + 1; nolines = [j for j, b in enumerate(BLOCKS) if not block_cnots(b)]
    r0 = dr[0]; put(D, f"A{r0}", "Reference line against CNOT count", H2); put(D, f"B{r0 + 1}", "F = 0.5", HD); put(D, f"C{r0 + 1}", "CNOTs", HD)
    for i, v in enumerate((0, xm)): put(D, f"B{r0 + 2 + i}", .5, C0); put(D, f"C{r0 + 2 + i}", v, C0)
    hx = (r0 + 1, r0 + 2, r0 + 3); dr[0] = r0 + 6
    chart(N, f"A{n + 2}", "Simulated (placeholder noise): F vs CNOT count", d_sim, 5, "Total CNOTs", "Fidelity F", xr=d_cx, xmax=xm, half=hx, pts=nolines)
    chart(N, f"J{n + 2}", "Measured: F vs CNOT count", d_meas, 5, "Total CNOTs", "Fidelity F", sd=d_sd, xr=d_cx, xmax=xm, half=hx, pts=nolines)

    # ---- Bell states
    V = S["Bell states"]; widths(V, A=16, B_M=11); put(V, "A1", "Do all four Bell states decay at the same rate?", T); put(V, "A2", "CNOT pairs are the test. X·X pairs add no CNOTs, so they are the control.", NT); r = 4
    for b in bell_blocks:
        sts = [x[0] for x in bsets[b]]; ns_ = len(sts); put(V, f"A{r}", b, H2); r += 1
        merge(V, f"B{r}:{L(1 + ns_)}{r}", "Simulated F", HD); merge(V, f"{L(2 + ns_)}{r}:{L(1 + 2 * ns_)}{r}", "Measured F", HD); put(V, f"A{r}", "", HD); dcol = L(2 + 2 * ns_); put(V, f"{dcol}{r}", "Measured", HD); r += 1
        put(V, f"A{r}", "k", HD); hr = r
        for j, st in enumerate(sts): put(V, f"{L(2 + j)}{r}", st, HD); put(V, f"{L(2 + ns_ + j)}{r}", st, HD)
        put(V, f"{dcol}{r}", "Φ mean − Ψ mean", HD); V.row_dimensions[r].height = 30; f0 = r + 1
        mc = {st: L(2 + ns_ + j) for j, st in enumerate(sts)}; ph, ps = [mc[s] for s in sts if s[0] == "Φ"], [mc[s] for s in sts if s[0] == "Ψ"]
        for k in range(K_MAX + 1):
            r += 1; put(V, f"A{r}", k, C0)
            for j in range(2 * ns_):
                c = L(2 + j); kg = f'{GRR("A")},"{b}",{GRR("B")},{c}${hr},{GRR("C")},$A{r}'; col = "E" if j < ns_ else "L"
                put(V, f"{c}{r}", f'=IF(COUNTIFS({kg},{GRR(col)},">-9")=0,"",SUMIFS({GRR(col)},{kg}))', FM)
            if ph and ps:
                lst = lambda q: ",".join(f"{c}{r}" for c in q); put(V, f"{dcol}{r}", f'=IF(COUNT({lst(ph + ps)})<{len(ph + ps)},"",AVERAGE({lst(ph)})-AVERAGE({lst(ps)}))', FM)
        f1 = r; per_cx = block_cnots(b) > 0; r += 1; put(V, f"A{r}", "Error per CNOT" if per_cx else "Error per block", BD)
        for j in range(2 * ns_):
            c = L(2 + j); col = (("X" if j < ns_ else "AE") if per_cx else ("W" if j < ns_ else "AD")); kg = f'{ZF("Q")},"{b}",{ZF("R")},{c}${hr}'
            put(V, f"{c}{r}", f'=IF(COUNTIFS({kg},{ZF(col)},">-9")=0,"",SUMIFS({ZF(col)},{kg}))', F4)
        rg = f"{dcol}{f0}:{dcol}{f1}"; r += 1; put(V, f"A{r}", "Φ − Ψ, average over k", BD); put(V, f"D{r}", f'=IF(COUNT({rg})=0,"",AVERAGE({rg}))', FM)
        put(V, f"E{r}", "± std error", BD); put(V, f"F{r}", f'=IF(COUNT({rg})<3,"",STDEV({rg})/SQRT(COUNT({rg})))', FM)
        merge(V, f"G{r}:L{r}", f'=IF(COUNT(F{r})=0,"Not enough data yet",IF(ABS(D{r})<2*F{r},"No significant difference between Φ and Ψ","Φ and Ψ differ by more than 2 std errors"))', CL)
        a_, b_ = block(f"Simulated F, {b}, Bell states", bsets[b], "sim"), block(f"Mean measured F, {b}, Bell states", bsets[b], "meas"); c_ = block(f"Std dev, {b}, Bell states", bsets[b], "sd")
        r += 2; chart(V, f"A{r}", f"Simulated, {b}", a_, ns_, "Blocks added (k)", "Fidelity F", half=d_half); chart(V, f"I{r}", f"Measured, {b}", b_, ns_, "Blocks added (k)", "Fidelity F", sd=c_, half=d_half); r += 21
    for s in ("Theory: under amplitude damping (T1) with probability γ per qubit, the entanglement (concurrence) of Ψ states falls linearly, as 1 − γ, and that of Φ states quadratically, as (1 − γ)². In fidelity the gap is much smaller: F = 1 − γ for Ψ and 1 − γ + γ²/2 for Φ, so a difference in F may be too small to see.",
              "Finding no difference is also a valid result. It would suggest that T1 decay is not the main source of error here.",
              "The ± value comes from how much the difference varies from one k to the next, because Φ−, Ψ+ and Ψ− are measured only once. Part of the Φ+ data was taken in an earlier session, so drift between sessions could also show up as a difference."):
        merge(V, f"A{r}:M{r}", s, TX); V.row_dimensions[r].height = 44; r += 1

    # ---- Data issues
    I = S["Data issues"]; widths(I, A=5, B=15, C=8, D_E=10, F=28, G=9, H=30, I=62, J=11, K=34)
    put(I, "A1", "Data issues: values to check", T); put(I, "A2", "Nothing here has been changed. Correct a value in the measurement sheet, or set Exclude? to yes and Results will skip that run.", NT)
    merge(I, "A4:I4", "Found automatically when the workbook was built", HD); merge(I, "J4:K4", "Your decision: type here", HY)
    for j, t in enumerate(("#", "Sheet", "Run", "Cell", "Cell in ORIGINAL", "Circuit", "Readout", "P00, P01, P10, P11 as typed", "Why it is listed", "Exclude?", "Your comment")): put(I, f"{L(1 + j)}5", t, HY if j > 8 else HD)
    issues = find_issues(data); r = 5; prev = data["issues"]
    for (idk, key, val) in issues:
        r += 1; nrow = 5 + RUN_NO[key]; ex = prev.get(idk, (None, None, False)); orow = data.get("orig_where", {}).get(key)
        for j, v in enumerate((r - 5, idk[0], idk[1], f"N{nrow}:Q{nrow}", f"L{orow}:O{orow}" if orow else "", title(key[1]) + f", repeat {key[0]}", key[2], val, idk[2])): put(I, f"{L(1 + j)}{r}", v, CL if j > 4 else C0)
        put(I, f"J{r}", ex[0], YT); put(I, f"K{r}", ex[1], YT); I.row_dimensions[r].height = 30
    if not data["checks"]:
        r += 1
        for j, v in enumerate((r - 5, "Checks", "", "B3:I16", "B3:I16", "Session details and machine checks", "", "all blank", "The machine checks and session details are empty. The X on q0 check is what shows whether P01 and P10 are swapped.")): put(I, f"{L(1 + j)}{r}", v, CL if j > 4 else C0)
        put(I, f"J{r}", None, YT); put(I, f"K{r}", None, YT); I.row_dimensions[r].height = 30
    r += 2; put(I, f"A{r}", "Exclude another run: type its sheet name, run number and yes", H2)
    own = [(k, v) for k, v in prev.items() if v[2]]; first_own = r + 1
    for i in range(15):
        r += 1; k, v = own[i] if i < len(own) else ((None, None, None), (None, None, None))
        for c, x in (("B", k[0] or "Probabilities"), ("C", k[1]), ("I", k[2]), ("J", v[0]), ("K", v[1])): put(I, f"{c}{r}", x, YT)
    if len(own) > 15: raise SystemExit("More than 15 hand-added exclusions: raise the limit in build_workbook.py")
    dv = DataValidation(type="list", formula1='"yes,no"', allow_blank=True); I.add_data_validation(dv); dv.add(f"J6:J{r}"); I.freeze_panes = "A6"
    I.conditional_formatting.add(f"A6:K{r}", FormulaRule(formula=['$J6="yes"'], font=Font(color="999999", strike=True)))
    for ws, col in ((P, "X"), (Q, "W")):
        ws.conditional_formatting.add(f"{col}6:{col}{ws.max_row}", FormulaRule(formula=[f'OR(LEFT({col}6,5)="Error",LEFT({col}6,5)="Check",LEFT({col}6,3)="Add",LEFT({col}6,7)="Missing")'], fill=PatternFill("solid", bgColor="F8CBAD")))
        ws.conditional_formatting.add(f"{col}6:{col}{ws.max_row}", FormulaRule(formula=[f'LEFT({col}6,4)="Done"'], fill=PatternFill("solid", bgColor="D5E8D4")))
    D.conditional_formatting.add(f"B4:Z{dr[0]}", FormulaRule(formula=["ISNA(B4)"], font=Font(color="BBBBBB")))
    wb.save(path); return issues


# ---------------- checks ----------------
def preservation_check(new_path=TARGET, orig_path=ORIGINAL, show=True):
    """Every typed cell of ORIGINAL must be in the new file, same value and type, same key."""
    import openpyxl
    o, n = openpyxl.load_workbook(orig_path), openpyxl.load_workbook(new_path); rows = []; bad = 0
    for sheet, nv, ov, nvn, ot, nt_ in (("Probabilities", 4, 12, 14, 19, 22), ("Density matrix", 5, 12, 15, 19, 24)):
        a, b = o[sheet], n[sheet]; pos = {}
        for r in range(6, b.max_row + 1):
            k = tuple(b.cell(r, c).value for c in (3, 4, 5, 6)) + ((b.cell(r, 8).value,) if nv == 4 else ()); assert k not in pos; pos[k] = r
        for r in range(6, a.max_row + 1):
            cells = [(a.cell(r, ov + j), nvn + j) for j in range(nv)] + [(a.cell(r, ot), nt_), (a.cell(r, ot + 1), nt_ + 1)]
            typed = [(c, j) for c, j in cells if c.value not in (None, "")]
            if not typed: continue
            g = lambda c: a.cell(r, c).value
            key = (int(g(2) or 1), g(3), "Φ+", int(g(4))) + ((g(6),) if nv == 4 else ()); t = pos.get(key)
            same = t is not None and all(type(b.cell(t, j).value) in ((int, float) if isinstance(c.value, (int, float)) else (type(c.value),)) and b.cell(t, j).value == c.value for c, j in typed)
            blanks = t is not None and all(b.cell(t, j).value in (None, "") for c, j in cells[:nv] if c.value in (None, ""))
            bad += not (same and blanks); rows.append((sheet, r, t, " ".join(map(str, key)), len(typed), "OK" if same and blanks else "FAILED"))
        for row in a.iter_rows(min_row=6, min_col=ot + 2):
            for c in row:
                if c.value not in (None, ""): bad += 1; rows.append((sheet, c.row, None, f"stray value in {c.coordinate}", 1, "FAILED"))
    for r in o["Checks"]["B3:E10"] + o["Checks"]["F15:I16"]:
        for c in r:
            if c.value not in (None, ""): k = n["Checks"][c.coordinate].value == c.value; bad += not k; rows.append(("Checks", c.row, c.row, c.coordinate, 1, "OK" if k else "FAILED"))
    if show:
        print(f"{'Sheet':15s}{'old row':>8s}{'new row':>8s}  {'key':38s}{'cells':>6s}  result")
        for s, a, b, k, c, v in rows: print(f"{s:15s}{a:8d}{b or 0:8d}  {k:38s}{c:6d}  {v}")
    print(f"Measured-data check: {len(rows)} rows, {sum(r[4] for r in rows)} typed cells, {bad} failed")
    return bad == 0


def check_old_simulation():
    """Recompute the ORIGINAL's grey values to prove the simulator settings match."""
    import openpyxl
    ws = openpyxl.load_workbook(ORIGINAL, data_only=True)["Probabilities"]; n = 0; worst = 0; shown = {7: 1, 20: 1, 65: 1}
    for r in range(6, ws.max_row + 1):
        old = [ws.cell(r, c).value for c in range(8, 12)]
        if any(v is None for v in old): continue
        cfg = (ws.cell(r, 3).value, "Φ+", int(ws.cell(r, 4).value)); new = probabilities(cfg, ws.cell(r, 6).value)
        d = max(abs(a - b) for a, b in zip(old, new)); worst = max(worst, d); n += 1
        if r in shown: print(f"  row {r} {title(cfg)} {ws.cell(r, 6).value}: old {[round(v, 4) for v in old]} new {[round(v, 4) for v in new]}")
        if d > 5e-5: raise SystemExit(f"Simulated value in ORIGINAL row {r} does not match")
    print(f"Old simulated values reproduced: {n} rows, largest difference {worst:.1e}")


def check_circuits():
    for cfg in GRID:
        assert abs(abs(np.vdot(target(cfg[1]), state_vector(cfg))) - 1) < 1e-9, cfg
        assert abs(fidelity_dm(density(cfg, IDEAL), cfg[1]) - 1) < 1e-9, cfg
        F = (1 + sum(sign(cfg[1], b) * corr(probabilities(cfg, b, IDEAL)) for b in BASES)) / 4; assert abs(F - 1) < 1e-9, cfg
    print(f"Circuits: all {len(GRID)} give the target Bell state (up to global phase) and ideal F = 1")
    print("Block check (does it keep the state for every k?)")
    for b in BLOCKS: print(f"  {b:13s}", "  ".join(f"{st}: {'pass' if not BLOCK_CHECK[b, st] else 'FAIL'}" for st in STATES))


def current_source():
    import openpyxl
    if TARGET.exists() and "Data issues" in openpyxl.load_workbook(TARGET, read_only=True).sheetnames: return TARGET
    return ORIGINAL


def load_all():
    src = current_source(); data = read_data(src); data["orig_where"] = {k: r for (s, k), r in read_data(ORIGINAL)["where"].items() if s == "prob"}; return src, data


def summary(data, issues):
    done = {k for k, e in data["prob"].items() if has_values(e)}
    print(f"\n{'Probabilities runs':34s}{'total':>7s}{'done':>6s}{'to do':>7s}{'optional, to do':>17s}")
    for lab, f in [("Repeat 1, Φ+", lambda k: k[0] == 1 and k[1][1] == "Φ+"), ("Repeat 1, other Bell states", lambda k: k[0] == 1 and k[1][1] != "Φ+"), ("Repeat 2", lambda k: k[0] == 2),
                   ("Repeat 3", lambda k: k[0] == 3), ("Repeats 4-5 (baseline)", lambda k: k[0] > 3), ("All", lambda k: True)]:
        s = [k for k in PROB_RUNS if f(k)]; d = [k for k in s if k in done]; print(f"{lab:34s}{len(s):7d}{len(d):6d}{len(s) - len(d):7d}{sum(optional(k[1]) and k not in done for k in s):17d}")
    print(f"Density matrix method instead: {len(DM_RUNS)} runs. Data issues listed: {len(issues)}")


def main():
    if "--check" in sys.argv: sys.exit(0 if preservation_check() else 1)
    if not ORIGINAL.exists(): raise SystemExit("SpinQ_lab_results_ORIGINAL.xlsx is missing. Copy the original workbook to that name first.")
    src, data = load_all()
    if "--analyse" in sys.argv:
        ex = {k[1] for k, v in data["issues"].items() if k[0] == "Probabilities" and str(v[0]).lower() == "yes"}; return analyse(measured_F(data, ex))
    if (HERE / f"~${TARGET.name}").exists(): raise SystemExit("The workbook is open in Excel. Close it and run again.")
    print(f"Reading measured data from {src.name}"); check_old_simulation(); check_circuits()
    import build_diagrams; build_diagrams.make_pngs(PNG_DIR)
    tmp = HERE / ".build_tmp.xlsx"; issues = build(data, tmp); again = read_data(tmp)
    same = all(again[s][k]["vals"] == e["vals"] and again[s][k]["time"] == e["time"] and again[s][k]["note"] == e["note"] for s in ("prob", "dm") for k, e in data[s].items())
    if not same or again["checks"] != data["checks"]: raise SystemExit("Measured data did not survive the rebuild. The old workbook was not replaced.")
    if src == ORIGINAL and not preservation_check(tmp): raise SystemExit("Measured-data check FAILED. The old workbook was not replaced.")
    if src == TARGET: shutil.copy2(TARGET, HERE / f"SpinQ_lab_results_backup_{time.strftime('%Y%m%d_%H%M%S')}.xlsx")
    tmp.replace(TARGET); print(f"Wrote {TARGET.name}"); summary(data, issues); analyse(measured_F(data))


if __name__ == "__main__":
    main()
