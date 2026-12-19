#!/usr/bin/env python3
"""Draw circuit_diagrams.pdf and the images for the Circuits sheet.

    python scripts/build_diagrams.py

The circuits, the k range and the run numbers all come from build_workbook.py.
"""
import io, math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle, Rectangle
import build_workbook as B

PDF = B.HERE / "circuit_diagrams.pdf"
BLUE, ORANGE, GREEN, INK, GREY = "#1f5fa8", "#b8510d", "#1d7a4c", "#222222", "#555555"
COLOUR = {"prepare": BLUE, "pad": ORANGE, "basis": GREEN, "check": BLUE}
PER = 14          # steps per line before wrapping
W, H = 11.69, 8.27


def layers(ops):
    """Gates grouped into parallel steps."""
    level, out = [0, 0], {}
    for o in ops:
        d = max(level[q] for q in o[1])
        for q in o[1]: level[q] = d + 1
        out.setdefault(d, []).append(o)
    return [out[i] for i in sorted(out)]


def columns(cfg, basis):
    name, st, k = cfg
    c = [(l, "prepare", 0) for l in layers(B.STATES[st]["prep"])]
    for j in range(k): c += [(l, "pad", j + 1) for l in layers(B.BLOCKS[name]["ops"])]
    c += [(l, "basis", 0) for l in layers(B.READOUT[basis])]
    # the drawing must contain exactly the gates that are simulated, in order on each qubit
    flat, want = [o for l, _, _ in c for o in l], B.circuit(cfg) + B.READOUT[basis]
    for q in (0, 1): assert [o for o in flat if q in o[1]] == [o for o in want if q in o[1]], (cfg, basis)
    return c


def lines(c): return max(1, math.ceil(len(c) / PER))
def label(o): return {"Rz": "Rz\n270°", "Ry": "Ry\n60°"}.get(o[0], o[0])


def render(ax, y0, c, title, u):
    """Draw one circuit with its top at y0. u = inches per unit."""
    fs = lambda s: s * u / .72
    ax.text(-1.0, y0 - .3, title, fontsize=fs(12), weight="bold", color=INK, va="center")
    for r in range(lines(c)):
        seg = c[r * PER:(r + 1) * PER]; n = len(seg); yt = y0 - 1.45 - r * 2.75; last = r == lines(c) - 1; Y = {0: yt, 1: yt - 1}
        for q in (0, 1):
            ax.plot([-.25, n + .65 if last else n + .1], [Y[q]] * 2, color=INK, lw=fs(1.2), zorder=1)
            ax.text(-.35, Y[q], f"q{q}  |0⟩" if r == 0 else f"q{q}  …", ha="right", va="center", fontsize=fs(11), color=INK)
            if not last: ax.text(n + .2, Y[q], "…", ha="left", va="center", fontsize=fs(11))
            else:
                ax.add_patch(Rectangle((n + .25, Y[q] - .3), .9, .6, fc="#eeeeee", ec=INK, lw=fs(1.2), zorder=3)); ax.text(n + .7, Y[q], "read", ha="center", va="center", fontsize=fs(9), zorder=4)
        if n: ax.text(-.35, yt + .6, "step", ha="right", va="center", fontsize=fs(8.5), color=GREY)
        for i, (gates, stage, _) in enumerate(seg):
            x = i + .4; k = COLOUR[stage]; ax.text(x, yt + .6, str(r * PER + i + 1), ha="center", va="center", fontsize=fs(8.5), color=GREY)
            for o in gates:
                if o[0] == "CX":
                    a, t = Y[o[1][0]], Y[o[1][1]]
                    ax.plot([x, x], [a, t], color=k, lw=fs(1.8), zorder=2); ax.add_patch(Circle((x, a), .09, fc=k, ec=k, zorder=4)); ax.add_patch(Circle((x, t), .22, fc="white", ec=k, lw=fs(1.8), zorder=3))
                    ax.plot([x - .22, x + .22], [t, t], color=k, lw=fs(1.8), zorder=4); ax.plot([x, x], [t - .22, t + .22], color=k, lw=fs(1.8), zorder=4)
                else:
                    y = Y[o[1][0]]; l = label(o); ax.add_patch(Rectangle((x - .37, y - .34), .74, .68, fc="white", ec=k, lw=fs(1.8), zorder=3))
                    ax.text(x, y, l, ha="center", va="center", fontsize=fs(8.5 if len(l) > 2 else 12), color=k, weight="bold", zorder=4)
        i = 0
        while i < n and seg[0][1] != "check":
            j = i
            while j + 1 < n and seg[j + 1][1:] == seg[i][1:]: j += 1
            a, b = i + .04, j + .76; yb = yt - 1.5; k = COLOUR[seg[i][1]]; ax.plot([a, a, b, b], [yb, yb - .1, yb - .1, yb], color=k, lw=fs(1.3))
            t = seg[i][1] if seg[i][1] != "pad" else (f"block {seg[i][2]}" if j > i else f"b{seg[i][2]}")
            ax.text((a + b) / 2, yb - .3, t, ha="center", va="center", fontsize=fs(8.5), color=k); i = j + 1


CHECKS = [("check1_no_gates", "Check 1: no gates (expect 00)", []), ("check2_X_on_q0", "Check 2: X on q0 (expect 10)", [([B.X(0)], "check", 0)])]
def readout_title(cfg, b): return f"{b} readout (ideal: {B.ideal_text(cfg[1], b)})"


def make_pngs(folder):
    from PIL import Image
    folder = Path(folder); folder.mkdir(exist_ok=True)
    for f in folder.glob("*.png"): f.unlink()
    jobs = [(i, t, c) for i, t, c in CHECKS] + [(B.cid(x, b), f"{B.title(x)}, {readout_title(x, b)}", columns(x, b)) for x in B.GRID for b in B.BASES]
    for id_, title, c in jobs:
        h, n, u = 1.45 + lines(c) * 2.75 - .6, min(len(c), PER), .72; wi, hi = max((n + 2.8) * u, 8.2), h * u
        fig = plt.figure(figsize=(wi, hi)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(-1.2, wi / u - 1.2); ax.set_ylim(-hi / u, 0); ax.axis("off"); render(ax, 0, c, title, u)
        buf = io.BytesIO(); fig.savefig(buf, dpi=130); plt.close(fig); buf.seek(0)
        Image.open(buf).convert("RGB").quantize(48, dither=Image.Dither.NONE).save(folder / f"{id_}.png", optimize=True)
    print(f"Drew {len(jobs)} circuit images")


def runs_of(cfg, basis): return [B.RUN_NO[r, c, basis] for r, c in B.PLAN if c == cfg]
def dm_runs_of(cfg): return [B.DM_NO[r, c, "ZZ"] for r, c in B.PLAN if c == cfg]


def table(fig, rect, rows, widths, size=10):
    ax = fig.add_axes(rect); ax.axis("off"); t = ax.table(cellText=rows[1:], colLabels=rows[0], cellLoc="left", colLoc="left", colWidths=widths, bbox=[0, 0, 1, 1]); t.auto_set_font_size(False); t.set_fontsize(size)
    for (r, _), c in t.get_celld().items():
        c.set_edgecolor("#bbbbbb")
        if r == 0: c.set_facecolor("#1F3B57"); c.get_text().set_color("white"); c.get_text().set_weight("bold")


def summary_page(pdf):
    fig = plt.figure(figsize=(W, H)); fig.text(.05, .935, "SpinQ lab: circuits to build", fontsize=18, weight="bold")
    fig.text(.05, .9, "Every circuit prepares a Bell state, adds k blocks that should change nothing, then reads both qubits.", fontsize=11)
    star = lambda cs: ", ".join(f"{c}{'*' if c > B.CNOT_LIMIT else ''}" for c in cs) if len(set(cs)) > 1 else str(cs[0])
    rng = f"0–{B.K_MAX} (all)"; rows = [["Circuit", "One block", "k values", f"CNOTs, k = 0 to {B.K_MAX}", "Source"], [B.BASE, "none", "0", "1", "both notebooks, merged"]]
    for b, v in B.BLOCKS.items(): rows.append([b, v["short"], rng, star([B.cnots((b, "Φ+", k)) for k in range(B.K_MAX + 1)]), "both notebooks, merged" if b == "CNOT pairs" else "prog1, circuit " + v["source"][-1]])
    table(fig, [.05, .635, .9, .24], rows, [.13, .27, .13, .27, .20])
    fig.text(.05, .6, "Bell-state task (repeat 1 only)", fontsize=13, weight="bold")
    rows = [["Bell state", "Preparation", "Ideal ZZ", "Ideal XX", "Ideal YY", "Blocks", "k values"]]
    for st, v in B.STATES.items():
        bl = [b for b, s in B.BELL_PAIRS if s == st]; rows.append([st, v["text"], *(B.ideal_text(st, b) for b in B.BASES), "main set (all types)" if st == "Φ+" else ", ".join(bl) or "none", rng])
    table(fig, [.05, .42, .9, .165], rows, [.09, .23, .12, .12, .12, .21, .11])
    notes = [f"* Optional: more than the roughly {B.CNOT_LIMIT} CNOTs the vendor guarantees. Run these last, if the machine accepts them.", "Follow the Run order column in the spreadsheet. The run numbers on each page match its Run column.",
        "Add gates left to right by step number. Gates with the same step number go in the same column.", "Blue = prepare the Bell state.  Orange = the added blocks.  Green = change of readout basis.",
        'If the row ends in "…", the same circuit continues on the next line.', "Turn off circuit optimisation, or the machine may delete blocks that cancel out.", "Angles: Ry 60° = 1.0472 rad, Rz 270° = 4.7124 rad (the same as −90°).", "If the machine shows a density matrix, run only the ZZ version of each circuit."]
    for i, s in enumerate(notes): fig.text(.05, .375 - i * .04, s, fontsize=10.5)
    pdf.savefig(fig); plt.close(fig)


def circuit_page(pdf, head, items, right=""):
    hs = [1.45 + lines(c) * 2.75 - .5 for _, c in items]; w = max(min(len(c), PER) for _, c in items) + 2.8; u = min(.62, (W - .7) / w, (H - 1.0) / sum(hs))
    fig = plt.figure(figsize=(W, H)); fig.text(.04, .95, head, fontsize=15, weight="bold"); fig.text(.96, .953, right, fontsize=9.5, color=GREY, ha="right")
    ax = fig.add_axes([.03, .02, .95, .90]); ax.axis("off"); ax.set_xlim(-1.2, W * .95 / u - 1.2); ax.set_ylim(-H * .90 / u, 0); y = 0
    for (t, c), h in zip(items, hs): render(ax, y, c, t, u); y -= h
    pdf.savefig(fig); plt.close(fig)


def sections():
    """[(section name, {k: config})] in page order."""
    out = [("Φ+ baseline", {0: B.PHI_GRID[0]})] + [(b, {k: (b, "Φ+", k) for k in range(1, B.K_MAX + 1)}) for b in B.BLOCKS]
    for st in B.STATES:
        bl = [b for b, s in B.BELL_PAIRS if s == st]
        if bl: out += [(f"{st} baseline", {0: (B.BASE, st, 0)})] + [(f"{st}, {b}", {k: (b, st, k) for k in range(1, B.K_MAX + 1)}) for b in bl]
    return out


def main():
    secs = sections(); page = {}; n = 4                      # 1 summary, 2 contents, 3 checks
    for _, s in secs:
        for c in s.values(): page[c] = n; n += 1
    assert sorted(page, key=page.get) == B.GRID
    raw = io.BytesIO(); links = []
    with PdfPages(raw) as pdf:
        summary_page(pdf)
        fig = plt.figure(figsize=(W, H)); fig.text(.05, .93, "Contents", fontsize=18, weight="bold"); fig.text(.05, .895, "Click a page number to go to that circuit.", fontsize=11)
        rows = [("Machine checks", None)] + secs; step = min(.045, .72 / (len(rows) + 1)); y = .84; kx = lambda k: .34 + k * .6 / max(B.K_MAX + 1, 1)
        for k in range(B.K_MAX + 1): fig.text(kx(k), y, f"k = {k}", fontsize=11, weight="bold", ha="center")
        def cell(x, y, p): fig.text(x, y, str(p), fontsize=11, color="#0563C1", ha="center"); links.append((x - .03, y - .01, x + .03, y + .024, p))
        for name, s in rows:
            y -= step
            if name in ("Φ+ baseline", next((q for q, _ in secs if q[:2] != "Φ+" and q.endswith("baseline")), "")): fig.lines.append(plt.Line2D([.05, .95], [y + step * .72] * 2, color="#bbbbbb", lw=.8, transform=fig.transFigure, figure=fig))
            fig.text(.05, y, name, fontsize=11)
            for k, p in ([(0, 3)] if s is None else [(k, page[c]) for k, c in s.items()]): cell(kx(k), y, p)
        pdf.savefig(fig); plt.close(fig)
        circuit_page(pdf, "Machine checks (run first)", [(t, c) for _, t, c in CHECKS])
        for c in B.GRID:
            nc = B.cnots(c); head = B.title(c) + f"   |   {nc} CNOT{'s' if nc > 1 else ''}" + ("   |   Optional" if B.optional(c) else "")
            items = [(f"{readout_title(c, b)}   ·   run{'s' if len(runs_of(c, b)) > 1 else ''} {', '.join(map(str, runs_of(c, b)))}", columns(c, b)) for b in B.BASES]
            circuit_page(pdf, head, items, f"Density matrix run{'s' if len(dm_runs_of(c)) > 1 else ''}: {', '.join(map(str, dm_runs_of(c)))}   ·   page {page[c]}")
    from pypdf import PdfReader, PdfWriter
    from pypdf.annotations import Link
    raw.seek(0); wr = PdfWriter(); wr.append(PdfReader(raw)); pw, ph = W * 72, H * 72
    for a, b, c, d, p in links: wr.add_annotation(1, Link(rect=(a * pw, b * ph, c * pw, d * ph), target_page_index=p - 1))
    for t, p in (("Summary", 0), ("Contents", 1), ("Machine checks", 2)): wr.add_outline_item(title=t, page_number=p)
    main_, bell = wr.add_outline_item(title="Φ+ circuits", page_number=3), None
    for name, s in secs:
        if name[:2] != "Φ+" and name[:1] in "ΦΨ" and bell is None: bell = wr.add_outline_item(title="Bell states", page_number=page[next(iter(s.values()))] - 1)
        sec = wr.add_outline_item(title=name, page_number=page[next(iter(s.values()))] - 1, parent=bell or main_)
        for k, c in s.items(): wr.add_outline_item(title=f"k = {k}", page_number=page[c] - 1, parent=sec)
    with open(PDF, "wb") as f: wr.write(f)
    print(f"Wrote {PDF.name}: {n - 1} pages, {len(links)} contents links")


if __name__ == "__main__":
    main()
