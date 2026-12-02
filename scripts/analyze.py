#!/usr/bin/env python3
"""Turn results/raw/*.csv into the tables and figures of report_material/.

Run from the repository root:  python3 scripts/analyze.py [--host HOST]
Every number in report_material/tables and every figure comes from here.
Medians over repeats; the raw files keep every repeat.
"""
import csv, glob, os, statistics, sys
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAW = "results/raw"
TAB = "report_material/tables"
FIG = "report_material/figures"
PHASES = ["P", "attraction", "build", "com", "walk", "gradient", "total"]
VERS = ["seq", "openmp", "pthreads", "opencilk"]
COL = {"seq": "#444444", "openmp": "#1f77b4", "pthreads": "#d62728", "opencilk": "#2ca02c"}
GRAPHS = ["k49_norm_10NN", "com-Amazon", "coPapersDBLP"]

def load(pattern, tag=None):
    rows = []
    for f in sorted(glob.glob(os.path.join(RAW, pattern))):
        with open(f) as fh:
            for r in csv.DictReader(fh):
                if tag is None or r.get("tag") == tag:
                    r["_file"] = os.path.basename(f)
                    rows.append(r)
    return rows

def medians(rows, keys):
    g = defaultdict(list)
    for r in rows:
        g[tuple(r[k] for k in keys)].append(float(r["seconds"]))
    return {k: (statistics.median(v), min(v), max(v), len(v)) for k, v in g.items()}

def fmt(t):
    return f"{t*1e3:.1f}" if t < 10 else f"{t*1e3:.0f}"

def timing_tables(host):
    rows = load(f"timings_{host}.csv", "timing")
    if not rows:
        print("no timing rows for", host); return
    # keep the latest batch per (graph, version, p, schedule): later runs supersede
    latest = {}
    for r in rows:
        k = (r["graph"], r["version"], r["p"], r["schedule"])
        latest[k] = max(latest.get(k, ""), r["datetime"])
    rows = [r for r in rows if r["datetime"] == latest[(r["graph"], r["version"], r["p"], r["schedule"])]]
    med = medians(rows, ["graph", "version", "p", "schedule", "phase"])
    graphs = [g for g in GRAPHS if any(k[0] == g for k in med)]
    ps = sorted({int(k[2]) for k in med})
    meta = {r["graph"]: (int(r["n"]), int(r["edges"])) for r in rows}
    md = [f"# Timings on {host} (median of repeats, ms; schedule dynamic unless noted)\n"]
    for g in graphs:
        n, e = meta[g]
        md.append(f"\n## {g} (n = {n:,}, edges = {e:,})\n")
        md.append("| version | p | " + " | ".join(PHASES) + " | speedup (total vs seq) |")
        md.append("|---|---|" + "---|" * len(PHASES) + "---|")
        seq_tot = med.get((g, "seq", "1", "dynamic", "total"), (None,))[0]
        for v in VERS:
            for p in ps:
                for s in (["dynamic", "static"] if v in ("openmp", "pthreads") else ["dynamic"]):
                    k = (g, v, str(p), s)
                    if (k + ("total",)) not in med: continue
                    cells = [fmt(med[k + (ph,)][0]) for ph in PHASES]
                    sp = seq_tot / med[k + ("total",)][0] if seq_tot else float("nan")
                    md.append(f"| {v}{' static' if s == 'static' else ''} | {p} | " + " | ".join(cells) + f" | {sp:.2f} |")
    open(os.path.join(TAB, f"timings_{host}.md"), "w").write("\n".join(md) + "\n")

    # LaTeX: per graph, best p of each version vs seq, per phase
    tex = []
    for g in graphs:
        for v in VERS:
            for p in ps:
                k = (g, v, str(p), "dynamic")
                if (k + ("total",)) not in med: continue
                tex.append(f"{g} & {v} & {p} & " + " & ".join(fmt(med[k + (ph,)][0]) for ph in PHASES) + r" \\")
    open(os.path.join(TAB, f"timings_{host}.tex"), "w").write("\n".join(tex) + "\n")

    # Figures: per graph, time vs p for each phase (dynamic), one line per version; seq as dashed level
    for g in graphs:
        fig, axes = plt.subplots(1, 5, figsize=(15, 3.1), sharex=True)
        for ax, ph in zip(axes, ["P", "attraction", "build", "walk", "total"]):
            s = med.get((g, "seq", "1", "dynamic", ph))
            if s: ax.axhline(s[0] * 1e3, color=COL["seq"], ls="--", lw=1, label="seq")
            for v in VERS[1:]:
                xs = [p for p in ps if (g, v, str(p), "dynamic", ph) in med]
                ys = [med[(g, v, str(p), "dynamic", ph)][0] * 1e3 for p in xs]
                lo = [med[(g, v, str(p), "dynamic", ph)][1] * 1e3 for p in xs]
                hi = [med[(g, v, str(p), "dynamic", ph)][2] * 1e3 for p in xs]
                ax.plot(xs, ys, "o-", color=COL[v], label=v, ms=4)
                ax.fill_between(xs, lo, hi, color=COL[v], alpha=0.15, lw=0)
            ax.set_title(ph); ax.set_xscale("log", base=2); ax.set_xticks(ps); ax.set_xticklabels(ps)
            ax.set_xlabel("threads p"); ax.set_ylim(bottom=0); ax.grid(alpha=0.3)
        axes[0].set_ylabel("time (ms)")
        axes[-1].legend(fontsize=7)
        fig.suptitle(f"{g}: time per phase vs threads ({host}; median, band = min..max)", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, f"time_vs_p_{g}_{host}.pdf")); fig.savefig(os.path.join(FIG, f"time_vs_p_{g}_{host}.png"), dpi=110)
        plt.close(fig)

def sweep_m():
    rows = load("sweep_m.csv", "sweep_m")
    if not rows: return
    med = medians(rows, ["graph", "m", "phase"])
    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    md = ["| graph | m | build ms | com ms | walk ms | build+com+walk ms |", "|---|---|---|---|---|---|"]
    for g, c in zip(GRAPHS, ["#1f77b4", "#d62728"]):
        ms = sorted({int(k[1]) for k in med if k[0] == g})
        if not ms: continue
        tot = [sum(med[(g, str(m), ph)][0] for ph in ("build", "com", "walk")) for m in ms]
        t0 = min(tot)
        ax.plot(ms, [t / t0 for t in tot], "o-", color=c, label=g)
        for m, t in zip(ms, tot):
            md.append(f"| {g} | {m} | {fmt(med[(g,str(m),'build')][0])} | {fmt(med[(g,str(m),'com')][0])} | {fmt(med[(g,str(m),'walk')][0])} | {fmt(t)} |")
    ax.set_xscale("log", base=2); ax.set_xlabel("leaf capacity m"); ax.set_ylabel("tree+walk time / best")
    ax.grid(alpha=0.3); ax.legend(fontsize=7); ax.set_title("Leaf capacity (seq, theta=0.5)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "sweep_m.pdf")); fig.savefig(os.path.join(FIG, "sweep_m.png"), dpi=110)
    plt.close(fig)
    open(os.path.join(TAB, "sweep_m.md"), "w").write("\n".join(md) + "\n")

def crossover():
    rows = load("crossover.csv", "crossover")
    if not rows: return
    med = medians(rows, ["version", "p", "n", "phase"])
    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    md = ["| version | p | n | BH (build+com+walk) ms | direct ms | direct / BH |", "|---|---|---|---|---|---|"]
    for (v, p), c in zip([("seq", "1"), ("openmp", "2")], ["#444444", "#1f77b4"]):
        ns = sorted({int(k[2]) for k in med if k[0] == v and k[1] == p})
        bh = [med[(v, p, str(n), "total")][0] for n in ns]
        di = [med[(v, p, str(n), "direct")][0] for n in ns]
        ax.plot(ns, [x * 1e3 for x in bh], "o-", color=c, label=f"Barnes-Hut {v} p={p}")
        ax.plot(ns, [x * 1e3 for x in di], "s--", color=c, label=f"direct {v} p={p}")
        for n, b, d in zip(ns, bh, di):
            md.append(f"| {v} | {p} | {n} | {b*1e3:.3f} | {d*1e3:.3f} | {d/b:.2f} |")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("points n (random subsets of k49 Y0)")
    ax.set_ylabel("repulsion time (ms)"); ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=6)
    ax.set_title(r"Direct $O(n^2)$ vs Barnes-Hut ($\theta$=0.5)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "crossover.pdf")); fig.savefig(os.path.join(FIG, "crossover.png"), dpi=110)
    plt.close(fig)
    open(os.path.join(TAB, "crossover.md"), "w").write("\n".join(md) + "\n")

def sweep_theta():
    rows = load("sweep_theta.csv", "sweep_theta")
    chk = list(csv.DictReader(open("results/checks/sweep_theta_checks.csv"))) if os.path.exists("results/checks/sweep_theta_checks.csv") else []
    if not rows or not chk: return
    med = medians(rows, ["graph", "theta", "phase"])
    err = {(r["graph"], r["theta"]): (float(r["Frep_rel"]), float(r["Z_rel"])) for r in chk}
    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    md = ["| graph | theta | walk ms | Frep error | Z error |", "|---|---|---|---|---|"]
    for g, c in zip(GRAPHS, ["#1f77b4", "#d62728"]):
        ts = sorted({k[1] for k in med if k[0] == g}, key=float)
        if not ts: continue
        ax.plot([med[(g, t, "walk")][0] for t in ts], [err[(g, t)][0] for t in ts], "o-", color=c, label=g)
        for t in ts:
            ax.annotate(t, (med[(g, t, "walk")][0], err[(g, t)][0]), fontsize=6, xytext=(3, 3), textcoords="offset points")
            md.append(f"| {g} | {t} | {fmt(med[(g,t,'walk')][0])} | {err[(g,t)][0]:.1e} | {err[(g,t)][1]:.1e} |")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("walk time (s), seq"); ax.set_ylabel("F_rep error vs reference")
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=7); ax.set_title("Accuracy vs time, labels = theta", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "sweep_theta.pdf")); fig.savefig(os.path.join(FIG, "sweep_theta.png"), dpi=110)
    plt.close(fig)
    open(os.path.join(TAB, "sweep_theta.md"), "w").write("\n".join(md) + "\n")

if __name__ == "__main__":
    os.makedirs(TAB, exist_ok=True); os.makedirs(FIG, exist_ok=True)
    hosts = sys.argv[sys.argv.index("--host") + 1:] if "--host" in sys.argv else \
        sorted({os.path.basename(f)[8:-4] for f in glob.glob(os.path.join(RAW, "timings_*.csv"))})
    for h in hosts: timing_tables(h)
    sweep_m(); crossover(); sweep_theta()
    print("tables:", sorted(os.listdir(TAB))); print("figures:", sorted(f for f in os.listdir(FIG) if f.endswith(".pdf")))


# ---------------------------------------------------------------- report tables (LaTeX)
SHORT = {"k49_norm_10NN": "k49", "com-Amazon": "Amazon", "coPapersDBLP": "DBLP"}

def latest_timings(host):
    rows = load(f"timings_{host}.csv", "timing")
    latest = {}
    for r in rows:
        k = (r["graph"], r["version"], r["p"], r["schedule"])
        latest[k] = max(latest.get(k, ""), r["datetime"])
    rows = [r for r in rows if r["datetime"] == latest[(r["graph"], r["version"], r["p"], r["schedule"])]]
    return rows, medians(rows, ["graph", "version", "p", "schedule", "phase"])

def report_tables(host):
    rows, med = latest_timings(host)
    if not rows: return
    graphs = [g for g in GRAPHS if any(k[0] == g for k in med)]
    meta = {r["graph"]: (int(r["n"]), int(r["edges"])) for r in rows}
    # phases: seq time, and per version the p=2 time (dynamic) and speedup
    out = []
    for g in graphs:
        n, e = meta[g]
        out.append(r"\multicolumn{10}{l}{\textbf{" + SHORT[g] + "}" + f" ($n$ = {n:,}, edges = {e:,})" + r"}\\")
        for v in VERS:
            p = "1" if v == "seq" else "2"
            k = (g, v, p, "dynamic")
            if k + ("total",) not in med: continue
            cells = [fmt(med[k + (ph,)][0]) for ph in PHASES]
            sp = med[(g, "seq", "1", "dynamic", "total")][0] / med[k + ("total",)][0]
            out.append(f"{v} & {p} & " + " & ".join(cells) + f" & {sp:.2f}" + r" \\")
        out.append(r"\midrule")
    open(os.path.join(TAB, "report_phases.tex"), "w").write("\n".join(out[:-1]) + "\n")

    # per-phase speedup at p=2, best version
    out = []
    for g in graphs:
        cells = []
        for ph in PHASES:
            s = med[(g, "seq", "1", "dynamic", ph)][0]
            best = max(s / med[(g, v, "2", "dynamic", ph)][0] for v in VERS[1:] if (g, v, "2", "dynamic", ph) in med)
            cells.append(f"{best:.2f}")
        out.append(SHORT[g] + " & " + " & ".join(cells) + r" \\")
    open(os.path.join(TAB, "report_speedup.tex"), "w").write("\n".join(out) + "\n")

    # prediction vs measurement (DBLP): best version at p=2, seq at p=1
    if "coPapersDBLP" in graphs and os.path.exists("report_material/prediction.csv"):
        pred = {(r["phase"], r["p"]): float(r["predicted_s"]) for r in csv.DictReader(open("report_material/prediction.csv"))}
        out = []; md = ["| phase | p | predicted s | measured s | (meas - pred) / pred |", "|---|---|---|---|---|"]
        for ph in PHASES:
            cells = []
            for p in ("1", "2"):
                if p == "1": m = med[("coPapersDBLP", "seq", "1", "dynamic", ph)][0]
                else: m = min(med[("coPapersDBLP", v, "2", "dynamic", ph)][0] for v in VERS[1:])
                pr = pred[(ph, p)]
                cells += [fmt(pr), fmt(m), f"{100*(m-pr)/pr:+.0f}\\%"]
                md.append(f"| {ph} | {p} | {pr:.4f} | {m:.4f} | {100*(m-pr)/pr:+.0f}% |")
            out.append(ph + " & " + " & ".join(cells) + r" \\")
        open(os.path.join(TAB, "report_prediction.tex"), "w").write("\n".join(out) + "\n")
        open(os.path.join(TAB, "prediction_vs_measurement.md"), "w").write("\n".join(md) + "\n")

def report_errors():
    f = "results/checks/checks.csv"
    if not os.path.exists(f): return
    last = {}
    for r in csv.DictReader(open(f)):
        if r["version"] == "seq" and r["theta"] == "0.5" and r["m"] == "16": last[r["graph"]] = r
    out = []
    for g in GRAPHS:
        if g not in last: continue
        r = last[g]
        out.append(f"{SHORT[g]} & {float(r['beta_abs']):.1e} & {float(r['Fattr_rel']):.1e} & {float(r['Frep_rel']):.1e} & {float(r['Z_rel']):.1e}" + r" \\")
    open(os.path.join(TAB, "report_errors.tex"), "w").write("\n".join(out) + "\n")

def report_speedup_figure(host):
    rows, med = latest_timings(host)
    graphs = [g for g in GRAPHS if any(k[0] == g for k in med)]
    ps = sorted({int(k[2]) for k in med})
    fig, axes = plt.subplots(1, len(graphs), figsize=(7.2, 2.3), sharey=True)
    for ax, g in zip(axes, graphs):
        for ph, c in zip(["P", "attraction", "build", "walk", "total"], ["#9467bd", "#8c564b", "#e377c2", "#17becf", "black"]):
            s = med[(g, "seq", "1", "dynamic", ph)][0]
            ys = [max(s / med[(g, v, str(p), "dynamic", ph)][0] for v in VERS[1:]) for p in ps]
            ax.plot(ps, ys, "o-", color=c, ms=3, lw=1.6 if ph == "total" else 1, label=ph)
        ax.axhline(1, color="gray", lw=0.6)
        ax.set_xscale("log", base=2); ax.set_xticks(ps); ax.set_xticklabels(ps); ax.set_title(SHORT[g], fontsize=9)
        ax.set_xlabel("threads p", fontsize=8); ax.grid(alpha=0.3); ax.tick_params(labelsize=7)
    axes[0].set_ylabel("speedup vs seq (best version)", fontsize=8)
    axes[-1].legend(fontsize=6)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, f"speedup_{host}.pdf")); fig.savefig(os.path.join(FIG, f"speedup_{host}.png"), dpi=110)
    plt.close(fig)

if __name__ == "__main__":
    for h in hosts:
        report_tables(h); report_speedup_figure(h)
    report_errors()
