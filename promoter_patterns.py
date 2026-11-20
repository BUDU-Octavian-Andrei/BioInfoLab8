#!/usr/bin/env python3
"""
DNA patterns (Objective Digital Stains) from gene promoter sequences.

For every sliding window (SW) of a sequence it computes
  * C+G %               = 100 * (C + G) / (A + C + G + T)
  * information content = self-sequence alignment (Kappa index of coincidence):

        kappa(s) = SUM_{u=1}^{|s|-1} [ SUM_{i=1}^{|s|-u} f(x_i, x_{i+u}) / (|s|-u) * 100 ] / (|s|-1)
        sigma(s) = 100 - kappa(s)                 (the form written on the board)
        f(a, b)  = 1 if a == b else 0

Each window becomes one point (C+G %, IC); the cloud of points is the "pattern".
The center of weight of the pattern is the mean of all its points.

Usage:
    python3 promoter_patterns.py                          # lab test sequence S
    python3 promoter_patterns.py --fasta promoters_sample.fa          # all records
    python3 promoter_patterns.py --fasta promoters_sample.fa -g TP53 -g INS
    python3 promoter_patterns.py --seq ACGT... --window 20
    python3 promoter_patterns.py --kappa                  # IC as in PromKappa (no "100 -")
    python3 promoter_patterns.py --verify                 # cross-check with Gagniuc's JS (node)

Charts are written to ./output/ (patterns.png, centers.png).
"""

import argparse
import json
import os
import shutil
import subprocess
import sys

LAB_S = "CGGACTGATCTATCT" + "A" * 27 + "CGTAGCATCTATCGATCTATCTAGCGATCTA"
EXPECTED_CG, EXPECTED_IC = 29.27, 27.53   # values given in the lab text


# ─── Core functions ───────────────────────────────────────────────────────────
def cg_content(s):
    """C+G percentage of a sequence (only A, C, G, T are counted)."""
    s = s.upper()
    acgt = sum(s.count(b) for b in "ACGT")
    return 100.0 * (s.count("C") + s.count("G")) / acgt if acgt else 0.0


def kappa_ic(s):
    """Average percentage of positions where s matches itself shifted by u
    (u = 1 .. |s|-1). This is IC() in PromKappa's Kappa.bas."""
    n = len(s)
    if n < 2:
        return 0.0
    total = 0.0
    for u in range(1, n):
        matches = sum(1 for i in range(n - u) if s[i] == s[i + u])
        total += matches / (n - u) * 100
    return total / (n - 1)


def sigma_ic(s):
    """Information content as written on the board: 100 - kappa."""
    return 100.0 - kappa_ic(s)


def sliding_windows(seq, window, step=1):
    """Yield (start_position_1_based, window_sequence)."""
    for u in range(0, len(seq) - window + 1, step):
        yield u + 1, seq[u:u + window]


def make_pattern(seq, window=30, step=1, ic_func=sigma_ic):
    """Return the list of (pos, window, cg, ic) points for a sequence."""
    return [(pos, w, cg_content(w), ic_func(w)) for pos, w in sliding_windows(seq, window, step)]


def center_of_weight(pattern):
    """Centroid (mean C+G %, mean IC) of a pattern."""
    n = len(pattern)
    return (sum(p[2] for p in pattern) / n, sum(p[3] for p in pattern) / n)


# ─── Input ────────────────────────────────────────────────────────────────────
def read_fasta(path):
    records, name, chunks = [], None, []
    with open(path, encoding="ascii", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name, chunks = line[1:], []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def short_name(header):
    """'EP 7273 (+) TP53_1; range -499 to 100.' -> 'TP53_1'."""
    if ")" in header and ";" in header:
        return header.split(")", 1)[1].split(";", 1)[0].strip()
    return header.split()[0]


# ─── Terminal output ──────────────────────────────────────────────────────────
def print_table(pattern, ic_label):
    print(f"  {'SW':>4}  {'window':<32} {'C+G %':>7} {ic_label:>8}")
    for pos, w, cg, ic in pattern:
        print(f"  {pos:>4}  {w:<32} {cg:7.2f} {ic:8.2f}")


def ascii_plot(pattern, center, ic_label, width=61, height=17):
    """Small terminal scatter: x = C+G % (0-100), y = IC (auto range)."""
    ics = [p[3] for p in pattern]
    lo, hi = min(ics), max(ics)
    pad = max(1.0, (hi - lo) * 0.1)
    lo, hi = max(0.0, lo - pad), min(100.0, hi + pad)
    grid = [[" "] * width for _ in range(height)]

    def cell(cg, ic):
        x = min(width - 1, int(cg / 100 * (width - 1) + 0.5))
        y = min(height - 1, int((hi - ic) / (hi - lo) * (height - 1) + 0.5))
        return x, y

    for _, _, cg, ic in pattern:
        x, y = cell(cg, ic)
        grid[y][x] = "-"
    x, y = cell(*center)
    grid[y][x] = "@"
    print(f"  {ic_label} ^   ('-' = sliding window, '@' = center of weight)")
    for r, row in enumerate(grid):
        label = f"{hi - r * (hi - lo) / (height - 1):6.1f}" if r % 4 == 0 else " " * 6
        print(f"  {label} |" + "".join(row))
    print("         +" + "-" * width + "> C+G %")
    print("          0" + " " * (width // 2 - 2) + "50" + " " * (width - width // 2 - 4) + "100")


# ─── Charts (matplotlib) ──────────────────────────────────────────────────────
def save_charts(results, ic_label, out_dir):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed: skipping charts (pip install matplotlib).")
        return []

    os.makedirs(out_dir, exist_ok=True)
    colors = plt.get_cmap("tab10").colors
    files = []

    # Chart 1: the pattern of each sequence (one panel per sequence)
    n = len(results)
    cols = min(3, n)
    rows = (n + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 4.0 * rows), squeeze=False)
    for k, (name, pattern, center) in enumerate(results):
        ax = axes[k // cols][k % cols]
        xs = [p[2] for p in pattern]
        ys = [p[3] for p in pattern]
        ax.scatter(xs, ys, marker="_", s=120, linewidths=1.2, color="black", alpha=0.6)
        ax.scatter(*center, marker="o", s=70, color=colors[k % 10], edgecolor="black",
                   zorder=3, label=f"center ({center[0]:.1f}, {center[1]:.1f})")
        ax.set_title(f"{name}  ({len(pattern)} windows)", fontsize=10)
        ax.set_xlim(0, 100)
        ax.set_ylim(0, 100)
        ax.set_xlabel("C+G %")
        ax.set_ylabel(ic_label)
        ax.grid(alpha=0.3)
        ax.legend(loc="lower right", fontsize=8)
    for k in range(n, rows * cols):
        axes[k // cols][k % cols].axis("off")
    fig.suptitle("DNA patterns (one point per sliding window)")
    fig.tight_layout()
    path = os.path.join(out_dir, "patterns.png")
    fig.savefig(path, dpi=120)
    plt.close(fig)
    files.append(path)

    # Chart 2: the center of weight of every pattern
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for k, (name, _, (cx, cy)) in enumerate(results):
        ax.scatter(cx, cy, s=90, color=colors[k % 10], edgecolor="black", zorder=3,
                   label=f"{name} ({cx:.1f}, {cy:.1f})")
    # zoom to the centers: on a 0-100 scale they would collapse into one band
    xs = [c[0] for _, _, c in results]
    ys = [c[1] for _, _, c in results]
    px = max(5.0, (max(xs) - min(xs)) * 0.15)
    py = max(2.0, (max(ys) - min(ys)) * 0.25)
    ax.set_xlim(max(0, min(xs) - px), min(100, max(xs) + px))
    ax.set_ylim(max(0, min(ys) - py), min(100, max(ys) + py))
    ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5))
    ax.set_xlabel("C+G %  (center of weight)")
    ax.set_ylabel(f"{ic_label}  (center of weight)")
    ax.set_title("Centers of weight of the patterns")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    path = os.path.join(out_dir, "centers.png")
    fig.savefig(path, dpi=120)
    plt.close(fig)
    files.append(path)
    return files


# ─── Cross-check against the reference JavaScript ─────────────────────────────
# CG() and IC() below are copied from P. A. Gagniuc, "Algorithms in Bioinformatics"
# (Wiley 2021), github.com/Gagniuc/Bioinformatics-Algorithms-in-JavaScript,
# Additional algorithm 30 (the "Pattern" / Objective Digital Stain example).
REFERENCE_JS = r"""
function IC(s) {
    var t = 0; var m = 0; var x = s.split('');
    for (var u=1; u<=(s.length - 1); u++) {
        for (var i=0; i<=(s.length-u); i++) {m += f(x[i], x[u+i]);}
        t += (m / (s.length-u) * 100);
        m = 0;
    }
    return (100 - (t / (s.length - 1))).toFixed(2);
}
function f(x1, x2){ if (x1 == x2) {return 1;} else {return 0;} }
function CG(s) {
    s = s.toLowerCase();
    var a = 0; var t = 0; var c = 0; var g = 0;
    for (var u=0; u<=s.length; u ++) {
        var n = s.substr(u,1);
        if (n == "a") {a = a + 1;}
        if (n == "t") {t = t + 1;}
        if (n == "g") {g = g + 1;}
        if (n == "c") {c = c + 1;}
    }
    return ((100 / (c + g + t + a)) * (c + g)).toFixed(2);
}
var input = JSON.parse(require('fs').readFileSync(0, 'utf8'));
var out = [];
for (var u=0; u<=input.s.length - input.n; u += input.sp) {
    var sw = input.s.substr(u, input.n);
    out.push([CG(sw), IC(sw)]);
}
console.log(JSON.stringify(out));
"""


def verify_with_reference(name, seq, window, step):
    node = shutil.which("node")
    if not node:
        print("  (node not found: cannot run the reference JavaScript)")
        return False
    proc = subprocess.run([node, "-e", REFERENCE_JS], capture_output=True, text=True,
                          input=json.dumps({"s": seq, "n": window, "sp": step}))
    if proc.returncode != 0:
        print("  reference JS failed:", proc.stderr.strip()[:200])
        return False
    ref = json.loads(proc.stdout)
    mine = make_pattern(seq, window, step, sigma_ic)
    bad = [(k, m, r) for k, (m, r) in enumerate(zip(mine, ref))
           if f"{m[2]:.2f}" != r[0] or abs(m[3] - float(r[1])) > 0.0051]
    same_len = len(ref) == len(mine)
    ok = same_len and not bad
    print(f"  {name}: {len(mine)} windows, reference JS {len(ref)} windows -> "
          f"{'IDENTICAL pattern' if ok else f'{len(bad)} differences'}")
    for k, m, r in bad[:5]:
        print(f"    SW {k + 1}: python ({m[2]:.2f}, {m[3]:.2f}) vs JS ({r[0]}, {r[1]})")
    return ok


# ─── CLI ──────────────────────────────────────────────────────────────────────
def parse_args():
    p = argparse.ArgumentParser(description="DNA patterns (C+G %% vs information content) "
                                            "from sliding windows over promoter sequences.")
    src = p.add_mutually_exclusive_group()
    src.add_argument("--seq", help="a DNA sequence (default: the lab test sequence S)")
    src.add_argument("--fasta", help="FASTA file with one or more promoter sequences")
    p.add_argument("-g", "--gene", action="append",
                   help="only FASTA records whose header contains this text (repeatable)")
    p.add_argument("-w", "--window", type=int, default=30, help="sliding window length (30)")
    p.add_argument("-s", "--step", type=int, default=1, help="sliding window step (1)")
    p.add_argument("--kappa", action="store_true",
                   help="use PromKappa's IC (kappa, without the '100 -') instead of sigma")
    p.add_argument("--table", action="store_true", help="always print the per-window table")
    p.add_argument("--no-plot", action="store_true", help="do not write PNG charts")
    p.add_argument("--out", default="output", help="directory for the charts (output)")
    p.add_argument("--verify", action="store_true",
                   help="cross-check every window against Gagniuc's reference JS (needs node)")
    return p.parse_args()


def main():
    args = parse_args()
    ic_func = kappa_ic if args.kappa else sigma_ic
    ic_label = "IC (kappa)" if args.kappa else "IC (sigma)"

    if args.fasta:
        records = [(short_name(h), s) for h, s in read_fasta(args.fasta)]
        if args.gene:
            records = [(n, s) for n, s in records
                       if any(g.upper() in n.upper() for g in args.gene)]
        if not records:
            sys.exit("No matching FASTA records.")
    else:
        seq = "".join((args.seq or LAB_S).split()).upper()
        records = [("custom" if args.seq else "lab S", seq)]

    results = []
    for name, seq in records:
        if len(seq) < args.window:
            print(f"Skipping {name}: shorter ({len(seq)} bp) than the window ({args.window}).")
            continue
        pattern = make_pattern(seq, args.window, args.step, ic_func)
        center = center_of_weight(pattern)
        results.append((name, pattern, center))

        print("=" * 72)
        print(f"{name}: {len(seq)} bp, window {args.window}, step {args.step}, "
              f"{len(pattern)} windows")
        print(f"  whole sequence : C+G = {cg_content(seq):.2f} %   "
              f"kappa IC = {kappa_ic(seq):.2f}   sigma IC = {sigma_ic(seq):.2f}")
        print(f"  center of weight: C+G = {center[0]:.2f} %   {ic_label} = {center[1]:.2f}")
        if args.table or len(pattern) <= 60:
            print()
            print_table(pattern, ic_label)
        print()
        ascii_plot(pattern, center, ic_label)
        print()

    if not results:
        sys.exit("Nothing to analyse.")

    if not args.fasta and not args.seq:
        name, pattern, center = results[0]
        print(f"Lab expected values: C+G ~ {EXPECTED_CG}, IC ~ {EXPECTED_IC}")
        print(f"  note: a {args.window}-bp window can only have C+G = k/{args.window} "
              f"(steps of {100 / args.window:.2f} %), so {EXPECTED_CG} cannot come from one "
              f"window;\n  {EXPECTED_CG} % = 12/41, i.e. a 41-bp sequence. Check the "
              f"sequence S against the original lab sheet.\n")

    if len(results) > 1:
        print("Centers of weight:")
        print(f"  {'sequence':<14} {'C+G %':>7} {ic_label:>11}")
        for name, _, (cx, cy) in results:
            print(f"  {name:<14} {cx:7.2f} {cy:11.2f}")
        print()

    if not args.no_plot:
        for f in save_charts(results, ic_label, args.out):
            print(f"Chart saved: {f}")

    if args.verify:
        print("\nCross-check with the reference JavaScript (Gagniuc, Algorithm 30):")
        all_ok = all([verify_with_reference(n, s, args.window, args.step) for n, s in records
                      if len(s) >= args.window])
        print("  -> all patterns identical" if all_ok else "  -> differences found")


if __name__ == "__main__":
    main()
