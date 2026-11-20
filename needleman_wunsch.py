#!/usr/bin/env python3
"""
Needleman-Wunsch global alignment of two DNA sequences.

Usage examples:
    python3 needleman_wunsch.py                      # aligns the default S1/S2
    python3 needleman_wunsch.py --matrix             # also print the DP score matrix
    python3 needleman_wunsch.py --all                # list every optimal alignment
    python3 needleman_wunsch.py -m 2 -x -1 -g -2     # custom scoring scheme
    python3 needleman_wunsch.py --s1 GATTACA --s2 GCATGCT
    python3 needleman_wunsch.py -i                   # type sequences interactively

    python3 needleman_wunsch.py --list               # list the built-in examples
    python3 needleman_wunsch.py -e 5                 # run example 5
    python3 needleman_wunsch.py -e 5 -e 9 --matrix   # run several examples
    python3 needleman_wunsch.py --demo               # run every example in a row
"""

import argparse
import random
import sys

DEFAULT_S1 = "ACCGTGAAGCCAATAC"
DEFAULT_S2 = "AGCGTGCAGCCAATAC"
DEFAULT_SCORING = (1, -1, -2)  # match, mismatch, gap
VALID_BASES = set("ACGTUN")
WRAP = 60            # alignment line width
MATRIX_LIMIT = 30    # don't print matrices for sequences longer than this

# Traceback direction codes
DIAG, UP, LEFT = "D", "U", "L"


# ─── Example sequence pairs ───────────────────────────────────────────────────
def revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def random_dna(n, rng):
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(seq, rate, rng):
    """Copy `seq`; each base mutates with probability `rate`
    (70 % substitution, 15 % insertion, 15 % deletion)."""
    out = []
    for base in seq:
        if rng.random() >= rate:
            out.append(base)
            continue
        kind = rng.random()
        if kind < 0.70:
            out.append(rng.choice([b for b in "ACGT" if b != base]))
        elif kind < 0.85:
            out.append(base + rng.choice("ACGT"))
    return "".join(out)


_rng = random.Random(7)          # fixed seed -> reproducible "random" examples
_RAND_A = random_dna(60, _rng)
_RAND_MUT = mutate(_RAND_A, 0.10, _rng)
_RAND_B = random_dna(60, _rng)

# (title, s1, s2, (match, mismatch, gap), what to look for)
EXAMPLES = [
    ("Lab 7 pair", DEFAULT_S1, DEFAULT_S2, (1, -1, -2),
     "Two substitutions, no indels: expensive gaps give a clean gap-free alignment."),
    ("Lab 7 pair, mismatch = two gaps", DEFAULT_S1, DEFAULT_S2, (1, -2, -1),
     "A mismatch (-2) costs the same as two gaps (-2): try --all to see the ties."),
    ("Lab 7 pair, free gaps", DEFAULT_S1, DEFAULT_S2, (1, -1, 0),
     "Gaps cost nothing, so every mismatch is replaced by a pair of gaps."),
    ("Textbook GATTACA", "GATTACA", "GCATGCT", (1, -1, -1),
     "The classic Wikipedia example: score 0, three co-optimal alignments (--all)."),
    ("5-base insertion", DEFAULT_S1, "AGCGTGAAAAACAGCCAATAC", (1, -1, -2),
     "S2 carries 5 extra bases; a linear gap cost lets them split (4+1) instead of one block."),
    ("6-base deletion", DEFAULT_S1, DEFAULT_S1[:5] + DEFAULT_S1[11:], (1, -1, -2),
     "S2 is S1 with positions 6-11 removed."),
    ("Prefix added (end gaps)", DEFAULT_S1, "GGATCCTT" + DEFAULT_S1, (1, -1, -1),
     "Global alignment pays for leading gaps; a local aligner would ignore them."),
    ("Mismatches forbidden", "CGGGCTCTCTCACGTCTAC", "GCTCTCTCACGTCTAC", (1, -20, -1),
     "Mismatch = -20, so the aligner uses gaps instead; S2 = S1 minus 3 bases."),
    ("Reverse complement", DEFAULT_S1, revcomp(DEFAULT_S1), (1, -1, -1),
     "Same double-stranded DNA read from the other strand: NW sees little similarity."),
    ("CAG repeat expansion", "GCC" + "CAG" * 12 + "CCGCCA", "GCC" + "CAG" * 8 + "CCGCCA",
     (1, -1, -1),
     "(CAG)x12 vs (CAG)x8: 12 gaps, and many equally good places to put them."),
    ("Low-complexity blocks", "AAAATTTTAAAACCCCCAAAAAAAAAAA", "AAATTTTAAAAAAAAAACCCCCCAAAAA",
     (1, -1, -1),
     "Shifted C block in poly-A: the path bends to keep the blocks matched."),
    ("Random vs mutated copy", _RAND_A, _RAND_MUT, (1, -1, -1),
     "60 bp random sequence vs a copy with ~10 % mutations (seed 7)."),
    ("Random vs unrelated random", _RAND_A, _RAND_B, (1, -1, -1),
     "Two unrelated 60 bp sequences: the similarity you get purely by chance."),
    ("Two 63 bp sequences",
     "AAGGTTTGTACTGTAAGTAAGGTAAATTCGGTACGGCGGGTGAGGAAGGTGAATAAGGTAGGA",
     "AGAGTAATTCTTGTAAGTCCGGTACGCCAGGTGAAAGATGTACATATGGTTAGAGTGGTTTAA", (1, -1, -1),
     "Longer pair from the VB6 demo (experiment 16)."),
    ("Longest common subsequence",
     "GCGCGTGCGCGGAAGGAGCCAAGGTGAAGTTGTAGCAGTGTGTCAGAAGAGGTGCGTGGCACCATGCTGTCCCCCGAGG",
     "GACTTGTGGAACCTACTTCCTGAAAATAACCTTCTGTCCTCCGAGCTCTCCGCACCCGTGGATGACCTGCTCCCGTACAC",
     (1, 0, 0),
     "match=1, mismatch=0, gap=0: the score is exactly the LCS length."),
]


# ─── ANSI colours (disabled automatically when output is not a terminal) ──────
class Color:
    enabled = sys.stdout.isatty()

    @classmethod
    def wrap(cls, text, code):
        return f"\033[{code}m{text}\033[0m" if cls.enabled else text

    @classmethod
    def green(cls, t):  return cls.wrap(t, "32;1")
    @classmethod
    def red(cls, t):    return cls.wrap(t, "31;1")
    @classmethod
    def yellow(cls, t): return cls.wrap(t, "33;1")
    @classmethod
    def cyan(cls, t):   return cls.wrap(t, "36;1")
    @classmethod
    def bold(cls, t):   return cls.wrap(t, "1")
    @classmethod
    def dim(cls, t):    return cls.wrap(t, "2")


# ─── Core algorithm ───────────────────────────────────────────────────────────
def build_matrices(s1, s2, match, mismatch, gap):
    """
    Fill the (n+1) x (m+1) score matrix F and a traceback matrix T.

    F[i][j] = best score aligning s1[:i] with s2[:j]
            = max( F[i-1][j-1] + s(s1[i-1], s2[j-1]),   # diagonal: (mis)match
                   F[i-1][j]   + gap,                   # up: gap in s2
                   F[i][j-1]   + gap )                  # left: gap in s1

    T[i][j] holds the *set* of directions achieving that max, so ties are kept.
    """
    n, m = len(s1), len(s2)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    T = [[set() for _ in range(m + 1)] for _ in range(n + 1)]

    # Initialisation: global alignment => leading gaps are penalised.
    for i in range(1, n + 1):
        F[i][0] = i * gap
        T[i][0] = {UP}
    for j in range(1, m + 1):
        F[0][j] = j * gap
        T[0][j] = {LEFT}

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            sub = match if s1[i - 1] == s2[j - 1] else mismatch
            candidates = {
                DIAG: F[i - 1][j - 1] + sub,
                UP: F[i - 1][j] + gap,
                LEFT: F[i][j - 1] + gap,
            }
            best = max(candidates.values())
            F[i][j] = best
            T[i][j] = {d for d, v in candidates.items() if v == best}

    return F, T


def traceback_one(s1, s2, T):
    """Return a single optimal alignment (prefers diagonal > up > left) and its path."""
    i, j = len(s1), len(s2)
    a1, a2, path = [], [], [(i, j)]
    while i > 0 or j > 0:
        dirs = T[i][j]
        if DIAG in dirs:
            a1.append(s1[i - 1]); a2.append(s2[j - 1]); i -= 1; j -= 1
        elif UP in dirs:
            a1.append(s1[i - 1]); a2.append("-"); i -= 1
        else:
            a1.append("-"); a2.append(s2[j - 1]); j -= 1
        path.append((i, j))
    return "".join(reversed(a1)), "".join(reversed(a2)), set(path)


def traceback_all(s1, s2, T, limit=100):
    """Enumerate up to `limit` distinct optimal alignments (iterative DFS)."""
    results = []
    stack = [(len(s1), len(s2), "", "")]
    while stack and len(results) < limit:
        i, j, a1, a2 = stack.pop()
        if i == 0 and j == 0:
            results.append((a1, a2))
            continue
        for d in sorted(T[i][j], reverse=True):  # pushes L,U,D -> D explored first
            if d == DIAG:
                stack.append((i - 1, j - 1, s1[i - 1] + a1, s2[j - 1] + a2))
            elif d == UP:
                stack.append((i - 1, j, s1[i - 1] + a1, "-" + a2))
            else:
                stack.append((i, j - 1, "-" + a1, s2[j - 1] + a2))
    return results


# ─── Presentation helpers ─────────────────────────────────────────────────────
def alignment_stats(a1, a2):
    matches = sum(1 for x, y in zip(a1, a2) if x == y)
    gaps = sum(1 for x, y in zip(a1, a2) if x == "-" or y == "-")
    mismatches = len(a1) - matches - gaps
    return matches, mismatches, gaps


def midline(a1, a2):
    """'|' = match, '.' = mismatch, ' ' = gap."""
    out = []
    for x, y in zip(a1, a2):
        if x == "-" or y == "-":
            out.append(" ")
        elif x == y:
            out.append("|")
        else:
            out.append(".")
    return "".join(out)


def colorize(a1, a2):
    c1, c2 = [], []
    for x, y in zip(a1, a2):
        if x == "-" or y == "-":
            f = Color.yellow
        elif x == y:
            f = Color.green
        else:
            f = Color.red
        c1.append(f(x)); c2.append(f(y))
    return c1, c2


def print_alignment(a1, a2, score, label="Alignment"):
    """Print the alignment in WRAP-wide blocks with residue positions."""
    matches, mismatches, gaps = alignment_stats(a1, a2)
    length = len(a1)
    mid = midline(a1, a2)
    c1, c2 = colorize(a1, a2)
    print(Color.bold(f"\n{label}"))
    p1 = p2 = 0  # residues consumed so far in each sequence
    for k in range(0, length, WRAP):
        seg1, seg2 = a1[k:k + WRAP], a2[k:k + WRAP]
        s1_from, s2_from = p1 + 1, p2 + 1
        p1 += len(seg1) - seg1.count("-")
        p2 += len(seg2) - seg2.count("-")
        print(f"  S1 {s1_from:>4} {''.join(c1[k:k + WRAP])} {p1}")
        print(f"{'':10}{mid[k:k + WRAP]}")
        print(f"  S2 {s2_from:>4} {''.join(c2[k:k + WRAP])} {p2}")
        if k + WRAP < length:
            print()
    print(f"  Score      : {fmt(score)}")
    print(f"  Length     : {length}")
    print(f"  Identity   : {matches}/{length} ({100 * matches / length:.1f}%)")
    print(f"  Mismatches : {mismatches}")
    print(f"  Gaps       : {gaps}")


def fmt(v):
    return f"{v:g}" if isinstance(v, float) else str(v)


def print_matrix(s1, s2, F, path):
    """Print the DP matrix; cells on the traceback path are highlighted."""
    if len(s1) > MATRIX_LIMIT or len(s2) > MATRIX_LIMIT:
        print(Color.dim(f"\n(Matrix not printed: sequences longer than {MATRIX_LIMIT} bp.)"))
        return
    width = max(len(fmt(v)) for row in F for v in row) + 2
    header = " " * (width + 1) + "".join(f"{c:>{width}}" for c in "-" + s2)
    print(Color.bold("\nScore matrix (rows = S1, columns = S2; * = traceback path)"))
    print(Color.cyan(header))
    for i, row in enumerate(F):
        label = "-" if i == 0 else s1[i - 1]
        cells = []
        for j, v in enumerate(row):
            text = f"{fmt(v)}*" if (i, j) in path else f"{fmt(v)} "
            text = f"{text:>{width}}"
            cells.append(Color.green(text) if (i, j) in path else text)
        print(Color.cyan(f"{label:>{width}} ") + "".join(cells))


def list_examples():
    print(Color.bold("Built-in examples (run with -e N):\n"))
    for k, (title, s1, s2, (ma, mm, gp), note) in enumerate(EXAMPLES, 1):
        print(f"  {k:>2}. {Color.bold(title)}  "
              f"[{len(s1)} vs {len(s2)} bp; match={ma}, mismatch={mm}, gap={gp}]")
        print(f"      {Color.dim(note)}")


# ─── CLI ──────────────────────────────────────────────────────────────────────
def clean_sequence(seq, name):
    seq = "".join(seq.split()).upper()
    if not seq:
        sys.exit(f"Error: {name} is empty.")
    bad = set(seq) - VALID_BASES
    if bad:
        sys.exit(f"Error: {name} contains invalid characters: {''.join(sorted(bad))}")
    return seq


def number(text):
    v = float(text)
    return int(v) if v.is_integer() else v


def parse_args():
    p = argparse.ArgumentParser(
        description="Global alignment of two DNA sequences with the Needleman-Wunsch algorithm.",
        epilog="Scoring flags override an example's own scoring when combined with -e/--demo.",
    )
    p.add_argument("--s1", default=DEFAULT_S1, help=f"first DNA sequence (default {DEFAULT_S1})")
    p.add_argument("--s2", default=DEFAULT_S2, help=f"second DNA sequence (default {DEFAULT_S2})")
    p.add_argument("-m", "--match", type=number, help=f"match score (default {DEFAULT_SCORING[0]})")
    p.add_argument("-x", "--mismatch", type=number,
                   help=f"mismatch score (default {DEFAULT_SCORING[1]})")
    p.add_argument("-g", "--gap", type=number, help=f"gap score (default {DEFAULT_SCORING[2]})")
    p.add_argument("-e", "--example", type=int, action="append", metavar="N",
                   help="run built-in example N (repeatable)")
    p.add_argument("--list", action="store_true", help="list the built-in examples")
    p.add_argument("--demo", action="store_true", help="run every built-in example")
    p.add_argument("--matrix", action="store_true", help="print the dynamic-programming matrix")
    p.add_argument("--all", action="store_true", help="list all co-optimal alignments")
    p.add_argument("--limit", type=int, default=10, help="max alignments shown with --all")
    p.add_argument("-i", "--interactive", action="store_true", help="prompt for sequences")
    p.add_argument("--no-color", action="store_true", help="disable coloured output")
    return p.parse_args()


def run(s1, s2, scoring, args, title=None, note=None):
    match, mismatch, gap = (
        args.match if args.match is not None else scoring[0],
        args.mismatch if args.mismatch is not None else scoring[1],
        args.gap if args.gap is not None else scoring[2],
    )
    print(Color.bold("=" * 72))
    print(Color.bold(title or "Needleman-Wunsch Global Alignment"))
    if note:
        print(Color.dim(note))
    print(f"S1 ({len(s1)} bp): {s1}")
    print(f"S2 ({len(s2)} bp): {s2}")
    print(f"Scoring: match={fmt(match)}, mismatch={fmt(mismatch)}, gap={fmt(gap)}")

    F, T = build_matrices(s1, s2, match, mismatch, gap)
    score = F[len(s1)][len(s2)]
    a1, a2, path = traceback_one(s1, s2, T)

    if args.matrix:
        print_matrix(s1, s2, F, path)

    print_alignment(a1, a2, score, label="Optimal alignment")

    if args.all:
        alignments = traceback_all(s1, s2, T, limit=args.limit)
        capped = " (limit reached, raise with --limit)" if len(alignments) >= args.limit else ""
        print(Color.bold(f"\nAll optimal alignments: {len(alignments)}{capped}"))
        for k, (b1, b2) in enumerate(alignments, 1):
            print_alignment(b1, b2, score, label=f"#{k}")
    print()


def main():
    args = parse_args()
    if args.no_color:
        Color.enabled = False

    if args.list:
        list_examples()
        return

    if args.demo or args.example:
        picks = range(1, len(EXAMPLES) + 1) if args.demo else args.example
        for k in picks:
            if not 1 <= k <= len(EXAMPLES):
                sys.exit(f"Error: example must be 1-{len(EXAMPLES)} (see --list).")
            title, s1, s2, scoring, note = EXAMPLES[k - 1]
            run(s1, s2, scoring, args, title=f"Example {k}: {title}", note=note)
        return

    if args.interactive:
        s1 = input(f"Enter S1 [{DEFAULT_S1}]: ").strip() or DEFAULT_S1
        s2 = input(f"Enter S2 [{DEFAULT_S2}]: ").strip() or DEFAULT_S2
    else:
        s1, s2 = args.s1, args.s2
    run(clean_sequence(s1, "S1"), clean_sequence(s2, "S2"), DEFAULT_SCORING, args)


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, EOFError):
        print()
        sys.exit(130)
