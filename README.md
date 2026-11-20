# Lab 7 – Bioinformatics

Two terminal applications in Python:

1. **Needleman-Wunsch global alignment** of two DNA sequences – `needleman_wunsch.py`
2. **DNA patterns from gene promoters** (C+G % and information content over a sliding window) – `promoter_patterns.py`

## Setup

Python 3.8+. Part 1 uses only the standard library; part 2 needs matplotlib for the charts:

```bash
pip install -r requirements.txt
```

---

## Part 1 – Needleman-Wunsch alignment

Aligns the lab sequences

```
S1 = ACCGTGAAGCCAATAC
S2 = AGCGTGCAGCCAATAC
```

```bash
python3 needleman_wunsch.py               # align S1 and S2 (match +1, mismatch -1, gap -2)
python3 needleman_wunsch.py --matrix      # also print the score matrix with the traceback path
python3 needleman_wunsch.py --all         # list every co-optimal alignment
python3 needleman_wunsch.py -m 1 -x -1 -g -1          # custom scoring
python3 needleman_wunsch.py --s1 GATTACA --s2 GCATGCT # any two sequences
python3 needleman_wunsch.py -i            # type the sequences interactively
python3 needleman_wunsch.py --list        # 15 built-in example pairs
python3 needleman_wunsch.py -e 5          # run example 5
python3 needleman_wunsch.py --demo        # run all examples
```

Result for the lab pair:

```
  S1    1 ACCGTGAAGCCAATAC 16
          |.||||.|||||||||
  S2    1 AGCGTGCAGCCAATAC 16
  Score 12 · Identity 14/16 (87.5%) · 2 mismatches · 0 gaps
```

---

## Part 2 – DNA patterns from promoter sequences

For every sliding window (default 30 bp, step 1) the program computes

- **C+G %** = 100 · (C + G) / (A + C + G + T)
- **Information content** by self-sequence alignment:

  kappa(s) = Σ<sub>u=1..|s|−1</sub> [ Σ<sub>i=1..|s|−u</sub> f(x<sub>i</sub>, x<sub>i+u</sub>) / (|s|−u) · 100 ] / (|s|−1),  f(a,b) = 1 if a = b else 0

  σ(s) = 100 − kappa(s) (the form used in the lab). `--kappa` switches to the PromKappa convention.

Each window is a point (C+G %, IC); all points form the **pattern**, and the mean of the
points is the pattern's **center of weight**.

```bash
python3 promoter_patterns.py                                  # lab test sequence S
python3 promoter_patterns.py --fasta promoters_sample.fa      # 9 human promoters
python3 promoter_patterns.py --fasta promoters_sample.fa -g TP53 -g INS
python3 promoter_patterns.py --seq ACGT... -w 20              # custom sequence / window
python3 promoter_patterns.py --verify                         # compare with the reference JS (needs node)
```

Charts are written to `output/`:

| File | Content |
|---|---|
| `output/patterns.png` | the pattern of each promoter (one dash per window, center of weight marked) |
| `output/centers.png`  | the centers of weight of all patterns |

![patterns](output/patterns.png)
![centers](output/centers.png)

### Verification

`--verify` runs the reference implementation (P. A. Gagniuc, *Algorithms in Bioinformatics*,
Algorithm 30, the code behind PromKappa) with node and compares it window by window:
all 44 windows of the test sequence and all 5,139 windows of the 9 promoters give identical values.

Note: with S = `CGGACTGATCTATCT` + 27×`A` + `CGTAGCATCTATCGATCTATCTAGCGATCTA` (73 bp) the
expected values C+G ≈ 29.27 and IC ≈ 27.53 could not be reproduced: a 30-bp window can only
have C+G = k/30, while 29.27 % = 12/41.

### Data

`promoters_sample.fa` – promoters (−499 to +100) of TP53, BRCA1, GAPDH, ACTB, VEGFA, CDKN2A,
INS, HBB and ALB, taken from the EPD-derived file shipped with
[PromKappa 3.0](https://github.com/Gagniuc/PromKappa-3.0-Objective-Digital-Stains-in-VB6).

## References

- P. A. Gagniuc. *Algorithms in Bioinformatics: Theory and Implementation*. Wiley, 2021.
- [Visual Sequence Alignment in VB6](https://github.com/Gagniuc/Visual-Sequence-Alignment-in-VB6)
- [PromKappa 3.0](https://github.com/Gagniuc/PromKappa-3.0-Objective-Digital-Stains-in-VB6)
