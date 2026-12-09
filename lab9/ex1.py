import math
import os
import sys
import urllib.request

import matplotlib.pyplot as plt
import numpy as np

ACCESSION = "NC_000913.3"
HERE = os.path.dirname(os.path.abspath(__file__))
FASTA = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, f"{ACCESSION}.fasta")
EXAMPLES = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "examples.txt")
URL = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
       f"?db=nuccore&id={ACCESSION}&rettype=fasta&retmode=text")

ALPHABET = "ACGT"
NULL_MODEL = 0.25
PSEUDOCOUNT = 0.01
TOP_N = 10


def read_fasta(path):
    if not os.path.exists(path):
        with urllib.request.urlopen(URL) as resp:
            data = resp.read().decode()
        with open(path, "w") as f:
            f.write(data)
    with open(path) as f:
        lines = f.read().splitlines()
    return lines[0][1:], "".join(l.strip() for l in lines[1:] if not l.startswith(">")).upper()


def read_examples(path):
    with open(path) as f:
        examples = [l.strip().upper() for l in f if l.strip() and not l.startswith("#")]
    if not examples:
        sys.exit("No examples found")
    if len({len(e) for e in examples}) != 1:
        sys.exit("All examples must have the same length")
    if any(set(e) - set(ALPHABET) for e in examples):
        sys.exit("Examples may contain only A, C, G, T")
    return examples


def count_matrix(examples):
    m = [[0] * len(examples[0]) for _ in ALPHABET]
    for e in examples:
        for j, base in enumerate(e):
            m[ALPHABET.index(base)][j] += 1
    return m


def frequency_matrix(counts, n):
    return [[c / n for c in row] for row in counts]


def log_likelihood_matrix(counts, n):
    return [[math.log((c + PSEUDOCOUNT) / (n + len(ALPHABET) * PSEUDOCOUNT) / NULL_MODEL)
             for c in row] for row in counts]


def print_matrix(title, m, fmt):
    print(f"\n{title}:")
    print("     " + "".join(f"{j + 1:>8}" for j in range(len(m[0]))))
    for base, row in zip(ALPHABET, m):
        print(f"  {base}  " + "".join(f"{v:{fmt}}" for v in row))


def scan(genome, llm):
    width = len(llm[0])
    codes = np.array([ALPHABET.find(b) for b in genome], dtype=np.int64)
    n = len(codes) - width + 1
    table = np.array(llm)
    scores = np.zeros(n)
    invalid = np.zeros(n, dtype=bool)
    for j in range(width):
        col = codes[j:j + n]
        invalid |= col < 0
        scores += table[np.where(col < 0, 0, col), j]
    scores[invalid] = np.nan
    return scores


if __name__ == "__main__":
    header, genome = read_fasta(FASTA)
    examples = read_examples(EXAMPLES)
    n, width = len(examples), len(examples[0])

    print(f"Genome  : {header}")
    print(f"Length  : {len(genome)} bp")
    print(f"Examples: {n} sequences of {width} nt (exon-intron border)")
    for e in examples:
        print(f"   {e}")

    counts = count_matrix(examples)
    freqs = frequency_matrix(counts, n)
    llm = log_likelihood_matrix(counts, n)
    print_matrix("Count matrix", counts, "8d")
    print_matrix("Relative frequency matrix", freqs, "8.2f")
    print_matrix(f"Log-likelihood matrix  ln(P / {NULL_MODEL}), pseudocount {PSEUDOCOUNT}",
                 llm, "8.2f")

    best = sum(max(col) for col in zip(*llm))
    consensus = "".join(ALPHABET[max(range(4), key=lambda i: llm[i][j])] for j in range(width))
    print(f"\nConsensus: {consensus}   maximum possible score: {best:.3f}")

    scores = scan(genome, llm)
    valid = scores[~np.isnan(scores)]
    positive = int((valid > 0).sum())
    print(f"\nSliding windows: {len(scores)}  (window = {width} nt, step = 1)")
    print(f"Score range    : {valid.min():.3f} .. {valid.max():.3f}   mean {valid.mean():.3f}")
    print(f"Windows with score > 0 (more likely a border than random): "
          f"{positive} ({positive / len(valid):.2%})")

    order = np.argsort(np.nan_to_num(scores, nan=-np.inf))[::-1][:TOP_N]
    print(f"\nTop {TOP_N} candidate functional structures:")
    print("  #  | Position | Window    |  Score")
    for k, i in enumerate(order, start=1):
        print(f"  {k:2d} | {i + 1:8d} | {genome[i:i + width]} | {scores[i]:7.3f}")

    x = np.arange(1, len(scores) + 1)
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 8),
                                   gridspec_kw={"height_ratios": [2, 1]})
    ax1.plot(x, scores, linewidth=0.3, color="steelblue")
    ax1.axhline(0, color="red", linestyle="--", linewidth=1, label="score = 0")
    ax1.scatter(order + 1, scores[order], color="red", s=25, zorder=3,
                label=f"top {TOP_N} windows")
    ax1.set_title(f"Exon-intron border scores per sliding window ({width} nt) - {header[:60]}")
    ax1.set_xlabel("Window start position (bp)")
    ax1.set_ylabel("Log-likelihood score")
    ax1.legend(loc="lower right"); ax1.grid(alpha=0.3)

    ax2.hist(valid, bins=100, color="steelblue")
    ax2.axvline(0, color="red", linestyle="--", linewidth=1)
    ax2.set_title("Distribution of window scores")
    ax2.set_xlabel("Log-likelihood score")
    ax2.set_ylabel("Windows")
    ax2.set_yscale("log")

    plt.tight_layout()
    plt.show()
