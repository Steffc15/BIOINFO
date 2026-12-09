import math
import sys

import matplotlib.pyplot as plt

S1 = sys.argv[1].upper() if len(sys.argv) > 1 else "AGCTAAGATC"
S2 = sys.argv[2].upper() if len(sys.argv) > 2 else "CGCTACAACTGGTAC"
T = sys.argv[3].upper() if len(sys.argv) > 3 else "CATGCTAATCCGTACTGTAACACG"
WINDOW = int(sys.argv[4]) if len(sys.argv) > 4 else 5
PSEUDOCOUNT = 0.01

ALPHABET = "ACGT"


def transition_counts(seq):
    m = [[0] * 4 for _ in ALPHABET]
    for a, b in zip(seq, seq[1:]):
        m[ALPHABET.index(a)][ALPHABET.index(b)] += 1
    return m


def transition_probabilities(counts, pseudocount=0.0):
    probs = []
    for row in counts:
        total = sum(row) + 4 * pseudocount
        probs.append([(c + pseudocount) / total if total else 0.0 for c in row])
    return probs


def log_likelihood_matrix(c1, c2):
    p1, p2 = transition_probabilities(c1), transition_probabilities(c2)
    q1, q2 = transition_probabilities(c1, PSEUDOCOUNT), transition_probabilities(c2, PSEUDOCOUNT)
    m = [[0.0] * 4 for _ in ALPHABET]
    for i in range(4):
        for j in range(4):
            if p1[i][j] == 0 and p2[i][j] == 0:
                m[i][j] = 0.0
            elif p1[i][j] > 0 and p2[i][j] > 0:
                m[i][j] = math.log2(p1[i][j] / p2[i][j])
            else:
                m[i][j] = math.log2(q1[i][j] / q2[i][j])
    return m


def score(seq, llm):
    return sum(llm[ALPHABET.index(a)][ALPHABET.index(b)] for a, b in zip(seq, seq[1:]))


def print_matrix(title, m, fmt):
    print(f"\n{title}:")
    print("       " + "".join(f"{b:>8}" for b in ALPHABET))
    for base, row in zip(ALPHABET, m):
        print(f"    {base}  " + "".join(f"{v:{fmt}}" for v in row))


def verdict(value):
    if value > 0:
        return "belongs to S1 (model +)"
    if value < 0:
        return "belongs to S2 (model -)"
    return "cannot be decided"


if __name__ == "__main__":
    for name, seq in (("S1", S1), ("S2", S2), ("T", T)):
        if set(seq) - set(ALPHABET):
            sys.exit(f"{name} may contain only A, C, G, T")

    c1, c2 = transition_counts(S1), transition_counts(S2)
    p1, p2 = transition_probabilities(c1), transition_probabilities(c2)
    llm = log_likelihood_matrix(c1, c2)

    print(f"S1 (+): {S1}  ({len(S1)} nt)")
    print(f"S2 (-): {S2}  ({len(S2)} nt)")
    print(f"T     : {T}  ({len(T)} nt)")

    print_matrix("S1 transition counts", c1, "8d")
    print_matrix("S1 transition probabilities", p1, "8.2f")
    print_matrix("S2 transition counts", c2, "8d")
    print_matrix("S2 transition probabilities", p2, "8.2f")
    print_matrix("Log-likelihood matrix  log2(P+ / P-)", llm, "8.2f")
    print(f"\n(0/0 = 0; a transition missing from only one model uses pseudocount {PSEUDOCOUNT})")

    print("\nScoring T:")
    print("   #  | Transition |   Score  | Cumulative")
    total = 0.0
    for k, (a, b) in enumerate(zip(T, T[1:]), start=1):
        v = llm[ALPHABET.index(a)][ALPHABET.index(b)]
        total += v
        print(f"  {k:3d} |   {a} -> {b}   | {v:8.3f} | {total:8.3f}")

    print(f"\nScore(T) = {total:.3f}  ->  T {verdict(total)}")

    windows = [T[i:i + WINDOW] for i in range(len(T) - WINDOW + 1)]
    scores = [score(w, llm) for w in windows]
    print(f"\nSliding window ({WINDOW} nt) over T:")
    print("  Pos | Window |   Score  | Model")
    for i, (w, s) in enumerate(zip(windows, scores), start=1):
        model = "S1 (+)" if s > 0 else "S2 (-)" if s < 0 else "-"
        print(f"  {i:3d} | {w:<6} | {s:8.3f} | {model}")

    limit = max(abs(v) for row in llm for v in row) or 1
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5),
                                   gridspec_kw={"width_ratios": [1, 1.6]})
    im = ax1.imshow(llm, cmap="coolwarm_r", vmin=-limit, vmax=limit)
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04, label="log2(P+ / P-)")
    ax1.set_xticks(range(4)); ax1.set_xticklabels(ALPHABET)
    ax1.set_yticks(range(4)); ax1.set_yticklabels(ALPHABET)
    ax1.set_xlabel("To"); ax1.set_ylabel("From")
    for i in range(4):
        for j in range(4):
            ax1.text(j, i, f"{llm[i][j]:.2f}", ha="center", va="center", fontsize=9)
    ax1.set_title("Log-likelihood matrix")

    x = range(1, len(scores) + 1)
    ax2.bar(x, scores, color=["tab:blue" if s > 0 else "tab:red" for s in scores])
    ax2.plot(x, scores, color="black", marker="o", linewidth=1)
    ax2.axhline(0, color="black", linestyle="--", linewidth=1)
    ax2.set_xticks(list(x))
    ax2.set_xticklabels(windows, rotation=60, family="monospace", fontsize=8)
    ax2.set_title(f"Sliding window scores over T (window = {WINDOW} nt)  "
                  "blue = S1 (+), red = S2 (-)")
    ax2.set_xlabel("Window")
    ax2.set_ylabel("Score")
    ax2.grid(alpha=0.3)

    fig.suptitle(f"Markov chain discrimination   Score(T) = {total:.2f}  ->  T {verdict(total)}")
    plt.tight_layout()
    plt.show()
