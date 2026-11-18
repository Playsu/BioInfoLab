import matplotlib.pyplot as plt

S = "CGGACTGATCTATCT" + "A" * 27 + "CGTAGCATCTATCGATCTATCTAGCGATCTA"

W = 30

def get_sliding_windows(seq: str, window_size: int = 30) -> list[str]:
    seq = seq.upper().strip()
    return [seq[i : i + window_size] for i in range(len(seq) - window_size + 1)]

def calc_cg_content(seq: str) -> float:
    return ((seq.count("C") + seq.count("G")) / len(seq)) * 100.0

def calc_info_content(seq: str) -> float:
    L = len(seq)
    total_similarity = 0.0
    for u in range(1, L):
        matches = sum(1 for i in range(L - u) if seq[i] == seq[i + u])
        total_similarity += matches / (L - u)
    return (total_similarity / (L - 1)) * 100.0

def generate_pattern(seq: str, window_size: int = 30) -> tuple[list[float], list[float]]:
    windows = get_sliding_windows(seq, window_size)
    cg_vals = [calc_cg_content(w) for w in windows]
    ic_vals = [calc_info_content(w) for w in windows]
    return cg_vals, ic_vals

cg_coords, ic_coords = generate_pattern(S, W)

plt.figure(figsize=(6, 5))
plt.scatter(cg_coords, ic_coords, color="#2563eb", alpha=0.75)
plt.title("DNA Pattern for Sequence S")
plt.xlabel("(C+G)%")
plt.ylabel("Information Content (%)")
plt.xlim(0, 100)
plt.ylim(0, 100)
plt.grid(True, linestyle="--", alpha=0.4)
plt.tight_layout()
plt.show()

def calc_center_of_weight(cg_vals: list[float], ic_vals: list[float]) -> tuple[float, float]:
    return sum(cg_vals) / len(cg_vals), sum(ic_vals) / len(ic_vals)

gene_sequences = {
    "Sequence_S": S,
    "GC_Rich_Promoter": "GCGCGGCGGCGCCGGCGATCGCCGGCGCGTAGCGCCGGCGCGATCGCGGCGC",
    "AT_Rich_Element": "TATATAAATATAATTTAAATATATATAAATTTATATAAATATATATAAATTA",
    "Balanced_Coding": "ATGCGTACGTAGCTAGCTAGCATCGATCGATCGTAGCTAGCTAGCATCGATC",
}

plt.figure(figsize=(6, 5))
for name, seq in gene_sequences.items():
    cg_vals, ic_vals = generate_pattern(seq, W)
    cx, cy = calc_center_of_weight(cg_vals, ic_vals)
    plt.scatter(cx, cy, s=100, label=name)
    plt.text(cx + 1, cy + 1, name, fontsize=9)

plt.title("Pattern Centers of Weight")
plt.xlabel("Mean (C+G)%")
plt.ylabel("Mean Information Content (%)")
plt.xlim(0, 100)
plt.ylim(0, 100)
plt.grid(True, linestyle="--", alpha=0.4)
plt.legend()
plt.tight_layout()
plt.show()


plt.figure(figsize=(6, 5))
for name, seq in gene_sequences.items():
    cg_vals, ic_vals = generate_pattern(seq, W)
    plt.scatter(cg_vals, ic_vals, alpha=0.7, label=name)

plt.title("DNA Patterns from Gene Parameters")
plt.xlabel("(C+G)%")
plt.ylabel("Information Content (%)")
plt.xlim(0, 100)
plt.ylim(0, 100)
plt.grid(True, linestyle="--", alpha=0.4)
plt.legend()
plt.tight_layout()
plt.show()