import matplotlib.pyplot as plt

seq1 = "GATTACATTA"
seq2 = "GCATGCTTTA"

match = 1
mismatch = -1
gap = -2

rows = len(seq1) + 1
cols = len(seq2) + 1

score = [[0] * cols for _ in range(rows)]
trace = [[""] * cols for _ in range(rows)]

for i in range(1, rows):
    score[i][0] = i * gap
    trace[i][0] = "UP"

for j in range(1, cols):
    score[0][j] = j * gap
    trace[0][j] = "LEFT"

for i in range(1, rows):
    for j in range(1, cols):
        diag = score[i - 1][j - 1] + (match if seq1[i - 1] == seq2[j - 1] else mismatch)
        up = score[i - 1][j] + gap
        left = score[i][j - 1] + gap

        best = max(diag, up, left)
        score[i][j] = best

        if best == diag:
            trace[i][j] = "DIAG"
        elif best == up:
            trace[i][j] = "UP"
        else:
            trace[i][j] = "LEFT"

i, j = len(seq1), len(seq2)
align1, align2 = "", ""
path = [(i, j)]

while i > 0 or j > 0:
    if trace[i][j] == "DIAG":
        align1 = seq1[i - 1] + align1
        align2 = seq2[j - 1] + align2
        i -= 1
        j -= 1
    elif trace[i][j] == "UP":
        align1 = seq1[i - 1] + align1
        align2 = "-" + align2
        i -= 1
    else:
        align1 = "-" + align1
        align2 = seq2[j - 1] + align2
        j -= 1
    path.append((i, j))

print(align1)
print(align2)
print("Score:", score[len(seq1)][len(seq2)])

plt.imshow(score, cmap="Blues")
plt.xticks(range(cols), ["-"] + list(seq2))
plt.yticks(range(rows), ["-"] + list(seq1))

for i in range(rows):
    for j in range(cols):
        plt.text(j, i, score[i][j], ha="center", va="center")

path_y = [p[0] for p in path]
path_x = [p[1] for p in path]
plt.plot(path_x, path_y, color="red", marker="o")

plt.title("DNA Alignment")
plt.show()