import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

S1 = "ACGTCCATAG"
S2 = "ATTCGGATGC"

S = "ATTCGAATCCGATCGGATA"

alphabet = ["A", "T", "C", "G"]

def transition_matrix(sequence):

    counts = pd.DataFrame(
        0,
        index=alphabet,
        columns=alphabet
    )

    for i in range(len(sequence) - 1):
        current = sequence[i]
        following = sequence[i + 1]

        counts.loc[current, following] += 1

    probabilities = counts.div(
        counts.sum(axis=1),
        axis=0
    ).fillna(0)

    return counts, probabilities


counts1, Tr_plus = transition_matrix(S1)
counts2, Tr_minus = transition_matrix(S2)


print("Transition matrix S1:")
print(Tr_plus.round(2))

print("\nTransition matrix S2:")
print(Tr_minus.round(2))

LLM = pd.DataFrame(
    0.0,
    index=alphabet,
    columns=alphabet
)

for i in alphabet:
    for j in alphabet:

        positive = Tr_plus.loc[i, j]
        negative = Tr_minus.loc[i, j]

        if positive > 0 and negative > 0:
            LLM.loc[i, j] = np.log(positive / negative)

        else:
            LLM.loc[i, j] = 0


print("\nLog-Likelihood Matrix:")
print(LLM.round(2))

window_size = 4

results = []

for i in range(len(S) - window_size + 1):

    window = S[i:i + window_size]

    score = 0

    for j in range(len(window) - 1):

        current = window[j]
        following = window[j + 1]

        score += LLM.loc[current, following]

    results.append({
        "Position": i + 1,
        "Window": window,
        "Score": score
    })


results_df = pd.DataFrame(results)

print("\nSliding Window Results:")
print(results_df.round(3).to_string(index=False))

plt.figure(figsize=(12, 5))

plt.plot(
    results_df["Position"],
    results_df["Score"],
    marker="o",
    linewidth=2
)

plt.axhline(y=0, linestyle="--", alpha=0.5)

plt.xlabel("Window position")
plt.ylabel("Log-Likelihood Score")
plt.title("Sliding Window Log-Likelihood Scores")

plt.xticks(results_df["Position"])
plt.grid(alpha=0.3)

plt.tight_layout()
plt.show()
