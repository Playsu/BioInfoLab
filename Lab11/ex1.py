import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

S = "AABCAAAEABBCAEAECDADDBCACCADECABBBCE"
states = ["A", "B", "C", "D", "E"]
n_states = len(states)

counts = pd.DataFrame(
    0, index=states, columns=states, dtype=int
)

for current_state, next_state in zip(S[:-1], S[1:]):
    counts.loc[current_state, next_state] += 1

print("Transition counts:")
print(counts)

P = counts.div(counts.sum(axis=1), axis=0).fillna(0)

print("\nTransition probability matrix:")
print(P.round(4))

steps = 30
time = np.arange(steps + 1)

fig, axes = plt.subplots(3, 2, figsize=(13, 12), sharex=True, sharey=True)
axes = axes.flatten()

for i, initial_state in enumerate(states):
    initial_vector = np.zeros(n_states)
    initial_vector[i] = 1

    probabilities = [initial_vector.copy()]
    current_vector = initial_vector.copy()

    for _ in range(steps):
        current_vector = current_vector @ P.to_numpy()
        probabilities.append(current_vector.copy())

    probabilities = np.array(probabilities)

    ax = axes[i]
    for j, state in enumerate(states):
        ax.plot(time, probabilities[:, j], label=state, linewidth=2)

    ax.set_title(f"Initial state: {initial_state}")
    ax.set_xlabel("Transition step")
    ax.set_ylabel("State probability")
    ax.set_ylim(-0.03, 1.03)
    ax.grid(True, alpha=0.3)
    ax.legend(title="State")

axes[-1].axis("off")

fig.suptitle(
    "Markov Chain: State Probability Trends",
    fontsize=16,
    fontweight="bold"
)
plt.tight_layout()
plt.show()

eigenvalues, eigenvectors = np.linalg.eig(P.to_numpy().T)
stationary_index = np.argmin(np.abs(eigenvalues - 1))
stationary = np.real(eigenvectors[:, stationary_index])
stationary = stationary / stationary.sum()

print("\nLong-run stationary distribution:")
print(pd.Series(stationary, index=states).round(4))
