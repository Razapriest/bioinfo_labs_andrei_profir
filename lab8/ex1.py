
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

S = "CGGACTGATCTATCTAAAAAAAAAAAAAAAAAAAAAAAAAAACGTAGCATCTATCGATCTATCTAGCGATCTA"

WINDOW = 30
STEP = 1


def calculate_cg(sequence):
    sequence = sequence.upper()

    c = sequence.count("C")
    g = sequence.count("G")

    return ((c + g) / len(sequence)) * 100


def calculate_cg_pattern(window, total_cg, window_size):
    c = window.count("C")
    g = window.count("G")

    return (total_cg / window_size) * (c + g)


def calculate_information_content(window):
    n = len(window)
    total = 0

    for shift in range(1, n):
        suffix = window[shift:]
        prefix = window[:len(suffix)]

        matches = sum(
            a == b
            for a, b in zip(prefix, suffix)
        )

        percentage = (matches / len(suffix)) * 100
        total += percentage

    return total / n


def analyze_sequence(sequence, window_size=30):
    sequence = sequence.upper()

    if not sequence:
        raise ValueError("DNA sequence is empty.")

    if not set(sequence).issubset(set("ACGT")):
        raise ValueError("Invalid DNA sequence. Use A, C, G and T only.")

    if window_size < 2:
        raise ValueError("Window size must be at least 2.")

    if window_size > len(sequence):
        raise ValueError("Window is longer than DNA sequence.")

    total_cg = calculate_cg(sequence)
    results = []

    for i in range(0, len(sequence) - window_size + 1, STEP):
        window = sequence[i:i + window_size]

        cg = calculate_cg_pattern(
            window,
            total_cg,
            window_size
        )

        ic = calculate_information_content(window)

        center = i + (window_size + 1) / 2

        results.append({
            "Start": i + 1,
            "End": i + window_size,
            "Center": center,
            "Window": window,
            "CG": cg,
            "IC": ic
        })

    return pd.DataFrame(results)


def calculate_center_of_weight(df):
    weights = df["IC"].to_numpy()

    if np.sum(weights) == 0:
        return np.nan, np.nan, np.nan

    center_cg = np.sum(
        df["CG"].to_numpy() * weights
    ) / np.sum(weights)

    center_ic = np.sum(
        df["IC"].to_numpy() * weights
    ) / np.sum(weights)

    center_position = np.sum(
        df["Center"].to_numpy() * weights
    ) / np.sum(weights)

    return center_cg, center_ic, center_position


df = analyze_sequence(S, WINDOW)

print("DNA sequence:", S)
print("Sequence length:", len(S))
print("Whole-sequence C+G:", round(calculate_cg(S), 2), "%")
print("Number of sliding windows:", len(df))

print("\nSLIDING WINDOW RESULTS")
print(df.to_string(index=False))

plt.figure(figsize=(12, 5))

plt.plot(
    df["Center"],
    df["CG"],
    label="C+G percentage",
    linewidth=2
)

plt.plot(
    df["Center"],
    df["IC"],
    label="Information Content",
    linewidth=2
)

plt.xlabel("DNA position")
plt.ylabel("Pattern value")
plt.title("DNA Promoter Pattern - Sliding Window 30")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()

center_cg, center_ic, center_position = calculate_center_of_weight(df)

print("\nCENTER OF WEIGHT")
print("CG:", round(center_cg, 2))
print("IC:", round(center_ic, 2))
print("DNA positional center:", round(center_position, 2))

plt.figure(figsize=(8, 6))

plt.scatter(
    df["CG"],
    df["IC"],
    alpha=0.6,
    label="Sliding windows"
)

plt.scatter(
    center_cg,
    center_ic,
    color="red",
    marker="X",
    s=180,
    label="Center of weight"
)

plt.xlabel("C+G percentage")
plt.ylabel("Information Content")
plt.title("General Distribution of DNA Patterns")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()

df.to_csv("DNA_pattern_results.csv", index=False)

print("\nAnalysis completed.")
