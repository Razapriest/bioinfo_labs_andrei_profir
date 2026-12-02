
S1 = "ACCGTGAAGCCAATAC"
S2 = "AGCGTGCAGCCAATAC"

match = 1
mismatch = -1
gap = -2

m = len(S1)
n = len(S2)

matrix = [[0] * (n + 1) for _ in range(m + 1)]

for i in range(m + 1):
    matrix[i][0] = i * gap

for j in range(n + 1):
    matrix[0][j] = j * gap

for i in range(1, m + 1):
    for j in range(1, n + 1):

        if S1[i-1] == S2[j-1]:
            score = match
        else:
            score = mismatch

        matrix[i][j] = max(
            matrix[i-1][j-1] + score,
            matrix[i-1][j] + gap,
            matrix[i][j-1] + gap
        )

print("Global alignment score:", matrix[m][n])
