"""Two coordinates of the marked quotient from chart.py."""

from flint import fmpq, fmpq_mat

FRAME = fmpq_mat(
    [
        [fmpq(-24729705, 26519), fmpq(-15497539200, 5383357)],
        [fmpq(-409058936, 397785), fmpq(-583102693888, 48450213)],
    ]
)
