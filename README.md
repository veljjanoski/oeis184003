# OEIS A184003: arrays in which all 2 x 2 blocks have the same sum — a closed formula

**Problem.** [A184003](https://oeis.org/A184003) (R. H. Hardin, 2011) is the table T(n,k) = number of
(n+1) x (k+1) arrays with entries 0..2 in which all 2 x 2 blocks of adjacent cells have the same sum. The entry has
only an "Empirical" recurrence of order 9 "for every row and column". [A184029](https://oeis.org/A184029) and
[A237015](https://oeis.org/A237015) are the same count for entries 0..3, with an empirical recurrence of order 15.
The columns are A183995-A184002 (with Colin Barker's empirical generating functions) and A184021-A184028; the
diagonals are A183994 and A184020. For binary arrays ([A183986](https://oeis.org/A183986)) Andrew Howroyd gave a
closed formula in 2024.

**Result.** Let z >= 1 and m, l >= 2, and let T_z(m, l) be the number of m x l arrays with entries in 0..z in which
all 2 x 2 blocks have the same sum. Then

    T_z(m, l) = Sum over a, b, c, d in 0..z of
                F(ceil(m/2), a) * F(ceil(l/2), b) * F(floor(m/2), c) * F(floor(l/2), d)
                * w(a, b) * w(b, c) * w(c, d) * w(d, a)

    w(i, j) = max(0, z + 1 - i - j)
    F(g, 0) = 1,   F(g, r) = (r+1)^g - 2 r^g + (r-1)^g   for r >= 1

A184003(n, k) = T_2(n+1, k+1), A237015(n, k) = T_3(n+1, k+1), A184029(n, k) = T_3(n+1, k+1) / 8 and
A183986(n, k) = T_1(n+1, k+1) / 4. The proof is elementary and about one page: [PROOF.md](PROOF.md).

For z = 2, with A = floor(n/2) + 1, B = floor((n+1)/2), C = floor(k/2) + 1, D = floor((k+1)/2):

    A184003(n, k) = 2^(n+k+2) + 3^(n+1) + 3^(k+1) - 2^(n+4) - 2^(k+4) + 7
                    + 2^(n+2) (2^C + 2^D) + 2^(k+2) (2^A + 2^B)
                    + 2 (2^A 3^B + 3^A 2^B) + 2 (2^C 3^D + 3^C 2^D)
                    + 2 (3^A + 3^B + 3^C + 3^D) - 4 (2^A + 2^B + 2^C + 2^D)

**What follows from it.**

- Every row and column of the table for 0..z satisfies the linear recurrence whose characteristic polynomial is the
  least common multiple of the polynomials x - r (1 <= r <= z+1) and x^2 - r s (1 <= r < s <= z+1).
- For z = 2 this polynomial is (x-1)(x-2)(x-3)(x^2-2)(x^2-3)(x^2-6). It gives exactly the empirical recurrence
  printed in A184003 and in its columns A183995-A184002, so that recurrence is proved.
- For z = 3 it has degree 15 and gives exactly the empirical recurrence printed in A184029 and in its columns
  A184021-A184025.
- Colin Barker's empirical generating functions in A183995-A184002 are correct.
- For z = 1 the formula is 4 times Howroyd's formula in A183986.
- The diagonals A183994 and A184020 get a formula (they have none in the OEIS).

**Idea of the proof.** In a row, look at the sums of neighbouring entries. The block condition says that these sums
in two consecutive rows add up to the common block sum S. So they repeat every second row. This forces the entries
to be x_i + s_j, t_j - x_i, y_i - s_j, S - y_i - t_j, depending on the parities of the row i and the column j. The
condition "all entries in 0..z" then only involves the minima and maxima of x, s, y, t. Counting first the spreads
(max - min) and then the positions gives the four factors w and the four factors F.

**Status (26 Nov 2026).** The argument has been checked by the computations below and by one AI referee pass (no
error found), but not by a human referee. It is not in the OEIS yet. AI-usage disclosure: Claude (Anthropic) was
used as assistant.

## Checks

All checks use exact integers. Python 3.12; `derive.py` and `check_columns.py` need sympy.

    python get_bfiles.py       # downloads the 22 OEIS b-files into ./bfiles (OEIS data is not kept in this repo)
    python check_all.py        # -> check_all.log
    python derive.py           # -> derive.log
    python check_columns.py    # reads the entries from oeis.org -> check_columns.log
    python check_printed.py    # reads the entries from oeis.org -> check_printed.log

- `check_all.py`: the formula equals (1) the count by full enumeration from the definition on 58 small sizes
  (z = 1..5), (2) an independent row-by-row count on 468 sizes (z = 1..6, up to 13 rows), (3) every term of the
  b-files of the four tables, the 16 columns and the 2 diagonals (3416 terms), (4) Howroyd's formula for
  z = 1.
- `derive.py`: expands the formula for z = 1, 2, 3; compares the characteristic polynomials for z = 2, 3 with the
  empirical recurrences coefficient by coefficient; derives the numerators of three of Barker's generating
  functions from the formula.
- `check_columns.py`: every "Empirical" recurrence and generating function in the column entries holds for the
  formula (recurrences up to n = 259, generating functions for n = 1..200).
- `check_printed.py`: the recurrences printed in the entries are identical to the proved ones.

## Files

| File | Content |
| --- | --- |
| `PROOF.md` | statement, proof, consequences, checks, prior work |
| `formula.py` | the closed formula |
| `brute.py` | two counters that do not use the formula: the definition, and a row-by-row count |
| `check_all.py`, `derive.py`, `check_columns.py`, `check_printed.py` | the checks above |
| `*.log` | their output on 26 Nov 2026 |
| `get_bfiles.py` | downloads the OEIS b-files |

## Prior work

- R. H. Hardin (2011): the tables and their empirical recurrences. Colin Barker (2018): empirical generating
  functions of the columns A183995-A184002.
- Andrew Howroyd (2024): closed formula for the binary table A183986.
- [the-omega-institute/trureturing](https://github.com/the-omega-institute/trureturing) (Lean, Nov 2026): the
  recurrences of the neighbouring "constant-stress" tables A235280, A235289, A235310, A235319, in which all blocks
  have one fixed sum. Their argument starts with the same step. The tables treated here were not in their problem
  list on 26 Nov 2026.

Sequence data and entry texts are from the [OEIS](https://oeis.org).

## License

MIT, see [LICENSE](LICENSE).
