# Arrays over 0..z in which all 2 x 2 blocks have the same sum: a closed formula

Status (26 Nov 2026): elementary proof, checked by computer (see "Checks") and by one AI referee pass (no error
found); not checked by a human referee.

## Statement

Let z >= 1 and m, l >= 2. Let T_z(m, l) be the number of m x l arrays a(i, j), 0 <= i < m, 0 <= j < l, with
entries in {0, 1, ..., z}, such that all 2 x 2 blocks of adjacent cells
a(i,j), a(i,j+1), a(i+1,j), a(i+1,j+1) have the same sum.

For integers g >= 1 and r >= 0 put

    F(g, 0) = 1,    F(g, r) = (r+1)^g - 2 r^g + (r-1)^g   (r >= 1),
    w(u, v) = max(0, z + 1 - u - v).

**Theorem.**

    T_z(m, l) = Sum_{a, b, c, d = 0..z}  F(ceil(m/2), a) F(ceil(l/2), b) F(floor(m/2), c) F(floor(l/2), d)
                                         * w(a, b) w(b, c) w(c, d) w(d, a).

OEIS: A184003(n, k) = T_2(n+1, k+1); A237015(n, k) = T_3(n+1, k+1); A184029(n, k) = T_3(n+1, k+1) / 8;
A183986(n, k) = T_1(n+1, k+1) / 4.

## Proof

Call a row or column index even or odd by its parity; rows and columns are numbered from 0.

**Lemma 1 (count of vectors with given minimum and maximum).** For g >= 1, r >= 0 and any integer e, the
number of vectors v in Z^g with min v = e and max v = e + r is F(g, r).

Proof. Shift to e = 0. For r = 0 only the zero vector. For r >= 1 count the vectors in {0..r}^g, remove those
that avoid 0 and those that avoid r, and add back those that avoid both: (r+1)^g - 2 r^g + (r-1)^g. ∎

**Lemma 2 (shape of the arrays).** Let S be an integer and let a(i, j) be any integer array with m, l >= 2.
All 2 x 2 block sums of a are equal to S if and only if there are integers x_i (i even), y_i (i odd),
s_j (j even), t_j (j odd) with

    a(i, j) = x_i + s_j        (i even, j even)
    a(i, j) = t_j - x_i        (i even, j odd)                         (*)
    a(i, j) = y_i - s_j        (i odd,  j even)
    a(i, j) = S - y_i - t_j    (i odd,  j odd).

Two such families (x, y, s, t) and (x', y', s', t') give the same array if and only if, for one integer h,
x' = x + h, s' = s - h, t' = t + h, y' = y - h.

Proof. "If": a block has rows i, i+1 and columns j, j+1, so it has exactly one cell of each of the four kinds.
With e, o the even and odd of its two rows and e', o' the even and odd of its two columns, its sum is
(x_e + s_e') + (t_o' - x_e) + (y_o - s_e') + (S - y_o - t_o') = S.

"Only if": put D_i(j) = a(i, j) + a(i, j+1) for 0 <= j < l-1. The block condition is D_i(j) + D_{i+1}(j) = S,
so D_i(j) = D_0(j) for even i and D_i(j) = S - D_0(j) for odd i. Write q_j = a(0, j), so D_0(j) = q_j + q_{j+1}.
For even i this gives (a(i,j) - q_j) = -(a(i,j+1) - q_{j+1}), hence a(i, j) = q_j + (-1)^j x_i with
x_i = a(i, 0) - q_0. For odd i it gives (a(i,j) + q_j) + (a(i,j+1) + q_{j+1}) = S, hence a(i, j) + q_j = y_i for
even j and S - y_i for odd j, with y_i = a(i, 0) + q_0. With s_j = q_j (j even) and t_j = q_j (j odd) this is (*)
(this particular family has x_0 = 0).

Uniqueness: if two families give the same array, the even-even cells give x'_i - x_i = s_j - s'_j for all even i
and even j, so both sides are one constant h. The even-odd cells then give t' = t + h and the odd-even cells give
y' = y - h. (Even rows, even columns, odd rows and odd columns all exist because m, l >= 2.) Conversely this
shift leaves the four expressions in (*) unchanged. ∎

**Proof of the Theorem.** For m, l >= 2 an array has at least one block, so the common sum S is determined by
the array. By Lemma 2 (choose h = -min x), the arrays counted by T_z(m, l) correspond one to one to the tuples
(S, x, y, s, t) of integers with min x = 0 for which all four expressions in (*) lie in [0, z]. Write a, b, c, d
for the spreads max - min of x, s, y, t. A two-sided bound on a sum over all pairs is a bound on the extreme
pairs, so the conditions are

    even-even:  0 <= x_i + s_j <= z       <=>   min s >= 0           and  max s <= z - a
    even-odd:   0 <= t_j - x_i <= z       <=>   min t >= a           and  max t <= z
    odd-even:   0 <= y_i - s_j <= z       <=>   min y >= max s       and  max y <= z + min s
    odd-odd:    0 <= S - y_i - t_j <= z   <=>   max y + max t <= S <= z + min y + min t.

Now count, for fixed spreads a, b, c, d >= 0, in this order:

1. x with min 0 and max a: F(ceil(m/2), a) ways (Lemma 1; there are ceil(m/2) even rows).
2. min s = B with 0 <= B <= z - a - b: w(a, b) ways; then s: F(ceil(l/2), b) ways.
3. min t = t1 with a <= t1 <= z - d: w(d, a) ways; then t: F(floor(l/2), d) ways.
4. min y = y1 with B + b <= y1 <= z + B - c: w(b, c) ways, whatever B is; then y: F(floor(m/2), c) ways.
5. S with y1 + c + t1 + d <= S <= z + y1 + t1: w(c, d) ways, whatever y1 and t1 are.

Each number of ways depends only on the spreads, so the total for fixed (a, b, c, d) is the product, and summing
over a, b, c, d gives the formula. Spreads above z contribute 0 because w(u, v) = 0 for u > z. ∎

## Consequences

**C1 (power form and the recurrences).** F(g, r) is a combination of (r-1)^g, r^g, (r+1)^g, and 0^g = 0 for
g >= 1. So for fixed l,

    T_z(m, l) = Sum_{p, q = 1..z+1}  C_{p,q}(l) * p^ceil(m/2) * q^floor(m/2)

with integers C_{p,q}(l). The sequence m -> p^ceil(m/2) q^floor(m/2) satisfies u(m+2) = p q u(m), and for p = q
it is p^m. Hence every row and every column of the table (the formula is symmetric in m and l) satisfies the
linear recurrence whose characteristic polynomial is

    P_z(X) = lcm of  X - r (1 <= r <= z+1)  and  X^2 - r s (1 <= r < s <= z+1).

- z = 1: (X-1)(X-2)(X^2-2) = X^4 - 3X^3 + 6X - 4: a(n) = 3a(n-1) - 6a(n-3) + 4a(n-4) (A183986).
- z = 2: (X-1)(X-2)(X-3)(X^2-2)(X^2-3)(X^2-6):
  a(n) = 6a(n-1) - 60a(n-3) + 85a(n-4) + 150a(n-5) - 360a(n-6) + 396a(n-8) - 216a(n-9).
  It agrees, coefficient by coefficient, with the "Empirical" recurrence printed in A184003 and in each of its
  columns A183995-A184002.
- z = 3: (X-1)(X-2)(X-3)(X-4)(X+2)(X^2-2)(X^2-3)(X^2-6)(X^2-8)(X^2-12), degree 15 (X^2 - 4 only adds X + 2).
  Expanded, it agrees, coefficient by coefficient, with the "Empirical" order-15 recurrence printed in A184029
  and in its columns A184021-A184025 (A184026-A184028 print none; A237015 only says "order 15").

**C2 (z = 2 in closed form).** With m = n+1, l = k+1 and
A = ceil(m/2) = floor(n/2) + 1, B = floor(m/2) = floor((n+1)/2), C = floor(k/2) + 1, D = floor((k+1)/2):

    A184003(n, k) = 2^(n+k+2) + 3^(n+1) + 3^(k+1) - 2^(n+4) - 2^(k+4) + 7
                    + 2^(n+2) (2^C + 2^D) + 2^(k+2) (2^A + 2^B)
                    + 2 (2^A 3^B + 3^A 2^B) + 2 (2^C 3^D + 3^C 2^D)
                    + 2 (3^A + 3^B + 3^C + 3^D) - 4 (2^A + 2^B + 2^C + 2^D).

**C3 (z = 1).** The formula gives T_1(m, l) = 2^m + 2^l - 8 + 2 (2^ceil(m/2) + 2^floor(m/2) + 2^ceil(l/2) +
2^floor(l/2)), which is 4 times Andrew Howroyd's formula in A183986 (Mar 09 2024).

**C4 (generating functions of the columns).** A sequence that satisfies the order-9 recurrence of C1 has the
g.f. N(x) / ((1-x)(1-2x)(1-3x)(1-2x^2)(1-3x^2)(1-6x^2)) with N of degree at most 9, fixed by the first 9 terms.
The offset is 1, so N = x * (degree at most 8). Colin Barker's empirical g.f.s in A183995-A184002 have exactly
this denominator and such a numerator, so each is correct as soon as its first 9 coefficients are; they agree
with the formula for n = 1..200 (`check_columns.log`).

## Checks (all exact integers; `check_all.log`, `derive.log`)

- Formula = full enumeration from the definition on 58 sizes (z = 1..5, up to 6 million arrays per size).
- Formula = an independent row-by-row count on 468 sizes (z = 1..6, m up to 13).
- Formula = every term of the b-files: tables A184003 (199 terms), A237015 (112), A184029 (127), A183986 (683);
  columns A183995-A184002 and A184021-A184028 (up to 200 terms each); diagonals A183994 and A184020.
- z = 1 formula = Howroyd's formula for n, k < 40.
- P_2 and P_3 expanded = the printed empirical recurrences of A184003 and A184029, coefficient by coefficient.
- C2 = the general formula (expanded by sympy, compared on 100 sizes).
- Barker's g.f.s of all eight columns A183995-A184002 = the formula for n = 1..200 (`check_columns.log`); the
  numerators of A183995, A183996, A184002 = the numerators derived from the formula (`derive.log`).
- The recurrences printed in the entries are identical to P_2 / P_3 (`check_printed.log`).

## Prior work

- R. H. Hardin, 2011: the tables and the empirical recurrences. Colin Barker, 2018: empirical g.f.s of the columns.
- Andrew Howroyd, 2024: the binary table A183986 with a closed formula (stated without proof in the entry).
- [the-omega-institute/trureturing](https://github.com/the-omega-institute/trureturing) (Lean, Nov 2026): the
  recurrences of the neighbouring "constant-stress" tables A235280, A235289, A235310, A235319, where all blocks have
  one fixed sum. Their argument starts with the same step (rows with alternating neighbour-sum profiles). The
  tables treated here are not among them (their problem list was read on 26 Nov 2026).
