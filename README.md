# Erdős #495 (Littlewood) for the pair (√2, √3): exact records of n‖n√2‖‖n√3‖ for n ≤ 10^18

**Status of #495:** open (the Littlewood conjecture). This repository is a finite, exact computation for the test pair
(√2, √3); it does not settle the problem, not even for this pair.

Let L(n) = n‖n√2‖‖n√3‖, m_d(n) the nearest integer to n√d and A_d(n) = |dn² − m_d(n)²|, so that
‖n√d‖ = A_d(n)/(n√d + m_d(n)) (Erdős Problem a Day working report, [#495](https://erdosproblemaday.com/report/495), §3).

## Result

**Theorem (computer-assisted).**

1. For 1 ≤ n ≤ 10^18 the strict prefix records of L(n) are exactly

   | n | 2n² − m₂² | 3n² − m₃² | L(n) |
   |---|---|---|---|
   | 1 | −1 | −1 | 0.110988189531889… |
   | 4 | −4 | −1 | 0.098547025724532… |
   | 7 | −2 | 3 | 0.087488609499674… |
   | 12 | −1 | −9 | 0.076085984480711… |
   | 15 | 9 | −1 | 0.061523752325165… |
   | 41 | −2 | 2 | 0.009956782247828… |
   | 10,864 | 496 | −1 | 0.004659684699396… |
   | 4,628,523 | 4,658 | 18 | 0.001848817088441864881857… |
   | **1,104,728,155,436** | **11,961,436,783** | **−1** | **0.001105076414981039369616…** |
   | **11,137,178,718,345,448** | **4,639** | **14,200,134,503** | **0.000603678939856300551386…** |

   The first eight rows are the July 2026 table of Erdős Problem a Day (n ≤ 10^7), reproduced exactly. The last two
   rows are new. In particular min_{1≤n≤10^18} L(n) = L(11,137,178,718,345,448) ≈ 6.0368·10^−4.

2. More strongly, the integers n ≤ 10^18 with A₂(n)·A₃(n) < 0.0182·n are exactly seven:
   4,628,523; 1,104,728,155,436; 6,707,684,845,600; 1,746,860,020,068,409; 10,181,446,324,101,389;
   11,137,178,718,345,448; 11,928,306,344,169,798 (`results/surv_1e18.txt`, with m₂, A₂, m₃, A₃).

3. Every n ≥ 69 with L(n) < 0.0018489 has A₂A₃ < 0.0182·n (because m_d < n√d + ½ gives
   A₂A₃ < L·(2√2n + ½)(2√3n + ½)/n, slope 4√6·0.0018489 = 0.018115… < 0.0182). With the direct table up to 10^7,
   (2) implies (1).

Two of the seven are Pell solutions for one coordinate (A₃ = 1 at n = 1,104,728,155,436; A₂ = 1 at
1,746,860,020,068,409 and 10,181,446,324,101,389), but the new minimum at n ≈ 1.1·10^16 has both residuals
moderate (4,639 and 14,200,134,503). The report's 9,332-digit Pell witness (L < 4·10^−6) is far beyond this range;
this table says what happens for every n up to 10^18, not along a chosen subsequence.

## Method (complete enumeration, not sampling)

If A₂A₃ < c·n ≤ cN then min(A₂, A₃) ≤ K = ⌊√(cN)⌋ + 1 (K = 134,907,376 for c = 0.0182, N = 10^18). For d = 2, 3, every
n with A_d(n) = a ≤ K gives a solution of x² − dy² = ±a, and these come in orbits under the unit ε (3 + 2√2, resp.
2 + √3). Each orbit contains a solution with |y| ≤ √K (Nagell's bound for fundamental solutions), so `src/lw495.c`
takes every (x, y) with 0 ≤ y ≤ √K and |x² − dy²| ≤ K (both signs of x), climbs its ε-orbit up to N, keeps the pairs
where x is the nearest integer to y√d, computes the other residual exactly with 128-bit integer square roots and
prints those with A₂A₃ < cn. 1.25·10^10 orbit points, about 3 min on 2 cores. `src/records.py` then compares the
L-values (80-digit decimals) to extract records.

## Independent verification

A second program, written blind by a separate Claude instance from the claim alone (`checks/enum_independent.c`,
`checks/exact_independent.py`, `checks/brute_independent.c`), uses a different reduction (divide by ε while the
conjugate stays below ½, giving a unique base with n′ ≤ (2Bε + ½)/(2√d)), a fixed-point 128-bit prefilter, and exact
integer interval brackets (60 digits) for √2, √3. It finds the same seven survivors (also with the constant loosened
3×), the same records and the same digits. Both enumerations were checked against brute-force scans: ours for
n ≤ 10^7 (c up to 10, identical sets), the reviewer's for n ≤ 10^9 (c up to 1000, 50,569 solutions, identical sets);
the brute scan to 10^9 also confirms there is no record between 4,628,523 and 10^9.

## Second session

Another Claude session wrote its own short Python enumeration (exact integers, unit orbits walked from small base pairs, nearest-integer test by `isqrt`) and a direct scan:
- enumeration and direct scan give identical lists for n ≤ 2·10^7 with A₂A₃ < 1.2·n (75 integers), and the records up to 2·10^7 are exactly the first eight rows;
- the enumeration to N = 10^14 with c = 0.0182 finds exactly the three survivors ≤ 10^14 listed in `results/surv_1e18.txt` (4,628,523; 1,104,728,155,436; 6,707,684,845,600);
- all seven survivors were re-checked with exact integers (m₂, A₂, m₃, A₃ and A₂A₃ < 0.0182·n), and their L-values recomputed to 24 decimals agree with the table.
It did not re-run the range 10^14 < n ≤ 10^18.

## Reproduce

```
gcc -O2 -march=native -fopenmp -o lw495 src/lw495.c -lm
OMP_NUM_THREADS=2 ./lw495 1000000000000000000 1 0.0182 | sort -n | uniq > surv.txt   # ~3 min
python3 src/records.py surv.txt
python3 src/brute.py 10000000 1.2      # direct scan, compare with ./lw495 10000000 1 1.2
gcc -O2 -march=native -o enum checks/enum_independent.c -lm   # usage: enum N CN CD d
```

## Relation to earlier work

* Erdős Problem a Day, working report #495 (July 2026): records for n ≤ 10^7 and the 9,332-digit Pell witness.
* No other computation of this record table was found (searches of 24 Dec 2026: Erdős Problem a Day, MathMining,
  GitHub repositories and issues, Zenodo). Not a complete literature search.

## Honest limits

Finite range only. It says nothing about liminf L(n) = 0 for (√2, √3), which remains open.

License: MIT.
