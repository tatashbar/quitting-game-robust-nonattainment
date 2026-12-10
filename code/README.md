# Programs for the paper on game 201/9668

This folder contains the programs for the computer-assisted steps of the paper "Robust Nonattainment of Nash
Equilibrium in a Four-Player Quitting Game" (Appendix C lists the steps), and for the finite computations that
the text states. The output of each program, as printed by the command given below, is in the subfolder
`outputs`, in the file `outputs/<name>.txt`; the first line of each output file is the command. For the three
JavaScript programs that have a Python counterpart of the same name the output file is `<name>_js.txt`, and
the run of `certify_cube.js` with the radius 8e-25 is saved as `certify_cube_8e-25.txt`.

## Requirements and how to run

- Python 3.11.0 was used for the saved outputs; any Python 3.8 or later should do. Packages: `sympy` (1.14.0;
  used by `check_cycle_formulas.py` and by the four `check_family_*.py` programs with their module
  `check_family_common.py`), `mpmath` (1.3.0; used by `cycle_mp.py` and `cycle_profiles_mp.py`) and
  `z3-solver` (the outputs were made with the version that reports 5.4.1; used only by
  `check_escape_game.py`). Every other Python program uses only the standard library (`fractions`,
  `decimal`, `math`, `itertools`, `json`, `hashlib`, `argparse`, `pathlib`, `re`, `random`).
- Node.js 26.15.0 was used for the JavaScript programs; they need a Node.js with BigInt and no package.
- Run every command from this folder. The payoff table is the file `payoffs_201_9668.json` in this folder:
  the raw rewards of the fifteen nonempty sets of players that can quit (in the order of the index
  `s = sum of 2^i over the players i of the set`), the raw payoff 0 when nobody ever quits, and the
  normalized table obtained by subtracting 1 from every entry. The five JavaScript programs contain the
  normalized table typed in, and so does `check_family_common.py`; it is the same as the table of the file.
- `check_payoff_table.py` takes as first argument the LaTeX source of the paper, which contains Table 1
  (in the repository: `../paper/game9668.tex`; the saved output was made with a copy of that file in this
  folder, so its command names `game9668.tex`).
- The times below are those of one core of a personal computer. `certify_strip.js` takes about 14 minutes;
  all the other programs together take about 110 seconds. No program prints its run time.
- Two programs contain random samples in floating point, three random parts in all, with a fixed seed so that
  the output can be reproduced: `check_family_activity.py` (seed 20261210) and `check_family_successors.py` (seed 9668), as
  does `cycle_profiles_mp.py` (seed 9668). These parts are controls; they prove nothing.

## Arithmetic

The programs for steps of proofs use exact rational arithmetic (Python `fractions.Fraction`, JavaScript
BigInt fractions) or interval arithmetic in which every endpoint is an integer divided by a fixed power of ten
(10^80, 10^60 or 10^75) and every operation rounds outward; a square root is enclosed by integer square roots,
and a division by an interval that contains zero stops the program. Every test is a comparison of integers or
of fractions. Some programs print decimal numbers next to the tests (for example the enclosures in the JSON
outputs); these decimals are for reading only and no test uses them. Floating point and a solver occur only
where no proof depends on the result: `cycle_profiles_mp.py` works
in multiprecision floating point (mpmath, 60 to 70 digits), the random controls of
`check_family_activity.py` and `check_family_successors.py` use double precision, and
`check_escape_game.py` reports the answers of the solver Z3, which come without a certificate.

## Words in the printed labels

Some labels and keys of the outputs use words that the paper does not use. `Krawczyk`: the contraction
test of Appendix C (the key holds the enclosure of the image of the square under the map of the test,
minus the centre; it must lie inside the square). `guard`, `guard1`, `guard2`: a strict inequality for a player who does not quit at a date (the
value before the date minus the payoff from quitting); `guardMin` and `guardLabel` are the smallest tested
lower bound of a cell and the label of its test; "guard systems" are the two systems of inequalities of
Lemma D.9. `{0,3} stretch`: the backward sequence of dates with support {0,3}. `{2}`: the date at which
only player 2 quits. `{3}`: the stretch on which only player 3 quits. "honest identity": the equation
between the values before and after a date when every player follows the profile. `leaves`: the boxes of
the final subdivision; `pruned`: the excluded boxes; `certain=i`: player i is assumed to quit with
probability one. `phase`: the date within the period, counted from 0.

## Steps of the proof of Theorem 1 (first table of Appendix C)

### cover_no_certain_quitter.py

- Certifies: at no reached date of the base game does a player quit with probability one. For each player
  assumed to quit with probability one, the cube [0,1]^3 of the quit probabilities of the other three players
  is covered by boxes obtained by bisection; on each box either that player gains more than 1/5 by
  continuing once, or some other player gains more than 1/5 by changing its action. The gains are affine in
  each variable and are evaluated at the vertices of the box.
- Used in: Step 1 of Section 4 and Appendix A (no certain quitter); also Lemma D.4 of Appendix D.
- Counts: covers of 15, 36, 14 and 19 boxes (84 in all), depths 6, 8, 6, 9. The program also checks the
  SHA-256 hash of the raw table of the payoff file.
- Command: `python3 cover_no_certain_quitter.py payoffs_201_9668.json`
- Output: for each player, the number of boxes on which each other player gains more than 1/5 by quitting
  (keys 0 to 3) and on which that player itself gains more than 1/5 by continuing (key `G`).
- Expected last line: `PASS: for each player quitting with probability one, on every box some player (G: that
  player) gains more than 1/5 by changing its action, whatever the values after the date`
- Run time: 1.0 s.

### cover_increase_F.py and cover_increase_F.js

- Certifies: at a date with support {0,1,3} of the base game, with odds a, b, c of players 0, 1, 3 in the box
  [0,3/2] x [0,3] x [1/20,2], four times the increase of F = (3Y_0 - 4Y_1 + 5Y_3)/4 is at least (a+b+c)/10 on
  every box of a subdivision on which the bounds on the values after the date hold; on the other boxes the
  bounds fail. The closed formula for the increase is checked against the one-date equations on a grid of
  27 points, which suffices by degree. The programs write c for the odds of player 3 (the paper: d). A box
  is excluded when one of four inequalities holds on it; its margin is the largest of the four differences
  between the two sides, each taken at the worst corner of the box, and both programs print the smallest
  margin over the 94 excluded boxes, 1/80. The JavaScript program is a second implementation of the same
  cover, in BigInt fractions, with the same counts and the same margin.
- The Python program ends with seven arithmetic assertions: the first three are the values at odds 1/20 of
  player 3 used in the proof of the lemma on dates with support {0,1,3} with small odds of player 3
  (1 - 16/20 = 1/5, 1 - 12/20 = 2/5, 10(1 - 1/20)/(1 + 1/20) >= 9); the last four (3/5 + 2/3 = 19/15,
  19/30 < 2/3, 4(2/3)/(3(1 + 2/3)) = 8/15 and 2 + 8/(1 + 2/3) - 9(8/15) = 2) hold but are used by no
  statement of the paper as it stands. The JavaScript program checks the inequalities 1/10 <= 1/5, 1/10 <= 2/5
  and the third value (key `thin`).
- Used in: Step 7 of Section 4 and Appendix A (the drift of F).
- Counts: 329 boxes on which the inequality holds, 94 boxes excluded, depth at most 19, smallest exclusion
  margin 1/80 (both programs).
- Commands: `python3 cover_increase_F.py` and `node cover_increase_F.js`
- Expected last lines: `smallest exclusion margin over the 94 excluded boxes: 1/80`, then
  `PASS positive leaves 329 pruned 94 depth 19`; and for the JavaScript program the printed object
  `{ accepted: 329, excluded: 94, maxDepth: 19, smallestExclusionMargin: '1/80', thin: 'PASS' }` (over
  several lines).
- Run time: 0.5 s and 0.3 s.

### check_value3_bound.py

- Certifies: the arithmetic part of the lower bound Y_3 > -1/6 on the value of player 3 (base table): the
  identity of one polynomial in two odds and the parameter M (checked on a grid of 27 points, which suffices
  by degree), the value 29/972 of the smaller of its values at the two points used, and the signs of its
  coefficients at M = 1/6. The
  rest of the argument is in the text; the step can be checked by hand.
- Used in: Step 2 of Section 4 and Appendix A; also Lemma D.7 of Appendix D.
- Counts: 32 checks.
- Command: `python3 check_value3_bound.py`
- Expected last line: `PASS: 32 exact checks for the bound Y_3 > -1/6: polynomial identity on a grid of 27
  points, values at M = 1/6, signs of coefficients`
- Run time: 0.3 s.

## Steps of the proofs of Theorem 2 and Proposition 6.1 (second table of Appendix C)

### certify_base_cycle.py

- Certifies Lemma B.1: on the square of half-width 1e-30 centred at the stated point (b, d) the closing map F
  of the base table has exactly one zero (contraction test with a fixed matrix, mean value form), its
  Jacobian determinant lies in an interval that excludes zero, and the strict inequalities (a) to (e) of the
  lemma hold: the fourteen dates with support {0,1,3}, the 24 latest dates of the backward sequence with two inequalities, one for each of the players 1 and 2, for all earlier dates, the date of player 2, the stretch, and the probability that nobody quits during one passage through the cycle. Interval endpoints in 10^-80 Z, outward rounding.
- Used in: Propositions 5.9 and 5.11, Appendix B.
- Output: status PASS; determinant in [-482848398.28352165, -482848398.2835199] (printed as decimals);
  H = 0.00069391740465315..., C = 1.88808911491445..., probability of a period without quitting
  0.0575823397254..., quit probability of player 2 0.36169639463..., mass of the stretch 0.38626323508....
- Command: `python3 certify_base_cycle.py`
- Expected last line: `}` (the JSON output ends; its second line is `"status": "PASS",`).
- Run time: 0.6 s.

### certify_base_cycle.js

- Certifies the same as `certify_base_cycle.py`, with the same formulas, on the square of half-width 1e-20,
  with interval endpoints in 10^-60 Z and a fixed decimal matrix. It is a second implementation of the same
  computation, not a second derivation of the formulas; no proof depends on it.
- Used in: none (confirmation of Lemma B.1).
- Output: status PASS; contraction factor and Jacobian enclosures in the JSON output.
- Command: `node certify_base_cycle.js`
- Expected last line: `}`
- Run time: 0.4 s.

### certify_cube.js

- Certifies Lemma B.2: for every table whose 56 free entries lie within 7e-25 of the base table (each entry an
  interval, the four own rewards exactly zero), the closing map has exactly one zero in the square of
  half-width 8e-17 centred at the same point, the contraction test holds for all these tables at once, and the
  strict inequalities (a) to (f) of the lemma hold, among them the seven tests of item (e):
  0.0006 < H < 0.001, 1.88 < C < 1.89, p_* > 0.36 and 0.38 < U < 0.39. Interval endpoints in 10^-60 Z.
- Used in: Proposition 5.10, Theorem 2, the bounds (K).
- Output: status PASS; bound 0.4737715... on the row sums of |I - M_0 DF| (the text says at most 0.474);
  enclosures of H, C, p_* and U.
- Command: `node certify_cube.js`
- Expected last line: `}`
- With the radius 8e-25 (`node certify_cube.js 0.0000000000000000000000008`) the program stops at the test
  that the image of the square lies inside the square; the saved output `certify_cube_8e-25.txt` shows the
  error message, in which the location of the program has been shortened to its file name.
- Run time: 0.4 s (with 8e-25: 0.4 s).

### certify_strip.js and check_strip_cells.py

- Certifies Lemma B.3: for each integer n with -400 <= n <= 160 and every tau in the cell
  [(2n-1)1e-6, (2n+1)1e-6], the closing map of the second cycle has exactly one zero in a square of
  half-width 5e-7 centred at a point that depends on n (the centres are proposed by a few floating-point Newton
  steps and accepted only through the interval test), and 205 strict inequalities hold, among them those of
  the 32 latest dates of the backward sequence and two inequalities, one for each of the players 1 and 2, for all earlier dates, with the two entries
  of player 2 at their upper end 0.001. Interval endpoints in 10^-75 Z. The first command writes one JSON
  record per cell; the second reads it and checks that there are 561 cells, that each passed with 205 tests,
  and that the cells have common endpoints, compared as exact fractions, from -801/10^6 to 321/10^6.
- Used in: Proposition 6.1, Appendix B.
- Counts: 561 cells, 205 tests in each; smallest tested lower bound 1.47e-6.
- Commands: `node certify_strip.js .001 .001 400 .0000005 1000000 -400 160 > strip_cells.json`, then
  `python3 check_strip_cells.py strip_cells.json`. The saved output `outputs/certify_strip.txt` is the
  content of `strip_cells.json`.
- Expected last lines: `}` for the first command; for the second, a line beginning `Krawczyk max abs:`,
  after the line `all PASS with 205 tests: True | adjacent: True | from -801/1000000 to 321/1000000 | ...`.
- Run time: 854.4 s and 0.3 s.

## Appendix D (nine-coordinate family): third and fourth table of Appendix C

The tables of Appendix D differ from the base table in nine entries: r_1({0,1}) = -1 + tau, and the four
entries at {0,1,2} and the four at {0,1,2,3} moved by e_i and f_i. The computer-assisted steps of the proof
of Proposition D.3 are in the third table of Appendix C: `cover_no_certain_quitter.py` and
`check_value3_bound.py`, both for the base table and described above, and the cover
`cover_increase_F_family.py` with `cover_increase_F_family.js`, described below. The four
`check_family_*.py` programs are in the fourth table of Appendix C: they check identities and numerical
constants that Appendix D states and that can be verified by hand; they prove nothing on a region, and no
proof depends on them. They use SymPy with tau, e_i, f_i as free symbols and exact rational constants;
each counts its exact checks and prints a line `<name>: <n> ok, 0 failed` (`<name>, exact part: <n> ok,
0 failed` for the two programs that then run random controls). Their common functions (the table
r^{tau,e}, the polynomials of a support, the counters) are in the module `check_family_common.py`, which
contains the normalized base table typed in; `check_family_values.py` compares it with the payoff file
given as argument.

### cover_increase_F_family.py and cover_increase_F_family.js

- Certifies: the cover of `cover_increase_F.py` for the family: the same box, the same lower bound, with the
  third test of exclusion (2+a)c - a/100 > 4 in place of (2+a)c > 4 (c the odds of player 3, the paper d).
  The Python program also checks that each of the 94 excluded boxes is excluded by the first or the fourth
  test (85 by the first, 9 by the fourth and not the first), so that the changed third test is not used. The
  JavaScript program is a second implementation in BigInt fractions with the same counts.
- Used in: Lemmas D.29 and D.30 of Section D.8 (the linear form F).
- Counts: 329 boxes on which the inequality holds, 94 excluded (85 by the first test, 9 by the fourth),
  depth at most 19 (both programs).
- Commands: `python3 cover_increase_F_family.py` and `node cover_increase_F_family.js`
- Expected last lines: `excluded by the first test 85 by the fourth test and not by the first 9`, then
  `PASS positive leaves 329 pruned 94 depth 19`; and `{ accepted: 329, excluded: 94, maxDepth: 19, thin: 'PASS' }`.
- Run time: 0.5 s and 0.3 s.

### check_family_values.py

- Checks: the change of the polynomials of every support and every player from the base table to the family
  (closed formulas in tau, e_i, f_i), and that the polynomial of a smaller support is the restriction; the
  base polynomials printed in Appendix A; the identities and constants of the two bounds on the values
  Y_2 > 0 and Y_3 > -1/6 for the family (the ratios at a = 4/5 and their monotonicity, the coefficient table
  of the numerator, its monotonicity in M, the size of the perturbation at M = 1/6).
- Where: Sections D.1 to D.3; no proof depends on it.
- Counts: 468 checks.
- Command: `python3 check_family_values.py payoffs_201_9668.json`
- Expected last line: `check_family_values: 468 ok, 0 failed`
- Run time: 5.1 s.

### check_family_activity.py

- Checks: the values and identities at the supports {0}, {0,1}, {0,3} and {0,1,3} used for the eventual
  activity of player 3, the increase of the form Phi at {0,1,3}, and the identities, coefficients and minors of
  the two systems of Lemma D.9. Then a random search in floating point (600000 draws, seed 20261210) for
  points that satisfy the inequalities of the two systems; it finds none. The search is a control and proves
  nothing.
- Where: Section D.4 and Lemma D.9; no proof depends on it.
- Counts: 46 exact checks; the control: 546187 admissible samples, 0 solutions, largest scaled slack -0.10841.
- Command: `python3 check_family_activity.py`
- Expected last line: `guard systems: 546187 samples, 0 solutions found, largest min-slack per unit -0.10841`
  (the line before it: `check_family_activity, exact part: 46 ok, 0 failed`).
- Run time: 19.2 s.

### check_family_forms.py

- Checks: the identities and constants of Section D.5 (the linear form L with weights (3, 21, 10, 25 - lambda)
  at the full support, its value at the receiving supports {0,3}, {1,3}, {0,1,3}, the polynomials P = -L(B) of
  the supports {3}, {2,3}, {0,2,3}, {1,2,3} and the full support, and the final margins for the line and the
  box), and of Section D.6 (the form Psi = V_1 + theta V_3 at the supports {2,3}, {0,2,3}, {0,3}, {0,1,3},
  {1,3}, {1,2,3}, and the bounds on the odds used there).
- Where: Sections D.5 and D.6; no proof depends on it.
- Counts: 64 checks.
- Command: `python3 check_family_forms.py`
- Expected last line: `check_family_forms: 64 ok, 0 failed`
- Run time: 4.3 s.

### check_family_successors.py

- Checks: the chain of constants of Lemma D.9, the final constants of Section D.5, the identities and
  constants of Section D.7 (what follows a date with support {0,1,3}) and of Section D.8 (the increase of F,
  the constants of a run). Then two random controls in floating point (seed 9668): the increase of F on
  admissible points (random a, b, d), and the signs of L(X) and P at the full support. They are controls and
  prove nothing.
- Where: Sections D.5, D.7, D.8 and Lemma D.9; no proof depends on it.
- Counts: 53 exact checks; the controls: 36180 samples, smallest scaled increase 0.6217 (the cover gives at
  least 0.06), and 134235 samples, largest scaled L(X) -0.0090 and P -19.4337 (both must be negative).
- Command: `python3 check_family_successors.py`
- Expected last line: `control full support: 134235 samples, max L(X)/sigma -0.0090, max P/sigma -19.4337
  (both must be < 0)` (the line `check_family_successors, exact part: 53 ok, 0 failed` comes two lines
  before it).
- Run time: 17.1 s.

## Computations on which no proof depends, or which can be checked by hand (fourth table of Appendix C)

### check_payoff_table.py

- Checks: Table 1 of the paper, entry by entry (15 rows of raw and normalized rewards and the row for
  perpetual continuation), against `payoffs_201_9668.json`, and the facts about the table stated in Sections 1
  to 3 and the sign conditions of Section 5.
- Used in: Section 3 (Table 1).
- Counts: 120 printed entries plus the last row; 16 checks, all `ok`.
- Command: `python3 check_payoff_table.py ../paper/game9668.tex payoffs_201_9668.json`
- Expected last line: `ALL OK`
- Run time: 0.4 s.

### check_cycle_formulas.py

- Checks, symbolically and exactly from the payoff table (SymPy): the backward sequence of dates with support
  {0,3} for a general table and for the base table; the payoffs and the values after a date with support
  {0,1,3} and the quadratic equation of its inversion; the date of player 2 and the stretch; the mesh
  identities; the date with support {0,1} of the second cycle; the inversion of a date with support {0,1,3}
  for a general table, as used by `certify_cube.js`; the quadratic equation and the return formulas of the
  second cycle.
- Used in: Appendix B (Sections B.1, B.3 and B.5); these formulas can also be checked by hand.
- Counts: 31 identities printed `OK`, then 8 identities printed `True`.
- Command: `python3 check_cycle_formulas.py`
- Expected last line: `H' and C' of the second cycle: True True`
- Run time: 12.9 s.

### regret_example_profiles.py

- Computes, in exact rational arithmetic, the regret at the first date of the period and the largest regret
  over all dates and players of the three periodic profiles `example_period52.json`, `example_period79.json`
  and `example_period107.json` (quit probabilities that are multiples of 2^-64), and rounds them upward. A
  best plan from a given date either never quits or quits within one period, so finitely many values
  decide.
- Used in: the table of three example profiles in Section 5.6; no proof depends on it.
- Output: periods 52, 79, 107; regret at the first date at most 0.000038557236255397, 0.000000038551388731,
  0.000000000038546802; largest regret at most 0.000223261993668812, 0.000000223228317749,
  0.000000000223201757 (player 2 in each case).
- Command: `python3 regret_example_profiles.py example_period52.json example_period79.json example_period107.json`
- Expected last line: the JSON line with `"period": 107`.
- Run time: 2.9 s.

### cycle_profiles_mp.py (with the module cycle_mp.py)

- Computes, in multiprecision arithmetic (mpmath, 70 and 60 digits): the closing cycle of the base table from
  the payoff table alone, all its one-date conditions and the digits displayed in Proposition 5.9; the
  periodic profiles sigma_{N,eta} of Section 5 for epsilon from 0.5 to 1e-12, with the regret at every date
  compared with the bound eta + 2 mu_N/(1-q) and the period compared with 23 + 9 log(1/epsilon); the same for
  six tables with all 56 entries moved at random (seed 9668) by up to 1e-9, 1e-6 and 1e-4.
- Used in: Section 5.6 and Proposition 5.9 (displayed digits); illustration only, no proof depends on it.
- Output: for example, for epsilon = 1e-3: N = 24, mesh of 37 dates, period 76, largest regret 0.00029984917
  (player 2); for epsilon = 1e-6: period 134, largest regret 2.9995457e-7.
- Command: `python3 cycle_profiles_mp.py`
- Expected last line: `ALL OK`
- Run time: 40.9 s.

### check_escape_game.py

- Checks, with the solver Z3 (nonlinear real arithmetic), the statement of Section 2 used for the
  escape-game conditions of Simon (2007): if every player's payoff from joint continuation is larger than 1
  and at most its largest raw reward (4, 5, 5, 4 for players 0 to 3), the one-date game has no Nash
  equilibrium other than joint continuation. One system for each of the 80 ways in which each player quits
  with probability 0, strictly between 0 and 1, or 1, not all 0; two encodings, one in raw and one in
  normalized payoffs. For the base game only; the answers of the solver come without a certificate; no proof
  depends on it.
- Used in: Section 2.
- Counts: 80 of 80 systems unsatisfiable in each encoding.
- Command: `python3 check_escape_game.py payoffs_201_9668.json`
- Expected last line: `{'unsat': 80}`
- Run time: 5.1 s.

## Data files

- `payoffs_201_9668.json`: the payoff table (see above).
- `example_period52.json`, `example_period79.json`, `example_period107.json`: the three periodic profiles of
  the table in Section 5.6 (denominator 2^64; the rows are repeated in order).
- `strip_cells.json` is not stored; the first command for the strip writes it.
