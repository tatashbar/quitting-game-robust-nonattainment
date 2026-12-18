# Robust Nonattainment of Nash Equilibrium in a Four-Player Quitting Game

Tohid Atashbar. Version v1.1, 14 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25067942 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.25204726 . Version 1.0: https://doi.org/10.5281/zenodo.25067943 .

Changes from version 1.0. The passages on the existence of approximate equilibria, in the abstract (one changed
sentence) and in Sections 1, 2 and 7 of the paper, now mention a theorem of Schiffner (2026), which gives
approximate equilibria in every quitting game. The reference list has three new entries. No theorem, proof,
number or program was changed.

Series. This paper is Part 4 of a series on undiscounted quitting games. Part 1:
[A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games](https://github.com/tatashbar/quitting-games-nonexistence-certificate),
doi:10.5281/zenodo.25037246. Part 2:
[Logarithmic-Period Approximation in Tournament Quitting Games](https://github.com/tatashbar/tournament-quitting-games-logarithmic-period),
doi:10.5281/zenodo.25039623. Part 3:
[Game 201/2: Exact Nonexistence and the Unattained Zero-Regret Infimum](https://github.com/tatashbar/quitting-game-201-2-exact-nonexistence),
doi:10.5281/zenodo.25059070. Part 5:
[Exact Nonexistence and Logarithmic Periods in Forked Quitting Games](https://github.com/tatashbar/quitting-games-forked-nonexistence),
doi:10.5281/zenodo.25072200. Part 6:
[Public-State Complexity of Targeted Equilibria in Quitting Games](https://github.com/tatashbar/quitting-games-public-state-complexity),
doi:10.5281/zenodo.25077892. Part 7:
[Private Memory Tradeoffs in Quitting Games](https://github.com/tatashbar/quitting-games-private-memory),
doi:10.5281/zenodo.25078036. Part 8:
[The Rank Boundary for Periodic Equilibrium in Quitting Games](https://github.com/tatashbar/quitting-games-rank-boundary),
doi:10.5281/zenodo.25080276. Part 9:
[Joint Quitting in Approximate Equilibria of Quitting Games](https://github.com/tatashbar/quitting-games-joint-quitting),
doi:10.5281/zenodo.25080673. Part 10:
[Exact Equilibrium and Infinite Clocks in Three-Player Quitting Games](https://github.com/tatashbar/quitting-games-infinite-clocks),
doi:10.5281/zenodo.25102385. Part 11:
[The Cost of Restricting Who Can Quit Together](https://github.com/tatashbar/quitting-games-restricted-supports),
doi:10.5281/zenodo.25181579. Further parts are in preparation. Each part can be read on its own. The current list of
parts, with a link to the repository of each (paper, programs and saved outputs), is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Quitting games).


## What this is

A paper (`paper/game9668.pdf`, with its LaTeX source `paper/game9668.tex`) and the programs for its
computer-assisted steps, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the programs in Python (with the modules `cycle_mp.py` and `check_family_common.py`) and in JavaScript, the
  payoff table `payoffs_201_9668.json`, the three example profiles `example_period52.json`,
  `example_period79.json` and `example_period107.json`, and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program, in the file `<name of the program>.txt` (`<name>_js.txt` for
  the three JavaScript programs that have a Python program of the same name; `certify_cube_8e-25.txt` for the run
  of `certify_cube.js` with the larger radius; `certify_strip.txt` holds the cells written by `certify_strip.js`).

## Summary

In an undiscounted quitting game each player chooses at every date whether to continue or to quit, and the game
ends as soon as somebody quits. Solan (2001) showed that a three-player game of this kind can have no exact Nash
equilibrium although it has approximate equilibria of every precision (Solan 1999). The paper studies a
four-player game given by a table of integer payoffs, labelled 201/9668, together with all games whose payoff
tables are close to it. The table has neither the cyclic nor the tournament structure of the games treated in
the first two companion papers (https://github.com/tatashbar/quitting-games-nonexistence-certificate and
https://github.com/tatashbar/tournament-quitting-games-logarithmic-period), and it is a different table from the
one of the third (https://github.com/tatashbar/quitting-game-201-2-exact-nonexistence).
Earlier notes in the public repository elazarg/UniformEquilibrium (folder math/exports, 17 and 18 November 2026)
state, for other four-player tables, the absence of exact equilibrium on open sets of tables and, for some of
them, periods of order log(1/epsilon) with lower bounds of this order; table 201/9668 and the tables near it are
not among those tables, and the proofs of the notes were not verified here. Results of both kinds were therefore stated before
for other tables, and so was the condition on the payoff for perpetual continuation (in the note of 17 November);
the paper adds them for this table and the tables near it, with explicit constants for the period. One of the
notes describes its open set by an explicit distance, 1/100 in all rewards measured from each player's reward
for quitting alone, together with further strict inequalities; the explicit bounds of this paper for the absence of exact equilibrium are for nine entries only.
After the normalization
in which quitting alone pays zero, a table has 56 free entries; distance is the largest change of an entry. The
paper proves two results.

1. There is a neighbourhood of the table, in all 56 entries, such that a game with a table in it has an exact
   Nash equilibrium in independent strategies if and only if no player strictly prefers quitting alone to
   perpetual continuation. In particular game 201/9668 has no exact equilibrium. The proof covers all strategies
   and assumes neither stationarity nor periodicity. The neighbourhood is qualitative: no radius in all 56
   entries is computed. For changes of nine named entries (one by at most 0.01, eight by at most 0.001, the
   other 47 fixed) the same statement is proved with explicit bounds (Appendix D).
2. There is a neighbourhood of the table on which every game has, for every 0 < epsilon <= 1/2, a periodic
   profile with period at most 23 + 9 log(1/epsilon) whose regret is at most epsilon at every phase, against
   arbitrary unilateral deviations, including never quitting. The construction is certified by a computation
   for every table within 7e-25 of the base table in every entry, and it persists on an open neighbourhood by
   the implicit function theorem.

Together: for the tables in both neighbourhoods, when some player strictly prefers quitting alone to perpetual
continuation, the infimum of the regret over all profiles is zero and is not attained. The same holds on an
explicit strip of tables in the nine entries (see Limits).

Limits. The results are about one payoff table and the tables near it; no other game is classified. No
quantitative radius in all 56 entries is established for the absence of exact equilibrium, and so none for the
statement about the infimum; explicit bounds are proved for nine entries only, and they are not claimed to be
the largest possible. The radius 7e-25 is the reach of one interval computation in which all 56 entries vary at once, and
it concerns approximation only. A further section shows approximation, with constants that are not computed,
on a strip in which nine entries vary (one of them between -0.000801 and 0.000321, eight by at most 0.001) and
the other 47 are fixed; Appendix D proves the absence of exact equilibrium on that strip, and more widely when
the one entry varies by at most 0.01, so that on the strip the infimum of the regret is zero and not attained
when some player strictly prefers quitting alone to perpetual continuation. Neither set is a neighbourhood of
the table, and outside the strip nothing is shown about approximation for these tables. The results concern
exact equilibria and regret in independent strategies, without correlation and without public signals. The
proofs are computer-assisted: for the first result two covers by boxes in exact rational arithmetic (84 boxes;
329 accepted and 94 excluded boxes), for Appendix D the first of them and a third cover with the same counts,
for the second the location of a zero of a map in two unknowns and
finitely many strict inequalities at it, in interval arithmetic with integer endpoints and outward rounding;
these cannot be checked by hand. The existence of approximate equilibria of the base game is not the
contribution: it follows from a later theorem of Schiffner (2026), and, subject to a finite verification described in the paper, which rests on the output of a solver,
the base game is an escape game in the sense of Simon (2007), for which approximate equilibria are known to
exist. What is proved is the explicit periodic profile, the logarithmic bound on its period, the bound on its
regret at every phase, and their persistence. The constants 23 and 9 are not sharp, no lower bound on the
period is claimed, and no positive lower bound on regret is claimed.

## How to run

The programs are written in Python 3 and in JavaScript for Node.js. `code/README.md` gives the command of each
program, the statement of the paper that it supports, the last line that it prints and what it needs beyond the
standard library (`sympy`, `mpmath` and `z3-solver`, only for programs on which no proof depends or whose
result can be checked by hand; `sympy` is needed by `check_cycle_formulas.py` and by the four programs
`check_family_*.py` with their module `check_family_common.py`). Run every command from the folder `code/`. Appendix C of the paper names
the programs step by step: for Theorem 1 `cover_no_certain_quitter.py`, `cover_increase_F.py` with
`cover_increase_F.js`, and `check_value3_bound.py`; for Appendix D `cover_no_certain_quitter.py`,
`check_value3_bound.py` and `cover_increase_F_family.py` with `cover_increase_F_family.js`; for Theorem 2 and
Proposition 6.1 `certify_base_cycle.py`,
`certify_base_cycle.js`, `certify_cube.js`, and `certify_strip.js` with `check_strip_cells.py`; and, with no
proof depending on them, `check_payoff_table.py`, `check_cycle_formulas.py`, `regret_example_profiles.py`,
`cycle_profiles_mp.py`, `check_escape_game.py`, and, for Appendix D, `check_family_values.py`,
`check_family_activity.py`, `check_family_forms.py` and `check_family_successors.py`. These four check
identities and constants of Appendix D (468, 46, 64 and 53 checks, none failed); the random parts of two of
them are controls and prove nothing. Only `certify_strip.js` takes long, about 14 minutes; the others together
take about two minutes. The saved outputs are in `code/outputs/`. To rebuild the paper: `pdflatex game9668.tex`, three times, in `paper/`; the
reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
