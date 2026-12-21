# Public-State Complexity of Targeted Equilibria in Quitting Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25077892 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25077893 .

Series. This paper is Part 6 of a series on undiscounted quitting games. Part 1:
[A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games](https://github.com/tatashbar/quitting-games-nonexistence-certificate),
doi:10.5281/zenodo.25037246. Part 2:
[Logarithmic-Period Approximation in Tournament Quitting Games](https://github.com/tatashbar/tournament-quitting-games-logarithmic-period),
doi:10.5281/zenodo.25039623. Part 3:
[Game 201/2: Exact Nonexistence and the Unattained Zero-Regret Infimum](https://github.com/tatashbar/quitting-game-201-2-exact-nonexistence),
doi:10.5281/zenodo.25059070. Part 4:
[Robust Nonattainment of Nash Equilibrium in a Four-Player Quitting Game](https://github.com/tatashbar/quitting-game-robust-nonattainment),
doi:10.5281/zenodo.25067942. Part 5:
[Exact Nonexistence and Logarithmic Periods in Forked Quitting Games](https://github.com/tatashbar/quitting-games-forked-nonexistence),
doi:10.5281/zenodo.25072200. Part 7:
[Private Memory Tradeoffs in Quitting Games](https://github.com/tatashbar/quitting-games-private-memory),
doi:10.5281/zenodo.25078036. Part 8:
[The Rank Boundary for Periodic Equilibrium in Quitting Games](https://github.com/tatashbar/quitting-games-rank-boundary),
doi:10.5281/zenodo.25080276. Part 9:
[Joint Quitting in Approximate Equilibria of Quitting Games](https://github.com/tatashbar/quitting-games-joint-quitting),
doi:10.5281/zenodo.25080673. Part 10:
[Exact Equilibrium and Infinite Clocks in Three-Player Quitting Games](https://github.com/tatashbar/quitting-games-infinite-clocks),
doi:10.5281/zenodo.25102385. Part 11:
[The Cost of Restricting Who Can Quit Together](https://github.com/tatashbar/quitting-games-restricted-supports),
doi:10.5281/zenodo.25181579. Further parts are in preparation. Each part can be read on its own. The current
list of parts, with a link to the repository of each (paper, programs and saved outputs), is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Quitting games).


## What this is

A paper (`paper/publicstate.pdf`, with its LaTeX source `paper/publicstate.tex`) and four programs that check
its examples, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the four programs in Python, the data file `rotation_game_table.json`, and `README.md`, which
  describes every program.
- `code/outputs/`: the saved output of each program, in the file `<name of the program>.txt`.

## Summary

In an undiscounted quitting game each player chooses at every date whether to wait or to quit, and the game ends
at the first date at which some players quit; the set of quitters determines the payoffs. Solan and Solan (2020)
showed that every quitting game has approximate equilibria when the players observe a public random variable at
each date. This paper asks how many states such a public signal needs when the aim is a given outcome: a given
law of the terminal coalition and a given payoff. The players observe the current state, or cue, of a finite
Markov chain whose transitions do not depend on play; the prescribed quit probabilities depend only on the
current cue, while a deviator may use the whole public history. Never stopping is assumed to be strictly worse
for every player than quitting alone, and the regret is measured at the initial date.

The paper proves three statements.

1. For each number k, a pair of a terminal law and a payoff is a limit of models with at most k cues and
   vanishing initial regret if and only if there is a certificate with at most k states. A certificate has
   diffuse states (quit probabilities tending to zero), atomic states (positive probability of stopping at one
   date) and dormant states (reached only after a deviation). For each k the condition is a finite system of
   polynomial equations and inequalities; no algorithm is claimed. Conversely, every certificate gives models
   with regret, law error and payoff error of order delta and mean duration of order 1/delta.
2. In a three-player game, a law of the terminal coalition is the law of an exact equilibrium of a two-cue
   model whose second cue is reached only after a deviation, and in every sequence of models with vanishing
   initial regret whose laws tend to it some cue has a hit probability tending to zero. So a rarely reached cue
   can be needed, although there is also a certificate without dormant states for the same law and payoff. A two-player example shows only that one cue can be too few.
3. In one rational twelve-player game, for one payoff target, with the probability of joint quitting required
   to vanish: no fixed number of cues suffices; a model with O(log(1/epsilon)) cues reaches initial regret and
   payoff error epsilon with no date at which two players can quit; and every model whose initial regret, payoff
   error and probability of joint quitting are at most epsilon has at least c log(1/epsilon) cues, with a
   constant c that depends on the table and is not evaluated. In a one-parameter family of rational games the
   least number of cues is finite and as large as we wish. The obstruction is a rotation of infinite order,
   with cosine 1/7, that acts on continuation laws.

## What is not claimed

- The lower bounds concern one table, its one-parameter family and one payoff target with vanishing joint
  quitting. Nothing is said about other payoffs of these games or about a regret bound without a target.
- The signal is an exogenous finite Markov chain and the prescription depends only on its current state.
  Prescriptions that use earlier signals or the date, and private or correlated recommendations, are not
  treated.
- Only the regret at the initial date is controlled; there is no claim at later dates and no subgame
  perfection. Deviations may use the whole public history, and the proofs use this.
- The characterization gives no algorithm and no complexity bound, and its construction has constants that
  depend on the certificate. The constants of the logarithmic lower bound are not evaluated.
- The three-player example shows that some cue must be rarely reached; it does not show that a
  certificate for that law needs a dormant state (one without dormant states exists).
- The remarks on positive and zero joint-quitting budgets and on other rotation angles are not proved in full.
- The public model is not new (see below), and the use of a rational rotation of infinite order is not new.
- The programs check examples and two tolerances only. The theorems rest on the written proofs, which contain no
  computer-assisted step.
- The results have not yet been peer reviewed.

## Relation to earlier work

The public model, with a finite exogenous public state, independent quits whose probabilities depend on the
current state, and a deviator who uses the whole public history, is defined in Section 13 of a public note of
E. Gershuni in the repository elazarg/UniformEquilibrium (file
math/notes/CODEX_EMMY_BOX__OBJECTIVES_AND_GLOBAL_SELECTION.md, commit 16121a7, 11 October 2026), which studies
when such profiles can be replaced by private stationary clocks and does not count states. A note of
29 November 2026 in the same repository (commit e4619e8) relates the payoffs of public-signal equilibria with at
most one possible quitter to continuous paths along which single players quit, with the conditions of the
diffuse states of this paper. A note of 2 October 2026 (commit 61bf457), with a Lean file first committed on
28 August 2026 (commit 94ab5cb), uses a rational rotation of infinite order with a geometric tail for an
aperiodic orbit of a normalized flow relation. The proofs of these notes were not verified here, and no proof
of this paper uses them. The diffuse states are those of the absorption paths of Ashkenazi-Golan, Krasikov,
Rainer and Solan (2024). The criterion of Dmitriev and Dynkin (1946) on eigenvalues of stochastic matrices is
cited, and the case that is used is proved directly.

A periodic profile of period m, as in Parts 2 and 5, is a public model with m cues and a deterministic cyclic
transition. Part 2 constructs periodic profiles with period of order log(1/epsilon) on tables near tournament tables that contain a suitable triangle of players, and
Part 5 proves that on its forked class every periodic profile with initial regret epsilon has period of at
least order log(1/epsilon). Those bounds have no payoff target and a deterministic clock; the bounds of this
paper concern a payoff target, a bound on joint quitting and Markov clocks, on a different game. Neither result
implies the other.

## How to run

The programs are written in Python 3 and use only the standard library. `code/README.md` gives the command of
each program, the statement of the paper that it supports and the last line that it prints. Run every command
from the folder `code/`:

- `python3 check_rotation_table.py` checks the rotation, the twelve-player table, the target and the role orbit
  for 48 roles, and the trace inequality for d up to 64; about one second.
- `python3 check_truncated_controller.py` and `python3 check_truncated_controller.py --epsilon 1/1000000` build
  the model with label cues at epsilon = 1/1000 (151 cues) and epsilon = 1/1000000 (244 cues) and compute its
  initial regret exactly; about two and four seconds.
- `python3 check_regret_independently.py` computes the same quantities by another method for several numbers of
  roles, and checks the two-player example; about thirty seconds.
- `python3 check_dormant_state_example.py` checks the arithmetic of the two-player example; under one second.

All arithmetic is exact (Python fractions). The saved outputs are in `code/outputs/`.

## How to build the paper

Run `pdflatex publicstate.tex` three times in `paper/`. The reference list is written out in the source, so no
bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Public-State Complexity of Targeted Equilibria in Quitting Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25077892 (all versions); https://github.com/tatashbar/quitting-games-public-state-complexity.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
