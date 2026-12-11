# Programs for the paper on public-state complexity in quitting games

This folder contains the programs for the finite computations behind the paper "Public-State Complexity of
Targeted Equilibria in Quitting Games". The theorems rest on the written proofs; the programs check the
literal examples of the paper (the two-player example of Remark 4.6 and the rational twelve-player game of
Section 5) and the model of Section 5.4 at chosen tolerances. The output of each program, as
printed by the command given below, is in the subfolder `outputs`, in the file `outputs/<name>.txt`; the
first line of each output file is the command.

## Requirements and how to run

- Python 3.11.0 was used for the saved outputs; any Python 3.8 or later should do. All programs use only the
  standard library (`fractions`, `itertools`, `argparse`, `json`, `sys`). No program reads the network,
  writes a file or uses random numbers; everything is printed to the screen.
- Run every command from this folder. The arithmetic is exact throughout: every payoff, probability, value
  and regret is a Python `Fraction`, and every test is an exact comparison. Numbers printed as `...e-18` are
  upper bounds: the exact fraction raised to the next multiple of 10^-18.
- The times below are those of one core of a personal computer. No program prints its run time.
- Players are numbered 0 to 11: A0, A1, A2 (core group A), B0, B1, B2 (core group B), then the markers
  A'0, A'1, A'2, B'0, B'1, B'2. In the two-player example the players 1 and 2 of the paper are 0 and 1 in
  `check_regret_independently.py`.
- In the printed lines and comments of the programs, "Proposition 2" denotes the two-player example of
  Remark 4.6 of the paper, "Section 4" its Section 5 (with 4.1 for 5.1 and 4.3 for 5.4), R the rotation
  called Theta in the paper, and H the number of roles called T in the paper.

## check_rotation_table.py

The program builds the payoff table of Section 5.1 (the rotation R of (5.1), the core block (5.2), the marker
rule) and checks, exactly: R is orthogonal with determinant 1 and trace 9/7; 3 - tr(R^d) is at least 7^(-d)
and 7^d (3 - tr(R^d)) is an integer for d = 1, ..., 64; the core block of six players is invertible; the
target w* = M x* has zero A-core and A-marker coordinates and the B coordinates 1419/2100, 1413/2100,
1368/2100 and 1425/4200, 1458/4200, 1317/4200; the sum of the three A-marker rows equals half the sum of the
A-core rows plus 2 on A-marker columns and 3 on B-marker columns (a consequence of the marker rule of Section 5.1). Along
the orbit b, Rb, R^2 b, ... from b0 for 24 rotations (48 alternating A and B roles of Section 5.4) it checks
that the distance to the center stays fixed, that every emission law is positive with entries at least 7/24,
the identities linking each role to its successor, that all payoffs at the roles are nonnegative, and that
the active core and active marker payoffs are zero. It supports the facts on the table and the target used
in Theorem 3 (Sections 5.1 to 5.4) and the bound 3 - tr(R^d) >= 7^(-d) of Lemma 5.1 for d up to 64. It does
not prove the invariant-polygon argument (part 1 of Theorem 3), the bound for all d, or the margins for
every b in the ball of radius 1/40 (only the orbit points are computed). Command:
`python3 check_rotation_table.py`. Expected last line: `PASS: 48 successive A/B role recurrences,
fixed-radius orbit, support zeros, and marker margins.` Run time: 0.8 s.

With the option `--export` the program prints the table as JSON instead; this is the data file
`rotation_game_table.json` below (`python3 check_rotation_table.py --export > rotation_game_table.json`).

## check_dormant_state_example.py

For the two-player example of Remark 4.6 (singleton payoffs (0,1) and (1,0), joint payoff (1,1), Never
(-1,-1)) the program checks the arithmetic of the proof: with quit probabilities (1, 1/2) at the initial
state the terminal law puts 1/2 on {1} and 1/2 on {1,2}; the truthful values are (1/2, 1); quitting and
waiting (followed by the all-Wait state, where the best continuation is zero) give each player the same
value; and in a single stationary state the ratios of terminal masses determine the two quit probabilities.
The second printed line states the conclusion of the proof for one state; the program computes only the
values at the limit point (regret 1/2 for player 1), not the limiting argument. The last part checks a
signed variant (a dormant state whose benchmark must be negative), which illustrates the statement in Definition 4.1
that a dormant benchmark need not be nonnegative; this variant is not stated in the paper. Command:
`python3 check_dormant_state_example.py`. Expected last line: `PASS: signed variant needs a negative dormant
bound; all-Wait cannot supply it.` Run time: 0.6 s.

## check_truncated_controller.py

The program builds the model of Section 5.4 with H roles (three label cues per role, the label drawn
afresh at every date, quit probability delta for the label's player, advance probability delta/(1-delta)
after all wait) and one tail cue at which marker A'0 quits with probability delta forever, so 3H + 1 cues and
no date with two possible quitters. The defaults are of the same orders as the choice in the proof of the paper
(delta of order epsilon and H of order log(1/epsilon)) but not equal to it: delta = epsilon/256 and H the least integer with (4/5)^H <= epsilon/64. Going backward
from the tail it computes, for every player, the truthful value and the best value of any unilateral
deviation (the stopping problem on the cue states, solved exactly within each role), and asserts that the
initial regret and the initial payoff error are below epsilon and that the terminal law differs from x* by
exactly 2^(-H) in total variation. The saved output has two runs: epsilon = 1/1000 (H = 50, 151 cues,
initial regret below 6.582e-6) and epsilon = 1/1000000 (H = 81, 244 cues, initial regret below 6.583e-9).
The printed `exact_joint=0` is a property of the construction (one possible quitter per cue), not a computed
number. This supports part 2 of Theorem 3 at these two tolerances only; it does not prove the statement for
every small epsilon, and it says nothing about the lower bound of part 3. The regret is the initial regret
of the paper, not the regret from the inserted tail cue. Commands: `python3 check_truncated_controller.py`
and `python3 check_truncated_controller.py --epsilon 1/1000000` (the option `--roles H` sets H directly).
Expected last line of each run: `max_regret_player=6`. Run time: 1.8 s and 3.6 s.

## check_regret_independently.py

A second computation, written separately from the other programs, with a different method. It reads
`rotation_game_table.json` and checks all 4,095 coalition payoff vectors against a table rebuilt from the
words of Section 5.1 (with R inverted by elimination, not by transposition), and checks the target in the
file. It then builds the model of Section 5.4 as a Markov chain on all 3H + 1 cues and computes from
it, for the cases H = 2, 3, 4, 6, 50 and 81 (with the tolerances shown in the output): the terminal law over
all coalitions from the expected visits, the probability of Never and of joint quitting (both exactly zero),
the initial payoff error, and the initial regret against every unilateral stopping deviation. The best
deviation value of each player is found by exact policy iteration on the cue states and then verified to be
at least the quit payoff and the wait payoff at every cue and to be attained by a stopping rule; since a
deviator facing opponents who respond only to the current cue cannot gain by using more of the public
history, this is the best value of any deviation. The numbers agree with those of
`check_truncated_controller.py` for the same H and epsilon. Finally it checks the two-player example of Remark 4.6 (printed as Proposition 2): the two-state
profile (one state never reached under the prescribed play) is an exact equilibrium with the target law, and
for every single stationary state with quit probabilities on a grid of sixteenths, player 1's regret is at
least the mass of {1} (and with no quitting by player 2 there is no joint mass), so a one-state profile near
the target law has regret near 1/2. Command: `python3 check_regret_independently.py` (optional arguments:
the path of the data file, then cases `H:epsilon`). Expected last line: `at (p1, p2) = (1, 1/2): mass of {1}
= 1/2 , regret of player 1 = 1/2`. Run time: 30 s.

## What the programs do not show

Theorem 1 (the characterization, both directions, and the O(delta) rates of the construction),
Proposition 2 (the three-player example), part 1 of Theorem 3 (no fixed number of states suffices), the
lower bound of part 3 (Appendix B) and Lemma A.1, part 4 (Section 5.5) and the remarks of Section 6 rest
on the written proofs only. The
programs compute the literal examples and finitely many controllers.

## Data file

- `rotation_game_table.json` (656 kB): written by `python3 check_rotation_table.py --export`; keys
  `players` (the twelve names), `Never` (the Never payoff, -1 for each player), `terminal` (for each of the
  4,095 nonempty coalitions, keyed by its players in increasing order such as `"0,3"`, the payoff of each of
  the twelve players as an exact fraction), `target_singletons` (the singleton law x*) and `target_payoff`
  (w* = M x*).
