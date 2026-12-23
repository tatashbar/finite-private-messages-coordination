# When Do Finitely Many Private Messages Suffice? Exact Implementation and Bounded Approximation in Coordination Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25105734 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25105735 .

The results of this text and of a second one are brought together in [How many private messages does coordination require? Finite Signal Structures, Sharp Alphabet Bounds, and Decidability](https://github.com/tatashbar/how-many-private-messages-coordination), DOI 10.5281/zenodo.25579458.

## What this is

A paper (`paper/finite_messages.pdf`, with its LaTeX source `paper/finite_messages.tex`) and the programs that
check its decision procedures and its examples, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer sends private, correlated messages to the players of a binary-action supermodular game and wants a
given joint law of states and actions to arise in the smallest equilibrium. Three questions can have different
answers for the same target: can it be produced exactly by a finite signal structure; can it be approximated
arbitrarily well with one fixed number of messages per player; or only with a number of messages that grows as
the error shrinks? Morris, Oyama and Takahashi (2024) characterize the closure of the implementable laws under a
dominance-state assumption. The paper asks how to decide all three questions for a given finite game, also when
no state makes adoption dominant for everyone.

## What is in the paper

1. Transport representation (Sections 4 and 5, Lemma 1). A finite signal structure is the same thing as a
   sequence of batches that move probability mass over the subsets of players who have adopted. An activation is
   strict only if the gain is positive within the batch of the same player; a positive gain of another player
   does not count. Lemma 1 says when such a transport exists, by a state equation and two support tests.
2. Bounded approximation (Lemma 2). A target can be approximated with one fixed number of messages if and only if
   a weak transport for it can be run alongside a strict transport of some other law with the same sequence of
   actors.
3. Decision (Theorem 1). Membership in each of the three sets is decided in time polynomial in the size of the
   explicit payoff table (|Theta| n 2^(n-1) entries), the prior and the target; the same holds over a rational
   polytope of laws. The closure is one projected polytope. No common dominance state is needed.
4. Optimal values (Proposition 1). For a linear objective the tests decide whether the best value is attained
   by a finite scheme, approached with one fixed number of messages, or approached only with growing alphabets.
5. Uniform rate (Theorem 2). In a fixed game every law in the closure is within eps of an implementable law that
   uses at most C/eps messages per player, without a dominance state.
6. Examples (Section 8), and exact targets of bit length O(B) in a fixed two-player game for which some player
   needs more than 2^(B-3) + 7/4 messages, while 2^(B-2) + 2 suffice (Proposition 2).

## What is known and is used as such

Morris, Oyama and Takahashi (2024) show, under a dominance-state assumption, that the closure is described by
consistency, obedience and sequential obedience (their Theorem 1); their Theorem A.1(2) gives exact
implementation when the target has positive all-high mass at the dominance state, and their Supplement B.2.7
shows that this mass cannot be dropped, with a three-state example of the same kind as the first example of
Section 8. Their Supplement B.2.6 relaxes the assumption to sequential dominance states and notes that players who
cannot be reached never adopt; B.2.5 treats uncountable type spaces with the iteration used in the paragraph on
measurable signals; Section 6.5 and B.2.4 discuss finite structures and leave open the smallest number of types.
The idea that a prefix and a suffix of positive support can finance small steps along an interpolated path comes
from continuous Petri nets (Fraca and Haddad 2015). That the first example of Section 8 lies in the closure, and
that the rate C/eps cannot be improved, are taken from the companion paper (Atashbar 2026, How Many Private
Messages Does Coordination Require?). Polynomial-time linear programming is Khachiyan's (1979). What the paper adds
is the representation by transports over subsets of adopters, the same-player rule, the synchronized test for
bounded approximation, the polynomial-time decisions without a dominance state, and Proposition 2.

## Limits

- Binary actions, supermodular and finite games, finitely many messages.
- The payoff table is given explicitly, so the running time is polynomial in a table whose size grows as 2^n in
  the number of players.
- The tests decide membership; they do not compute the least alphabet at a prescribed cap, and an accepted target
  may need a very large scheme (Proposition 2).
- The polynomial running time is proved, not measured: the programs use a simplex method in exact arithmetic.
- The machine checks used games with two or three players; the exhaustive search over schemes covered two
  players and at most three labels per player.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library and exact rational arithmetic. Run every command
from the folder `code/`:

- `python3 -I decide_implementation.py` (about 10 minutes): the three tests of the paper (rays, maximal supports,
  sponsor rule, pruning, two copies, restricted system) on the six targets of Section 8.
- `python3 -I check_decisions_independently.py` (about 1 minute): a second program with a different criterion,
  which is not a result of the paper (only players who can ever adopt; one-copy tests with and without the
  sponsor rule; the state equation with lower obedience), on four games of its own.
- `python3 -I fixtures_and_three_state_family.py` (about 5 minutes): the targets of the two programs above and
  the game of the companion paper for rho = 1/2, 1, 2, with the tests written again from the text
  (`three_tests.py`).
- `python3 -I section8_examples.py` (about 1 minute): the examples of Section 8.
- `python3 -I exponential_example.py 12 3` (about 1.5 minutes): path schemes for the targets of Proposition 2 up
  to B = 12, and the least number of labels for small B by exhaustive search.
- `random_comparison.py`, `compare_with_decide_implementation.py`, `compare_with_independent_checks.py` and
  `alternating_path_search.py`: comparisons on random games; their arguments and run times are in
  `code/README.md`.

`code/README.md` gives the command of each program, its run time and what it checks. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex finite_messages.tex` three times in `paper/`. The reference list is written out
in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the results and proofs were obtained mainly with Astra 6.2; Claude Fable 5.2 was used for separate checks and
corrections. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *When Do Finitely Many Private Messages Suffice? Exact Implementation and Bounded Approximation in Coordination Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25105734 (all versions); https://github.com/tatashbar/finite-private-messages-coordination.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
