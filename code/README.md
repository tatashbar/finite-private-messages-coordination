# Programs and outputs

Python 3 (tested with 3.11), standard library only, exact rational arithmetic (`fractions.Fraction`), no floating-point tolerances. Run from this folder. Each file in `outputs/` starts with the command line (`$ ...`) and ends with a line `# exit status ... ; run time ... s` added when it was saved. Run times are wall-clock times on a Windows 11 desktop, with several programs running at the same time.

## Programs

| program | what it checks | what it does not check |
|---|---|---|
| `decide_implementation.py` | Reference implementation of the three tests (exact, bounded approximation, unrestricted approximation): maximal-support pruning, forward/reverse support tests with same-player strict sponsors, and a two-copy test for the bounded set. Applied to the examples of Section 8. The expected verdicts are written into the program and asserted. | No polytope or optimal-face variant. Its small simplex is not a polynomial-time LP routine. |
| `check_decisions_independently.py` | Separate code using vertex enumeration on four small two-state fixtures. It also computes the smallest equilibrium of explicit message structures directly. | Its 'weak' and 'equation' modes are a one-copy weak support test and a state-equation test, with an extra filter on which players can ever adopt. These are not literally the bounded and unrestricted tests of the text. Its enumeration is exponential. |
| `exact_lp.py` | Exact two-phase simplex (Bland's rule) and a one-LP maximal-support routine. | |
| `three_tests.py` | The three tests written again from the text (Sections 4-6), independently of `decide_implementation.py`. | |
| `equilibrium.py` | Smallest equilibrium of an explicit finite joint law, from all-low with strict activation. | |
| `small_case_search.py` | Ground truth for two players and at most K labels per player. It enumerates active labels and activation orders and solves an exact LP for each. Gives exact implementability with K labels, and the closure of such laws (weak table plus strict table with the same order). | Larger alphabets. |
| `scheme_from_certificate.py` | Builds an explicit message structure from an accepted certificate (forward prefix, reverse prefix, interpolation blocks), then compares its smallest-equilibrium law with the target. | Skipped when more than 250 blocks would be needed. |
| `random_comparison.py` | Random two-player games with 2-3 states, and a random "coordination family". Compares the three tests with ground truth and with laws of random explicit schemes, and builds schemes from certificates. | |
| `alternating_path_search.py` | Exact LPs over alternating activation orders with many labels. For cases the K <= 3 search could not decide, it looks for an exact scheme, or for the least error of strict schemes. | |
| `compare_with_decide_implementation.py` | Verdicts of `decide_implementation.py` against `three_tests.py` on random cases. | |
| `compare_with_independent_checks.py` | Verdicts of `check_decisions_independently.py` against `three_tests.py` on random cases. | |
| `fixtures_and_three_state_family.py` | `three_tests.py` on all fixtures of both programs above, and on the three-state family with middle-state gain -1 against low and rho against high, for rho = 1/2, 1, 2. | |
| `exponential_example.py` | The example with targets of bit length O(B): it builds an explicit path scheme for B = 2..12 and computes its smallest equilibrium exactly. It compares the label count with the lower bound (4K-7)s > 1/2, and finds the brute-force minimum for B = 2, 3. | |
| `section8_examples.py` | The L/R/B path scheme (strict order, mass on the path), and brute force on the zero-gain and critical examples. | |

## Outputs

| output | command | run time | last line |
|---|---|---|---|
| decide_implementation.txt | `python3 -I decide_implementation.py` | 582 s | no dominant seed: all low yes yes yes |
| check_decisions_independently.txt | `python3 -I check_decisions_independently.py` | 48 s | Independent fixture check PASS |
| fixtures_and_three_state_family.txt | `python3 -I fixtures_and_three_state_family.py` | 292 s | fixtures differing: 0 |
| exponential_example.txt | `python3 -I exponential_example.py 12 3` | 85 s | B=3: E test yes; brute-force minimum labels per player: 3 |
| section8_examples.txt | `python3 -I section8_examples.py` | 43 s | time 10.6s |
| compare_with_decide_implementation_2states.txt | `python3 -I compare_with_decide_implementation.py 21 30 2` | 263 s | cases 30, differing 0 |
| compare_with_decide_implementation_3states.txt | `python3 -I compare_with_decide_implementation.py 22 12 3` | 841 s | cases 12, differing 0 |
| compare_with_independent_checks.txt | `python3 -I compare_with_independent_checks.py 31 9` | 39 s | differences: 0, 0, 0 |
| random_comparison_seed11..15.txt | `python3 -I random_comparison.py S 48 outputs/random_comparison_seedS.txt` (S = 11..15) | 328-886 s each | summary table; no flag |
| coordination_family_seed51..54.txt | `python3 -I random_comparison.py S 30 outputs/coordination_family_seedS.txt E` (S = 51..54) | 713-942 s each | summary table; 3 cases flagged "undecided with <= 3 labels" |
| alternating_path_search_seed52_case17.txt, _seed54_case17.txt, _seed54_case23.txt | `python3 -I alternating_path_search.py outputs/coordination_family_seedS.txt N 10` | 2-5 s | exact scheme found with 4, 5 and 4 labels |

The random-comparison files were written by the program under a temporary name, then saved under the name shown; the command shown reproduces them.

Results in brief:
- 360 random cases. No law known to be exactly implementable (through an explicit scheme or brute force) was rejected, and no bounded-alphabet law found by brute force was rejected. The three verdicts were always nested.
- 108 schemes built from certificates reproduced their targets exactly. The three cases the small search could not decide were settled by explicit exact schemes.
- `decide_implementation.py` and `three_tests.py` agree on 42 of 42 cases.
