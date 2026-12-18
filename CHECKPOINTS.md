# Research checkpoints

The [source journal](Kolakoski_Continuation/README.md) is the extracted 14 December archive. The [continuation](Kolakoski_Continuation/research_2026-12-15/README.md) contains the research since then. Proofs are offered for review. The ordinary half-density conjecture for the classical sequence is still open. Times below are UTC. The [claims table](Kolakoski_Continuation/research_2026-12-15/claims.tsv) distinguishes proposed theorems, conditional tests and finite results. Use the Markdown sources for updates between PDF editions.

## 18 December 2026, 00:50 UTC

This is the final checkpoint for this session on the public branch `research/continuation-2026-12`. The [previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/d0189c31f213a105445eb3b0c4397fd418a84483) was verified with Git and the GitHub API. **The ordinary half-density problem remains open.**

### Exact interval lengths through 133

The [proposed computer-assisted proof](Kolakoski_Continuation/research_2026-12-15/recurrence.md) gives the shortest interval guaranteed to contain every smooth word of a given length. The answers agree for the classical Kolakoski word, its tail starting with two twos and the bound uniform over all smooth rows.

| Word length | Smooth words | Shortest guaranteed interval |
|---:|---:|---:|
| 58 | 3,434 | 105,557 |
| 88 | 10,174 | 345,559 |
| 133 | 30,266 | 1,104,098 |

For example, some interval of 1,104,097 digits in the classical sequence misses a word of length 133. The [table](Kolakoski_Continuation/research_2026-12-15/data/recurrence.csv) covers every length from 1 to 133 in 27 ranges. The [verifier](Kolakoski_Continuation/research_2026-12-15/verify_recurrence.py) checks the bounds at each length in extended mode and reconstructs the lower witnesses from actual digits. A second [traversal](Kolakoski_Continuation/research_2026-12-15/walk_blocks.cpp) agrees with the earlier padded counts at six through ten bits. The [gap calculation](Kolakoski_Continuation/research_2026-12-15/key_gaps.cpp) checks seven letters on each side of a cut. The six-letter check gives the same gaps at six through ten bits. Finiteness at all lengths remains open.

### Other completed work

* For every prescribed column the [information bounds](Kolakoski_Continuation/research_2026-12-15/walk_limits.md) are now **0.53430 to 0.53517 bits per step**. Two traversals agree on all 56 rounds at height 26. The ordered calculation gives the new bounds after 64 rounds at height 27 on 134,217,728 states. See the [integer rows](Kolakoski_Continuation/research_2026-12-15/data/walk_dual.csv) and the [corresponding exponents](Kolakoski_Continuation/research_2026-12-15/walk_offsets.md).
* The [ordinary substring comparisons](Kolakoski_Continuation/research_2026-12-15/plain_substrings.md) and [joint stopping counts](Kolakoski_Continuation/research_2026-12-15/stopping_counts.md) now include all 15,251,194,969,974 starts at depth 27. The [two-count measurements](Kolakoski_Continuation/research_2026-12-15/two_measurements.md) reach 45,753,584,909,922 starts at depth 28. These finite observations leave the required asymptotic bounds open.
* At prefix parameter 34 the [forward scan](Kolakoski_Continuation/research_2026-12-15/coverage.md#6-forward-census-at-the-next-prefix) found 1,060,110 missing height-32 keys and 64 phases lacking both seeds. Every lower key is covered. The [check](Kolakoski_Continuation/research_2026-12-15/verify_missing34.py) reconstructs the second-child sources. Finding the first missing word still requires additional work.
* See the [illustrated recurrence notes](Kolakoski_Continuation/research_2026-12-15/reading/reach.pdf), [80-page report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) and [1,220-page collection](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf). The [offline index](Kolakoski_Continuation/research_2026-12-15/reading/index.html) covers 384 notes. The [reproduction guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) contains build instructions, checks and commands for the large computations.

### Unfinished investigations and restart points

The outstanding computations were paused before publication. Only completed groups enter the tables. Process memory is local to the original environment. The following restart points use the published programs and saved data. Regenerate a partially completed pass in a fresh output file.

| Investigation | Last complete result and next work |
|---|---|
| Half-density and word frequencies | Study whether a linear global count at a single height suffices. The [ordinary and shifted length scans](Kolakoski_Continuation/research_2026-12-15/relative_lengths.md) reach 27. Repeat `relative_lengths 28` with and without `--shifted`. Continue the intermediate-length, two-height and upper-parent tail tests. |
| Finite samples | Joint counts, ordinary substrings and stopped blocks reach 27. Resume with `joint_stops 28 28`, `plain_blocks 9 28 1` and `block_stops 9 28`. The joint scan completed its first ordinary pass at 28. |
| Phase searches | The [partial results](Kolakoski_Continuation/research_2026-12-15/walk_padded.md#4-partial-counts-for-the-next-tests) and [replay instructions](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md#partial-target-groups) cover 11 of 16 ten-color groups and 15 of 32 eleven-bit padded groups. Continue at low values 88 and 120, respectively. The collision census ends at 14. Repeat `walk_matches 15`. Existence of a single information rate in the classical sequence remains open. |
| Aligned addresses | [Depth 33](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) covers 9,438,807,937,117,878 sites through job 445097. Resume with `--after-even` at job 445098, next block 109634459, through job 524288 exclusive. |
| Factors and coverage | The reverse height-32 scan last reported 36,509,319,168 driver letters. Repeat it and compare against the saved forward file. Resume `factor_scores 35 38 --forward` and compare both directions. Keep the parity, rectangle and depth-33 moment checks open. |
| Returns and language | The height-24 triple search covers lags 1026 through 1536 in the unfinished run. The four-return search covers spans 1554 through 2280. Follow the guide for both. Continue spacing through lag 8192, paired changes through one million, and both length trees at generation 32. |
| Index and verification | Preserve the four-pass directory for the next lift. The full extended replay of an earlier snapshot was paused at the appearance check. Targeted checks on the revised data passed. A fresh full replay uses `python3 -B check.py --extended` in the research directory. |

## 18 December 2026, 00:10

The [preceding checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/91d647b72b4057e410507579e7d5d5bad32205b0) was verified on the public branch `research/continuation-2026-12` using both Git and the GitHub API. The ordinary half-density question remains open.

**Every interval, every smooth row**

Every interval of **1,694,146 digits** contains all **30,266** smooth words of length **133**. This includes every interval of the classical Kolakoski word. The sufficient interval sizes for lengths 88 and 58 improve to 501,940 and 148,697. See the [short illustrated collection](Kolakoski_Continuation/research_2026-12-15/reading/reach.pdf) and the [proof](Kolakoski_Continuation/research_2026-12-15/walk_padded.md).

* A third possible move, just to the right of a run start, fills the available interval if omitted on the final step. For a digit with nine colors, 21 moves leave 6,624 missing input and target pairs. With 22 moves, all 2,147,483,648 inputs reach all 1,024 targets. The original two moves first succeed at 25. The [tables](Kolakoski_Continuation/research_2026-12-15/data/walk_padded.csv) and [two-move comparison](Kolakoski_Continuation/research_2026-12-15/data/walk_key_parts10.csv) include witnesses. An [eightfold symmetry](Kolakoski_Continuation/research_2026-12-15/walk_eight.cpp) reduces the search. A [separate check](Kolakoski_Continuation/research_2026-12-15/verify_walk_eight.py) expands the digits literally for small cases and the reported witnesses.
* The [length calculation](Kolakoski_Continuation/research_2026-12-15/padded_extrema.md) gives the maxima 2,541,343, 3,812,152 and 5,718,308 at heights 32, 33 and 34. Two searches split the expansions at different heights and give the same results, with four maximizing inputs at each height. The [checks](Kolakoski_Continuation/research_2026-12-15/verify_padded.py) compare earlier heights with the full distributions and expand the witnesses.

**How much of a walk can be learned from its endpoint?**

For any prescribed starting list of colors, including any column in W, the lower and upper information rates for the fair two-move walk are both between **0.53420 and 0.53527 bits per move**, almost surely. The [proof](Kolakoski_Continuation/research_2026-12-15/walk_limits.md) controls the information lost about the first move and bounds successive conditional means. The [integer certificates](Kolakoski_Continuation/research_2026-12-15/data/walk_dual.csv) use 32 rounds on all 67,108,864 states of length 26. Two enumeration orders agree in all 32 rows, including the extremizing inputs. The [replay](Kolakoski_Continuation/research_2026-12-15/verify_walk_limits.py) also tests smaller instances with a separate implementation. Convergence to a single rate in W is open.

* For every limiting distribution of endpoint rays, [relative mass on either side of a typical mark](Kolakoski_Continuation/research_2026-12-15/walk_offsets.md) has lower and upper growth exponents between 0.9131 and 0.9151.
* The [stationary entropy calculation](Kolakoski_Continuation/research_2026-12-15/walk_stationary.md) describes the growth of allowed lists. A [conditional law for future colors](Kolakoski_Continuation/research_2026-12-15/walk_conditional.md) implies that horizontal ergodicity under a stationary law forces the color entropy to be zero or one. Neither alternative is assumed for the classical word.
* The [report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) presents these calculations on pages 71 and 73. The [collected notes](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf) have 1,216 pages with [383 indexed papers](Kolakoski_Continuation/research_2026-12-15/reading/index.html). The [reproduction guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) includes the new algorithms.

**Investigations in progress**

| Subject | Current status |
|---|---|
| Ordinary frequencies | Test whether a bound at just one height suffices for ordinary digit and word frequencies. Continue intermediate lengths, two-height localization and upper-parent tails. The ordinary and shifted length scans to 28 are active, with results through 27 saved. |
| Phases and coverage | Compare two orders of the 56-round calculation, extend the color-only test to ten and the interval test to eleven, continue the collision census to 15, and study uniqueness, entropy and recurrence beyond the finite checks. |
| Index and checks | Keep the four-pass directory and its anchors for a further lift when memory permits. The extended replay continues on an immutable snapshot. |
| Aligned addresses | The [depth-33 table](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) covers 9,265,086,609,701,112 sites through job 436905. The next 8,192 jobs are running. Target 524288 exclusive. |
| Factors and coverage | Continue the forward `35 38 --forward` scan, planned reverse replay, both coverage passes, parity comparisons, ordinary substring tests, stopped blocks, joint stopping counts, rectangles through 22 and depth-33 moments. |
| Returns and full language | Continue the height-24 four-return and triple counts, spacing through lag 8,192, paired changes through a million and both length trees through generation 32. |

## 17 December 2026, 23:22

The [previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/0d6a6974644ab40ae3ef0b74f7ec74d6a5ed990f) was verified on the public branch `research/continuation-2026-12` by matching the Git and GitHub references. The ordinary half-density problem is open.

**Uniform bounds for short words**

Every interval of **1,694,146 digits** in any smooth row contains **all 10,174 smooth words of length 88**. Every interval of 501,940 digits contains all 3,434 of length 58. This applies to K and W at every starting position. These are sufficient lengths. The separate question of the shortest prefix containing every word through a million digits is treated in the [first appearance study](Kolakoski_Continuation/research_2026-12-15/appearance.md).

* The [reachability proof](Kolakoski_Continuation/research_2026-12-15/walk_language.md) shows that minimality of the full smooth shift is equivalent to this test for all k. At some time depending on k, every input must be able to reach all possible lists of k remaining colors by walking on either side of run boundaries. A second test asks for the endpoint letter and k minus one colors. In the finite cases it can save a level. The infinite assertions are open.
* For k equal to nine the [color](Kolakoski_Continuation/research_2026-12-15/data/walk_parts9.csv) and [letter with colors](Kolakoski_Continuation/research_2026-12-15/data/walk_key_parts9.csv) tests first succeed after 23 moves. One move earlier there are 40 and 64 omitted ordered pairs respectively. The [C++ enumeration](Kolakoski_Continuation/research_2026-12-15/walk_reach.cpp) uses intersections of sets of omissions. The [literal check](Kolakoski_Continuation/research_2026-12-15/verify_walk_reach.py) reconstructs the output words and positions, including every input through k equal to four and every reported witness. It checks the interval calculations and smooth word counts independently of the phase permutations.
* A [proposed characterization](Kolakoski_Continuation/research_2026-12-15/walk_entrance.md) identifies all limits of the laws at walk endpoints with the families of probability distributions on lists compatible under one fair step. Given an endpoint ray, a common rule samples the past. The horizontal translation ratios and the support conditions characterize exactly the endpoint laws. Uniqueness of the time-stationary list law alone would suffice for all smooth words to occur infinitely often in W.
* The separate [collision census](Kolakoski_Continuation/research_2026-12-15/data/walk_matches.csv) now covers all 268,435,456 starting lists for 14 moves with 14 remaining colors. The 4,209,563,966,704 ordered matches at distinct sites give a probability with 14th root about 0.49844. The [ergodicity tests](Kolakoski_Continuation/research_2026-12-15/walk_matches.md) need estimates along an unbounded sequence.

**Digit access and checks**

* The [four-pass directory](Kolakoski_Continuation/research_2026-12-15/data/word_index_four.bin) provides 159,402,716,181,288,305 digits of W and prefix sums through length 106,268,517,595,804,416. For K add one to each limit. The [audit](Kolakoski_Continuation/research_2026-12-15/long_index.md) replayed 210 queries, including comparisons with the shorter directory, the lifts, endpoints and sampled run equations. Its SHA-256 is `56954bee0d157318490a914efdf20bf7486b735ebbe18a0d976edec6bc6b2573`.
* The [offline explorer](Kolakoski_Continuation/research_2026-12-15/reading/explorer.html) now carries the four passes in a shorter form. The [reader check](Kolakoski_Continuation/research_2026-12-15/reading/verify_explorer.cjs) recovered the binary data byte for byte. A separate [packing formula](Kolakoski_Continuation/research_2026-12-15/three_flips.md) stores eight tile orientations in one 64-bit dictionary entry. All keys were compared through height 20 and samples checked through 29.
* The updated [report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) includes the coverage result on page 71 and the count at a hundred quadrillion digits on page 72. The [collected notes](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf) have 1,199 pages. The [index](Kolakoski_Continuation/research_2026-12-15/reading/index.html) covers 377 papers. The [reproduction guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) includes the new tests.

**Investigations in progress**

| Subject | Current status |
|---|---|
| Ordinary frequencies | Continue the global criterion, intermediate tile lengths, two-height localization, upper-parent tails and transfer to digit and word frequencies. The ordinary and shifted length scans to 28 are active. Results through 27 are saved. |
| Phases and coverage | Continue the collision census to 15, the reachability calculations to ten colors, and the questions of stationary list entropy, uniqueness and recurrence. An eightfold symmetry is being tested on the larger search. |
| Index and verification | Check the compact dictionary at larger heights before a further lift. Retain the raw anchors. Extended verification is running on the preceding immutable snapshot. |
| Aligned addresses | The [depth-33 table](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) covers 9,265,086,609,701,112 sites through job 436905. The new segment starts at 436906. The target is 524288 exclusive. |
| Factors and coverage | The forward `35 38 --forward` factor scan, planned reverse replay, both coverage passes, parity comparisons, ordinary substring tests, stopped blocks, joint stopping counts, rectangles through 22 and depth-33 moments remain active. |
| Returns and full language | Continue the height-24 four-return and triple counts, spacing through lag 8,192, paired changes through a million and both length trees through generation 32. |

## 17 December 2026, 22:41

The [previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/617681eb5c420d58b6a8a7c65f7ab521e618b27d) was verified by Git and the GitHub reference on the public branch `research/continuation-2026-12`. The classical half-density problem remains open.

**Four exact prefix counts**

At exactly 100,000,000,000,000,000 digits the classical sequence K has **50,000,000,022,520,652 twos** and **49,999,999,977,479,348 ones**. The excess of twos is 45,041,304. Deleting the leading 1 and taking the same length of W gives an excess of 45,041,306. These are finite observations.

* The [calculation](Kolakoski_Continuation/research_2026-12-15/high_samples.md) also covers twice the 34th and 35th powers of three and the 56th power of two. The [table](Kolakoski_Continuation/research_2026-12-15/data/high_samples.csv) gives the sums, excesses and surrounding strings.
* The [standalone replay](Kolakoski_Continuation/research_2026-12-15/high_samples.cpp) reproduced all four counts using three dictionary heights, 20 through 22. It uses the same [absolute cuts](Kolakoski_Continuation/research_2026-12-15/data/high_anchors.csv) as the large calculation. It generates its own driver from the run equation and checks both ends of each interval, the intervening colors, and a 33-digit window. All selected cuts and their images matched the raw files. The [query check](Kolakoski_Continuation/research_2026-12-15/verify_high_samples.py) agreed for both K and W.

**Four papers on phases, proposed for review**

* The [invariant events](Kolakoski_Continuation/research_2026-12-15/walk_tail.md) of the random walk law equal those determined by increasingly remote observations of the starting phase list and the past. The information per output color that survives in the limit is either zero or at least three fifths of a bit. The zero case is equivalent to horizontal ergodicity. If the law is nonergodic, the [odd phase graph gaps](Kolakoski_Continuation/research_2026-12-15/walk_energy.md) at exponentially growing ranks have summable maxima over dyadic bands.
* At a [canonical site](Kolakoski_Continuation/research_2026-12-15/walk_typical.md) the log path count from the largest possible ancestor grows at a rate between 0.24812995 and 0.24855260 nats per step. Two integer calculations using [column products](Kolakoski_Continuation/research_2026-12-15/data/walk_columns.csv) and [row products](Kolakoski_Continuation/research_2026-12-15/data/walk_typical.csv) agree on all finite increments through 21 trits of earlier history. The [upper estimate](Kolakoski_Continuation/research_2026-12-15/data/walk_majorant.csv) covers 387,420,489 blocks at depth 18.
* For two paths through the same random column, count [matches at distinct sites](Kolakoski_Continuation/research_2026-12-15/walk_matches.md) of the next n colors after n steps. A lower limit of the nth roots of these probabilities at most 0.7002 would prove horizontal ergodicity of both the canonical and random walk laws. A bound of 0.75785 would suffice for the walk law alone. At 13 steps the [census](Kolakoski_Continuation/research_2026-12-15/data/walk_matches.csv) covers all 67,108,864 initial lists and gives a root of about 0.49794. An [independent computation](Kolakoski_Continuation/research_2026-12-15/verify_walk_matches.py) checks every list through seven steps. The asymptotic bounds remain open.
* The [short edition](Kolakoski_Continuation/research_2026-12-15/reading/rates.pdf) has 14 pages. The [report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) has 78, with the new results on pages 69–71. The [collected notes](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf) have 1,189 pages, with 374 notes and 3,710 checked local links. The [instructions](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) include both local replays and full recomputation commands. The extended checks of the [earlier snapshot](https://github.com/mingweiw/Kolakoski-4/commit/d6576999c3ceed5e59687a7a190a930db513610c) completed successfully in 268 minutes.

**Investigations in progress**

All earlier investigations are preserved. The large scans below continue separately from these completed calculations.

| Subject | Current status |
|---|---|
| Index and direct counts | The third and fourth lifts reached 159,402,716,181,288,305 digits. The packed directory has 2,681,902 main and 30,109 driver records. The general replay has matched 39 queries in the earlier reader and the saved lifts. Its remaining expansion and boundary checks are running. Retain the four-pass directory until that audit finishes. Its SHA-256 is `56954bee0d157318490a914efdf20bf7486b735ebbe18a0d976edec6bc6b2573`. |
| Phase lists | Continue the census to depth 14, investigate upper bounds for repeated phases and how much information can survive. Determine whether endpoint laws are unique in fixed columns. |
| Ordinary frequencies | Continue the global match criterion, control of intermediate tile lengths, upper-parent tails, two-height localization, and the transfer to digit and word frequencies for W. Both ordinary and shifted tile scans to 28 are running. The saved tables extend through 27. |
| Aligned addresses | The [depth-33 table](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) covers 9,091,365,368,377,788 sites through job 428713. The next segment is 428714 through 436905, with a final target of 524288 exclusive. |
| Factors and coverage | Forward factor scan with arguments `35 38 --forward`, planned reverse replay, both coverage passes, parity comparisons, ordinary substring tests, stopped blocks, joint stopping counts, rectangles through 22 and depth-33 moments remain active. |
| Returns and full language | Continue the height-24 four-return and triple counts, spacing through lag 8,192, paired changes through a million, and both length trees through generation 32. |

## 17 December 2026, 21:59

The [previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/b8bb8dbfd68ce536fe8b265df21b732bccbddcd0) was verified by Git and the GitHub reference on the public branch `research/continuation-2026-12`. The ordinary half-density problem remains open. The [seven papers on the boundary walk](Kolakoski_Continuation/research_2026-12-15/reading/walk.pdf) contain proposed proofs for review.

**A shift rule that holds with prescribed colors**

* [Every limiting law of endpoints](Kolakoski_Continuation/research_2026-12-15/walk_fixed.md) of the fair boundary walk in the prescribed word has the same local probability ratios under horizontal shifts. For example moving the mark one site right takes digit 2 and trits 100202 to digit 1 and trits 200202. It multiplies probability by two thirds even after fixing the same higher trits. The rule does not require uniqueness of the limiting law. The sums of the shift densities diverge and grow strictly sublinearly on the logarithmic scale.
* The proof counts all paths with six matrices. A four-trit string forces all possible routes through one ancestor. The [enumeration](Kolakoski_Continuation/research_2026-12-15/data/walk_fixed.csv) at depth 14 checks 98,304 inputs. For each one at least five of the 16,384 paths force the reset regardless of later choices. A [second calculation](Kolakoski_Continuation/research_2026-12-15/verify_walk_fixed.py) reproduced those counts by concatenating bit sets and checked the matrix formula on 118,098 individual counts. At depth 17 the minimum is 620 among 131,072 paths, over 786,432 inputs.

**A comparison model with independently fair integration colors**

* The [hidden Markov description](Kolakoski_Continuation/research_2026-12-15/walk_law.md) uses exactly six states. A rank test proves minimality and rules out finite memory even though seeing 0202 resets the state. Integration of literal strings verified all 6,560 address probabilities through depth seven. Two complete evaluations of the [integer entropy table](Kolakoski_Continuation/research_2026-12-15/data/walk_entropy.csv) agreed through length 20, with 3,486,784,401 trit words at the last length.
* With the colors known, the [information in the endpoint](Kolakoski_Continuation/research_2026-12-15/walk_information.md) has a limiting rate between 0.3706459 and 0.3706536 nats per step, or about 0.535 bits. The proof gives exponentially small probabilities of fixed proportional deviations and a central limit theorem under joint sampling.
* [Coincidence probabilities](Kolakoski_Continuation/research_2026-12-15/walk_pressure.md) of s independent walks in the same random column use a matrix with s squared states. For two paths the probability has exponential factor about 0.708635. The [integer bounds](Kolakoski_Continuation/research_2026-12-15/data/walk_moments.csv) cover 2 to 24 walks, with direct checks of every color list through ten steps. The limiting log power sum per step is analytic for every real nonnegative order.
* In the [random law](Kolakoski_Continuation/research_2026-12-15/walk_shift.md), the prefix dimension and the growth exponent of the density sums are respectively h/u and (h − log 2)/u for the trit entropy rate h and fair expansion speed u. The [shift calculator](Kolakoski_Continuation/research_2026-12-15/verify_walk_shift.py) checked 114,004 directed moves in all 59,048 addresses through depth nine. The numerical rates for the random law have not been proved for walks in the classical sequence.
* The short edition has 26 pages. The [report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) has 75, with the new results on pages 66–68. The [collected notes](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf) have 1,174 pages. The index check covered 369 notes in 13 parts and 3,631 local links. The [instructions](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) include the two shift examples and commands to regenerate the tables.

**Investigations in progress**

All previous investigations are preserved. Only completed rows are included in the published tables.

| Subject | Current status |
|---|---|
| Fixed columns | Determine whether endpoint limits are unique and whether the entropy rate can be identified from the observed path. Investigate the averaging operator on parity lists and its connection with phase graph energies. The same local ratios need not by themselves imply equality of probability laws. |
| Ordinary frequencies | Continue the single global match count, intermediate tile lengths, upper-parent tails, two-height localization and transfer to ordinary digit and word frequencies. |
| Tile measurements | Both scans through 28 are running. The [ordinary](Kolakoski_Continuation/research_2026-12-15/data/relative_lengths.csv) and [shifted](Kolakoski_Continuation/research_2026-12-15/data/relative_shifted.csv) tables are certified through 27. Ordinary substring tests, stopped blocks, joint stopping counts, rectangles through 22, parity replay and depth-33 moments continue. |
| Aligned addresses | The [depth-33 table](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) is verified through job 420521. The next segment covers 420522 through 428713, with 7,000 jobs completed inside that segment. The target remains 524288 exclusive. |
| Factors and coverage | The forward factor scan with arguments `35 38 --forward` continues. Check earlier rows and perform a reverse comparison with the first witnesses. Both coverage passes and the lifted index remain in progress. |
| Returns and full language | Continue unrestricted four-return counts at height 24, triple replay, spacing to lag 8,192, paired changes to one million, both length trees through generation 32, endpoint laws and the extended replay of the earlier snapshot. |

## 17 December 2026, 21:15

The [previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/54d23623120e1f8bb2e71ee2442e08ba53fbcb9b) was verified on the public branch `research/continuation-2026-12` using Git and the GitHub reference. The ordinary half-density question remains open. The proofs below are proposed for review.

**Fair digits along a walk and the bias of its endpoint**

* Starting at any positive site in W, toss a fair coin to choose the first site of the indicated run or the last site of the preceding run. This gives independent fair digits. The [first paper](Kolakoski_Continuation/research_2026-12-15/cut_walk.md) proves that the endpoint law has total variation distance tending to one exponentially fast from uniform sampling on the reachable sites, even with arbitrary finite starting distributions. In a different direction, conditioning on the endpoint usually makes the most recent steps independent of the choice of prior. A uniformly positive fraction of the paths force passage through a common earlier site.
* At step 42 from 1, the [census](Kolakoski_Continuation/research_2026-12-15/data/cut_walk.csv) covers all 4,398,046,511,104 paths and 48,864,152 sites. The 9,750,479 sites with more paths than average receive 81.9013% of all paths. The [integer checks](Kolakoski_Continuation/research_2026-12-15/verify_cut_walk.py) include the four local inequalities in the proof. A separate replay recovered every weight from incoming edges.
* The [second paper](Kolakoski_Continuation/research_2026-12-15/walk_words.md) gives a test on just the digits starting at the endpoint. Its error tends to zero for both a walk and a long horizontal interval, with no relation needed between the growing observation length, walk time and interval length. Any limit law of the forward ray at a walk endpoint is singular to every shift-invariant law on smooth rows. The number of paths between two given indices in h steps is bounded by Fibonacci number h+1. This is sharp with free choices of integration colors.
* At height 42 the [forward test](Kolakoski_Continuation/research_2026-12-15/data/walk_words.csv) passes on 20.43% of reachable sites and 78.13% of paths. The [full-language enumeration](Kolakoski_Continuation/research_2026-12-15/data/walk_all.csv) includes 258,280,326 shortest strings at height 17. A [literal reader](Kolakoski_Continuation/research_2026-12-15/verify_walk_words.py) verified all 59,048 strings through height nine against propagation on entire tiles and checked 840 cases of the Fibonacci induction.
* The [phase experiment](Kolakoski_Continuation/research_2026-12-15/data/walk_phases.csv) uses every input list through 25 bits, including lists whose realization in W is unknown. At step 23 the absolute deviation of the probability of even S(i) at the endpoint i from one half is at most 377804 / 16777216. The [checker](Kolakoski_Continuation/research_2026-12-15/verify_walk_phases.py) used literal integrations through input length 13 and compared 5,184 sums with walks from the first 64 positive sites. See the [guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) for encoding and commands.
* The [shifted cuts](Kolakoski_Continuation/research_2026-12-15/data/relative_shifted.csv) now have 377 rows through N = 27, including all earlier rows unchanged. At the last depth there are 15,251,194,943,787 retained sites. The mean and peak ratios to the observed tile mean, sampling a retained site and a height, were 1.165752 and 1.801247. The uncapped match count on the entire sample averaged 2.000065 with maximum 11.
* The [walk papers](Kolakoski_Continuation/research_2026-12-15/reading/walk.pdf) have ten pages. The [illustrated report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) has 72 and the [collected notes](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf) have 1,158. The index check verified 364 notes in 13 parts and 3,570 local links.

**Investigations in progress**

All earlier lines remain open. The computations below are preserved separately from the completed tables.

| Subject | Status and next checks |
|---|---|
| Walk | Study the limiting law of parity lists along a fair walk. The measured decay is finite. Compare the resulting averaging operator with the phase graphs and look for a transfer to ordinary sampling of a single digit. |
| Density | Continue the single global count test, intermediate tile lengths, long parents, localization at two heights and the ordinary word frequency problem. The walk results rule out one direct comparison of measures. They do not settle the mean digit. |
| Tile measurements | The ordinary depth-28 replay matched the prior table through 27. Both conventions are now running through 28. Preserve the ordinary substring tests, stopped blocks, joint stopping counts, rectangles through 22, parity replay and depth-33 moments. |
| Aligned addresses | The [depth-33 table](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) is verified through job 420521 and covers 8,917,645,504,549,536 sites. Jobs 420522 through 428713 are in progress. Continue with `--after-even` up to job 524288 exclusive. |
| Factors and coverage | Continue `35 38 --forward`, compare earlier rows and reverse traversal, and verify first witnesses. Both coverage passes and the lifted index are still running. |
| Returns | Continue the unrestricted height-24 four-return search, triple replay and spacing calculations to lag 8,192. |
| Full language | Continue paired changes through one million, both length trees through generation 32, endpoint laws, and the extended replay of the earlier archive. |

## 17 December 2026, 20:34

[Previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/b1bf8f150f3f2498c31e14aa09e10f6f7555fcd1) verified through Git and GitHub on `research/continuation-2026-12`. The ordinary half-density problem remains open. The new arguments are proposed for review.

**A global count and the length of a typical tile**

* The [length test](Kolakoski_Continuation/research_2026-12-15/relative_lengths.md) needs only one comparison of forward strings per start. Use either an ordinary length calibrated by iterated prefix sums or a capped stopping word. At a uniform site count matching starts among the first 2·3^N sites. At a second, independently uniform height h between 1 and N, divide the containing tile length by the observed mean length at h in the complete part of the sample. Tightness of the match count divided by N and of this length ratio would imply ordinary half-density. Neither asymptotic estimate is proved here.
* The argument also works for a full stopping word with no cap if the length comparison uses (3/2)^h. More generally one may use a quantile over growing sets of heights, choose comparison intervals separately at every site and combine several upper heights. A maximal inequality controls all the upper comparisons at once. The [reading edition](Kolakoski_Continuation/research_2026-12-15/reading/count.pdf) includes the proof as paper four.
* The [ordinary cut table](Kolakoski_Continuation/research_2026-12-15/data/relative_lengths.csv) has 377 rows through N = 27. At that depth 2,387,354,727,140 of 411,782,263,762,536 pairs of a retained site and a height exceed twice the mean. The peak ratio was 2.049353. The earlier [sums of squares](Kolakoski_Continuation/research_2026-12-15/data/moments31.csv) give a mean ratio of 1.27470556 at N = 31. They give no peak at that depth.
* The [shifted cuts](Kolakoski_Continuation/research_2026-12-15/data/relative_shifted.csv) start at site one. The 324 rows through N = 25 agree with the top cut counts and omitted tails from the [stopping census](Kolakoski_Continuation/research_2026-12-15/data/stopping_counts.csv). At N = 25, over 1,694,577,212,167 retained sites and 25 heights, the mean and peak ratios to the observed mean were 1.165376 and 1.801111. The uncapped match count across all starts averaged 2.000024 with maximum 10.
* The [first checker](Kolakoski_Continuation/research_2026-12-15/verify_relative_lengths.py) verified 6,551 literal stopping endpoints. Through depth nine it checked the joint distributions of a lower tile type and the full vector of upper lengths, covering 63,120 shifted and 26,324 ordinary combinations. The maximal inequality passed 806 threshold cases. The [second checker](Kolakoski_Continuation/research_2026-12-15/verify_shifted_cuts.py) rebuilt 3,155,134 shifted and 3,155,377 ordinary keys at literal cuts through depth 12. The [guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) gives the commands.
* The [report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) now has 70 pages. The [collected papers](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf) have 1,149 pages. The index check verified 362 notes in 13 parts and 3,542 local links.

**Investigations in progress**

All earlier investigations remain open. The finite checks above establish no growth bounds.

| Subject | Status and next checks |
|---|---|
| Density | Seek a direct bound on repetitions in the classical word. Can a linear upper bound in probability suffice on its own? Study the simultaneous occurrence of long intermediate tiles and a short parent. Keep the uncapped and ordinary reading problems distinct and continue work on general word frequencies. |
| Tile measurements | The lower-memory ordinary scan is extending the table to 28. The shifted extension to 27 has started. Compare every overlapping row in both runs. Keep the two ordinary substring experiments, the stopped blocks, rectangles through 22, joint stops, parity replay and depth-33 moments active. |
| Aligned addresses | The [depth-33 table](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) is verified up to job 412330 exclusive. The next segment covers 412330 to 420522 exclusive. Continue with `--after-even` to 524288 exclusive. |
| Factors | The larger search `35 38 --forward` is under way. Reproduce the old rows, compare reverse traversal and check the first witnesses. |
| Coverage and returns | Continue the two coverage passes and the lifted index, the unrestricted height-24 four-return search, the further triple replay and the spacing calculation through lag 8,192. |
| Full language | Continue paired changes through one million, both length trees through generation 32, endpoint laws and the extended replay of the earlier archive. |

## 17 December 2026, 19:50

[Previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/ce9f62b4c3c7ed8a4a8093146be533bd674903bb) verified through Git and GitHub on `research/continuation-2026-12`. The ordinary half-density question remains open. The new proofs are for review.

**Two counts and fixed words**

* [A linear global threshold](Kolakoski_Continuation/research_2026-12-15/linear_counts.md) suffices for convergence to the canonical frequency of every fixed word if the local match count J and the global match count M divided by N are both tight. At a uniform site count matches among the first 2·3^N starts and within the aligned block of size 2·3^k, respectively using depths N and k = floor(N/3). Stopped readings and [calibrated ordinary strings](Kolakoski_Continuation/research_2026-12-15/plain_substrings.md) both work. The proof compares two lists of entering colors by resampling positions within a tile. The [extended checker](Kolakoski_Continuation/research_2026-12-15/verify_linear_counts.py) covered 347,480 list pairs and 6,045,084 outcomes with resampled positions per convention.
* [Exceptional ranges of scales](Kolakoski_Continuation/research_2026-12-15/likelihood_bands.md) gives a summable error bound with no growth assumptions. One can choose the comparison intervals separately for each site and allow a range of local depths. If J and M/(N(1+log N)) are tight, the dyadic bands of N containing even one error above a fixed tolerance have indices with finite reciprocal sum. This allows isolated exceptions. The [second checker](Kolakoski_Continuation/research_2026-12-15/verify_likelihood_bands.py) covered 32,767 interval families and 1,126,400 threshold cases. It also ran 24,057 telescoping tests per convention. The actual repetition bounds in both applications remain unproved.

**Computations**

* The [ordinary measurements](Kolakoski_Continuation/research_2026-12-15/data/plain_tests.csv) now reach N = 26 with 5,083,731,656,658 starts, 37,876 global digits and 25 local digits. The mean counts are 47.489069 and 36.104897, with maxima 133 and 85. The earlier rows were reproduced exactly. The [validation](Kolakoski_Continuation/research_2026-12-15/verify_plain_blocks.py) checked 96 histograms, 24 paired experiments and 3,199,218 local starts by direct comparison.
* The second traversal of the [factor search](Kolakoski_Continuation/research_2026-12-15/factor_scan.md) reproduced all 210 rows through 2^34 starts byte for byte. The optional compact rank table and integer comparison bounds gave identical rows in both directions for exponents 18, 20, 21, 22 and 26. The [guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) gives the commands.
* The [report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) has 69 pages and the [collected papers](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf) have 1,143 pages. The index check verified 361 papers in 13 parts and 3,518 local links.

**Investigations in progress**

Keep all earlier investigations open. The table records where to continue. A test on a finite prefix supplies no asymptotic bound.

| Subject | Status and next checks |
|---|---|
| Density | Seek bounds on observed counts. Investigate the logarithmic loss in the single-height test, the role of long subtiles inside a shorter normalized parent and the endpoint adjustment for ordinary readings. Continue checking the role of component dependence for general word frequencies. |
| Aligned addresses | The [depth-33 segments](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) now cover 101,563,187 blocks and 8,743,924,349,319,654 sites. The check with `python3 -B verify_aligned_jobs.py` passed. Resume at job 412330 with `--after-even` through 524288 exclusive. |
| Other classical counts | Continue the two block experiments through 28, ordinary tile counts at 28, rectangles through 22, joint stops, parity replay and depth-33 moments. The next factor traversal is `35 38 --forward` with both switches. Compare all old rows, check a second traversal and replay the witnesses. |
| Coverage and returns | Continue the two coverage passes and the lifted index. Retain the unrestricted search for four returns at height 24, the further triple replay and the spacing calculation through lag 8,192. |
| Full language | Continue paired changes through one million, both length trees through generation 32, the analysis of endpoint laws and the full extended replay from the earlier archive. |

## 17 December 2026, 19:14

[Previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/7dfc93cb2b82d85a1a7fdd2351ad9a881935e041) verified through Git and GitHub on `research/continuation-2026-12`. These are proposed proofs and finite calculations. The classical density question remains open.

**Ordinary digits and word frequencies**

* [A local likelihood test](Kolakoski_Continuation/research_2026-12-15/local_likelihood.md) removes the logarithm of the global cutoff B from the two-count condition. Measure multiplicities globally at depth N and within the chosen site's block at depth k = floor(N/3). If the counts exceed B or A, respectively, with vanishing probability and B(m+1)(1+log A) = o(N), the word distributions converge in total variation at lengths o((3/2)^m). The stopped readings can be uncapped. When the local count is tight, a global count divided by N tending to zero in probability suffices for every fixed word. Both ordinary readings also work if their lengths are calibrated by prefix sums. The [checker](Kolakoski_Continuation/research_2026-12-15/verify_local_likelihood.py) tested 338,520 pairs of list prefixes and 39,804 slot comparisons for each integration convention.
* [One count at a random height](Kolakoski_Continuation/research_2026-12-15/band_counts.md) gives a second way to weaken the required bounds. Choose uniformly from any growing set of heights between one and N. Tightness of the normalized count divided by the number of heights suffices for half-density. A summable energy estimate also controls exceptional sizes when testing just height N. On 20,920,706,406 starts at N = 21, the [exact means](Kolakoski_Continuation/research_2026-12-15/data/band_counts.csv) over heights 11–21 are approximately 1.136449 globally after normalization and 1.999481 within aligned blocks. The [finite tests](Kolakoski_Continuation/research_2026-12-15/verify_band_counts.py) include 928 mixed decompositions with shifted integration and 1,008 with ordinary integration. Neither new count hypothesis has been proved for the classical word.

**Smooth words and shortest circles**

* [What the two ends share](Kolakoski_Continuation/research_2026-12-15/harmonic_ends.md). Sample smooth words at a given derivative height with weights proportional to reciprocal length. In the proposed limit the empirical distribution identifies a random ergodic component of the canonical law, and the ends are conditionally independent given that component. Comparing matching windows to independent canonical rows gives a test for ergodicity. The uniform-word version assumes a bounded normalized second moment. The [integer calculation](Kolakoski_Continuation/research_2026-12-15/data/harmonic_ends.csv) covers 16,729,418,602 words at height 15. With the weight halved for singleton terminals, the end-digit correlation is about 7.46 × 10⁻¹⁰ and the mean squared bias about 8.99 × 10⁻⁶. They have the same limit in the proof. The value of that limit is unknown.
* [All optimal count vectors](Kolakoski_Continuation/research_2026-12-15/cover_faces.md) at height 25 have now been enumerated over 2,092 intervals of orders. At the first full cost, order 82,420, there are exactly 3^88 times 2^455288 vectors, all balanced. Eight of the 96 exceptional components have dimension two. Only swaps remain from 82,536. A single vector remains from 84,561 through 87,990. The [threshold table](Kolakoski_Continuation/research_2026-12-15/data/cover_plateau.csv) and [component table](Kolakoski_Continuation/research_2026-12-15/data/cover_faces.csv) both include these orders.
* The updated [report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) has 68 pages. The collected notes have 1,133 pages with 359 indexed papers in 13 parts. The index check verified 3,501 local links. See the [reproduction guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) for the code and checks.

**Investigations in progress**

Retain all earlier open questions. Continue the following runs and verify overlaps before merging new ranges.

| Subject | Status and next checks |
|---|---|
| Density and windows | Bound the observed repetitions. Investigate the remaining loss in the one-count test, the need for prefix calibration and the behavior of the likelihood ratio over a range of depths. For smooth words study component dependence and control of length moments. |
| Aligned addresses | The [partial table at 33](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) now covers 99,545,385 blocks and 8,570,204,829,865,170 sites. Check with `python3 -B verify_aligned_jobs.py`. The next segment starts at job 404138. Continue with `--after-even` to 524288 exclusive. |
| Other classical counts | Continue ordinary and stopped block tests through 28, ordinary tile tests at 28, pair rectangles through 22, joint stops, parity replay, height-33 moments and factor scores at 34. |
| Coverage and returns | Continue both depth-32 coverage passes and the lifted index. Continue the unrestricted four-site return search at height 24, the additional triples replay and the spacing calculation through lag 8,192. |
| Full language | Continue paired changes through one million and both length trees through generation 32. Cross-check overlaps, totals and boundary terms. The full extended software replay from the earlier archive is also in progress. |

## 17 December 2026, 18:35

[Previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/d6576999c3ceed5e59687a7a190a930db513610c) verified through Git and GitHub on `research/continuation-2026-12`. These are proposed proofs and finite calculations. The ordinary half-density conjecture for the classical sequence remains open.

**Classical sequence**

* [Compare before the last integrations](Kolakoski_Continuation/research_2026-12-15/before_expansion.md). With global and local counts below B and A except on a vanishing fraction of sites, the condition B(m+1)(1+log B+log A) = o(N) gives convergence in total variation for lengths o((3/2)^m). The local height is fixed. The proof works both for stopped strings and ordinary substrings, with no extra quantile for abstract tile lengths. For half-density alone the ordinary global count can grow more slowly than N/log(N+1) in probability. The required bounds on the observed counts remain open.
* [Ordinary substrings](Kolakoski_Continuation/research_2026-12-15/reading/plain.pdf), [paired counts](Kolakoski_Continuation/research_2026-12-15/data/plain_tests.csv) and [standalone calculator](Kolakoski_Continuation/research_2026-12-15/ordinary_test.py). At N = 25 there are 1,694,577,218,886 starts in 129,140,163 local blocks. The lengths compared are 25,251 and 25. The means are 47.482206 and 36.104917. Direct byte comparisons reproduced the complete global and local histograms through N = 13. The compressed table checker tested 3,199,218 local starts. The two conventions in the proof each passed 347,238 slot comparisons.
* [Aligned addresses](Kolakoski_Continuation/research_2026-12-15/censuses.md). All twenty pieces of the N = 32 calculation join exactly. Among 3,706,040,377,703,682 sites, 3,703,844,208,880,078 have local multiplicity at most six. The new [smaller table option](Kolakoski_Continuation/research_2026-12-15/two_samples.cpp) for the separate ordinary tile experiment agrees with the existing calculation through 17 and at 24.
* Independent replays confirmed all 644 [exceptional parity visits](Kolakoski_Continuation/research_2026-12-15/data/parity_644.csv) and their digits. The reverse height-30 first-hit scan agreed byte for byte with all 286,180 entries of the [saved table](Kolakoski_Continuation/research_2026-12-15/data/supplement_first.csv.gz), including the 34 missing keys.

**Full smooth language**

* [First and last digits](Kolakoski_Continuation/research_2026-12-15/endpoint_test.md). For uniform words at derivative height h, let r be the probability that the end digits agree minus the probability they differ. Upper bounded signed partial sums of r would imply absolute summability, even taking absolute values before combining the individual rectangles. The proof uses a second moment of tile lengths. The [signed differences](Kolakoski_Continuation/research_2026-12-15/data/endpoint_test.csv) use counts through height 31. Both edge distributions were checked on 24,570 rectangles.
* [Balance on every interval](Kolakoski_Continuation/research_2026-12-15/height_intervals.md). Choosing a height uniformly through H and then a uniform smooth word gives concentration of its digit proportion about one half exactly when the second moment exponent is minimal. This is also equivalent to the average of the absolute end correlations tending to zero. At individual heights the criterion uses successive ratios instead. The tests include 28,426 words and 8,190 tile types.
* [First, last and interior windows](Kolakoski_Continuation/research_2026-12-15/height_windows.md). The proposed estimate controls total variation and joint tests of log length. Bounded second moments of normalized tile lengths suffice all the way to window lengths o((3/2)^H). The calculation verified slot uniformity for each upper length, over fifteen splits of H into two integration depths.
* The [generation-31 histogram](Kolakoski_Continuation/research_2026-12-15/data/strong31_hist.csv.gz) extends [smooth word counts](Kolakoski_Continuation/research_2026-12-15/data/complexity_extra.csv) to length 2,252,494. At that length there are 8,230,680,765,565,178 words. The first two differences and the sums of truncated linear functions agreed at 199 selected lengths.
* The [height-25 first pass](Kolakoski_Continuation/research_2026-12-15/data/cover_plateau25.csv) reports the first full cost at order 82,420. The [independent edge check](Kolakoski_Continuation/research_2026-12-15/verify_plateau_edges.py) reconstructed 2,528 edges in 25 negative cycles. At order 82,419 the 130-edge cycle saves 52,956 sites, giving a feasible length of 1,694,577,165,930. This last witness verifies a strict saving, leaving the full count of optimal vectors at 25 to the separate run.
* The illustrated [report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) has 66 pages. The collected notes have 1,120 pages and 356 indexed articles in 13 parts. [Reproduction guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md).

**Investigations in progress**

Keep the earlier open questions and runs. The following are working ranges. Use the corresponding families in the reproduction guide with the bounds below. Incomplete results are separate from the final measurements.

| Subject | Status and next checks |
|---|---|
| Ordinary digits and windows | Bound the observed tails, try to remove the logarithmic loss from the single global test, and study the need for the ordinary prefix calibration. For smooth words investigate the limiting length distribution jointly with digit windows and when an individual word is typical. |
| Aligned addresses | The [saved parts at 33](Kolakoski_Continuation/research_2026-12-15/data/aligned_jobs33.csv) follow the full 32 calculation and end at job 395,946 exclusive. Verify with `python3 -B verify_aligned_jobs.py`. Resume with `--after-even` from job 395946 to 524288 exclusive. The live run is continuing. |
| Other classical counts | Continue the ordinary block calculations at local heights 8 and 9 through 28, stopped blocks through 28, the low-memory ordinary tile run at 28, pair rectangles through 22, joint stops, the separate direct parity replay, factor scores at 34 and the height-33 moments. |
| Circles and coverage | Continue the enumeration of all optimal count vectors at height 25, the two height-32 coverage passes and the lifted index. Audit the first missing words and all extremal offsets. |
| Repeated words | Continue unrestricted four-site returns at height 24, the independent rerun of additional triples and the spacing calculation through lag 8,192. |
| Smooth counts | Continue paired changes to one million and both length trees through generation 32. Check overlap with the previous generation and compare the height counts by two methods. |

## 17 December 2026, 17:50

[Previous push](https://github.com/mingweiw/Kolakoski-4/commit/3e1518cd2d2bf0471471af112ec6515f46eaef2c) verified through both Git and GitHub on `research/continuation-2026-12`. The half-density conjecture remains open. All new implications are proposed proofs for review.

**Ordinary digits and word frequencies**

* [One ordinary substring length](Kolakoski_Continuation/research_2026-12-15/plain_substrings.md) suffices for a new conditional test of digit density. Start with twice a power of three. Use repeated inverse prefix sums to choose the length. Tightness of the match count would give half-density. A second count over short aligned blocks would give convergence of whole word distributions at lengths growing more slowly than every positive power of the prefix size. Section 5 replaces the global test by a linear bound on a weighted histogram of match lengths.
* [Two fixed heights](Kolakoski_Continuation/research_2026-12-15/fixed_letters.md) allow both stopped-string counts to grow more slowly than N/log(N+1) in probability, still giving every fixed frequency. [A random local height](Kolakoski_Continuation/research_2026-12-15/marked_letter.md) improves the available lengths for growing counts. [Local choices](Kolakoski_Continuation/research_2026-12-15/interval_choice.md) allow each site to choose an ordinary substring and its own comparison interval. The proof uses two coverings, first in the physical row and then on trits.
* [Ordinary counts](Kolakoski_Continuation/research_2026-12-15/data/plain_tests.csv) reach 62,762,119,218 starts. [Both stopped counts and ordinary tile averages](Kolakoski_Continuation/research_2026-12-15/two_measurements.md) reach 15,251,194,969,974 starts. At this last size the mean stopped counts are 2.000065 and 1.999579. These are finite calculations.
* The conditional comparisons were checked on 18,496 probability trees and 217,485 ancestor comparisons **in each integration convention**. The interval test checks 5,935 covers and 196,605 schedules. The ordinary block checker compares 2,145,084 local starts directly as byte strings on small samples. The stopped block checker compares 115 histograms, including 102 overlaps with a separate pair table.

**Other results**

* [All 644 visits](Kolakoski_Continuation/research_2026-12-15/data/parity_644.csv) to the unique parity list above 640 at 24 bits in the first 2^33 starts. Its label is 6,744,462 with the initial parity at bit zero. There were 311 visits in the first half and 333 in the second. The endpoint check covers 11,050 records in 19 lists at heights 23 to 25.
* [Odd circles](Kolakoski_Continuation/research_2026-12-15/odd_circles.md) now reach round 25. The round-25 circle has 16,532,279,556,824,181 positions and an excess of 14,332,375 twos. The separate initial agreement with the classical word has length 1,678,069,932.
* The [illustrated report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf) has 65 pages. The collected volume has 1,103 pages, 352 indexed papers and 3,417 checked local links. [Reproduction guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md).

**Investigations in progress**

Continue the older open questions as well. The following are working ranges. The saved tables stop at their checked endpoints. For a restart, the commands for each family in the reproduction guide accept the new bounds, with the same lower bounds as the previous published run unless stated below.

| Subject | Work to continue |
|---|---|
| Ordinary convergence | Bound the tails at the calibrated length, look for control without any prefix calibration, and try to remove the length quantile from the fixed-height estimate. The asymptotic hypotheses are open. |
| Counts | Continue the ordinary substring block scans beyond 22, the stopped block scan at local height 9 through 28, the stopped pair rectangles through 22, both parity index replays and the joint stops. Develop a smaller-memory version of the ordinary tile calculation for 28. |
| Repeats | Continue unrestricted fourth returns at height 24 on spans 1,554 to 2,280, the independent second enumeration of triples and the longer spacing search. |
| Coverage and circles | Finish both height-32 coverage scans, then check the missing masks, extreme offsets and witnesses independently. Compare the reverse level-30 supplement scan, enumerate the faces at shortest-circle height 25 and continue the lifted index. |
| Smooth and classical words | Extend the paired changes to one million. Continue the strong and single length histograms, factor scores at 34, the height-33 moments and aligned counts at 32 and 33. |

## 17 December 2026, 17:04

[Previous push](https://github.com/mingweiw/Kolakoski-4/commit/4552bf699f609371cc7d47e5bba8141b3f9ef2cf) verified through both Git and GitHub. The branch is `research/continuation-2026-12`. The density conjecture remains open.

**New proofs for review.** The [seven-paper collection](Kolakoski_Continuation/research_2026-12-15/reading/matches.pdf) covers equal factors and return times. See the [reproduction instructions](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) for both the small checks and the much larger enumerations.

* [Many copies](Kolakoski_Continuation/research_2026-12-15/key_clusters.md) gives a lower bound on the span of any number of equal blocks from four upwards, with no upper limit on block length. In particular, for lengths from 74,438 through 10^1163, four starts cannot fit in 200 block lengths. The proof works for smooth words, including factors of the classical word.
* Extending each of 40,480 close triples through site 3,076 gives just [six fourth returns](Kolakoski_Continuation/research_2026-12-15/data/fourth.csv). Two methods agree on the matches and the [full audit](Kolakoski_Continuation/research_2026-12-15/data/fourth_audit.csv) of 478,415,620 new prefixes. Grouping successive gaps proves that in a stationary row a specified digit with 24 entering colors has probability at most 1/769. The finite search imposes closeness of the first three. It does not claim to cover every arrangement of four.
* [Return times](Kolakoski_Continuation/research_2026-12-15/key_times.md) separates this site probability from a return along a path of descendants. For a key satisfying the cycle criterion, the mean time between visits exceeds 362 steps. For the constant initial key it would exceed 1,669. The hypotheses on a key have yet to be established. Integer convolution checks the rounded inequalities.
* The report now has 63 pages. The collected volume has 1,085 pages, 348 indexed papers and 3,369 checked local links. The previous archive's extended validation passed. A fresh build and the small replay checks passed, and all three saved classical examples were read back with the word index.

**Open work and resumption.** Keep the previous checkpoint's outstanding tasks as well. Outputs still being written stay in the computation workspace until a complete pass can be verified.

| Subject | Continuing investigation |
|---|---|
| Classical density | Try to replace the length-moment comparison in the two-count proof by an entropy bound at the marked letter itself. Study the logarithmic cost in the one-count test. |
| Four and three sites | Enumerate unrestricted four-site keys at height 24 over spans 1,554 to 2,280 with the height-eleven initial pass. Compare the independent height-nine rerun of the additional 34,600 triples with the sorted longer table. |
| Smooth words | Compute paired changes to one million and the new length histograms. Test whether the minimal complexity exponent forces typical balance. |
| First hits and circles | Two height-32 coverage passes, the level-30 reverse supplement scan, height-25 shortest circles and the longer lifted index are running. Compare masks, certification offsets, plateau faces and examples before expanding any published range. |
| Other checks | Continue parity extrema at 2^33, the direct check of earlier positions, two-sample counts, stopped rectangles, aligned counts, odd frequencies, moments, spacing boxes, factors and joint stops. |

## 17 December 2026, 16:30

[Previous checkpoint](https://github.com/mingweiw/Kolakoski-4/commit/19254ec5092659ba940c11d07919638d340a64b4) verified by matching the local commit, Git remote branch and GitHub ref. All work stays on `research/continuation-2026-12`. The original archive is unchanged.

**Recorded.** The [new criterion](Kolakoski_Continuation/research_2026-12-15/bulk_equivalence.md) equates concentration of digit proportions about one half in uniform smooth words with a one-sided bound on the mean probability of a change at lengths divisible by three. The proof uses overlapping right- and left-special words. The related estimate covers first, last and uniformly placed windows. The setting is the full finite language. The classical word still requires a separate argument.

* Two recursions reproduce all eight columns of the 411-row [table of changes](Kolakoski_Continuation/research_2026-12-15/data/bulk_changes.csv) through length 100,000. Direct tests of the overlap argument cover 82,148 words at lengths 2–64.
* The shortest-circle calculation now reaches height 24. At order 54,946 all the optimal local count vectors are balanced. The reverse search of the level-31 circle targets reproduces the 3,106,783 rows in the forward run byte for byte.
* The [larger triple search](Kolakoski_Continuation/research_2026-12-15/triple_extension.md) finds 40,480 candidates through lag 1,536. The two lift procedures agree at all 80,836 nodes. The claimed last block length with span at most 50 times the length remains 105,228 through the larger bound of 10^12807. Two intervals of the minimum-span calculation have only upper bounds. The earlier candidate tables and identifiers are preserved.
* The enlarged phase-count data cover 372,484 histogram rows, 1,080 Poisson comparisons and 5,220 tail tests. Every earlier row is preserved.
* The collected notes and index include 345 papers. The report has 62 pages. The triple extension brings the Markdown count to 346 with 3,334 checked local links. The extended checks for changes, shortest circles and circle supplements passed, as did both generations of the triple checker. Use the [reproduction guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) for the precise tests.

**In progress.** Earlier investigations continue unless recorded complete above. Scratch files from active computations are kept separate from the data tables.

| Investigation | Resume and verification |
|---|---|
| Typical balance | Seek a bound on the right-special second moment and study the converse from the minimal exponent. The larger change calculation uses cut 23, overlaps at length 100,000 and targets one million. |
| Triple enumeration | The early 5,880 cases agree across two traversals. The additional 34,600 come from the height-ten traversal. Independently enumerate every even lag 1,026–1,536 with the height-nine traversal and compare sorted rows. Check compatible overlapping triples and the wider index for classical examples. |
| First appearances | Complete both directions of the height-32 coverage scan at prefix level 34. Compare missing masks, calculate interval offsets and isolate the first gap. The strong height-31 and singleton height-32 histograms are running. |
| Finite circles | Finish the level-30 reverse supplemental scan. Compute height-25 thresholds, then reconstruct all optimal count vectors in compressed form. |
| Forward tests | The phase-count histograms through prefix length 2^33 now pass the replay, derived tables and overlap checks. Investigate the lone count of 644 at height 24. Continue the level-27 two-sample counts, aligned counts, stopped rectangles and joint stops. |
| Longer checks | Continue lifts, residue and parity counts, aligned passes, moments, spacing boxes, odd-frequency and factor calculations. The prior extended validation and a new build from source are running. |

## 17 December 2026, 15:45

**Recorded.** The 87 checksums in the original journal pass. The continuation has 339 indexed notes in 13 parts, 3,252 verified local links, a report, an offline word explorer, the collected notes, computation sources and the tables used in the proofs. The latest individual notes extend beyond the collected PDF. See the [reproduction guide](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md) for commands, treatment of endpoints and resource requirements.

* The two forward-count approaches give conditional tests for ordinary density and for window distributions. The capped counts now reach level 28. Both samples in the second test reach level 26.
* At orders 1 through 300 the shortest locally smooth circles have more than one optimal count vector at 120 orders. At 32 orders some shortest circles are unbalanced. The first is order 52. The order-279 example and the threshold computations through height 23 are preserved.
* New proofs relate two-letter change frequencies to the complexity exponent. The direct checker for the full smooth language agrees with the compressed calculation through length 48. Two table sizes agree for lengths 1 through 250 and for 400, 500, 700 and 1,000.

**In progress.** These searches continue independently of this snapshot. Partial scans in the working environment are excluded from the results tables until their range and consistency checks pass.

| Investigation | Current boundary and next verification |
|---|---|
| Smooth words and right extensions | Test whether the minimal exponent alone controls the law at the first position. Compute exact adjacent changes at larger lengths and compare word totals with the strong-word histograms. |
| First appearances and coverage | At height 32 the short-family enumeration found 100,128 families through minimum length 1,003,356. Check the full forward driver scan at prefix level 34, repeat in reverse and recover first occurrences. The wider prefix index and strong histogram are being computed. |
| Finite circles | Replay the level-30 supplemental scan and the level-31 target search in reverse order. Extend residual-graph thresholds and counts to height 24. |
| Equal blocks | Integrate the triples with spans through 1,536 and check the resulting windows and occurrence positions. The previous round through 1,024 is the documented reference. |
| Counting tests | Extend two-sample measurements to 27, aligned counts through 28, rectangular stopped pairs to 22 and joint stopped counts through 28. |
| Other computations | Continue the residue and dyadic counts, spacing boxes, aligned passes, moment calculation, odd-frequency calculation, lifts and factor scans. Check complete batches against the prior overlapping ranges. |
| Independent checks | Finish the longer replay of the earlier edition. Refresh the collected PDF and offline index after the latest tables and notes have been checked. |
