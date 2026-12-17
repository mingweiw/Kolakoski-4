# Kolakoski research continuation

December 2026 · Working papers and exact computations

**The ordinary half-density question for the classical Kolakoski word remains open here.** The work extends the [14 December journal](../README.md) with proofs proposed for review, explicit tests for the missing step and new finite calculations. The source archive and its [checksums](../SHA256SUMS) have been preserved.

The classical word is $K=122112122\ldots$. It lists the lengths of its own runs. Most proofs use $W=22112122\ldots$, so $K=1W$. Reading $W$ as run lengths and starting with a run of twos gives $W$ again. We number sites from zero. A prefix of length $n$ includes sites $0,\ldots,n-1$.

## Where to start

| Question | First paper | Result |
|---|---|---|
| What would suffice for ordinary half-density? | [Short account](reading/count.pdf), [nested tiles](persistent_marks.md), [entropy proof](single_count.md) and [census](capped_words.md) | Count equal stopped strings from the first \(2\cdot3^N\) starts. Growth of smaller order than \(N/\log(N+1)\) in probability suffices. The hypothesis is open. |
| Can I use just ordinary substrings? | [Proof collection](reading/plain.pdf), [calculator](ordinary_test.py), [one length chosen by the prefix sums](plain_substrings.md), [growing counts](before_expansion.md) and [paired measurements](data/plain_tests.csv) | Growth slower than \(N/\log(N+1)\) in probability gives half-density. When the global and local counts are both tight this covers words of length \(n^{o(1)}\). |
| Can two forward counts test the whole distribution at once? | [Proof collection](reading/blocks.pdf), [two fixed heights](fixed_letters.md), [random local height](marked_letter.md), [free local substring choice](interval_choice.md), [aligned blocks](two_blocks.md), [ordinary tiles](two_samples.md), [rates](tile_tails.md) and [measurements](two_measurements.md) | If both counts grow more slowly than \(N/\log(N+1)\) in probability, every fixed word would have its canonical frequency. Tightness would cover lengths \(n^{o(1)}\). Both tests remain open. |
| Can one statistic control errors for all words at all prefix lengths? | [Pair sum](stopped_discrepancy.md), [measurements](stopped_measurements.md) and [Python calculator](pair_score.py) | A near-linear bound would give a square-root exponent for all words. The calculation reaches 20,920,706,406 starts. |
| May the two heights in the journal's test depend on the site? | [Moving both heights](adaptive_pairs.md), [direct count](adaptive_scan.md), [many pairs](paired_coverage.md) and [credit levels](credit_levels.md) | Yes. In the first 774,840,978 digits of \(W\), the full-window passing fraction at global cap two rises from 54.14% to 93.45% when both can move. The asymptotic condition remains open. |
| How much can be missed between tested sizes? | [Exact loss](prefix_defect.md) and [prefix comparison](prefix_scales.md) | Compared with lengths \(2\cdot3^N\), the odds of concentration on canonically small sets can increase by at most a factor of 1.00723 on arbitrary lengths. The size of the concentration itself is unknown. |
| Can I look up the digits myself? | [Query the word](word_index.md) | The [extended 16.5 MB index](long_index.md) supports queries into the first 70 quadrillion positions and exact sums through \(2^{55}\). |
| How close to half is the observed digit frequency? | [Last exceptional prefix](departures.md) | An explicit all-later-prefix statement with a witness one digit earlier. |
| What if the interval can start anywhere? | [The height-35 bound](fixed_cost.md) | For any smooth word of length \(n\), 28,000 times the absolute excess of twos over ones is at most \(n+5\,338\,214\,283\). The two interval calculations now supply the numerical inputs to the [twelve-letter lower bound](twelve.md). |
| What could an exact return of the initial state imply? | [Initial key](key_initial.md), [finite exclusion](initial_chains.md) and [periodic paths](periodic_paths.md) | A criterion using counts of finite parity lists would imply every ordinary word frequency. The initial infinite list cannot return at any positive index of \(W\) below 59,646,101,846. |
| How long can two matching strings be in a given prefix? | [First matching parity lists](phase_front.md) and [larger records](later_pairs.md) | In the first 38,034,907,565,647,191 digits of \(W\), the longest equal pair has length 1,623,772,380 and the longest complementary pair has length 2,360,241,976. Use [the extended query](first_repeat.py) with the option `--extended`. |
| How tightly can many copies of one word cluster? | [Seven papers](reading/matches.pdf), [four-site tests and general bound](key_clusters.md) and [time between returns](key_times.md) | For lengths 74,438 through \(10^{1163}\), four copies cannot start within a span of 200 times their length. |
| How close can three identical blocks start? | [Three-copy proof](triple_returns.md), [complete cases](triple_spans.md), [larger lags](triple_extension.md) and [standalone examples](triple_example.py) | For outer starts within 50 block lengths, the last possible length through \(10^{12807}\) is 105,228. The bound is attained in both classical words. |
| When can two copies match for a third of their separation? | [Period descent](four_thirds.md) and [thresholds](data/third_ranges.csv) | Through period \(10^{80}\) exactly 347 periods qualify. The last is 592,669, with two equal strings of length 202,631. |
| Which long words can come close to a square? | [Square classification](smooth_squares.md), [near squares](near_squares.md) and [a standalone verifier](period_certificate.cpp) | Through period \(10^{1500}\) exactly 75 periods allow a match at least half as long as the period. The last has [period 4,633 and match length 2,513](data/three_halves.csv). |
| How close can two copies of the initial word be? | [Minimum spacing](initial_spacing.md) | The [minimum in a smooth row](spacing_rectangles.md) is known through length 8,622,645. For one million digits of W it is 400,575,962. [Generate any of the closest pairs](spacing_example.py). [Actual locations](spacing_positions.md) in the classical word attain the minima through length 66,430. |
| What do typical rows look like inside large tiles? | [Ancestor law](ancestor_law.md), [entropy](ancestor_entropy.md) and [word probabilities](ancestor_words.md) | Bias on the same side of half forces dimension one under an overlap condition. The [tile coding proof](ancestor_code.md) gives information limits in probability under [three other tests](ancestor_tests.md). |
| How can one key determine a stationary law? | [Normalized lengths](key_mass.md), [one atom](key_atoms.md), [the cycle criterion](key_cycles.md), [individual weights](key_packing.md) and [mean return times](key_times.md) | First returns and the numbers of paths avoiding a return characterize the ergodic cycles in which an individual infinite key has positive limiting physical weight. |
| What estimate would prove half-density? | [Two sums on the classical word](observed_moments.md) | Two uniform moment bounds on the same list of complete tiles would suffice. |
| What would a fast rate at a biased mean require? | [Separation of parity lists](split_rate.md), [the number of early words](prefix_types.md) and [limiting widths](power_keys.md) | With a noncentral mean and square-root error exponent, two positive lists agreeing through \(h\) bits and separating on the next would eventually require the later index to exceed \(1.49995317^h\). |
| Could the discrepancy stay bounded? | [Range](unbounded.md), [logarithmic spread](log_spread.md) and [best line](best_line.md) | The largest absolute prefix imbalance exceeds \(0.31111075\log\log N\) eventually. Even after fitting a slope, the error diverges. |
| What about the average error after fitting a line? | [Every positive moment](log_lines.md), [stationary obstruction](log_transfer.md), [mean square](moving_lines.md) and [numerical bounds](line_scan.md) | Even the geometric mean of one plus the absolute error for the prefix count of twos, with weights \(1/n\), diverges on every range whose endpoint ratio tends to infinity. One can refit the intercept on each doubling interval. |
| Could most errors be described by a few common values? | [Error entropy](entropy_lines.md), [proof on stationary rows](entropy_transfer.md), [a lower bound at half](entropy_rate.md) and [finite bounds for every slope](error_bins.md) | With the same weights, the Shannon entropy of the errors in unit bins must diverge. Each doubling interval can have its own intercept and histogram. At half the lower bound grows as an iterated logarithm. |
| Can errors cancel across a fixed number of run expansions? | [Repeated cuts](iterated_cuts.md), [periodic slopes](periodic_balance.md) and [the quantitative argument](iterated_range.md) | For every fixed \(t\), the largest absolute error of \(S^t(n)\) from \((3/2)^t n\) through \(N\) is at least \(c_t\log\log N\) eventually, with \(c_t>0\). |
| Would a two-step upper bound suffice? | [Two iterates](two_iterations.md) and [finite extrema](iterate_scan.md) | A power bound with exponent below one for normalized two-step error on every translated interval is equivalent to the same bound at all heights with one constant. |
| What would an exceptionally good affine fit require? | [Nested copies](nested_returns.md) and [reciprocal polynomials](reciprocal.md) | Simultaneous bounds on lifted distances and a necessary algebraic approximation to \(3/2\). |
| How far do we have to read to see every smooth word of length one million? | [First arrivals](appearance.md) | The exact length for $K$ is 31,518,785,096,253,057. |
| What if we group words by the number of derivatives instead? | [Coverage by height](height_coverage.md) | All 473,021,714,048,192,374,456 words of height 31 occur by digit 31,518,785,096,463,761 of $K$. Exactly 414,497 of them finish there for the first time. |
| How could a noncentral limit be tested? | [Two adjacent 2s](sibling_signs.md) and [a lower bound from entropy](sibling_laws.md) | A noncentral ordinary limit requires both words to keep the same strict sign forever from some height on. For stationary laws preserved by reading run lengths, a failed sign test forces a cumulative error in the tile averages. |
| What if a stationary law has a bias and fast convergence of tile means? | [Forced colors](greedy_keys.md), [components](greedy_components.md), [probable words](greedy_counts.md) and [partial rigidity](greedy_rigidity.md) | For laws fixed by run differentiation with summable average errors, all noncentral means come from a countable list. Their horizontal ergodic components lie on finite cycles. |
| Can the half-depth test use ordinary strings? | [Forward stopping times](stopping_test.md) and [joint counts](stopping_counts.md) | Count matching prefixes at two depths, both measured at the same physical site. The relaxed local threshold is \(1.13675^k\). The global tail condition remains open. |
| How much does a histogram reveal? | [Count distributions](forecast.md) and [a test without list labels](count_tails.md) | A bound on the lower tail for the fraction of positions in each list would test all ordinary word frequencies. One may keep just the positions carrying a 2. |
| What about nearly equal parity lists? | [Pair distances](hamming.md) and [counts](hamming_data.md) | Counts at distances zero and two give a sufficient test for ordinary word frequencies. |
| Can the next digit test the whole parity list? | [Three square sums](skew_balance.md), [fitted gains](skew_relative.md), [one moving height](moving_prediction.md) and [prediction scores](split_information.md) | Bounding the log loss saved by fitting an equality probability separately for each digit and parity list would suffice. The proposed bound is a constant times the number of lists. |
| Which words have the largest counting errors? | [All smooth words at once](factor_scan.md) | Through \(2^{34}\) starts, one run expansion links the strongest parity bias to the largest excess. The search covers all lengths, including absent words. |
| How few words need testing for a square-root bound? | [The tree from 2](single_tree.md), [shifted cuts](shifted_clocks.md) and [signed trit counts](orientation.md) | One family built by lifting 2 suffices for uniform normalized errors. A different test compares the two signs within each list of run positions. |
| How much can one predict? | [Next digit](next_digit.md) and [streaming predictor](sequential.md) | A predictor with logarithmic memory makes $O(\log n)$ mistakes on any smooth word of length $n$. |
| How much information do the addresses of a whole window add? | [Marked probabilities](marked_law.md), [mass counts](marked_counts.md), [orders](marked_orders.md) and [physical scales](marked_scales.md) | At length one million, keeping 14 trits at every site adds 2,499,063,316,480 possible records to the ordinary word count. |
| Are the shortest circles balanced? | [Six papers](reading/cover.pdf), [four minima](cover_paths.md), [order 52](cover_balance.md) and [whole ranges](cover_faces.md) | With arbitrary extra windows, every shortest covering circle is balanced. Requiring every window to be smooth admits 32 exceptional orders through 300. |
| What does a circle add to a classical prefix? | [Round 24](circle30.md), [the million-digit comparison](circle31.md) and [shortest supplements](circle_supplement.md) | The periodic sample supplies 72,701,983,652 of the missing length-one-million words in the depth-33 sample. |
| Can I generate an exact reference sample? | [Shortest circles](circular.md), [counting them](circle_entropy.md) and [a smaller graph](circle_graph.md) | [This 354,294-digit circle](data/circle300.txt.gz) has the exact canonical proportions through length 301. It is a constructed sample for comparison with $K$. |
| Can a periodic construction approximate $K$? | [Odd circles](odd_circles.md), [rotation trees](rotation_trees.md), [word counts](tree_windows.md) and [the first missing height](tree_scan.md) | At round 23 the circle and the equally long prefix of $K$ [differ on 193,468,003,123 words of height 28](circle_gaps.md). The repeated circle at round 44 agrees with $K$ for 8,246,642,749,237,014 digits. |
| How much freedom is there in a maximal orbit? | [Extension theorem](tree_extensions.md), [conditional law](tree_conditioning.md) and [aggregate expansions](tree_averages.md) | A uniform decoder conditioned on both flips has independent labels on the orbit tree. Almost surely, combined counts across its expansions approach the canonical proportions through nearly half the expansion depth. |
| What happens in the most repetitive window? | [Extrema and means over the full shift](circle_census.md) | At height eleven a window of 354,294 sites contains between 183,256 and 242,552 distinct marked addresses. The bounds hold for every smooth hierarchy and both are attained. |
| Can two paths of components match? | [A sharp finite comparison](orbit_majorization.md), [moments](orbit_moments.md) and [repeats](label_repeats.md) | In the nonergodic case there are exponential upper bounds on the chance of matching even with errors. The number of exact repeats among the next \((3/2)^h\) starts has exponentially decaying moment of order 2.56. |
| What would nonergodicity imply for the decoder group? | [Joint classes](common_orbits.md), [the one-fifth bound](orbit_share.md), [its sharpness](orbit_extremal.md) and [products](orbit_products.md) | The subgroup of returns has at most one fifth of the full log order on average over heights. The larger group preserving the child records has a [one-quarter bound](orbit_rank.md). The product result and the [single group for all typical rows](orbit_hull.md) also assume regularity of lengths. |
| Can two consecutive digits detect typical balance? | [Ten papers](reading/changes.pdf), [the sign bound](bulk_pointwise.md), [overlap proof](bulk_sides.md), [equivalence](bulk_equivalence.md) and [longer windows](bulk_individual_windows.md) | In a uniform smooth word at lengths divisible by three the mean probability of a change is at least two thirds. Convergence to that bound would be equivalent to concentration of digit proportions at all large lengths. |
| How does the change rate measure the growth exponent? | [Strong words](dirichlet.md), [all words](bulk_changes.md), [moment inequality](bulk_variance.md) and [counts](bulk_counts.md) | Critical inverse-length weights give local tests. Equality for the all-word test would force the minimal exponent. |
| How does a typical smooth word of a given derivative height behave? | [Balance on every interval](height_intervals.md), [first, last and interior windows](height_windows.md) and [small examples](data/height_intervals.csv) | With the height chosen uniformly from 1 to H, concentration about one half is equivalent to a minimal second moment exponent. |
| What do the two end digits reveal? | [Counts by derivative height](endpoint_test.md) and [signed differences](data/endpoint_test.csv) | For uniform smooth words of each height, upper bounded partial sums of the first and last digit correlations force absolute summability. |
| How many words of length $n$ are possible? | [Full smooth language](complexity.md), [counts through 2,252,494](data/complexity_extra.csv), [factors of W](classical_complexity.md) and [power lower bounds](counting_restart.md) | Existence of two counting exponents. Their equality is an additional question. |
| What would finitely many ergodic laws imply? | [Minimal cycles](minimal_cycles.md), [ordered speeds](speed_order.md), [arithmetic of the exponents](algebraic_exponents.md) and [cylinder probabilities](cycle_cylinders.md) | The exponent of word growth is either rational or transcendental. It also gives the Hausdorff and packing dimensions for the inverse-length prefix metric. |
| What gives the dimension of a language? | [Pressure from row laws](law_pressure.md), [stopping prefixes](height_variation.md) and [initial singletons](singleton_pressure.md) | For the classical language and the full smooth language, a single stationary law attains the dimension formula using the information left after a particular sequence of singleton runs. |
| How rigid is the full shift? | [Finite changes](tails.md) and [symmetries](stabilized.md) | A classification of pairs differing at finitely many sites and of automorphisms of powers of the shift. |
| Can the two ends of a row have different partners? | [All tail agreements](tail_network.md) and [moving cuts](split_search.md) | A classification in the full shift and a test on 100,663,296 pairs of cuts in the classical word. |

Open the [offline explorer](reading/explorer.html) in a browser to inspect the digits, follow a digit through 31 levels of expansion or compute exact prefix counts. It includes the index and runs locally.

The [results index](claims.tsv) has one entry per note. [The reading order](reading/parts.tsv) groups them by subject. The offline edition includes a searchable index and page links. The [reproduction guide](REPRODUCE.md) distinguishes checks on the published tables from full enumerations.

## The remaining step in the density problem

For the prefix of $W$, put $S(n)=\sum_{i<n}W_i$, $D_N=2\cdot3^N$, $q=3/2$. Write $S^N$ for iteration. Position $i$ in the driver expands to the interval
$[S^N(i),S^N(i+1))$, called an $N$-tile. Its length depends on the driver digit and the entering colors of the first $N-1$ integrations. Changing the last color complements the tile, leaving its length unchanged.

Keep just the complete tiles in $[0,D_N)$. Group the tiles by this shorter key. Let $c$ be the count and $L$ the common length of a group. Consider
$$
 A_N=\frac{\sum c^2}{4\cdot2^N},\qquad
 R_N=\frac{\sum cL^2}{D_N q^N}.
$$

The [proposed proof](observed_moments.md) gives, if both sequences are bounded,
$$
 \Delta(n)=\#_2(W[0:n])-\#_1(W[0:n])
          =o\!\left(\frac{n}{(\log n)^{1/3}}\right).
$$
Thus the fraction of twos $1/2+\Delta(n)/(2n)$ would tend to $1/2$. The same hypotheses give [a cubic bound on word-frequency errors](physical_powers.md) in logarithmic average for windows of length $n^{o(1)}$. The [measured moments](data/observed_bounds.csv) are encouraging. A uniform bound at **all** heights is missing.

A [second criterion](two_scales.md) uses only prefix sums. Test the mean at $D_N$ and compare $S^{j+1}(2^N)/S^j(2^N)$ at adjacent powers of two. If the first tends to $3/2$ and the successive changes in the second tend to zero for every fixed $j$, ordinary half-density follows.

For all ordinary word frequencies there is a simpler test. Record the parities of $i,S(i),\ldots,S^{h-1}(i)$ for $0\le i<2^N$. [Uniformity of these lists at every fixed height](plain_clocks.md) is equivalent to all canonical word frequencies. It even suffices to keep only the lists at ones, or only those at twos. The [counts](data/plain_clocks.csv) stop at $N=35$. The [growing version](moving_clocks.md) tests uniform relative errors, even for rare words. The [weighted version](sparse_clocks.md) gives an additional finite bound for growing heights.

## What the calculations say

* At length $D_{33}=11{,}118{,}121{,}133{,}111{,}046$, the [signed excess in W](data/prefix.csv) is $15{,}085{,}592$. This is one endpoint. The [all-later-prefix result](departures.md) uses a separate exhaustive bound. For example, in $K$ the fraction of twos stays within $1/64058$ of $1/2$ from length **24,287,984** onwards and fails at 24,287,983.
* In the same $D_{33}$ sites of $W$, a [random site's full address](censuses.md) occurs on average about 2.000026 times and at most 12 times. The archive's two tests use different intervals. The local test in an aligned block and the one inside a tile also have different denominators.
* All smooth words of lengths through 668,428 are present in both measured prefixes. [Exactly one](coverage.md) is absent at length 668,429. At length one million there are 912,143,297,883,050 possible words, of which 76,586,305,405 are still missing.
* An independent canonical sample of the same size would miss about 456 words at length 668,428. [Forced chains](forced_chains.md) explain why the window counts in any smooth row are constrained. The [comparison](sampling_test.md) gives exact bounds on the chance of such observations under the independent model.
* Two different repeat questions have separate answers. The [initial block](prefix_repeats.md) of $W$ of length 8,622,645 first returns at shift 2,783,069,382,940,141. The first [billion-digit block repeated anywhere](first_collisions.md) starts at 3,484,264,169,199,252 and again at 5,026,978,404,986,403.

## How to interpret the proofs

A **smooth word** survives the following test. Forbid three consecutive equal digits. Replace the word by its run lengths, dropping a singleton run at either exposed end. Repeat until empty. The [full smooth language](complexity.md) consists of all such finite words. Whether every one occurs in $W$ is unresolved here.

The **canonical law** is a stationary law on smooth rows. It assigns a word probability $3^{-h}2^{-e}$ if it first reaches terminal length $e\in\{0,1\}$ after $h$ derivatives. It differs from the uniform law on distinct words. Conclusions about random canonical rows, about random inputs to a decoder and about the prescribed deterministic word are marked separately.

The [phase graph](phase_gap.md) provides a route to ergodicity of the canonical law. [An exact recursive comparison](phase_transfer.md) bounds spectral gaps from below. [An independent construction](phase_edge.md) constrains them from above. The available bounds leave a gap between what is proved and what the ergodicity tests require. Even canonical ergodicity would still require a transfer argument for the prescribed word.

The word *theorem* identifies a mathematical argument offered for scrutiny. The arguments have not been independently peer-reviewed. A *criterion* states a logical implication or equivalence and its premises can remain open. A *finite* result concerns a specified range or example. A *mixed* entry combines a proof with finite inputs. Computations supporting a proof may check examples, verify a finite certificate, or both. They do not verify an asymptotic argument by themselves. No claim of priority is intended.

## Try it locally

From this directory, use Python 3 with assertions enabled. These examples require only the standard library.

~~~sh
python3 -B departures.py --elementary --literal --radius 1/10000
python3 -B lookup.py 1000000
python3 -B verify_prediction.py
gzip -dc data/million.txt.gz | python3 -B predict.py encode
python3 -B check.py --only counts
~~~

The full suite, accepted inputs and the large run recipes are in [REPRODUCE.md](REPRODUCE.md).
