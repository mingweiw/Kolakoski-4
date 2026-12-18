# Kolakoski-4

The classical Kolakoski word begins `122112122...` and gives the lengths of its own runs. Does the fraction of twos tend to one half? This project develops tests for that conjecture, counts factors of the word, and studies the associated smooth language. **The density question remains open here.**

* [Latest results and ongoing investigations](CHECKPOINTS.md)
* [Exact recurrence lengths through 133](Kolakoski_Continuation/research_2026-12-15/reading/reach.pdf). Every interval of 1,104,098 digits contains all 30,266 smooth words of length 133. Some interval one digit shorter in the classical sequence misses one. See the [proof](Kolakoski_Continuation/research_2026-12-15/recurrence.md), [table of witnesses](Kolakoski_Continuation/research_2026-12-15/data/recurrence.csv) and [checks](Kolakoski_Continuation/research_2026-12-15/verify_recurrence.py).
* [Endpoint information for any fixed color list](Kolakoski_Continuation/research_2026-12-15/walk_limits.md) lies between 0.53430 and 0.53517 bits per move in the limit inferior and superior. See the [consequences for translated marks](Kolakoski_Continuation/research_2026-12-15/walk_offsets.md), [stationary laws](Kolakoski_Continuation/research_2026-12-15/walk_stationary.md) and [predictions of future colors](Kolakoski_Continuation/research_2026-12-15/walk_conditional.md).
* [Four-pass digit and sum directory](Kolakoski_Continuation/research_2026-12-15/long_index.md) through 159,402,716,181,288,305 digits of W, with [a smaller expansion dictionary](Kolakoski_Continuation/research_2026-12-15/three_flips.md)
* [Counting twos in a hundred quadrillion digits](Kolakoski_Continuation/research_2026-12-15/high_samples.md), [four prefix measurements](Kolakoski_Continuation/research_2026-12-15/data/high_samples.csv) and [standalone replay](Kolakoski_Continuation/research_2026-12-15/high_samples.cpp)
* [What survives a walk?](Kolakoski_Continuation/research_2026-12-15/reading/rates.pdf) Four papers on [information in the colors](Kolakoski_Continuation/research_2026-12-15/walk_tail.md), [graph gaps](Kolakoski_Continuation/research_2026-12-15/walk_energy.md), [typical path counts](Kolakoski_Continuation/research_2026-12-15/walk_typical.md) and [matching phases at different sites](Kolakoski_Continuation/research_2026-12-15/walk_matches.md)
* [Illustrated research report](Kolakoski_Continuation/research_2026-12-15/reading/report.pdf)
* [A half-density test using ordinary substrings](Kolakoski_Continuation/research_2026-12-15/reading/plain.pdf), [calculator](Kolakoski_Continuation/research_2026-12-15/ordinary_test.py) and [exact match counts](Kolakoski_Continuation/research_2026-12-15/data/plain_tests.csv)
* [Two counts for growing words](Kolakoski_Continuation/research_2026-12-15/reading/blocks.pdf), [a linear threshold for fixed words](Kolakoski_Continuation/research_2026-12-15/linear_counts.md), [exceptional ranges of scales](Kolakoski_Continuation/research_2026-12-15/likelihood_bands.md) and [measurements](Kolakoski_Continuation/research_2026-12-15/two_measurements.md)
* [A walk along run boundaries](Kolakoski_Continuation/research_2026-12-15/reading/walk.pdf), [exponential separation from uniform sampling](Kolakoski_Continuation/research_2026-12-15/cut_walk.md), [a forward test](Kolakoski_Continuation/research_2026-12-15/walk_words.md) and [path counts through 42 steps](Kolakoski_Continuation/research_2026-12-15/data/cut_walk.csv)
* [Local shift ratios for every fixed column](Kolakoski_Continuation/research_2026-12-15/walk_fixed.md), [the six-state model](Kolakoski_Continuation/research_2026-12-15/walk_law.md), [endpoint information](Kolakoski_Continuation/research_2026-12-15/walk_information.md) and [simultaneous walks](Kolakoski_Continuation/research_2026-12-15/walk_pressure.md)
* [One global count and the length of a typical tile](Kolakoski_Continuation/research_2026-12-15/relative_lengths.md), [ordinary cuts](Kolakoski_Continuation/research_2026-12-15/data/relative_lengths.csv) and [shifted cuts](Kolakoski_Continuation/research_2026-12-15/data/relative_shifted.csv)
* [Counting forward matches](Kolakoski_Continuation/research_2026-12-15/reading/count.pdf), [one randomly chosen height](Kolakoski_Continuation/research_2026-12-15/band_counts.md) and [two fixed heights without a global logarithmic loss](Kolakoski_Continuation/research_2026-12-15/local_likelihood.md)
* [Two ends of a smooth word sampled by reciprocal length](Kolakoski_Continuation/research_2026-12-15/harmonic_ends.md) and [exact endpoint tests](Kolakoski_Continuation/research_2026-12-15/data/harmonic_ends.csv)
* [Two end digits](Kolakoski_Continuation/research_2026-12-15/endpoint_test.md), [balance on all intervals](Kolakoski_Continuation/research_2026-12-15/height_intervals.md) and [window laws](Kolakoski_Continuation/research_2026-12-15/height_windows.md) for uniform smooth words at a given derivative height
* [Unequal neighbors](Kolakoski_Continuation/research_2026-12-15/reading/changes.pdf) and [exact change counts](Kolakoski_Continuation/research_2026-12-15/data/bulk_changes.csv) for uniform smooth words
* [Shortest circles and digit balance](Kolakoski_Continuation/research_2026-12-15/reading/cover.pdf) and [counts through order 300](Kolakoski_Continuation/research_2026-12-15/data/balance.csv)
* [How close can equal blocks start?](Kolakoski_Continuation/research_2026-12-15/reading/matches.pdf) covers three or more copies and the time between returns
* [Largest normalized factor errors](Kolakoski_Continuation/research_2026-12-15/factor_scan.md) and [record witnesses](Kolakoski_Continuation/research_2026-12-15/data/factor_starts.csv) through 17,179,869,184 starts
* [Three equal blocks](Kolakoski_Continuation/research_2026-12-15/triple_extension.md) and [verified starting positions](Kolakoski_Continuation/research_2026-12-15/data/triple_hits.csv)
* [Near squares, a nine-page proof](Kolakoski_Continuation/research_2026-12-15/reading/periods.pdf) and [standalone C++17 verifier](Kolakoski_Continuation/research_2026-12-15/period_certificate.cpp)
* [All notes in one PDF](Kolakoski_Continuation/research_2026-12-15/reading/notes.pdf) and [searchable offline index](Kolakoski_Continuation/research_2026-12-15/reading/index.html)
* [New research and main results](Kolakoski_Continuation/research_2026-12-15/README.md)
* [Offline explorer](Kolakoski_Continuation/research_2026-12-15/reading/explorer.html) for digit queries, exact prefix sums and the expansion of a digit. Download the file and open it locally.
* [Results index with proof status and checks](Kolakoski_Continuation/research_2026-12-15/claims.tsv)
* [How to check the tables or repeat the computations](Kolakoski_Continuation/research_2026-12-15/REPRODUCE.md)
* [Original research journal](Kolakoski_Continuation/README.md) and [14 December source archive](Kolakoski_Continuation_2026-12-14.zip)

To check the extracted journal and run a first set of comparisons, use Python 3 with assertions enabled.

```sh
cd Kolakoski_Continuation/research_2026-12-15
python3 -B check.py --only counts
```
