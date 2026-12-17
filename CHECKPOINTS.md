# Research checkpoints

The [source journal](Kolakoski_Continuation/README.md) is the extracted 14 December archive. The [continuation](Kolakoski_Continuation/research_2026-12-15/README.md) contains the research since then. Proofs are offered for review. The ordinary half-density conjecture for the classical sequence is still open. Times below are UTC. The [claims table](Kolakoski_Continuation/research_2026-12-15/claims.tsv) distinguishes proposed theorems, conditional tests and finite results. Use the Markdown sources for updates between PDF editions.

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
