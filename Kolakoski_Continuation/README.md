# Kolakoski density research journal · 14 December 2026

**Status.** Ordinary half-density for the classical Kolakoski word remains open in this work. We have finite inequalities that would prove it given sufficient coverage of the actual word. The computational results are finite. No asymptotic lower bound is inferred from the data.

This continues the [previous research index](https://chatgpt.com/space/page_ba688f2a899c81918fff3c6099e10069) and [horizontal unitary argument](https://chatgpt.com/space/page_ebea05d923f0819187d914727e420990). The product order and boundary steps in that argument survive review. The new results fall into three independent lines. The first has the most direct route to the ordinary digit question.

## Start here · The half-depth theorem

The strongest conditional conclusion is in [the half-depth proof](entropy/Half_Depth.md), also available [as a reading copy](https://chatgpt.com/space/page_4df5a187ea788191933c074487ce420a). Use the prefix of length $D_N=2\cdot3^N$ and a uniform site $x$. Its address at depth $k$ consists of the digit and its first $k$ positions in successive ancestral runs. Write $n_k$ for the number of occurrences of the same address in its own aligned block of size $D_k$, including itself.

It would suffice for **every canonical word frequency**, in particular ordinary half-density, to prove both statements below.

- **Global.** The full-prefix multiplicities $n_N$ are tight. For every $\eta>0$ some fixed $M$ leaves at most fraction $\eta$ of sites with $n_N>M$ for all sufficiently large $N$.
- **Local.** For $k=\lfloor N/2\rfloor$, the fraction of sites with $n_k\le(9/8)^k$ has positive limsup.

The new interval argument shows that, within a canonical ergodic component, optimizing over every finite interval containing the mark changes the log frequency by at most $2\log k$ eventually almost surely. Earlier project results on [dimension](background/985.md), [parity](background/650.md) and [complementary siblings](background/15.md) then give an exponential obstruction in the nonergodic case. A clipping step makes the local observation readable from the longer address. The numerical margin is verified by an integer inequality. [The iterated-limit corollary](entropy/Iterated_Limit.md) recovers the component entropy from local counts under global tightness.

At $N=24$ the [half-depth scan](entropy/halfdepth/halfdepth.md) found 554,161,603,471 of 564,859,072,962 sites passing the threshold of four. All global multiplicities there were at most ten. [The global calculation](entropy/README.md) continued to $N=27$, where the mean was 2.000109 and the maximum was eleven. A separate [window calculation](entropy/local_notes.md) found a unique local occurrence at one of heights 3 to 6 for at least 97.8794% of sites in that prefix. The intervals, depths and criteria differ. None of these finite checks establishes a limit.

See [claims.tsv](claims.tsv) for a map of results and limitations. The archive includes reproducible source, integer tables and verification reports.

## A second proof using only the digit observable

The [two-entropy inequality](entropy/Two_Entropies.md) and [simultaneous repetition theorem](entropy/Simultaneous_Repetition.md) give an alternative to the cumulative length test below. This line gives direct estimates without the earlier component dimension and parity inputs. It would suffice to prove both of the following for a uniform site in the first $D_N=2\cdot3^N$ positions.

1. The number of occurrences of that site's full $N$-address in the whole prefix is tight in probability. A bounded mean would suffice.
2. At some height $k$ between $k_0(N)\to\infty$ and $2\lfloor N/9\rfloor$, its $k$-address occurs only $\exp(o(k))$ times in the surrounding aligned block of size $D_k$, in the precise probability sense of the theorem. The useful height can vary by site. A more general form allows a choice of interval as well.

If the first condition holds and ordinary half-density fails, a fixed positive share of sites along an unbounded subsequence must have exponentially many local repetitions at **every** intermediate height. These sites must also exhibit rapid length growth and cannot all be covered by small families of precursor mean profiles. The proof scans a single coupled list of squared means with a variable interval length, avoiding a separate probability loss for each possible height.

[The count computation](entropy/README.md) extends the full-prefix global statistic to $D_{27}=15,251,194,969,974$ positions by exact tile enumeration. The mean full-address multiplicity was 2.00010890603558 and the maximum was 11 there. These numbers are finite evidence for the first condition only. At that prefix parameter the largest local test height is six. No limiting inference is justified.

The earlier [two-collision argument](https://chatgpt.com/space/page_c2392c7b1e2881918557d3abbb66ee03) tests shorter histograms inside complete tiles at a different scale and targets all canonical word frequencies. The present result allows site-specific intermediate heights and aims at the ordinary digit mean. A separate [occupancy argument](entropy/canonical_occupancy.md) shows why transferring the first later selection requires a ratio correction.

## 1. A count that could prove the conjecture

Write $W=221121\ldots$ for the usual sequence with its initial 1 removed. Its run lengths again give $W$. Set $D_h=2\cdot3^h$ and $q=3/2$. In the prefix of length $D_N$, sample a site $x$ uniformly. Use the aligned block of length $D_h$ containing $x$. Its normalized bias $b_h$ is the mean of $(2W-3)/3$. An address $z$ records the digit and the first $h$ positions of that site in successive ancestral runs, each a singleton or either child of a double. It determines the full length $L_h(z)$ of the enclosing height-$h$ tile. Let $n_z$ be the multiplicity of that address in the block.

The [main proof](length_credit.md), also available [as a standalone note](https://chatgpt.com/space/page_7e925f3ea4b881918500acadd0353ec2), establishes the finite bound
$$
 C_h=\frac1{D_h}\sum_z\min\left(n_z,h\sqrt{q^h/L_h(z)}\right),
 \qquad
 \sum_{h=1}^N E[C_h b_h^2]/h\le K
$$
with an absolute constant. A complete distinct tile contributes all its offsets. Repetitions still get credit up to an allowance depending on tile length. The estimate uses a fair random expansion to bound squared biases, then transfers the bound to the actual address counts. It makes no randomness assumption about the classical word.

**Remaining sufficient statement.** Prove that for each fixed $A<\infty$,
$$
 \Pr_{x<D_N}\left\{\sum_{h=1}^N C_h(x)/h\le A\right\}\ \longrightarrow\ 0 .
$$
This would force small-bias blocks covering almost every site, and hence the correct limit at every prefix length. The reverse implication has not been established.

### What is known about the count

| Prefix | Heights | Measured quantity | Result |
|---|---|---|---:|
| $D_{12}=1,062,882$ | 1–12 | Independent scalar checks | 870 passed |
| $D_{20}=6,973,568,802$ | 1–20 | Minimum of the cumulative harmonic credit | 2.9915449011973 |
| $D_{20}$ | 14–20 | Blocks missing full credit | 0 |
| $D_{24}=564,859,072,962$ | 14–24 | Blocks missing full credit | 5 of 88,573 |
| $D_{24}$ | 14–24 | Minimum over sites, these eleven heights only | 0.59581830591792544 |

The two minima refer to different height ranges. The $D_{24}$ number is within $6.117\cdot10^{-6}$ of the full sum of $1/h$ over its eleven heights. At height 14, block 52,601 has 12 copies of a tile of length 525, so $12^2\cdot525=75,600$ exceeds the integer threshold 57,218. This refutes the extrapolation of perfect credit starting at 14 to all prefixes. There are three other exceptions at 14, one at 16, and none at the other tested heights in that prefix. All five are disjoint. Every tested block retains over 99.9914% of its credit at these eleven heights.

Read [the all-height experiment](computation/harmonic_check.md), [the integer scan](checks/README.md) and [the five witnesses](computation/exceptions/analysis.md) in that order. The latter includes an exact expression for the maximum harmonic loss. The integer comparisons were reproduced with explicit overflow checks. An independent implementation enumerated the exceptional offsets, and rational bounds using integer square roots certify the displayed minimum. The earlier discrepancies in background/tiles.csv match all 210 signed checks through $N=20$.

### Improvements and alternatives

- [Adaptive allowances](adaptive.md), also [available separately](https://chatgpt.com/space/page_ea87ac057d9c8191a50cf56634046833), let each actual block choose the shorter tile lists to reward. A decreasing sequence of log lengths shares one potential bound. The general cost is bounded by the expected maximum weight of a strictly increasing sequence of log-length bins on an auxiliary random expansion. With a chosen subpolynomial bound on normalized lengths at a positive fraction of intermediate heights, even a superlinear repetition allowance is possible. Sufficient coverage still has to be proved.
- [Restarting the estimate](restarts.md) lets an allowance depend on growth since an earlier expansion time or on the intervening squared means.
- [Sparse coverage](sparse_credit.md) bounds the cost of blocks with credit at least $\delta$ by $O(1+\log^*(1/\delta))$ on doubling heights, independently of how many other heights are tested. The estimate uses one copy per address.
- [Two local intervals](interval_credit.md) gives a different sufficient test. Each site can choose its own witnessing intervals, with a much larger allowance in one interval if the other count is small.
- [Concentration at the linear cap](critical_concentration.md) and [expansion growth on a common subsequence](spikes.md) describe what failure of half-density would force under a positive average of ordinary linear-cap credit. In particular a positive share of physical length would have to come from a polynomially small fraction of actual cuts at many heights. Neither the count assumption nor an exclusion of the resulting concentration is proved.

## 2. Actual prefix growth and moving windows

- [A finite inequality](finite.md) relates the credited mass on a single prefix to observed precursor means and moving-window errors. It separates the order of the finite tests from limiting assumptions.
- [One-sided moving averages](rising.md) show that polynomial repetition allowances at arbitrarily large heights can suffice under upper-tail bounds on moving-window deviations. The necessary numerical hypotheses remain open.
- [Information rates](information.md) give an obstruction for a putative biased cluster value $\lambda$. Under the stronger upper-tail hypothesis physical address information per trit would converge to $\log\lambda$. The lower-tail analogue forces zero forward phase entropy.
- [Fractional moments](fractional.md) sharpen the one-sided growth estimates under moment assumptions. The numerical illustration uses the published smooth-word interval constant linked in the note. That input is independent of the main finite energy proof.

## 3. Extending the preceding cancellation theorem

The [rank proof](irreversible_machines.md) handles readers that can merge states. The [entropy proof](entropy_machines.md) handles two readers traveling in opposite directions, with product of state counts up to an exponential of a small multiple of the tile height. The [dependent-pass proof](feedback.md) permits any fixed number of passes with earlier state streams available to later passes. The comparison recovers states on interior pieces while preserving the order of the unitary factors. Two other notes treat [affine contractions](stochastic_machines.md) and [Euclidean nonexpansive maps](nonlinear_machines.md). [Integer displacements](integer_displacements.md) applies the Fourier bound to recurrence, independence and finite grids.

These arguments give cancellation when at least one of the two ancestry characters is nonconstant. At the constant character the estimate permits a nonzero digit bias. Any deduction of ordinary half-density from that estimate alone would contain a gap. The finite singleton and joint checks reproduced the earlier numerical outputs. They verify the finite inputs, leaving the analytic arguments as written mathematical proofs subject to review.

## Restart here

1. For the half-depth theorem attack the upper tail of $n_N$ and the chance of $n_k\le(9/8)^k$ directly. A positive joint mass with $n_N\le M$ at unbounded $N$ would already give canonical ergodicity. The transfer to every classical prefix still needs control of the unbounded multiplicities or another independent argument. For the length test, focus on the lower tail of the actual cumulative credit. The current estimates tolerate isolated failures and even whole height ranges with poor credit. An average over all sites alone can miss a persistent exceptional set.
2. For a proposed obstruction at the linear cap, compare the actual concentration conclusion with the increasing-chain condition. A useful exclusion must apply to the same prefixes and actual tile lists. Marginal estimates on a fresh fair list at every height do not supply the joint assertion.
3. For the two-interval route, try to force a useful frequency ratio on a short address inside the containing tile and a moderate ratio on the long address in some interval around the same site. Estimates for the two sites sampled separately do not suffice.
4. Preserve the distinction between the top list kept fixed under the auxiliary law and the changing top at a physical site. Treat longer computations as tests of any proposed lemma. A finite upper cutoff alone cannot settle divergence.

The background directory contains earlier project proofs for reference, each with its original page link, and the earlier discrepancy data. It is separate from the current notes. Commands and expected outputs are included alongside the source files. SHA256SUMS records the contents of the package apart from the checksum file itself.

