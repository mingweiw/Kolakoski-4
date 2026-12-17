# Counting all marked words by their canonical masses

17 December 2026 · Proposed proof with finite computation

At depth \(h\), read the digit and first \(h\) trits at **every** one of \(n\) consecutive sites. Let \(P_h(n)\) be the number of distinct records over all smooth hierarchies. Let \(M_{h,s}(n)\) be the sum of the \(s\)-th powers of their canonical probabilities, for real \(s\). Thus \(M_{h,0}=P_h\). We give exact formulas, including the entire multiplicity distribution, from two trees of lengths. They specialize at \(h=0\) to the [unmarked formulas](renyi.md).

For \(n=10^6\) and \(0\le h\le14\) the answer for the count is particularly simple.
\[
        \boxed{P_h(10^6)=912\,143\,297\,883\,050+
                            2^{33}\big((3/2)^h-1\big).}            \tag{1}
\]
In particular adding 14 trits at every site creates **2,499,063,316,480** additional patterns. By the [first complete prefix calculation](marked_first.md) the counts in (1) are attained in the classical sequence. The canonical probabilities are probabilities in the stationary reference model.

## 1. The two trees

Put \(q=3/2,\ D_h=2\cdot3^h\). Each step integrates by alternating runs with a fair entering color. At a padded step add one extra site at each end of the color opposite to the bordering run. At a literal step add neither. All entering choices are independent.

* \(B_{k,h}\) is the length after \(k\) padded steps from the empty word followed by \(h\) literal steps. \(B_{0,h}=0\). The first padded step gives \(12\) or \(21\).
* \(C_{k,h}\) uses a fair singleton as initial word with the same steps.

Define the following expectations at fixed \(n,h\).
\[
 \begin{aligned}
 F_k&=E(n-1-B_{k,h})_+,& G_k&=E(n-1-C_{k,h})_+,\\
 X_k&=G_k-F_{k+1},&Y_k&=F_k-G_k .
 \end{aligned}
\]
All vanish eventually. Coupling the starting words by prefix gives \(B_{k,h}\le C_{k,h}\le B_{k+1,h}\) in stochastic order. Padded integration preserves a prefix because the first extra run provides the shorter word's last flank. Literal integration preserves it directly. The first two means are \(q^h(4q^k-4)\) and \(q^h(5q^k-4)\), by complement symmetry.

**Theorem.** The multiplicity \(N_{k,e}\) of probability \(3^{-(h+k)}2^{-e}\) is given by
\[
 \begin{aligned}
 N_{0,0}&=0,& N_{0,1}&=D_h-2^{h+1}Y_0,\\
 N_{k,0}&=2^{h+k}(Y_{k-1}-X_{k-1}),&
 N_{k,1}&=2^{h+k}(2X_{k-1}+Y_{k-1}-2Y_k)\quad(k\ge1).
 \end{aligned}                                                    \tag{2}
\]
In particular \(0\le X_k\le Y_k\le q^{h+k}\). For the random extra height \(K\) under canonical sampling, and for the total number of distinct marked words, we have
\[
 \boxed{\begin{aligned}
  \Pr(K>k)&=q^{-h-k}Y_k,\\
  P_h(n)&=D_h+2^{h+1}(n-1)+\sum_{k\ge1}2^{h+k} F_k .
 \end{aligned}}                                                   \tag{3}
\]
The extra height \(K\) counts trimmed derivatives of the touching driver. It need not agree with the height of the observed ordinary digits minus \(h\).

## 2. Proof by counting placements

Write \(d(t)=(n-1-t)_+\). For a driver word \(v\) of at least two digits, fix the initial \(h\) colors and let \(T\) be its literal image length. Let \(A,B\) be the lengths of the first and last tiles. The number of placements of the observed window that touch both end tiles and stay inside the image is
\[
               d(T-A-B)-d(T-A)-d(T-B)+d(T).
\]
Indeed, the positive amounts used in those tiles must sum to \(n-(T-A-B)\), with upper bounds \(A,B\). Count all positive decompositions and use inclusion and exclusion. For a singleton driver the count is \((T-n+1)_+=T-(n-1)+d(T)\).

Multiply each count by \((3^{-h}\rho[v])^s\) using the [exact probability](marked_law.md). No patterns are counted twice since the driver, entering colors and offset are recovered from the record. Group each term \(d(T')\) by the word with image of length \(T'\) after removing the indicated ends. Passing an initial driver letter permutes the \(2^h\) choices of entering colors, by the triangular cut rule.

Set \(a=2^{-s},\ b=3^{-s},\ r=2b\). After extracting \(r^h\), the length term for singletons contributes \(2a q^h\). The linear term from them and the empty middle in two-letter drivers gives \((2ab+2b-2a)(n-1)\). For a nonempty middle word the coefficient is the two-sided sum of extension weights minus both one-sided sums plus its own weight. By the [weighted extension calculation](renyi.md#weighted-extension-counts) only padded trees from the empty word or the two singletons survive. Their coefficients start at
\[
         \alpha=2ab+2b-4a+1,\qquad \beta=2(ab-2b+a).
\]
Each padded generation brings a factor \(r\), and each image length now includes \(h\) final literal integrations. Inserting the \(k=0\) empty-word term with \(F_0=n-1\) gives
\[
 \begin{aligned}
 r^{-h}M_{h,s}(n)
   &=2a q^h+(2a-1)(n-1)+\sum_{k\ge0}r^k(\alpha F_k+\beta G_k)\\
   &=2a q^h+\sum_{k\ge0}r^k(A_s X_k+B_s Y_k),\\
 A_s&=2b(2a-1),\qquad B_s=2(ab+b-a).
 \end{aligned}                                                    \tag{4}
\]
For the second equality expand the differences and use \(\alpha+\beta=(1-2a)(1-r)\). The bases \(3^{-h-k}2^{-e}\) are distinct, so comparing coefficients of their real powers proves (2). Nonnegativity and the mean bounds give the inequalities. Multiply by the respective masses and telescope to get the first line of (3). Set \(s=0\) in (4) for the second line.

## 3. Straight portions of the count

Couple an image in the mixed tree to one in the fully padded tree by matching the colors on the central word. At each of the final \(h\) steps the colors needed for the latter are obtained by a known flip. The lost portion on either side is a unilateral padded expansion from empty. With \(c_h\) as in the [collar calculation](marked_first.md#2-a-bound-using-only-a-small-collar),
\[
 B_{k+h,0}-2c_h\le B_{k,h}\le B_{k+h,0}\qquad (k\ge1)
\]
and likewise for \(C\), including \(k=0\). Thus a whole generation may often be handled using just its mean, or omitted.

Suppose that for \(h+1\le j\le J\) all lengths of \(B_{j-h,h}\) are at most \(n-1\), and the entire next generation is at least \(n-1\). The latter condition propagates by the prefix coupling. Summing (3) gives
\[
                  P_h(n)=2^{J+1}(n-1+4q^h)-6\cdot3^J .             \tag{5}
\]
For one million digits take \(J=30\). The [padded table](data/strong_levels.csv) gives maximum 848,359 at step 30, then minimum 1,001,870. Removing twice the largest collar, \(2\cdot773\), still gives 1,000,324. Formula (5) proves (1), using no singleton histogram.

A general deterministic comparison is
\[
              P_0(n)\le P_h(n)\le P_0(n+2c_h).
\]
To see the upper bound, differentiate the longer word \(h\) times, tracking the central interval of sites covered by the surviving complete runs. At each end at most a singleton is removed at each step. Expanded back to the original row, these margins are bounded by \(c_h\), since omitting an optional new flank can only shorten the maximum over all choices. More explicitly, each margin is contained in the corresponding full unilateral expansion, by matching colors at its inner cut and adjoining any absent guards on the outside. At least one central site survives because \(n>0\). Therefore all the central addresses are determined. The lower bound follows by projection.

## 4. Computation and direct checks

Here are all the counts at \(n=D_h\) through depth eleven.

| Depth | Sites | Marked words |
|---:|---:|---:|
| 1 | 6 | 34 |
| 2 | 18 | 346 |
| 3 | 54 | 4,222 |
| 4 | 162 | 67,502 |
| 5 | 486 | 1,083,690 |
| 6 | 1,458 | 20,538,154 |
| 7 | 4,374 | 389,430,638 |
| 8 | 13,122 | 7,132,883,450 |
| 9 | 39,366 | 143,223,648,914 |
| 10 | 118,098 | 2,857,103,196,206 |
| 11 | 354,294 | 53,566,919,843,658 |

The [multiplicity table](data/marked_counts.csv) records \(h+k\) as height. The [summary](data/marked_mass.csv) gives the two expectations of \(h+K\) and \(e\), collision probability, overlap with uniform sampling and three natural-log quantities rounded down after scaling by \(10^{12}\). The latter are canonical entropy and the two relative entropies, canonical against uniform first.

The [verifier](verify_marked_mass.py) applies the collar bounds separately to both trees. The [33 exceptional entries](data/marked_hinges.csv) include the number and the sum of lengths below \(n-1\). There the column **steps** counts steps after the initial pair for the empty tree and after the initial singleton for the other tree. It includes the literal steps. The [single-depth enumerator](complexity.cpp) sets the chosen number of outer flank contributions to zero. The [multiple-depth enumerator](mixed_lengths.cpp) carries all requested flank lengths simultaneously while sharing the central integration. In the million-site calculation a single generation of the singleton tree requires enumeration, with 2,147,483,648 choices before symmetry. Its ordinary histogram supplies a separate depth-zero check.

For small cases a second method starts with an [Euler circle](circular.md) and all entering colors and groups the actual strings of successive addresses, recovering each probability by its frequency. The extended check compares all mass classes at \(n=D_h\) through \(h=4\) and for \(1\le n\le12,\ 0\le h\le3\), including windows inside a single tile. A direct scan of \(W\) to the first complete prefix also gives the first four counts in the displayed table.
