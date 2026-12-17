# Exponential cancellation of singleton counts in Kolakoski tiles at every nontrivial frequency

https://chatgpt.com/space/page_99ed032b08608191a7be5e8a9c13d5c0

**Theorem.** Start with the digit 2 and perform h alternating run integrations with arbitrary entering colors. A leaf has counts U, L, R of singleton, first-of-double and second-of-double edges on its path. Write N for the number of leaves. Let F have modulus at most one and depend only on the bottom digit and the first k trits read upward, with k ≤ h/1000. For all unit complex z, w there are absolute constants C, c > 0 such that

```math
\Delta=\min\{|1-z|,|1-z/w|\},\qquad
\left|\frac1N\sum_{\rm leaves} Fz^U w^R\right|
\le C\exp(-c h\Delta^2).
```

The same estimate allows F to depend on the type and offset of the enclosing k-tile. Taking w = 1 gives exponential mixing of U modulo **every fixed modulus**, including parity, against the lower address. The proof refines the [exponential path tilt argument](https://chatgpt.com/space/page_8307ab65ec4c81918450ddfafb2098c4). Its key comparison has a difference of exactly one singleton step. The two cases z = 1 and z = w are outside the resulting cancellation estimate. In particular the ordinary digit density remains open.

# Growth and a reference probability

A j-tile is the expansion of one digit through j levels. Its type consists of the seed and its j entering colors, in order downward. A tile with seed 2 is binary, and one with seed 1 is unary. Reading a trit upward specifies the parent type and child index given the child type. Indeed passage across digit a on the colors is the permutation

```math
g_a(cu)=(3-c)\,g_c^a(u).
```

For a right child one inverts passage across its identical sibling to recover the entering colors. Any finite tile here occurs in a bilateral smooth hierarchy. A bilateral limit of translates of the classical word, with its run decompositions at all fixed levels, provides a row containing the chosen seed. Integrate it with the prescribed colors. This allows finite collars to be read in complete rows. All rows have no triple of either digit.

Use the two affine length estimates from the [uniform tile comparison](https://chatgpt.com/space/page_2080ba2a94208191921e8bf8315ff8b7), which derives the second from the [depth 33 mean bound](https://www.arthy.org/kola/kola.php). These are the numerical inputs on smooth words. For an interval of length L and its expansion of length L′ they give

```math
\begin{aligned}
1.499L-20.967&\le L'\le1.501L+20.967,\\
\ell L-D_0&\le L'\le b L+D_0,\\
\ell&=1.49992,\quad b=1.50008,\quad D_0=2^{67}.
\end{aligned}
```

Write Lⱼ for the length after j integrations. The census below gives 2497 ≤ L₂₁ ≤ 10210 for seed 2. Use the first estimate from height 21 to 135 and the second thereafter. For instance bounds at height 135 are (L₂₁ − 43) times 1.499 to the power 114 below, and (L₂₁ + 43) times 1.501 to that power above. The lower bound for seed 2 exceeds D₀/(ℓ − 1). Consequently lengths are at most a constant times bʲ for both seeds, and at least a positive constant times ℓʲ for seed 2. A unary tile follows a single path until its first binary node.

At heights at least 360 take the reference function v of the uniform tile comparison. For a binary node it is L₁₈₀/b¹⁸⁰. At a unary node with first binary descendant y after r ≤ 180 steps put

```math
v=\max(3b^{-180},b^{-r}v(y)).
```

For longer delays put v = 3b⁻¹⁸⁰. Choose children with probabilities proportional to v, obtaining a path law denoted by R₀. The affine bounds imply

```math
\frac{18359 L_{21}-839000}{10^8}\le v\le
\frac{21476 L_{21}+973000}{10^8}
```

with the lower estimate used only for seed 2. Indeed for the lower bound subtract D₀/(ℓ − 1) at height 135 and multiply by ℓ⁴⁵/b¹⁸⁰. For the upper bound add D₀/(b − 1) at height 135 and divide by b¹³⁵. The unary definition costs at most an additional (D₀/(b − 1) + 3)/b¹⁸⁰ by the upper affine estimate across the delay. The stated outward roundings cover this. Thus binary v lies in [0.449, 2.21], with lower bound 1.309 if its two children have digit 2 by the one-bit census below.

The sum of child v divided by parent v is at most V = 1.50008001. This follows at a unary parent from the definition and at a binary parent from the upper affine estimate at height 180, with additive error at most

```math
b^{-180}\big[D_0+2D_0/(b-1)+6\big]<1.5\cdot10^{-11}
```

before division by the parent v. At a binary parent the ratio is at least 1.4989. To see this, a unary child with delay r ≤ 180 has deficit L₁₈₀/b¹⁸⁰ − v bounded above by

```math
2.21(\ell^{-r}-b^{-r})+b^{-180}D_0/(\ell-1)<0.000212
```

by applying the lower affine estimate to the first binary descendant. For longer delays its L₁₈₀ equals one. Now subtract the two deficits from the lower affine estimate and divide by v ≥ 0.449. On a unary stretch leading to a binary node within 116 steps the ratio is b since the cutoff is inactive.

In any 116-step block from one root, let x be an immediate child of a binary node at the step being counted, with x at height j, and let H be a binary site at height k′. Whenever both paths are inside the block,

```math
\frac{R_0(x)}{R_0(H)}
\le 1.1\,q^{j-k'}\,\frac{v(x)}{v(H)},\qquad q=\tfrac32. \tag{1}
```

Indeed the v ratios telescope, and (V/1.4989)¹¹⁶ < 1.1. This also bounds the probability of an individual direct child x below a binary block root by taking H equal to the root.

# A path with little cancellation

Suppose the conclusion fails. We can take a sequence with h tending to infinity, positive separation and negative log modulus of the normalized sum equal to o(hΔ²). At each tile above height k let S be the sum using just the multipliers inside that tile, and A the sum divided by its physical length. Write χ for an edge weight. Descend from the root using

```math
P(i\mid x)=\frac{|S(i)|}{\sum_{y\text{ child of }x}|S(y)|},\qquad
\rho(x)=\frac{|S(x)|}{\sum_{y\text{ child of }x}|S(y)|}.
```

Only nonzero sums are visited. Under the uniform physical leaf law Q the transition probabilities are the child length shares. Put k₀ = max(k, 360) and d = h − k₀. Stop both paths at height k₀. Taking logs of the transition ratios and telescoping gives

```math
D(P\Vert Q)+\sum_x P(x)(-\log\rho(x))
\le -\log |A(\mathrm{root})|=o(h\Delta^2).
```

The sum is over nonterminal nodes. Since a path has Q probability equal to its terminal length share, its P entropy satisfies

```math
\mathcal H_P\ge h\log\ell-k_0\log b-O(1)-o(h).
```

The mean relative entropy per step to R₀ has upper limit below 0.000107, by the lower transition bound v(child)/(V v(parent)), bounded log v and telescoping. Explicitly the upper limit is at most

```math
\log(V/\ell)+\log(b/\ell)/999.
```

Throughout, an overbar denotes expectation under P averaged over interior heights, omitting boundedly many levels at the ends as needed. A fixed shift in this average changes bounded terms by o(1). The expected relative entropy in a fixed block of B steps has upper limit at most B times 0.000107 by the chain rule, since conditional descent depends only on the root type.

Use n = 10000 and average over m from k₀ + 9 to h − n. Let τⱼ denote the type at height j on the path. The next n upward trits T from τₘ together with τₘ are equivalent to the window root type τₘ₊ₙ and its marked m-subtile index. Therefore

```math
\mathcal H(T\mid\tau_m)
=\mathcal H(\tau_{m+n})-\mathcal H(\tau_m)
+\text{expected descent entropy in the window}.
```

Average this equality with m fixed in the individual entropies. The type terms telescope, losing at most n(k₀ + O(n)) log 2 in the sum. The lower limiting entropy per trit exceeds 0.4046 since

```math
\log\ell-\frac{\log(b/\ell)+\log 2}{999}>0.4046. \tag{2}
```

# Comparing two continuations

Extend the window down nine more levels. Given its root, the conditional total variation between P and Q tends to zero on average, and its expected sum of −log ρ is o(Δ²) on average. For a nonzero tile put φ = S/|S|. The one-step P mean squared distance from χφ(child) to φ(parent) equals 2(1 − ρ). Thus at any fixed depth in this extended window, the conditional expected squared error of a direction transported up to the root is bounded by 2(n + 9) times the conditional expected sum of −log ρ, by Cauchy–Schwarz.

Choose positive α and η tending to zero sufficiently slowly and put β = αη. Except on windows with root types of vanishing probability, the conditional total variation is below β/2 and the expected sum of −log ρ is o(βΔ²) uniformly. This is possible by Markov's inequality. Every subtile with Q share at least β in such a window has P share at least β/2. Its direction transported to the window root is within o(Δ) of the root direction. Discard the other windows and paths whose m-tile has physical share below α. The latter cost at most 2ⁿα plus the variation error. The average discarded probability tends to zero.

On retained paths record the last three positions of each of L and R in the upward trits, padding by zeros if fewer occur. Compare paths at any common upward prefix from the same m-type, with the same records. The current j-tile x is identical. If an immediate L competes with another trit, both paths have three further L steps, or the records would differ. Thus both contexts supply at least three j-sites on the right. The left analogue holds for an immediate R.

Look to the right of x. Its immediate sibling has the same digit as x, whereas in the competing path the next j-site has the opposite digit. The two outward rows therefore start with different digits 1 and 2. All entering colors at this cut agree because they are the exit colors of x. Descending once, those differing sites give one common first child t₁ followed by differing sites again. Repeat this at the new difference. At step s the common part expands, one new common digit tₛ is appended, and the next sites differ. The first three j-sites on each side of the comparison suffice indefinitely. At each descent at least three available sites from the difference expand to at least four and only one is consumed. All corresponding common digits have identical types, since the same preceding word has been crossed from the same cut.

For the leftward comparison reverse the rows and exchange L and R. The outward colors are the bitwise complement of the entering colors of x. The weight in reversed coordinates at a given depth is a common factor times (z/w) to the power U times (1/w) to the power R. Reversing a tile preserves its length. The comparisons of S at identical tiles always use their original orientations.

## A difference of one singleton

Immediately before appending tₛ let fₛ be 0 if the site with digit 1 at the difference has an immediate sibling ahead, and 1 otherwise. The 2 side goes to its second child. The 1 side goes to the first child of the next site, which has digit 1 for fₛ = 0 and digit 2 for fₛ = 1. Thus

```math
f_{s+1}=\mathbf 1\{f_s=0\ \text{or}\ t_s=1\}.
```

Indeed when tₛ = 1 the new differing 1 is the second child on the former 2 side. When tₛ = 2 it is the first child on the former 1 side, with an immediate sibling precisely when fₛ = 1.

**If fₛ = 0, the relative path multipliers at tₛ and tₛ₊₁ cannot both agree between contexts to o(Δ).** On the 1 side one passes between the singleton children of two sibling 1's, adding exactly one R. On the 2 side one passes to the second child, also adding one R. Descending to the common first child tₛ₊₁ adds one U on exactly one side. The ratio between the two relative multipliers therefore changes by z or its inverse, or by z/w or its inverse in the reversed comparison.

For each tₛ take as witness the first seed 2 on its single-child path, including tₛ itself when it equals 2. Write dₛ for the depth of that witness below j, using infinity if none occurs by D = 9. Descending to a witness multiplies both copies by the same factors. If its length is at least η times the length of x in the direct realization, the identical witness in both contexts has share at least β in its window. Dividing its transported direction by that of x shows that the relative path multipliers agree to o(Δ). Consequently for any pair with fₛ = 0 and both witnesses present, at least one witness has length below η times that of x.

## A charge depending only on the current type

Let r be the smallest depth by which **both** possible initial flags force a pair of visible witnesses. In formulas,

```math
r=\max_{f_1\in\{0,1\}}\ \min_{\substack{1\le s<D\\ f_s=0}}\ \max(d_s,d_{s+1}),
```

with empty minima infinite. Call a prefix of depth l special if r > l. Visibility through depth l can be determined from t₁ through tₗ alone. Expand the existing common part with the unique starting color which makes the newly appended digit tₛ.

Use M = 13 entering colors. For a seed-two witness at depth d let v⁻ be the minimum of the lower census bound over completions of its known M − d outward colors. This is a lower bound for its actual v, also on the reversed side since each finite reversed expansion has the same length. Put

```math
w_l=\min(1,7q^{-l})\quad(l\in\mathbb Z),\qquad
b_s=\min(w_{d_s}v^-,\ 0.449w_{d_s-2})
```

for visible witnesses, rounding each bₛ down to a multiple of 10⁻⁸. If r > D set Z = 0. Otherwise set

```math
Z=\min_{f_1\in\{0,1\}}
\ \max_{\substack{s<D,\ f_s=0\\\max(d_s,d_{s+1})\le r}}
\ \min(b_s,b_{s+1}).
```

Let v⁺(x) be the largest upper census bound over completions of the M actual entering colors of x and its seed. The charge a for this direction is

```math
a=\frac{Z}{\max(1.3,v^+(x))}<0.35.
```

Use a_L for the rightward comparison from an immediate L and a_R for the leftward comparison from an immediate R. They are functions of the current truncated type alone. Whenever a charged direct step competes with another trit, some actual witness at depth d ≤ r has length below η times that of x and bₛ ≥ Z. Indeed take a maximizing pair for the actual initial flag and use the preceding comparison.

# Bounding the entropy of the next trit

Write u for the seed and M entering colors of x. Define

```math
G(u)=\log\max\{e^{0.12},\
 1+e^{0.12-11a_L}+e^{0.12-11a_R}\}.
```

Condition on retention, the recorded positions and the prefix with starting type. At a genuine branch give the unary trit log weight zero and each direct trit log weight 0.12 − 11a for its direction. Entropy is at most the log sum of weights minus the mean log weight. At a prefix with only one choice the entropy is zero and the same upper bound works with no charge because G ≥ 0.12.

Let A★ be the charge actually incurred, zero except on retained direct steps at genuine branches. Summing the conditional bounds yields the following upper bound per trit,

```math
\frac{6\log(n+1)+\log 2}{n}
+\overline E\,\big[G(u)-0.12\,\mathbf1_{\{\mathrm{seed}=2\}}\big]
+11\,E_{\rm win} A_\star+o(1). \tag{3}
```

Here the last expectation averages over windows and positions within them and counts rejected paths as zero. Their full entropy cost is o(1). In the seed term we shifted one level because a direct step means the parent has seed 2. The other bounded terms give the same averages as over all interior heights, up to o(1).

# Paying for short witnesses once per missing subtree

Use a sliding block of B = 116 descents. Consider the 88 marked levels from depth 20 through 107 in the block, with depth measured down from its root. At each marked x count the appropriate a for a direct step if either of the following holds.

- There are fewer than three sites on the comparison side at that height inside the block root.

- There are at least three such sites and Z > 0. Some witness with dₛ ≤ r and bₛ ≥ Z in that direction has length below η times the length of x.

Let W be the sum over the 88 levels along the chosen path. Then W ≤ 31. This test depends just on the block root type and the path. The rule outside the three-site boundary follows the actual differing site, taking its first child as tₛ and the next site in that direction as the new difference. It works even without a competing realization. For a step charged in (3) either rule suffices when applicable. Therefore

```math
E_{\rm win}A_\star\le \overline E W/88+o(1).
```

Indeed for each possible depth in the block, the rule dominates the charged step pointwise, and any fixed shift in the averaging heights costs o(1). The block may extend past an end of the n-step window, remaining inside the full path except at boundedly many heights.

A **hole** is a maximal subtree of physical mass below η relative to the block root, through depth B. These subtrees are disjoint. Their union has Q mass at most 2ᴮη, and its mean P mass tends to zero by the relative entropy to Q on fixed blocks. Restrict attention for now to paths avoiding holes.

For each counted interior site x under the second rule, choose one qualifying witness. Its physical mass makes it lie in a hole. Replace that hole by its first binary descendant H along the unary chain, which exists at or above this witness. The replacement preserves its R₀ mass. Write k′ for the height of H and l = j − k′. The witness depth d satisfies l ≤ d ≤ r ≤ 9. Its contribution bₛ is at most wₗ v(H). For l = d this follows by the computed lower bound. For l = d − 1 the two children of H have digit 2, so v(H) ≥ 1.309, whereas 0.449 w(d − 2) ≤ 0.674 w(d − 1), writing w(i) for wᵢ. For all smaller l use v(H) ≥ 0.449. Equation (1) now gives

```math
R_0(x)\,a\le 1.1\,R_0(H)\,q^l w_l. \tag{4}
```

At a given level each x is counted once. When l < 0, H occupies an interval of j-sites and x lies outside it, at distance at most three. At most two L steps are possible among the three positions on its left, and likewise for R on its right. Thus the total coefficient before the factor 1.1 at negative l is at most 4 times the sum of qˡ there, equal to 8.

## Overlap at the nine lower levels and the level of H

For 0 ≤ l ≤ D the finite check below bounds the combined coefficient, before the same factor 1.1, by **66.9375**. Here are the exact tests. Take the ancestor of H nine levels above it, with three sites on either side. Its seven digits and trit directions are obtained by expanding a nine-digit parent word with either entering color and taking a seven-site subword. Nine digits suffice since each site has at least one child. We omit words containing triples, five alternating digits or four consecutive complete double runs. The alternating pattern has three consecutive interior singletons, and four complete doubles also violate smoothness. This gives 42 collars. Expand through nine further levels in all orientations, retaining the descendants of the central site as possible positions of H. The extension to a bilateral hierarchy justifies the collar even if a block end is near.

At height k′ + l examine every direct x pointing into this central interval or across part of it, up to three sites outside. From its sibling follow l successive differing positions as above. A site with a charge to H must still have a special prefix at depth l − 1 for l positive since l ≤ r. For a digit tₛ already appended by depth l, it can give this charge only if its single-child chain first reaches seed 2 at H itself. Indeed a previous 2 would already be its witness. The list C in the code tracks exactly these positions.

For a digit to be appended after depth l the prefix must still be special at l. The site H must be at the current difference or within two more sites along the row. Let i be its offset from the difference. If i is zero it needs at least one further level. If i is one and the intervening digit is a, at least 1 + a levels are needed. If i is two, the intervening pairs 11, 12, 21 require at least 3, 4, 5 levels respectively, and 22 cannot be passed. To verify these bounds expand the intervening prefix and remove its first child at each step, then allow one level for reaching a child of H. A prefix of length at least three never shrinks below three. A pair 11 leaves one site, 12 can leave 11 at best, and 21 leaves 12 or 21. These are necessary conditions, so counting all the indicated positions is an upper bound. This proves that the enumeration covers all assignments to H.

Combining (4) with the negative levels gives 1.1(8 + 66.9375) < 83. Hence the interior contribution to the R₀ expectation of W over paths avoiding holes is at most 83 times the R₀ mass of the holes.

## Boundary contribution and relative entropy

Let s be the delay of the block root to the first binary node. At most six marked steps on any path can satisfy the boundary rule. Each earlier direct step in that direction provides a separate site on that side at every deeper level. For s < 14, at each depth i ≥ 20 there are at most six possible sites, each with R₀ probability at most 1.1(2.21/0.449) times q to the power s − i by (1). Summing the geometric series and using the deterministic bound gives an R₀ expected boundary charge at most 0.35 m(u), where u is the truncated block root type and

```math
m(u)=\min(6,100q^{s-20}).
```

For s ≥ 14 use m = 6, so M entering colors suffice. Put λ = log(1 + 31/83)/31. The chord bound exp(λW) ≤ 1 + W/83 gives, conditional on the root,

```math
E_{R_0}[\mathbf 1_{\rm avoid}\exp(\lambda W)]
\le 1+0.35m(u)/83.
```

The missing mass of the holes paid for the interior term. Apply the variational inequality for relative entropy with log test λW on avoiding paths and −J on the holes. Average, let h tend to infinity at fixed J and then send J to infinity. The bounded loss on the holes vanishes since their average P mass tends to zero. Thus, in upper-limit notation,

```math
\begin{aligned}
11E_{\rm win}A_\star
&\le \frac{11}{88\lambda}
\left(116\cdot0.000107+\frac{0.35}{83}\overline E m(u)\right)+o(1)\\
&\le 0.152+0.053\,\overline E m(u)+o(1). \tag{5}
\end{aligned}
```

# A finite pressure bound

Set f(u) = G(u) − 0.12 times the seed-two indicator + 0.053 m(u). Each possible child type knows M − 1 entering colors. In the next expression maximize over its unknown last bit separately for each child. The check below constructs a positive vector v★ on the 16384 truncated states satisfying

```math
e^{f(u)/5}\sum_{\text{child }i}
\max_{\text{last bit}}v_\star(u_i)
\le 1.572\,v_\star(u). \tag{6}
```

For any actual downward transition probabilities the log sum on the left, excluding the exponential factor, dominates their entropy plus the mean child log v★. Summing down the path telescopes, and the positive finite vector has bounded log. The entropy lower bound on the path therefore implies

```math
\overline E f\le 5\log(1.572/\ell)
 +5\log(b/\ell)/999+o(1)<0.235+o(1).
```

Using (3) and (5), the upper limiting entropy per trit is below 0.235 + 0.152 + 0.0056 = 0.3926. This contradicts (2). The contradiction rules out every sequence with the assumed little-o cancellation cost and gives the absolute exponential bound after increasing C for bounded heights.

# Consequences

Fourier inversion gives an O(h⁻¹ᐟ²) bound for the largest atom of U by integrating the estimate with w = 1. For the signed difference R − L take z = ξ and w = ξ², ignoring the unit factor ξ⁻ʰ. The separation is again |1 − ξ|. Both statistics thus have exponentially uniform residues modulo every fixed integer, also jointly with the lower address in the sense of convergence to uniform residues times the actual lower-address law. This last assertion follows separately for each statistic by Fourier inversion and duality over F.

For a physical interval of length N in a smooth row, take h equal to the integer part of half the base-two logarithm of N. Two partial tiles cost at most 2ʰ⁺¹/N. Complete unary tiles with delay at least h/2 have length at most a constant times b to the power h/2. There are O(Nℓ⁻ʰ + 1) complete tiles by the lower growth bound and absence of triples. The long delays therefore cost an exponentially small fraction in h. Shorter delays reduce to binary tiles with at least h/2 remaining levels. Taking k ≤ h/2000 extends the exponential estimate to such intervals with modified constants, including intervals of the classical word.

# Reproducible checks

Run the three JavaScript blocks consecutively in one scope. The first counts collars, special masks and overlap. Positions are zero based. Row trit directions 1, 0, −1 mean L, U, R.

```javascript
const D=9, M=13, n=1<<M
// The first depth with a forced visible pair, or D+1 if none.
function cutoff(t,d){
  let r=0
  for(let f of [0,1]){
    let u=D+1
    for(let j=0;j+1<t.length;j++){
      if(!f) u=Math.min(u,Math.max(d[j],d[j+1]))
      f=+(!f || t[j]==1)
    }
    r=Math.max(r,u)
  }
  return r
}
// Input t as a bit mask, first symbol in the least significant bit.
function special(m,l){
  let w=[],t=[],d=Array(l).fill(D+1)
  for(let i=0;i<l;i++){
    let a=1+(m>>i&1), c=w.length%2?3-a:a, y=[]
    t.push(a)
    for(let [b,j] of w){
      for(let u=0;u<b;u++) y.push([c,j])
      c=3-c
    }
    y.push([a,i])
    for(let [b,j] of y) if(b==2) d[j]=Math.min(d[j],i+1)
    w=y
  }
  return cutoff(t,d)>l
}
const S=Array.from({length:D+1},(_,l)=>
  Array.from({length:1<<l},(_,m)=>special(m,l)))
function collars(){
  let h=new Map()
  for(let m=0;m<512;m++) for(let a of [1,2]){
    let p=Array.from({length:9},(_,i)=>1+(m>>i&1))
    if(/111|222|12121|21212|11221122|22112211/.test(p.join('')))continue
    let b=[],v=[]
    for(let i=0;i<9;i++){
      let c=i%2?3-a:a
      b.push(c); v.push(p[i]==1?0:1)
      if(p[i]==2){ b.push(c); v.push(-1) }
    }
    for(let j=3;j+3<b.length;j++){
      let u=b.slice(j-3,j+4),t=v.slice(j-3,j+4)
      h.set(u.join('')+t.join(''),{a:u,t,p:3,q:4})
    }
  }
  return [...h.values()]
}
function overlap(){
  let count=0,peak=0
  function descend(rows){
    let r=rows.at(-1),{a,p,q}=r
    if(rows.length<=D){
      for(let first of [1,2]){
        let b=[],t=[],f=[],c=first
        for(let h of a){
          f.push(b.length)
          b.push(c); t.push(h==1?0:1)
          if(h==2){ b.push(c); t.push(-1) }
          c=3-c
        }
        f.push(b.length); r.f=f
        rows.push({a:b,t,p:f[p],q:f[q]})
        descend(rows); rows.pop()
      }
      return
    }
    let score=new Float64Array(q-p)
    for(let l=0;l<=D;l++){
      let row=rows[D-l], inc=Math.min(1.5**l,7)
      for(let x=row.p-3;x<row.q+3;x++){
        let e=row.t[x]
        if(!e || x<row.p&&e<0 || x>=row.q&&e>0)continue
        let z=x+e,m=0,C=[]
        for(let i=0;i<l;i++){
          let u=rows[D-l+i],f=u.f
          C=C.filter(y=>u.a[y]==1).map(y=>f[y])
          let y=e>0?f[z]:f[z+1]-1
          C.push(y); z=y+e
          m+=(rows[D-l+i+1].a[y]-1)<<i
        }
        if(l && !S[l-1][m%(1<<(l-1))]) continue
        for(let w of C) if(w>=p && w<q && a[w]==2) score[w-p]+=inc
        if(!S[l][m]) continue
        for(let i=0;i<3;i++){
          let w=z+i*e
          if(w<p||w>=q||a[w]!=2)continue
          let need=i==0?1:i==1?1+a[z]:2*a[z]+a[z+e]
          if(i==2 && need==6) continue
          if(need<=D-l) score[w-p]+=inc
        }
      }
    }
    for(let k=p;k<q;k++) if(a[k]==2){
      count++; peak=Math.max(peak,score[k-p])
    }
  }
  for(let r of collars()) descend([r])
  return [count,peak]
}
```

A state index is the seed bit times 2ᴹ plus the entering colors as bits, first in the least significant position. Digit 1 gives bit zero. In the census the seed instead occupies the least significant bit. The permutation A is passage across digit 1, and passage across 2 is obtained by flipping the first bit after A and applying A again. The recursions follow by splitting off the first color. The function penalty computes 10⁸ times Z.

```javascript
// U[k][seed*2^k + p] advances the k color bits across seed+1.
const U=Array.from({length:M+1},(_,k)=>new Uint32Array(2<<k))
for(let k=1;k<=M;k++){
  let m=1<<k
  for(let p=0;p<m;p++){
    let c=(p&1)*(m/2),b=U[k-1][(p>>1)+c]
    U[k][p]=2*b+1-(p&1)
    U[k][p+m]=2*U[k-1][b+c]+1-(p&1)
  }
}
// 10^8 times the upper and lower bounds for v.
const hi=new Int32Array(2*n)
const lo=Array.from({length:M+1},(_,k)=>new Int32Array(1<<k).fill(1e9))
function lengths(){
  let L=Uint32Array.of(1,2),A=Uint32Array.of(1,0)
  for(let j=1;j<21;j++){
    let G=new Uint32Array(2*L.length),R=new Uint32Array(G.length)
    for(let i=0;i<L.length;i++){
      let u=A[i]^1
      G[2*i]=L[i]; G[2*i+1]=L[i]+L[u]
      R[2*i]=2*A[i]+1; R[2*i+1]=2*A[u]
    }
    L=G; A=R
  }
  let mn=1e9,mx=0
  for(let i=0;i<L.length;i++){
    let p=(i>>1)%n,z=(i&1)*n+p
    hi[z]=Math.max(hi[z],21476*L[i]+973000)
    if(!(i&1))continue
    mn=Math.min(mn,L[i]); mx=Math.max(mx,L[i])
    for(let k=0;k<=M;k++){
      let r=p%(1<<k)
      lo[k][r]=Math.min(lo[k][r],18359*L[i]-839000)
    }
  }
  return [mn,mx,lo[1][1]]
}
const weight=(i,x)=>Math.min(x,Math.floor(7*x/1.5**Math.max(i,0)))
function penalty(p){
  let w=[],t=[],d=Array(D).fill(D+1),v=[]
  for(let i=0;i<D;i++){
    let k=M-i-1,c=1+(p>>i&1),r=p>>(i+1),y=[]
    function append(j){
      y.push([c,j])
      if(c==2 && d[j]>D){
        d[j]=i+1
        v[j]=Math.min(weight(i+1,lo[k][r]),weight(i-1,44900000))
      }
      r=U[k][r+((c-1)<<k)]
    }
    for(let [a,j] of w){
      for(let u=0;u<a;u++)append(j)
      c=3-c
    }
    t.push(c); append(i); w=y
  }
  let r=cutoff(t,d)
  if(r>D)return 0
  let result=1e9
  for(let f of [0,1]){
    let h=0
    for(let i=0;i<D-1;i++){
      if(!f && Math.max(d[i],d[i+1])<=r) h=Math.max(h,Math.min(v[i],v[i+1]))
      f=+(!f || t[i]==1)
    }
    result=Math.min(result,h)
  }
  return result
}
```

The last block uses scaled integers. For exp(p/q) the reciprocal of (1 − p/(32768q)) to the power 32768 is an upper bound. Each division rounds upward, including the repeated squarings. The fifth root is rounded upward by integer search. Numeric integer arguments formed before conversion to BigInt are below 2⁵³. In weight, multiplying numerator and denominator by 2 to the power i gives integer division of this size and the denominator is at most 3⁹. A nonintegral quotient is separated from an integer by at least 1/3⁹, so the downward rounding is safe. The overlap score uses exact dyadic increments.

Starting with a constant positive vector, take 99 updates with these upper weights as v★. The final update reports an upper bound in millionths on the largest coordinate ratio in (6).

```javascript
const unit=10n**13n
const ceil=(x,y)=>(x+y-1n)/y
function expUp(p,q){
  let m=32768n*BigInt(q)
  let a=ceil(unit*m,m-BigInt(p))
  for(let i=0;i<15;i++)a=ceil(a*a,unit)
  return a
}
function root5(x){
  let a=0n,b=4n*unit,y=x*unit**4n
  if(b**5n<y)throw Error("large root")
  while(b-a>1n){
    let m=(a+b)>>1n
    if(m**5n>=y)b=m
    else a=m
  }
  return b
}
function pressure(){
  let h=Array.from({length:n},(_,p)=>penalty(p))
  let weights=[],next=[],g=expUp(12,100)
  for(let z=0;z<2*n;z++){
    let p=z%n,b=Math.max(130000000,hi[z])
    let term=x=>expUp(12*b-1100*h[x],100*b)
    let a=unit+term(n-1-p)+term(U[M][z])
    let r=z>=n?0:!p?14:32-Math.clz32(p&-p)
    let u=20-r, d=3**u, m=Math.min(6*d,100*2**u)
    let w=expUp(53*m-(z>=n?120*d:0),5000*d)
    weights.push(ceil(root5(a>g?a:g)*w,unit))
    let c=(p&1)*n,x=p>>1,y=U[M-1][x+c/2]
    next.push(z<n?[x+c]:[x+c,y+c])
  }
  let v=weights.map(()=>unit)
  for(let j=1;j<=100;j++){
    let u=weights.map((w,z)=>{
      let s=0n
      for(let i of next[z])s+=v[i]>v[i+n/2]?v[i]:v[i+n/2]
      return ceil(s*w,unit)
    })
    if(j==100)return Math.max(...u.map((x,i)=>Number(ceil(1000000n*x,v[i]))))
    v=u
  }
}
console.log(collars().length,S.map(x=>x.filter(Boolean).length),overlap())
console.log(lengths(),pressure())
```

The outputs are 42 collars, special-mask counts [1, 2, 4, 7, 10, 13, 16, 18, 18, 18], 413343 candidate binary positions with peak 66.9375, length census [2497, 10210, 130978620] and ratio bound 1571156 millionths. The last census entry is the scaled lower bound for binary nodes whose children have digit 2.
