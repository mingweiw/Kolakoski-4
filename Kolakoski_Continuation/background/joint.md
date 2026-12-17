# Joint Fourier decay at every nontrivial frequency for Kolakoski trit counts

https://chatgpt.com/space/page_b9417c9e83dc8191946c74acfa9a3af0

**Theorem.** Expand seed 2 through h alternating run integrations in arbitrary entering colors. For each leaf let U, L, R be the counts of singleton, first-of-double and second-of-double steps. Let F of modulus at most one depend on the type and offset in the enclosing bottom k-tile, with k ≤ h/1000. In particular it can depend on the bottom digit and the first k trits upward. Uniformly in the colors, F and all unit complex z, w,

```math
\left|\frac{1}{N}\sum_{\mathrm{leaves}}Fz^U w^R\right|
\le C\exp\!\left(-ch\,\max\{|1-z|,|1-w|\}^2\right),
\tag{1}
```

where N is the number of leaves and c, C are absolute positive constants.

The entire histogram (U,L,R) therefore has largest atom **O(1/h)**. The two free counts (U,R) become jointly uniform modulo every fixed integer, exponentially fast and asymptotically independent of the lower address. For a contiguous physical interval of length N in the classical Kolakoski word the corresponding joint bound is O(1/log N). The estimate at z = w = 1 gives no cancellation of the ordinary digit imbalance.

# The two remaining directions

This proof extends [Exponential cancellation of singleton counts](https://chatgpt.com/space/page_99ed032b08608191a7be5e8a9c13d5c0), called the singleton theorem below. That theorem proves (1) with the maximum replaced by the minimum of |1 − z| and |1 − z/w|. We give the additional argument near z = 1. Reading each row in reverse interchanges L and R, replacing the weights by a common factor wʰ times the character with parameters z/w and 1/w. Reversal is a bijection on tile types and offsets and preserves the allowed lower tests. This will also cover z close to w.

Put δ = |1 − w|. Work first with

```math
\delta>0,\qquad |1-z|\le 10^{-8}\delta.
\tag{2}
```

We prove exponential decay in hδ². In this region we can compare certain differences in the R counts even when the U counts are unknown. On the left side of a marked tile we reverse the reading convention locally, so the large weight w counts first children of doubles there.

## Probability estimates that enter the proof

We recall the estimates and notation from the singleton theorem and [exponential path tilt argument](https://chatgpt.com/space/page_8307ab65ec4c81918450ddfafb2098c4). A j-tile has a seed digit and j entering colors in downward order. Its two children, if binary, have the same digit. Distinct runs have alternating digits. Each finite tile and its hierarchy occur in a bilateral smooth row, by integrating a row containing the seed in the chosen colors. In particular no row has triples. One can recover the parent type and position from the child type and upward trit by inverting passage through a digit. The latter is the permutation

```math
g_a(cu)=(3-c)g_c^a(u).
```

The numerical growth inputs in the singleton theorem give length at least a constant times ℓʲ for seed 2 and at most a constant times bʲ for either seed, where ℓ = 1.49992 and b = 1.50008. To recall the reference law R₀, at a binary site put v = L₁₈₀/b¹⁸⁰, using the length after 180 integrations. At a unary site with first binary descendant y after r ≤ 180 steps put v = max(3b⁻¹⁸⁰, b⁻ʳ v(y)), and use 3b⁻¹⁸⁰ for longer delays. Choose children proportionally to v. At heights at least 360 the following bounds hold, proved from the two affine growth estimates in the singleton theorem,

```math
\begin{aligned}
\frac{18359L_{21}-839000}{10^8}&\le v\le
\frac{21476L_{21}+973000}{10^8},\\
\sum_{\rm children}v_i&\le1.50008001\,v.
\end{aligned}
```

The lower bound is used only for binary sites. Binary v lies in [0.449, 2.21] and is at least 1.309 if its children have digit 2. If x at height j is a direct child of a binary node and H at height k′ is binary, both in a fixed block of 116 descents, telescoping gives

```math
R_0(x)\le1.1\,q^{j-k'}\frac{v(x)}{v(H)}\, R_0(H),
\qquad q=3/2.
\tag{3}
```

Suppose decay in (2) fails. Take a sequence with h tending to infinity and negative log modulus of the normalized sum equal to o(hδ²). At each tile above height k let S be its unnormalized weighted sum using only internal multipliers and A its normalized sum. Descend with probabilities P proportional to the moduli of the child sums, and write ρ for the modulus of the parent sum divided by the sum of those moduli. Stop at k₀ = max(360,k). The physical law Q uses length shares. The path likelihood identity gives

```math
D(P\Vert Q)+\sum_x P(x)(-\log\rho(x))
\le-\log |A(\mathrm{root})|=o(h\delta^2).
```

Indeed the step log likelihood ratio equals the change in log |A| plus log ρ. The sum uses nonterminal nodes. Overbars will denote P expectation averaged over interior heights. Omitting a bounded number of heights at either end changes bounded averages by o(1).

With d = h − k₀ the descent entropy is at least h log ℓ − k₀ log b − O(1) − o(h), by the terminal length shares under Q. Relative entropy to R₀ per step has upper limit below 0.000107 by telescoping its probability lower bounds v(child)/(1.50008001 v(parent)). Here log v is bounded and the upper limit is at most log(1.50008001/ℓ) + log(b/ℓ)/999.

Take n = 10000. At fixed m from k₀ + 9 through h − n, consider the conditional entropy of the next n upward trits given the type at m. Average this entropy over m and divide by n. Its lower limit exceeds 0.4046. In fact the lower type and trits are equivalent to the window root type and index of the marked m-site. The chain rule thus gives the window descent entropy plus the difference of the root and lower type entropies. The differences telescope in the average. Using the upper bound (m + 1) log 2 at the low end gives the lower limit

```math
\log\ell-\frac{\log(b/\ell)+\log 2}{999}>0.4046.
\tag{4}
```

## Retained paths and common digits

Use the singleton theorem's retention argument with δ as the error scale. In the window extended nine levels lower, mean total variation to physical sampling tends to zero and mean conditional phase loss is o(δ²) by the path likelihood bound. Indeed the one-step mean squared error in the complex direction transported to the parent is 2(1 − ρ). Cauchy–Schwarz bounds the squared error at any of the fixed depths by 2(n + 9) times the conditional expected sum of −log ρ. Take α and η tending slowly to zero. Outside windows of vanishing probability the conditional total variation is below αη/2 and phase loss is o(αηδ²). Every subtile of physical share at least αη then has direction within o(δ) of the root direction after transport. Discard also paths whose marked m-tile has share below α. This costs at most 2ⁿα plus the variation error.

On retained paths record the last three positions of each of L and R in the upward window, padded by zeros. At any common prefix with the same initial type and records, the current j-tile x is identical. If an immediate L competes with a different trit then three more L steps remain in both contexts, or the records would differ. This provides three sites to the right in both realizations. An immediate R gives the reflected comparison on the left.

Start just outside x on the comparison side. The first sites differ since one is the sibling of x, the other the start of a different run. From the differing digits 1 and 2, one descent gives a common first outward child t₁, then differing sites again. At each further descent expand the entire common part and append the first child tₛ of the current differing sites. The next sites differ again. Three available sites suffice indefinitely because they expand to at least four and only one is consumed. The corresponding common digits have identical full types by the matching colors at the cut and the identical intervening word. The outward colors are the exit colors of x on the right, and the complement of its entering colors on the left.

For each tₛ let its witness be the first digit 2 on its single-child path, including itself when it equals 2. Denote its depth below j by dₛ, or infinity if beyond D = 9. If its length is at least η times that of x in the direct realization, both copies have physical share at least αη in their windows. Their identical directions before transport and the same fact for x force the relative path multipliers at tₛ with respect to x to agree between contexts to o(δ). The extra path down to the witness has identical multipliers. Reversal here changes only the bookkeeping of jumps, so all comparisons of actual sums are at identical tiles in the original orientation.

# A finite comparison of four sites

In the outward reading direction let J be the change in the cumulative R count from x to a specified neighbor at the same height, always using the original R count. Thus descending to a child adds 1 at a second child on the right, and at a first child of a double when reading outward to the left. For the three sites immediately beyond x we can always write their counts relative to x as in the following table. A is the digit of x and B the other digit. Here s = 1 on the right and s = −1 on the left. X and Y are free integer constants, allowed to vary separately between realizations.

| Digits in outward order | Three relative counts |
| --- | --- |
| AABB | s, s, 2s |
| AABA | s, X, Y |
| ABAB | X, X + s, Y |
| ABBA | X, X + s, Y |
| ABAA | X, Y, Y + s |

These are all possibilities without triples. For AABB the two consecutive double runs have sibling parents 22. For ABAB the two middle singleton runs have sibling parents 11. All other fixed differences come directly from siblings. Allowing the free constants to vary independently only enlarges the possibilities.

## Three states for the jump to the right

Track one label on the downward path. It is 0, 1, 2 according as the jump in R count to the immediate neighbor on the right is 1, 0, or negative. Initialize the top root with label 0. A singleton preserves the label, a first child of a double resets it to 0 and a second child increases it by one with saturation at 2. Indeed a first child has jump 1, and from a final child to the next run start the jump equals the parental jump less that child's R increment. Initialization can be arbitrary among the three states because any time the neighbor is present inside the window the path had a resetting first child. In particular only these three cases occur.

At a rightward comparison, a direct L with parental label i has its **second** neighbor's jump equal to 1 − i when i = 0 or 1. This neighbor is the first child of the next parent. For a delayed comparison whose first step is U with parental label j, its **first** neighbor's jump is 1 − j for j = 0 or 1. Label 2 imposes no restriction in either test. For a delayed comparison starting R use the unrestricted test as well. On the left no label restrictions are needed.

## Testing individual witnesses and pairs

Descend the three neighbor entries together. At each step record the first child's relative count and then omit this child, keeping the next three entries. The initial color is tₛ. The count recorded at each step is a known offset plus one of the free constants or zero. In comparing the two realizations, one direct and the other delayed, we obtain the following tests.

- For an individual tₛ with both counts known, the difference of offsets is an exact integer.

- For two appended digits whose free labels, including the zero label, agree within each realization, subtract the two differences of offsets. The unknown constants cancel.

In each test use the integer k′ so obtained if it meets the applicable rule,

```math
\begin{array}{ll}
 |1+w|\ge 0.02 & |k'|\in\{1,2\},\\
 |1+w|<0.02 & k'\ \mathrm{odd}.
\end{array}
```

Every offset starts with magnitude at most 2 and increases by at most 9. Hence the test integer has magnitude at most 44. Under the first rule |1 − w to the power k′| is at least 0.02δ. Under the second rule this modulus is at least 2 − 44(0.02) by comparison with −1. The extra contribution of z to a test changes a unit factor by at most 4(n + 9)|1 − z|, less than 0.001δ under (2). Thus in an individual test its witness must be missing or shorter than η times x. For a pair at least one must be missing or shorter. Otherwise the relative multipliers would agree to o(δ), contradicting the separation. In the code the rules are called modes 2 and 3.

# Charges and entropy prices

Use M = 13 entering colors. For a binary witness at depth d let v⁻ be the minimum of the lower census bound over completions of its M − d known outward colors. Reversal preserves every finite expansion length. For the actual type of x let v⁺ be the maximum of the upper bound over completions of its M entering colors. Put

```math
w_l=\min(1,7q^{-l}),\qquad
B_s=\min(w_{d_s}v^-,\,0.449 w_{d_s-2}),\qquad
b_x=\max(1.3,v^+(x)).
```

Round Bₛ down to a multiple of 10⁻⁸ and use zero for a missing witness. Each test has value Bₛ for a single witness and the smaller B for a pair. For fixed direct and delayed patterns take the largest test value, using zero if no tests apply. Take the minimum over the allowed pattern pairs. This gives a lower bound on the largest B of a short witness whenever the two steps compete. A missing witness contributes zero, so a positive lower bound implies an actual short witness.

## Restriction on the left

For the leftward comparisons use also the consecutive pair argument of the singleton theorem. Just before tₛ, let fₛ = 0 if the differing digit 1 has an immediate sibling ahead and fₛ = 1 otherwise. Then

```math
f_{s+1}=\mathbf1\{f_s=0\ \text{or}\ t_s=1\}.
```

Indeed the 2 side goes to its second child, whereas the 1 side goes to the first child of a site of digit 1 for flag zero and 2 for flag one. For fₛ = 0 the two successive jumps between tₛ and tₛ₊₁ differ by one U and no second child in the reversed coordinates. Both paths first gain one second child and the next first child adds U on exactly one side. This forces a mismatch since the reversed singleton factor z/w satisfies |1 − z/w| ≥ δ − |1 − z|.

Let r be the first depth forcing a visible pair for both initial flags,

```math
r=\max_{f_1\in\{0,1\}}\min_{\substack{s<D\\f_s=0}}\max(d_s,d_{s+1}),
```

with empty minima infinite. Call a prefix of length l special when r > l. For the left side set Bₛ to zero if dₛ > r. This restriction will limit overlap at a hole. With those restricted values take the larger of the four-site bound above and the pair bound

```math
\min_{f_1\in\{0,1\}}\max_{\substack{s<D\\ f_s=0}}\min(B_s,B_{s+1}),
```

using zero for empty maxima. Divide by bₓ to get the guaranteed charge a_R for direct R. For direct L use the rightward four-site bound without any cutoff, divided by bₓ. Denote this by a_L(i,j) for parental labels i on the direct path and j on a competing U path. For a competing R use a_L(i,2). Since label 2 imposes no restriction, a_L(i,2) ≤ a_L(i,j).

## Why prices can depend on the parental label

At any retained direct step that competes at its prefix, charge A★ equal to the largest Bₛ/bₓ among the short witnesses on its side, using the left cutoff when applicable. Charge zero elsewhere. This is at most 0.35 and dominates every applicable guaranteed charge above. In particular a single direct realization pays enough for **all** its competitors.

For each current truncated type u take numbers H_R, H_L(i), H_U(j) in (0,1] satisfying for every i,j

```math
H_U(j)+H_L(i)e^{-11a_L(i,j)}+H_R e^{-11a_R}\le1.
\tag{5}
```

Use the negative log of the corresponding H as the price of a step, denoted by λₜ(u,i) for its parent label i. For R the label is immaterial. The next conditional trit entropy at a common prefix is bounded by the mean price plus 11 times the mean charge.

To prove this, if there is only one trit its entropy is zero. Otherwise take for each available trit the largest value of H times exp(−11A★) among the realizations of that trit. If U is present, take j from a maximizing U and i from a maximizing L when available. Each direct realization compares against this U and pays at least its guaranteed charge. When only L and R coexist use j = 2. When only U and R occur any i works. In every case the sum of the available maxima is at most one by (5). The entropy bound follows by the log-sum inequality.

Averaging over prefixes and allowing the recorded positions and one rejection bit gives an upper bound per trit of

```math
\frac{6\log(n+1)+\log 2}{n}
 +\overline E\,\lambda_t(u,i)
 +11E_{\rm win}A_\star+o(1).
\tag{6}
```

The price is a bounded function of the downward edge with its label. Averages of that function over all positions in all windows agree up to o(1) with the full height average. On rejected paths use the full word cost, negligible since their mean probability tends to zero.

# Controlling the short witnesses

The argument uses the sliding blocks of the singleton theorem with a different overlap constant. In a block of 116 descents, mark depths 20 through 107, for 88 levels. At each marked direct x count the largest short-witness charge from its actual side, obeying the cutoff on the left. If fewer than three sites are available on that side within the block, count 0.35 instead. Let W be the sum along a path, at most 31. Averaging over the block start bounds Ewin A★ by the mean of W divided by 88, up to o(1), since each fixed shift in the sampling heights changes bounded averages by o(1).

A hole is a maximal subtree of physical mass below η relative to the block root through these 116 steps. The union has mean P mass tending to zero by the Q bound 2¹¹⁶η and the vanishing mean relative entropy to Q on fixed blocks. For the interior charges on paths avoiding all holes, choose one maximizing short witness for each positive site charge. It lies in a hole. Replace that hole by the first binary descendant H along its unary chain, which exists at or above this witness and has the same R₀ mass.

For x at height j, H at height k′ and l = j − k′, the chosen witness has dₛ ≥ l. Its Bₛ is at most wₗ v(H). Indeed equality of depths uses v⁻, one intervening step gives v(H) ≥ 1.309 since H has binary children, and at larger gaps use 0.449. Therefore by (3)

```math
 R_0(x)B_s/b_x\le 1.1\,q^l w_l\,R_0(H).
```

At negative l, x is outside the interval of j-sites occupied by H and within three sites of it. At most two L's and two R's are possible among the respective three edge positions. This costs at most 8 before the factor 1.1 by geometric summation.

## Overlap at nonnegative l

For 0 ≤ l ≤ 9 the first code block gives **77.3125** as the maximum sum of qˡ wₗ over the possible assignments to one H. It enumerates a seven-site collar of the ancestor nine levels above H and all nine expansion colors. Its trit directions come from expanding nine parent digits, sufficient since every parent contributes at least one site. Exclude triples, five alternating digits and four complete consecutive double runs, all forbidden by smoothness. This gives 42 collars. In the last row retain every digit 2 descended from the central site as a possible H.

At each level l examine direct steps from positions within the central interval and up to three sites outside pointing inward. Follow the successive differing sites from the immediate sibling, always recording the first child outward and moving to the next site. On the left the prefix through l − 1 must be special when l is positive since l ≤ dₛ ≤ r. On the right there is no such restriction. For an already recorded child the first binary descendant must occur exactly at H if this child is to account for the charge. The list C in the code follows those unary chains.

For a child to be recorded after depth l, the left prefix through l must still be special in a leftward comparison. In either direction H must occur at the current difference or one or two sites farther. The minimum additional depth is one at the difference and at least 1 + a if the intervening digit is a. With two intervening digits 11, 12, 21 the respective lower bounds are 3, 4, 5. The pair 22 is impossible. Indeed expand the intervening prefix and remove its first child at each step. A length of at least three can never fall below three. The pair 11 leaves one site, 12 can leave 11 at best, and 21 leaves 12 or 21. One final descent is required after exhausting the prefix. These necessary tests overcount all possible assignments.

Thus the mean interior cost under R₀ on avoiding paths is at most 94 times the mass of holes, since 1.1(8 + 77.3125) < 94.

## Boundary and entropy of the block

Write s for the unary delay of the block root and

```math
m(u)=\min(6,100q^{s-20})
```

for the root type u. At most six direct steps along any path can use the boundary rule, since each earlier direct step in that direction contributes a different site on that side at deeper levels. For s < 14 use (3) below the first binary node. At any depth i ≥ 20 there are at most six boundary candidates of probability at most 1.1(2.21/0.449) times q to the power s − i each. Summing and using the deterministic bound gives mean boundary cost at most 0.35 m(u). For s ≥ 14 use m = 6, so M colors suffice.

Put γ = log(1 + 31/94)/31. On avoiding paths exp(γW) ≤ 1 + W/94. The missing hole mass absorbs the interior cost and gives

```math
E_{R_0}[\mathbf1_{\rm avoid}\exp(\gamma W)]
\le 1+0.35m(u)/94.
```

Apply the variational bound for relative entropy on the block, using the log test γW on avoiding paths and −J on holes. Average, let h tend to infinity at fixed J, then let J tend to infinity. Holes have vanishing mean P mass and the limiting mean block entropy cost to R₀ is at most 116 times 0.000107. Consequently

```math
11E_{\rm win} A_\star
\le \frac{11}{88\gamma}
 \left(116\cdot0.000107+\frac{0.35}{94}\overline E m(u)\right)+o(1)
\le 0.169+0.051\,\overline E m(u)+o(1).
\tag{7}
```

# Certificate and conclusion

The code constructs the prices and a positive vector V on the 49152 states given by u and the right jump label. For a downward edge t from a parent (u,i), the label i′ is given by its deterministic update. The child type u′ knows M − 1 of its entering colors. Maximize over its unknown last bit separately for each edge. For both modes the verified inequality is

```math
 e^{0.051m(u)/5}
 \sum_{t\text{ child edge}}\ 
 \max_{\text{last bit}}\Big[
 e^{\lambda_t(u',i)/5}V(u',i')\Big]
 \le 1.568\,V(u,i).
```

Take logs and apply the entropy lower bound for a log-sum with the actual P transitions. After telescoping the vector terms over all levels, the path entropy estimate gives

```math
\overline E\,[\lambda_t(u',i)+0.051m(u)]
\le 5\log(1.568/\ell)+5\log(b/\ell)/999+o(1)
<0.222+o(1).
```

Equations (6) and (7) give an upper limiting entropy below 0.222 + 0.169 + 0.0056 = 0.3966. This contradicts (4), proving exponential decay under (2).

By reversal the same bound holds for |1 − z/w| ≤ 10⁻⁸δ with δ positive. In both cases the maximum in (1) is at most (1 + 10⁻⁸)δ. Elsewhere the minimum from the singleton theorem dominates that maximum divided by 1 + 10⁸, by the triangle inequality. At the trivial character use the bound one. Together these prove (1).

## Fourier consequences

For a fixed modulus every nonconstant joint Fourier mode has positive separation in (1). Fourier inversion and duality over F give exponentially small total variation between the joint law of the lower address and the residue pair, and the product of the actual lower-address law and the uniform residue pair. The same holds for any fixed finite abelian quotient of the two counts.

Integrating on the full two-dimensional torus gives O(1/h) because the squared maximum dominates half the sum of the two squared chord distances. This bounds the largest joint atom of (U,R), hence of (U,L,R) since the three counts sum to h. It also upper bounds the mass in any collection of m specified histogram cells by O(m/h).

For any physical interval of length N in a smooth row take h equal to the integer part of half the base-two logarithm of N. Cut tiles cost at most 2ʰ⁺¹/N. The number of complete tiles is O(Nℓ⁻ʰ + 1) by the binary lower bound and absence of triples. A unary delay of at least h/2 gives length at most a constant times b to the power h/2, hence exponentially small total share in h. Shorter delays contribute a common factor per tile followed by at least h/2 binary-rooted levels. With k ≤ h/2000 the estimate passes to the interval with modified constants. This proves the logarithmic atom bound and power decay for all fixed nonconstant joint residue modes.

# Reproducible checks

Run the following four JavaScript blocks in one scope. The first computes the overlap bound. A trit direction of 1 is L, −1 is R, and 0 is U. A positive direction points right.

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
        if(e<0 && l && !S[l-1][m%(1<<(l-1))]) continue
        for(let w of C) if(w>=p && w<q && a[w]==2) score[w-p]+=inc
        if(e<0 && !S[l][m]) continue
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

The next block constructs the color permutations and length bounds. In pressure states the seed bit is high and colors follow in order from the low bit. In the length census the seed is the low bit. Digits 1 and 2 correspond to bits zero and one. The permutation A advances across digit 1. Advancing across 2 flips the first bit after A and applies A again. All the bounds on v and the witness values are scaled by 10⁸. The division in weight has exact dyadic inputs and the corresponding integer denominator is at most 3⁹. The distance of any nonintegral quotient from an integer is therefore at least 1/3⁹, ensuring safe downward rounding with the numbers here.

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
function leaders(p){
  let w=[],t=[],d=Array(D).fill(D+1),v=Array(D).fill(0)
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
  let z=v.map((x,i)=>d[i]<=r?x:0),pair=1e9
  for(let f of [0,1]){
    let h=0
    for(let i=0;i<D-1;i++){
      if(!f)h=Math.max(h,Math.min(z[i],z[i+1]))
      f=+(!f || t[i]==1)
    }
    pair=Math.min(pair,h)
  }
  return {t,v,z,pair}
}
```

This block implements the five patterns, the two kinds of conflicts and the minimum over patterns of the largest available conflict value. The arguments of each rightward test are the labels i and j in that order. The index 3i + j runs from 0 to 8.

```javascript
// Each row stores the three neighbors, excluding x.
// Group 0 has a known jump, groups 1 and 2 have free constants.
function patterns(a,direct,left,j){
  let b=3-a,s=left?-1:1
  if(direct){
    let p=[]
    if(left || j==0 || j==2)
      p.push([[a,b,b],[0,0,0],[s,s,2*s]])
    if(left || j==2) p.push([[a,b,a],[0,1,2],[s,0,0]])
    else p.push([[a,b,a],[0,0,2],[s,1-j,0]])
    return p
  }
  let g=left||j==2?1:0,y=g?0:1-j
  return [
    [[b,a,b],[g,g,2],[y,y+s,0]],
    [[b,b,a],[g,g,2],[y,y+s,0]],
    [[b,a,a],[g,2,2],[y,0,s]]
  ]
}
function trace(t,row,left){
  let [a,g,v]=row,h=[]
  for(let c of t){
    let A=[],G=[],V=[]
    for(let k=0;k<3;k++){
      for(let i=0;i<a[k];i++){
        A.push(c);G.push(g[k])
        V.push(v[k]+(left?+(a[k]==2&&i==0):i))
      }
      c=3-c
    }
    h.push([G[0],V[0]])
    a=A.slice(1,4);g=G.slice(1,4);v=V.slice(1,4)
  }
  return h
}
function conflicts(t,a,left,mode){
  let tests=d=>mode==2?Math.abs(d)==1||Math.abs(d)==2:d%2!=0
  let rows=(direct,j)=>patterns(a,direct,left,j).map(x=>trace(t,x,left))
  function compare(X,Y){
    let C=[]
    for(let i=0;i<D;i++){
      let d=X[i][1]-Y[i][1]
      if(!X[i][0] && !Y[i][0] && tests(d)) C.push([i,i])
      for(let k=0;k<i;k++){
        if(X[i][0]==X[k][0] && Y[i][0]==Y[k][0]
          && tests(d-X[k][1]+Y[k][1])) C.push([i,k])
      }
    }
    return C
  }
  function cross(i,j){
    let C=[]
    for(let X of rows(true,i)) for(let Y of rows(false,j)) C.push(compare(X,Y))
    return C
  }
  if(left)return cross(2,2)
  return Array.from({length:9},(_,u)=>cross(Math.floor(u/3),u%3))
}
function charges(mode){
  let cache=[],out=[]
  function value(C,b){
    let v=1e9
    for(let test of C){
      let w=0
      for(let [i,k] of test) w=Math.max(w,Math.min(b[i],b[k]))
      v=Math.min(v,w)
    }
    return v
  }
  for(let p=0;p<n;p++){
    let {t,v,z,pair}=leaders(p)
    let mask=t.reduce((s,c,i)=>s+((c-1)<<i),0)
    if(!cache[mask])cache[mask]=[1,2].map(a=>
      [conflicts(t,a,false,mode),conflicts(t,a,true,mode)])
    out[p]=cache[mask].map(([R,L])=>
      [R.map(C=>value(C,v)),Math.max(pair,value(L,z))])
  }
  return out
}
```

The last block constructs prices and certifies the pressure inequality. The array L holds the nine guaranteed numerators for direct L, and R the one for direct R. The floating search merely proposes H_R and H_L. After rounding each candidate down to an integer on scale 10¹³, define H_U(j) by subtracting from one the upward rounded sum of the R contribution and the largest L contribution in (5). All seven values must belong to (0,1]. Thus validity of (5) is independent of the search heuristic. All factors for (5) use upper bounds, with label 2 including unrestricted competitors.

For exp(p/q), the reciprocal of (1 − p/(32768q)) to the power 32768 gives an upper bound. BigInt divisions round upward, and the fifth root is rounded upward by integer search. Integer arguments formed as numbers before conversion are below 2⁵³. Starting at a positive constant vector, the first 99 updates produce V. The 100th gives an upper bound on the maximum coordinate ratio in millionths.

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
// Choose prices. The floating search supplies candidates only.
function prices(L,R,d){
  let factors=L.map(x=>expUp(-11*x,d)),right=expUp(-11*R,d)
  let num=x=>Number(x)/Number(unit)
  let a=[2,5,8].map(i=>num(factors[i])), r=num(right)
  let w=a.map((v,i)=>[v,i==0?.5:.25]).sort((p,q)=>p[0]-q[0])
  let lo=0,hi=1
  for(let k=0;k<30;k++){
    let p=(lo+hi)/2,u=p
    for(let [v,h] of w){
      if(u<=v)break
      u=Math.max(v,u-p*h)
    }
    if(p+Math.min(p,r)+u>1)hi=p
    else lo=p
  }
  let share=Math.min(lo,r)
  let down=x=>BigInt(Math.floor(Number(unit)*Math.min(1,x)))
  let hR=down(share/r), hL=a.map(x=>down((1-lo-share)/x))
  let hU=[0,1,2].map(j=>{
    let s=0n
    for(let i=0;i<3;i++){
      let v=hL[i]*factors[3*i+j]
      if(v>s)s=v
    }
    return unit-ceil(s+hR*right,unit)
  })
  return [hR,...hL,...hU].map(x=>{
    if(x<=0n || x>unit)throw Error("price")
    return root5(ceil(unit*unit,x))
  })
}
function pressure(mode){
  let a=charges(mode),weights=[],next=[],edge=[]
  for(let z=0;z<2*n;z++){
    let p=z%n,s=+(z>=n)
    let L=a[U[M][z]][s][0],R=a[n-1-p][s][1]
    edge.push(prices(L,R,Math.max(130000000,hi[z])))
    let r=s?0:!p?14:32-Math.clz32(p&-p)
    let u=20-r,d=3**u,m=Math.min(6*d,100*2**u)
    weights.push(expUp(51*m,5000*d))
    let c=(p&1)*n,x=p>>1,y=U[M-1][x+c/2]
    next.push([x+c,y+c])
  }
  let v=Array(6*n).fill(unit)
  function child(i,j,t){
    let x=v[3*i+j]*edge[i][t]
    let y=v[3*(i+n/2)+j]*edge[i+n/2][t]
    return x>y?x:y
  }
  for(let k=1;k<=100;k++){
    let u=[]
    for(let z=0;z<2*n;z++){
      let [x,y]=next[z]
      for(let j=0;j<3;j++){
        let h=z<n?child(x,j,4+j):
           child(x,0,1+j)+child(y,Math.min(2,j+1),0)
        u.push(ceil(weights[z]*h,unit*unit))
      }
    }
    if(k==100)return Math.max(...u.map((x,i)=>Number(ceil(1000000n*x,v[i]))))
    v=u
  }
}
console.log(collars().length,overlap(),lengths())
console.log(pressure(2),pressure(3))
```

The first output gives 42 collars, 413343 tested binary positions with peak overlap 77.3125, and census [2497, 10210, 130978620]. The final census entry is the scaled lower bound on v for a binary node whose children have digit 2. The two pressure ratios in millionths are bounded by **1552143 and 1566075**, both below 1568000.
