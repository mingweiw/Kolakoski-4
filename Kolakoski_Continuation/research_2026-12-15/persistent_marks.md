# A stronger count test by following nested tiles

17 December 2026 · Proposed proof for review

Use the [single forward count](single_count.md). Write \(K=1W=122112122122\ldots,\ q=3/2,\ D_N=2\cdot3^N\). For all starts in \(W[0:D_N)\), read up to \(l\) digits, stopping earlier if \(N\) trimmed run derivatives leave a singleton. Count the starts sharing the same resulting string, including the chosen start. Let \(T_N\) be this count at a uniformly chosen start. Use any positive integer cap \(l=l_N\).

**Theorem.** The ordinary frequency of twos in \(K\) tends to \(1/2\) if
\[
  \boxed{\displaystyle
        T_N\frac{\log(N+1)+\log_+(l/q^N)}{N}\longrightarrow0
                \quad\text{in probability}.}                    \tag{1}
\]
Here \(\log_+ x=\max(0,\log x)\). In particular for \(l=\lfloor6q^N\rfloor\) the test is \(T_N=o_{\rm p}(N/\log N)\). This strengthens the square-root condition in the earlier proof. The hypothesis is open.

The proof works at **one specified depth**, even on a sparsely selected set of depths. Its two ingredients are a decomposition of a physical prefix into tiles carrying small digit averages and a count of sites that can escape this decomposition. The second ingredient uses overlapping blocks of ternary digits.

## 1. A finite inequality

Use the shifted tiles from §1 of the earlier proof. In brief, for \(i\ge1\) let \(P(i)=\sum_{j<i}W_j-1\), so that the \(h\)-tiles are \([P^h(i),P^h(i+1))\). A 0-tile is a single site. Each tile at positive depth is partitioned into one or two tiles of the preceding depth. There is a corresponding finite construction from either seed and a list of entering colors. At each step use alternating colors \(c\) on the successive letters, sending 1 to \(3-c\) and 2 to \((3-c)c\). A slot consists of such a type and one marked letter in its output.

The sign of a digit \(d\) is \(2d-3\). Define
\[
    \Xi_N=\frac1{D_N}\max_{0\le m\le D_N}
             \left|\sum_{x<m}(2W_x-3)\right|,
     \qquad \epsilon_N=(1+2^N)/D_N .
\]
For integers \(0\le r\le N\), and parameters \(0<\lambda<1,\ B,R>0,\ u\ge0\), we claim
\[
 \boxed{\begin{aligned}
  \Xi_N\le{}&\epsilon_N+\lambda+\Pr(T_N>B)
               +B3^{-r}+\frac{2^r l}{Rq^N}\\
            &+B\sqrt R\,e^{-u/72}
                     +\frac B{N+1}\left(1+\frac u{\lambda^2}\right).
 \end{aligned}}                                                  \tag{2}
\]
Only the tail on the right requires observation of the word. We give the proof so each cost can be checked separately.

## 2. Why a biased prefix needs persistent sites

At any positive site call the mark persistent if the absolute sign mean of its containing tile exceeds \(\lambda\) at **every** depth \(0,1,\ldots,N\). In a complete \(N\)-tile, stop if the absolute mean is at most \(\lambda\). Otherwise split and repeat on its children, down to single letters. The stopped tiles are disjoint and together contribute at most \(\lambda\) times their total length to the absolute discrepancy. The uncovered letters are precisely the persistent marks. In any prefix used for \(\Xi_N\) omit site zero and a possibly incomplete last \(N\)-tile at total cost at most \(\epsilon_N\).

It therefore suffices to count persistent sites in complete \(N\)-tiles of the sample. Discard sites with \(T_N>B\) once. For any set of \(N\)-slots the remaining sites in that set have sample fraction at most \(B\) times the **uniform slot probability** of the set. Indeed a slot determines a stopped string by the shifted endpoint construction in the earlier proof. There are \(D_N\) slots and at most \(B\) remaining sites at any one slot.

First discard the remaining sites in \(N\)-tiles of length \(L>Rq^N\). Each such tile is made of at most \(2^r\) tiles of depth \(N-r\). Those sites with at most \(l\) letters left in their smaller tile, counting themselves, occupy at most \(2^r l/L\) of the larger one. At all other sites the smaller slot determines all \(l\) letters, and stopping earlier is impossible since the stopping word extends to at least the end of the larger tile. These sites therefore have at most \(D_{N-r}\) different strings. This proves the two costs at the end of the first line of (2).

## 3. A length penalty from the successive integrations

In one abstract type let \(U_i\) be the sign mean of the entire word after \(i\) integrations from the seed, and \(X_i\) its length divided by \(q^i\). Put
\[
                         V=\sum_{i=0}^{N-1}U_i^2 .
\]
These are means of the **precursors of the whole tile**. They differ from the means on the nested smaller tiles in §2.

First choose the seed and entering colors by independent fair bits. As in the earlier proof \(X_{i+1}=X_i(1+U_i/3)\). After the first \(i\) bits, \(X_i\), \(|U_i|\) and all preceding squared means are known. The next bit orients the current word fairly, even at \(i=0\). For \(|a|\le1\),
\[
 \frac{\sqrt{1+a}+\sqrt{1-a}}2
        =\left(\frac{1+\sqrt{1-a^2}}2\right)^{1/2}
        \le e^{-a^2/8}.
\]
Multiply the successive conditional bounds with \(a=|U_i|/3\). This gives \(E_{\rm fair}[\sqrt{X_N}\exp(V/72)]\le1\). The uniform slot law weights each type by \(X_N\) relative to fair bits, since the type offers exactly its length in slots. Thus
\[
 \Pr_{\rm slot}(X_N\le R,\ V>u)\le\sqrt R\,e^{-u/72}.              \tag{3}
\]
This accounts for the first term on the second line of (2).

## 4. A count of overlapping marks

Encode a uniform \(N\)-slot by a fair marked digit and \(N\) independent uniform trits, proceeding from the mark towards the seed. Each trit tells which kind of parent produced the current mark. The possibilities are the only child of 1, the first child of 2, and the second child of 2. The earlier proof gives exactly one lift of each kind. In particular, deleting the top trits leaves the slot in the nested smaller tile.

We will also delete trits from the **bottom**. The remaining trits then describe the slot in the corresponding precursor word, with the appropriate new marked digit. Indeed the mark moves to the indicated parent at each step. All the absolute means used below depend only on the trits in the slot, irrespective of that digit. Changing it reverses the last entering color, complementing the last output without changing the offset, any earlier word or any trit. For zero trits the absolute mean is one.

Take \(2N\) independent uniform trits numbered from 0. At each \(s=0,\ldots,N\) consider the slot described by trits \([s,s+N)\), with an arbitrary marked digit. Call \(s\) good if its slot is persistent and \(V\le u\). All these tests have the same probability as under the uniform slot law by the preceding observations.

If there is a first good \(s\), consider any later good \(t\le N\). Use the overlapping trits
\[
                             [t,s+N).
\]
As a prefix at \(t\) these give a nested tile of depth \(s+N-t\), with absolute mean exceeding \(\lambda\) by persistence. As a suffix at \(s\) they give exactly the precursor used in \(U_{s+N-t}^2\) in \(V\), up to the irrelevant orientation. Each later good \(t\) therefore costs more than \(\lambda^2\) in a **different summand** of the first good mark's budget \(u\). This includes the empty overlap at \(t=s+N\).

There are at most \(1+u/\lambda^2\) good positions. Taking expectations gives
\[
     \Pr_{\rm slot}(\text{persistent},\ V\le u)
                      \le \frac{1+u/\lambda^2}{N+1}.              \tag{4}
\]
The [finite check](verify_persistent.py) constructs all slots at small depths, checks both projection rules, and tests the overlap inequality simultaneously for all thresholds. No independence between overlapping tests is needed. Applying the multiplicity bound of §2 to (3) and (4) proves (2).

## 5. Consequences for observed words

In (2) take
\[
 \begin{aligned}
  r&=\lceil\log_3(N+1)\rceil,&
  R&=2^r(N+1)\max(1,l/q^N),\\
  u&=72\log((N+1)\sqrt R),&
  H_N&=\log(N+1)+\log_+(l/q^N).
 \end{aligned}
\]
Thus \(r\le N\) for \(N\ge1\) and \(u=O(H_N)\). Under (1) take deterministic \(B=B_N\) with \(BH_N/N\to0\) and \(\Pr(T_N>B)\to0\), by choosing decreasing multiples of \(N/H_N\) on successive ranges. For each fixed \(\lambda\) the upper limit of \(\Xi_N\) is at most \(\lambda\). Now send \(\lambda\) to zero. For each large \(m\) choose \(N\) with \(D_N/3\le m\le D_N\). The absolute mean up to \(m\) is at most \(3\Xi_N\), proving the ordinary assertion. Restoring the initial 1 has vanishing effect.

Conversely if \(\Xi_N\ge\delta>0\), taking \(\lambda=\delta/4\) and \(B=c\delta^3 N/H_N\) with a sufficiently small absolute \(c>0\) gives
\[
        \Pr\{T_N>c\delta^3 N/H_N\}\ge\delta/2
\]
for all sufficiently large such \(N\), uniformly over the cap. This is a necessary obstruction to half-density failure.

For \(l\le Cq^N\) the same test works with only the first \(D_N\) digits, and even with \(o(2^N)\) edits in that sample, by the label comparison in §6 of the earlier proof. With growing caps the corresponding sufficient error bound is \(o(D_N/l)\) edits provided \(l=o(D_N)\). These are statements about the input to the count. No asymptotic estimate of the counts for the actual word follows from the proof.
