# A two-thirds bound at individual lengths

17 December 2026 · Proposed proof for review

Let \(P(n)\) count all finite smooth words of length \(n\) over the digits 1 and 2. Let \(A(n)\) count the unequal **linear** adjacent pairs in those words, with multiplicity. For example at \(n=2\) there are four words, contributing two changes. Write
\[
 D(n)=3A(n)-2(n-1)P(n).
\]
The sign of \(D(n)\) compares the probability of a change to \(2/3\) when choosing a uniform word and then a uniform one of its \(n-1\) adjacent pairs.

**Theorem.** For every \(n\ge2\),
\[
 \boxed{\quad D(n)\ \ge\
 \begin{cases}
 0 & n\equiv0,1\pmod3,\\
 -2\big(P(2j+1)-P(2j)\big)& n=3j+2 .
 \end{cases}\quad}                                                 \tag{1}
\]
Thus the probability of a change is at least \(2/3-2/((n+4)(n-1))\) at every length. Indeed \(R(k)=P(k+1)-P(k)\) is nondecreasing, so \((n-2j)R(2j)\le P(n)\), and \(n-2j=(n+4)/3\). The term in the second case is needed at some lengths. Through 250 the negative cases are \(2,5,14,20,23,29,32\). For instance \(D(32)=-28\).

We give an exact formula behind the bound. It also locates a contribution from words whose digits are unbalanced. The language here includes **all** smooth words. The theorem makes no assumption on factor frequencies in the distinguished Kolakoski word.

## 1. Two integrations of a counting identity

Write \(\mathcal R\) for the set of nonempty right-special words, meaning both one-letter continuations are legal. The set \(\mathcal B\) of nonempty strong words requires all four pairs of enclosing letters. For \(v\) put
\[
 m=|v|,\quad S(v)=\sum_i v_i,\quad \Delta(v)=2S(v)-3m,\qquad a_+=\max(0,a).
\]
By the [extension count](complexity.md) we have \(R(0)=1\), and for \(k\ge1\)
\[
                  R(k)=2+\#\{b\in\mathcal B:|b|<k\}.
\]
Use the change indicator as the two-letter test in the [window identities](bulk_changes.md). Denote by \(F_B(k)\) its total on strong words of length \(k\), and by \(P_R(k)\) its total at the **first** pair on right-special words. For \(k\ge1\) the identities and reversal give
\[
        A(k+2)-2A(k+1)+A(k)=F_B(k)+2P_R(k+1).
\]
In fact \(A(k+1)-A(k)=F_R(k)+P_L(k+1)\), where \(L\) denotes the full language. Difference once more and use \(k+1\ge2\).

There are two initial strong words \(12,21\), each contributing one change. Every other strong word is obtained by integrating a nonempty strong word \(b\) and adding a singleton at each end. Each of the two outputs has length \(S(b)+2\) and \(|b|+1\) changes. In the right-special tree the first pair changes at \(12,21\), and at the two fully guarded children of every nonempty right-special parent. These have the same length rule. Since \(A(1)=0,\ A(2)=2\), summing the differences gives, for \(n\ge1\),
\[
\begin{aligned}
 P(n)&=2n+2(n-3)_++2\sum_{b\in\mathcal B}(n-3-S(b))_+,\\
 A(n)&=2(n-1)+4(n-2)_++2(n-3)_+\\
     &\quad+4\sum_{v\in\mathcal R}(n-2-S(v))_+
       +2\sum_{b\in\mathcal B}(1+|b|)(n-3-S(b))_+ .                 \tag{2}
\end{aligned}
\]
All these sums have finite support.

## 2. Cancellation after exchanging the digits

For a word \(v\) and integer \(t\), set
\[
       H(v,t)=(|\Delta(v)|-|t|)_+,\quad
       z_v=2n-4-3|v|,\qquad y_v=2n-6-3|v|.
\]
Write \(C(n)=2R(2j)\) if \(n=3j+2\) and zero otherwise. The exact identity is
\[
 \boxed{\quad D(n)+C(n)=
        3\sum_{v\in\mathcal R}H(v,z_v)
         -\frac12\sum_{b\in\mathcal B}(y_b+1)H(b,y_b).\quad}        \tag{3}
\]
To prove it, average the terms of (2) over a word and its complement. Each positive part with \(S(v)\) replaced by \(3|v|/2\) needs an additive correction \(H(v,t)/4\), with \(t=z_v\) or \(y_v\). This follows from
\((t-u)_++(t+u)_+-2t_+=(|u|-|t|)_+\).
The combined coefficient of the strong positive part in \(D\) is \(6(1+|b|)-4(n-1)=-2(y_b+1)\). This proves the two sums.

It remains to calculate the value with \(3|v|/2\) everywhere. Use \(R(k)=2+\sum_{|b|<k}1\) for positive \(k\). A given strong word supplies one extra right-special word of every greater length. Its combined contribution for \(y=y_b\) is
\[
       6\sum_{i\ge1}(y+2-3i)_+-(y+1)y_+
       =-2\,\mathbf1_{\{y>0,\ y\equiv1\bmod3\}} .
\]
For \(y>0\) sum through \(\lfloor(y+1)/3\rfloor\) and split by the remainder. This is nonzero exactly when \(n=3j+2\) and \(|b|<2j\). The remaining contribution for \(n\ge3\) is
\[
 3(2(n-1)+4(n-2)+2(n-3))-2(n-1)(2n+2(n-3))
                +12\sum_{k\ge1}(2n-4-3k)_+ .
\]
Summing through \(\lfloor(2n-5)/3\rfloor\) gives \(-4\) for \(n\equiv2\bmod3\) and zero otherwise. The separate values at 1 and 2 are zero and \(-2\). This proves (3), including \(R(0)=1\).

## 3. Disjoint paths pay for the negative terms

Every right-special word has a unique suffix one digit shorter. Each nonempty node has one child on the left, except that a strong node has two. This is the extension count of §1 applied to enclosing letters. Continue each path with the unique child when possible. At a strong node \(b\), **start a fresh path** with the left digit which increases \(|\Delta(b)|\) by one, breaking a tie arbitrarily. Continue the old path with the other digit. These fresh paths are disjoint since no two nodes merge. If \(v_i\) is the word at distance \(i\ge1\) along the fresh path of \(b\), then
\[
                  |\Delta(v_i)|\ge|\Delta(b)|+2-i .
\]
Take \(y=y_b\ge0\). For \(1\le i\le1+\lfloor y/3\rfloor\) we have \(z_{v_i}=y+2-3i\ge-1\). Thus
\[
                    H(v_i,z_{v_i})\ge H(b,y).
\]
Indeed for \(z_{v_i}\ge0\) the margin before taking positive parts increases by at least \(2i\), and for \(z_{v_i}=-1\) by at least \(2i-2\). Three times the number of these terms is at least \(y+1\). Summing on the disjoint paths proves
\[
 \sum_{b\in\mathcal B}(y_b+1)_+ H(b,y_b)
              \le 3\sum_{v\in\mathcal R}H(v,z_v).
\]
In fact (3) now gives the stronger bound
\[
 D(n)+C(n)\ \ge\
    \tfrac32\sum_{v\in\mathcal R}H(v,z_v)
    +\tfrac12\sum_{b\in\mathcal B}(-1-y_b)_+H(b,y_b).               \tag{4}
\]
This proves (1). Away from the exceptional residue, equality in (1) requires all right-special discrepancies to miss the open interval condition \(|z_v|<|\Delta(v)|\).

The [checker](verify_bulk.py) enumerates the paths directly at small lengths, verifies that the charged sites are disjoint, and then checks (3) and the first term of (4) by a different method using only the aggregated sums in (2) and a length histogram. The [next argument](bulk_variance.md) uses the same fresh paths to bound the exponent in the weighted experiment.
