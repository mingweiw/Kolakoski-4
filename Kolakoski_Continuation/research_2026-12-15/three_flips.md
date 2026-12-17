# Eight orientations from one dictionary entry

17 December 2026 · Algorithm and finite checks

At one driver letter, look up the length of its full expansion through \(h\) integrations and the colors to use at the next driver letter. These two outputs are all that the [directory lift](long_index.md) needs from the large dictionary. The [previous format](two_flips.hpp) has one eight-byte entry for every four keys. The [new format](three_flips.hpp) uses the same entry size for **eight keys**. It uses one additional fixed table of 256 four-byte words.

## 1. Three free bits

Encode the seed in bit zero of the key, and the successive entering colors in bits 1 through \(h\). Digit 1 has bit 0 and digit 2 has bit 1. Denote the last three bits by \(a,b,c\), in that order. Fix all earlier bits and let \(v\) be the word just after using \(a=0\). For \(a=1\) the word at that stage is its complement. Set
\[
 l=|v|,\quad e=l\bmod 2,\quad z=v_1-v_2+v_3-\cdots,\quad
 A_0=\sum v_i,\quad A_1=3l-A_0,\quad 2d=A_1-A_0-e .
\]
Here \(d\) is an integer, and the alternating sum of the complement is \(3e-z\). The next expansion has length \(A_a\). Its digit sum is the final length, regardless of \(c\). If \(Z_0=z,\ Z_1=3e-z\), direct summation gives
\[
 L(a,b,c)=\frac{3A_a+(2b-1)Z_a}{2}
         =L(0,0,0)+(a\mathbin{\mathrm{xor}} b)z+3a(d+be).
\]
Consequently the constructor can use the shorter dictionaries to find \(z=L(0,1,0)-L(0,0,0)\) and \(d=(L(1,0,0)-L(0,1,0))/3\). No long digit strings are needed.

At each step the exit color is the entering color toggled by the parity of the input length. For the last three orientations those input lengths are independent of the last three bits, except that the last length \(A_a\) has parity changing by \(ae\). Thus the outgoing phase is the phase for \(000\) with the last three bits toggled by \(a,b,c\) and the final bit toggled once more by \(ae\). The penultimate bit of the base phase already gives \(e\).

## 2. The representation

The low eight bits of the outgoing phase, which include a cleared seed bit, depend only on the low eight input bits. Keep them in the height-seven table. For heights 10 through 31 the last three input bits all lie above this small table. The other fields, in order from the low end of the 64-bit record, are as follows.

| Bits | Contents |
|---|---|
| 0–23 | Bits 8 through 31 of the base phase |
| 24–43 | Base length |
| 44–53 | \(d+512\) |
| 54–63 | \(z+512\) |

The width choices are **checked at construction**. The code asserts the divisibility, all three ranges, equality of the decoded values to the four computed entries with \(c=0\), and the total length \(2\cdot3^h\) including the complementary last colors. Changing \(c\) alone preserves length and toggles just its exit bit. The representation makes no estimate on field sizes for untested heights.

The large table needs \(8\cdot2^{h-2}\) bytes. At height 31 this is 4 GiB. Retaining the preceding table during construction brings the two together to 6 GiB. These figures exclude input, output, and work arrays. The [lifting program](lift_lanes.cpp) selects this layout with the option `--compact`. The ordinary layout remains available for a direct comparison.

## 3. Replays

* The [literal integration check](verify_triple_dictionary.py) starts from a single digit and tests the identities for all keys through height 13. The optional lifting test uses three intervals with irregular final steps. It compares all cuts after each of two passes at height 13 for dictionary depths 10 through 13 with direct digit generation.
* A [second program](check_triple.cpp) compares to a [simpler table](tile.hpp) for every key at heights 10 through 20. At each larger height in the [results](data/triple_dictionary.csv), it checks 32,768 specified base keys in all eight orientations, using a depth-20 dictionary and recursion above it. The constructor checks still apply to the whole table.
* In the results, the last two columns are the sum and maximum over **only the checked keys**. In particular a sampled maximum does not certify an upper bound. See [the reproduction commands](REPRODUCE.md#three-free-colors).
