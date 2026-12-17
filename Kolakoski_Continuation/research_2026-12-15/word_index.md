# Looking up a digit or a sum far along the word

17 December 2026 · Algorithm, index and exact queries

The [extended index](long_index.md) now reaches over 70 quadrillion digits. This note describes the regular version and the query algorithm common to both.

The supplied [directory of cuts](data/word_index.bin) occupies **10,175,540 bytes**. With the [C++ reader](word_index.cpp) it supports direct access in either convention below. All limits are inclusive. Number both words from zero.

| Word | Highest digit index | Longest prefix whose sum can be requested |
|---|---:|---:|
| \(W=221121\ldots\) | 31,518,785,096,545,293 | 21,012,537,312,081,567 |
| \(K=1W\) | 31,518,785,096,545,294 | 21,012,537,312,081,568 |

Only the supplied index and the source files in this research directory are required. The large enumeration that produced the cuts does not have to be repeated for queries.

For a visual interface, open the [offline explorer](reading/explorer.html) in a browser. It embeds the extended directory, uses exact integers for absolute positions, and shows how each selected digit belongs to a sequence of tiles. The page can save blocks of up to eight million digits, including the last million-digit arrival and the last height-31 witness. The two closest-pair examples compare every digit in both copies with the beginning of \(W\).

## 1. Examples

Run in the research directory on Linux. Standard C++17 is sufficient. Leave assertions enabled.

~~~sh
mkdir -p build
g++ -std=c++17 -O3 word_index.cpp -o build/word_index
build/word_index bounds
build/word_index digits 9377242 12
build/word_index --k digits 0 12
build/word_index sum 18014398509481984
~~~

Both digit queries print **122112122122**. In fact this [long-lived pair](split_search.md) starts with the first 18 digits of \(K\), then differs at the next digit. The sum query prints **27021597772227242**. For the prefix of \(W\) of length \(n=2^{54}\), this gives
\[
       \#_2=S(n)-n,\qquad \#_2-\#_1=2S(n)-3n=16{,}008{,}532 .
\]
This last equation concerns a single prefix. The [extension of the two-scale test](two_scales.md#6-using-a-single-list-at-the-upper-end) includes a separate calculation of the value.

A single process can handle many requests. The command \(\texttt{cut}\ t\) returns \(S^{31}(t)\) on \(W\) for \(0\le t\le109{,}582{,}353{,}888\). A digit request takes a start and a count, with at most \(2^{24}\) digits per request. A sum takes a **length**, with the initial digit included for positive lengths.

~~~sh
printf '%s\n' 'cut 109582353884' 'sum 9007199254740992' \
  'digits 9377242 4' | build/word_index batch
build/word_index --k digits 31518785095253057 1000000 \
  | tr -d '\n' | cmp - <(gzip -dc data/million.txt.gz)
~~~

The comparison uses Bash. It checks the entire [last million-digit arrival](appearance.md#5-one-million-digits). All requests in one batch use the same starting convention. A separate process can specify the path with \(\texttt{--data}\). The default lookup depth of 21 takes about 100 MB of memory on the tested machine. A smaller \(\texttt{--depth}\) reduces table space at a cost in time.

**Intermediate cuts.** Use `image t r` for any indexed driver ordinal \(t\) and \(0\le r\le31\). This prints two integers, the length \(S^r(t)\) and the entering colors for the \(r\) integrations. Bit zero is clear. Bit \(i\), for \(1\le i\le r\), is the initial color of the \(i\)-th image from this cut minus one. In particular `image t 0` gives \(t\) and zero. The option `--k` shifts both the driver and final positions up by one and keeps the colors. Ordinal zero of \(K\) always returns two zeros. These conventions cover the [targets for long matches](data/third_targets.csv).

## 2. Why a single list suffices

The identity \(W=I_2(W)\), with \(I_2\) integration in alternating runs beginning in 2, gives a nested sequence of cuts \(S^h(t)\). In the main directory \(h=31\). For every \(2^{17}\)-th driver position \(t\), and once at the final position, record
\[
 x_t=S^h(t),\qquad v_t=\sum_{i=0}^{h-1}2^{i+1}\big(1-(S^i(t)\bmod 2)\big).
\]
The positions \(t\) follow from the record numbers. The low bit of \(v_t\) is clear. Putting \(W_t-1\) there gives the key of the complete tile from \(x_t\) to \(x_{t+1}\). The [recursion](sum_index.hpp) computes its length and the phase at \(t+1\), with tables only for the shorter lists.

For a raw position \(x\), find the last directory position with \(x_t\le x\). Advance one whole tile at a time until reaching the tile containing \(x\). To read a word, expand just the intersected tiles literally. For the operation \(\texttt{cut}\), use the same traversal starting instead at the preceding driver ordinal in the directory.

The driver itself is accessible by the same method. A second, small part of the file lists cuts at height 31 at every 64th ordinal beginning at zero, just far enough to cover all **driver** digits needed by the main directory. It includes one extra integration. It can be rebuilt from the first few hundred thousand digits of \(W\), obtained by the ordinary run generator. Consequently a lookup does not have to stream from position zero to a driver ordinal of order \(10^{11}\).

To compute an intermediate image at height \(r\), first find the last ordinal \(s\) with \(y=S^{31-r}(s)\le t\). Invert the increasing sum \(31-r\) times by binary search using the small directory. The large directory gives \(S^{31}(s)=S^r(y)\). Remove the low \(31-r\) colors and shift the rest into place. Finally advance through \(W[y:t]\) with the ordinary height-\(r\) tables. This last piece lies inside a single tile. [The checks](verify_index_images.py) test both word conventions, direct expansion at every height, the two file formats and the composition of sums on either end of the image.

For a prefix sum at position \(x\) we also need \(S(x_t)\). The key point is to evaluate a composition in the other order,
\[
                 S(x_t)=S(S^h(t))=S^h(S(t)).                     \tag{1}
\]
The small directory gives \(S(t)\). The main directory then gives the right side of (1) by ordinal. The additional entering color required at \(x_t\) is \(2-(x_t\bmod2)\), known from the position alone. Now advance the lengths and sums together. In the final tile split into children, use the full sum of each preceding child and recurse into the one containing the endpoint. This gives the exact rank in the tile.

The ordinal \(S(t)\) in (1) has to be available. Thus sums use all blocks whose **initial** ordinal has that property, through the right endpoint of the last such block. This explains both the shorter limit for sums and why the returned sum may itself exceed the digit limit. At a block endpoint the reader uses the preceding block if necessary. For \(K\), prefixing 1 changes the positive-length sum to \(1+S(n-1)\).

## 3. Format and checks

All integers in the binary file are unsigned little-endian. The first eight bytes are the ASCII string KOLWIDX1. The height, stride and last ordinal use 4, 4 and 8 bytes. Each of the 836,049 main entries has an eight-byte position and a four-byte phase. The list includes the last ordinal just once. The optional trailer begins with KOLWDRV1. Its 5,955 records give \(S^{31}(t)\), the **32-color** phase, and \(S^{32}(t)\) in three eight-byte fields. If the trailer is omitted the reader reconstructs it. The [index checker](verify_index.py) tests the layout, the recorded digest, and with the binary specified it can regenerate the trailer and check both conventions against other tables.

The original first-arrival pass reaches ordinal 109,582,353,885. To cover the full height-31 witness, the final record includes three more tiles. The driver begins 112 there. The literal tile lengths are 108,935, 356,628 and 193,036. The extended check compares the driver digits and positions, checks the last million-digit arrival against stored ASCII data and verifies the 62 longest witnesses by height in both conventions. The directory is a finite computational product. Validating the spacing and digest is distinct from replaying the first-arrival pass from scratch.

See [reproduction commands](REPRODUCE.md) for that replay and the smaller tests on a height-eight directory.
