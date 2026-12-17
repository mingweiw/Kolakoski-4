# Local windows in the prefix of 15,251,194,969,974 sites

This is a finite check of the site-specific window rule in [the simultaneous repetition theorem](Simultaneous_Repetition.md). It differs from the [half-depth experiment](Half_Depth.md), which fixes the size, the partition and the address depth in advance.

At a site $x$ in $I_{27}$ call a height $k$ witnessed if an interval of exactly $D_k=2\cdot3^k$ positions contains $x$ and no other occurrence of its $k$-address. In this calculation the interval has to lie in the intersection of the site's height-17 tile with the tested prefix. Restricting the windows this way gives a lower bound on the successful fraction if every possible interval is allowed. Each witness has relative frequency exactly one.

| Height $k$ | Length $D_k$ | Sites witnessed at $k$ | Share at $k$ | Share at some height from $k$ to 6 |
|---:|---:|---:|---:|---:|
| 3 | 54 | 13,222,447,391,770 | 86.6978% | 97.8794% |
| 4 | 162 | 12,465,487,394,851 | 81.7345% | 91.5301% |
| 5 | 486 | 9,630,712,844,514 | 63.1473% | 67.3650% |
| 6 | 1,458 | 3,119,469,760,067 | 20.4539% | 20.4539% |

Exactly **14,927,780,850,326** sites have at least one of these four witnesses. The restriction to a height-17 tile is particularly costly at $k=6$, where many enclosing tiles are shorter than the desired window. The different percentages by height should be interpreted with that restriction in mind.

## Method

The first pass counts each complete oriented height-27 type, using the actual driver, and records the initial part of the final tile. Propagate these frequencies down the hierarchy by expanding each type into its one or two child types. A partial tile yields any complete child it contains and at most one partial child. The total physical length is checked at every step. The table for the next lower depth can be read off from the one-letter expansions in the preceding table, since their first integration is a single child of known color.

At height 17, enumerate the offsets of each occurring type just once, carrying its actual multiplicity. The short addresses in a complete tile are independent of its exterior, as they specify the shorter subtile type and its offset. Use just the available offsets for the last partial tile.

For each height and offset $i$ inside this segment, let $l,r$ be the preceding and following offsets with the same address. If absent use the virtual offsets $-1$ and the segment length. The longest window available to $i$ with no other occurrence has length $r-l-1$. It contains a window of length $D_k$ containing $i$ exactly when $r-l-1\ge D_k$. For each physical site the output mask has bit $k-3$ set exactly for these heights. The CSV counts sites for each of the sixteen masks.

## Reproduction

~~~sh
g++ -O3 -std=c++17 local_windows.cpp -o local_windows
./local_windows 12 9 4 2 > small_windows.csv
./local_windows 27 17 6 3 > local_windows.csv 2> local_run.txt
python3 check_local.py
~~~

Allow about 6 GiB of free memory for the larger calculation. The small independent check constructs literal row positions and their parents. For each height it slides a fixed-width window one site at a time and explicitly tracks sole occurrences. All masks agree on the 1,062,882-site prefix using height-9 tiles and tested heights 2 through 4. The much larger calculation has integer mass checks at each propagated depth.

Both the upper and lower ends of the tested height range must be considered in an asymptotic argument. These four finite heights cannot witness an unbounded sequence of heights by themselves.

