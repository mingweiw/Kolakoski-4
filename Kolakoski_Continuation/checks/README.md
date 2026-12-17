# Integer checks and comparison certificates

Compile with assertions enabled. A 64-bit Linux host with about 4 GiB free suffices for the larger prefix scan. For the two numerical proofs from the preceding project notes, the JavaScript programs only require Node.

~~~sh
g++ -std=c++17 -O3 integer_caps.cpp -o integer_caps
./integer_caps 20 12 20 > scan20.csv
./integer_caps 24 14 24 > scan24.csv
cmp scan20.csv exact20.csv
cmp scan24.csv exact24.csv
node singleton.js > singleton.out
node joint.js > joint.out
cmp singleton.out singleton.txt
cmp joint.out joint.txt
~~~

## Checking every address without expanding the physical row

For a digit and a height-$h$ entering phase, store the length of the complete tile and the phase at the next tile. A set low bit means color 2 at the top expansion. Strip the low bit, use the lower table to advance the remaining phase through one or two identical letters, and toggle the low bit once. At depth zero each length is one. The sum of all lengths at depth $h$ is checked against $2\cdot 3^h$. Starting with all ones gives the actual word with all rows beginning in 2. The driver is generated from the initial run 22 by the run-length rule.

At fixed type and offset, full credit is equivalent to
$$
 m^2L\le \lfloor h^2 3^h/2^h\rfloor,
$$
where $m$ is the number of copies containing that offset and $L$ the full length. Complete occurrences add one at every offset. A starting clipped suffix and a terminating clipped prefix contribute one each at their own offsets. They contribute two somewhere exactly when the keys coincide and the terminal stop offset strictly exceeds the first start offset. The algorithm keeps the largest product using these cases. All block numbers and phase indices start at zero. Products use 64 bits and the guard on the multiplicity is checked for every update. In the runs here, $L\le 2^{24}$ and the guard gives $m^2 L<2^{64}$. Both the count and the comparison with the cap are integer computations.

The longer prefix contains 88,573 aligned blocks in total over heights 14 to 24. There are four failures of complete credit at height 14 and one at 16. See [the independent enumeration](../computation/exceptions/analysis.md) for the exact deficits and the bound on the least credit. The corresponding scan through depth 20 has no failures at heights 14 to 20. The change is caused by the larger prefix.

## Earlier finite comparison calculations

The files singleton.js and joint.js are copies of the finite calculations from the earlier [singleton](../background/singleton.md) and [joint](../background/joint.md) proofs. The saved outputs show the comparison count, overlap scores, and the integer pressure bounds. These are inputs to the new reader arguments. Rerunning the two finite calculations checks those numbers. It does not by itself verify the analytic arguments or the digit density conjecture.

