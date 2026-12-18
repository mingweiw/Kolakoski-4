# Reproducing the calculations

Use the extracted directory with its parent journal intact. Commands start in **research_2026-12-15**. The quick checks need only Python 3. The tested system was 64-bit Linux with CPython 3.12, GCC 14.2, GNU Make, Bash and OpenMP. Keep assertions enabled throughout. The programs read and write uncompressed CSV unless the file name or command says otherwise.

## Start with the saved tables

~~~sh
(cd .. && sha256sum --check --quiet SHA256SUMS)
python3 -B check.py --only counts
python3 -B check.py
python3 -B check.py --extended
~~~

Choose one check command. The last includes longer literal comparisons, extra enumerations of small words, and both million-digit reconstructions. To isolate a failure pass one or more group names after `--only`.

| Group | Main checks |
|---|---|
| counts | Journal checksums, reading index, three address censuses, prefix and sign scans, complete-tile moments |
| bounds | Partition of the state ranges, sample agreement, integer certificates and prefix records |
| returns | Return tables, fixed stems, lags and physical distances |
| words | Coverage, first appearances, repeat witnesses, rigidity, prediction, sampling |
| phases | Spectral witnesses, weighted powers, lifts, group actions, optimal list sizes and canonical random laws |
| residues | Pair counts, potentials, alternating sums and odd alphabets |
| lengths | Growth, word counts, pressures, coding rates and inverse profiles |
| changes | Two-digit test, word-count identities, moment transfers and endpoint decompositions |
| shortest | Four minimum lengths, certificates, balance, cost thresholds and optimal count vectors |
| supplements | Joint omissions of the periodic and classical samples, including the short height-31 families |

`check.py` prints the underlying commands. For more detail run a named command from this directory with `--help`. The tests have different force. Reading coverage of the state ranges from a CSV guards against missing pieces. It cannot by itself show that the maximum in every piece is correct. The independent small computations and the selected long replays test the enumeration. The integer bounds downstream of those maxima are independently recomputed. For a theorem with an infinite quantifier, read the argument too.

Some individual queries are inexpensive.

~~~sh
python3 -B departures.py --elementary --literal --radius 1/10000
python3 -B lookup.py 1000000
python3 -B first_repeat.py 1000000000
python3 -B repeat_at.py 0 1000000
python3 -B verify_stopping.py --extended
python3 -B verify_network.py --extended
python3 -B verify_boundaries.py --extended
python3 -B verify_split.py --extended
python3 -B split_law.py
python3 -B verify_index.py
python3 -B scale_extension.py
gzip -dc data/million.txt.gz | python3 -B predict.py encode
~~~

## Compile and test the enumerators

Run these in Bash. The scratch directory must be on a filesystem large enough for the intended job. Quoted variables below refer to this setup. Binaries and raw files stay outside the journal. The optional `gather` targets require a processor with AVX-512F and support in the compiler.

~~~sh
set -eo pipefail
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2
S=$PWD
R=$(mktemp -d)
B="$R/build"
mkdir -p "$R/survey" "$R/large" "$R/out"
make -j2 OUT="$B" all variants
python3 -B smoke.py --bin "$B"
# Optional on AVX-512F
make -j2 OUT="$B" gather
python3 -B smoke.py --bin "$B" --gather
~~~

The smoke test constructs small inputs from scratch in a temporary directory. It checks split jobs, independent traversals, alternative data layouts, lengths, automata and the bounds. It is a useful first place to inspect the file formats. Executing the full-height commands below can take **many CPU days**. Allow at least 32 GiB of RAM and about 60 GiB of scratch for one major computation at a time. Storing every intermediate indefinitely can take more. Some native binary files hold arrays of integers in host byte order. Regenerate them on the target machine. A stopped job may leave a valid-looking partial file. Check exit status, coverage of every interval and comparison with the released results.

All later examples use this working directory unless indicated.

~~~sh
cd "$R"
function join_tables() {
  awk 'FNR == 1 && NR > 1 { if ($0 != first) exit 1; next }
       NR == 1 { first=$0 } { print }' "$@"
}
~~~

Concatenate numeric heights **in numerical order**. The `out` directory is for regenerated files. Compare byte for byte when using the same format, for example `cmp out/global.csv "$S/data/global.csv"`. For a verifier with `--write`, use a disposable copy of the research directory with a copy of the data. The switch usually replaces derived tables there. The default mode checks the published output.

## Sibling sign test

The [sibling search](sibling_signs.md) integrates both 2s with one common sequence of entering colors. The first line selects the largest starting height in this edition. The last argument to the executable is a safety limit. For every tree the table must end with no survivors.

~~~sh
t=$(tail -n1 "$S/data/sibling_signs.csv" | cut -d, -f1)
"$B/sibling_signs" 1 "$t" 23 61 >out/sibling_signs.csv
cmp out/sibling_signs.csv "$S/data/sibling_signs.csv"
"$B/sibling_signs" 1 14 12 39 >siblings14.csv
head -n"$(wc -l <siblings14.csv)" out/sibling_signs.csv | cmp - siblings14.csv
python3 -B "$S/verify_siblings.py" --source out/sibling_signs.csv --extended
"$B/sibling_replay" 16 <out/sibling_signs.csv
python3 -B "$S/verify_sibling_cost.py"
python3 -B "$S/verify_bound.py" --stack 12
~~~

## Periodic path search

The [return test](key_cycles.md) requires different primitive trit words with the same infinite decoded history. These programs compare finite prefixes. The optional last argument `check` follows every tested path forward after decoding backward. The separate replay uses one full literal period and a second decoder for the remaining colors.

~~~sh
files=()
for t in $(cut -d, -f1 "$S/data/periodic_paths.csv" | tail -n+2 | uniq); do
  if ((t<=12)); then a=$t; d=$((t+5)); else a=$((3*t/2)); d=$((t+6)); fi
  "$B/periodic_paths" "$t" "$a" 63 "$d" 2 check >"period$t.csv"
  files+=("period$t.csv")
done
python3 -B "$S/verify_periodic_paths.py" --extended --merge "${files[@]}" --write --path out/periodic_paths.csv
cmp out/periodic_paths.csv "$S/data/periodic_paths.csv"
"$B/periodic_replay" 18 <out/periodic_paths.csv
python3 -B "$S/verify_packing.py"
python3 -B "$S/verify_key_times.py" --extended
python3 -B "$S/verify_initial.py" --bin "$B/word_index"
~~~

The [weighted return test](key_times.md) uses the saved horizontal spacings, classical initial counts and three-copy lift table through lag 1,536. The extended option expands every primitive path through period six in two ways. Both modes verify the integer products independently of the weight recursion.

## Spacing in the smooth language

Run the two searches in [the spacing proof](initial_spacing.md). The first records the **fixed** all-2 phase for every allowed driver. The second calculates distances in the expanded sequence by an independent finite-state search, with cutoffs 13 and 14 on the number of derivatives. Both cutoffs suffice at these lengths.

~~~sh
n=$(tail -n1 "$S/data/initial_spacing.csv"|cut -d, -f1)
"$B/initial_spacing" "$n" 17 52 21 4 >out/initial_spacing.csv
cmp out/initial_spacing.csv "$S/data/initial_spacing.csv"
python3 -B "$S/verify_spacing.py" --path out/initial_spacing.csv --extended --cap 52
"$B/spacing_distance" 512 13 27 16 20 >out/spacing_distance.csv 2>direct.count
"$B/spacing_distance" 512 14 27 12 19 >alt.csv 2>alt.count
cmp out/spacing_distance.csv alt.csv
cmp direct.count alt.count
cmp out/spacing_distance.csv "$S/data/spacing_distance.csv"
head -n257 out/initial_spacing.csv | cut -d, -f1-3 | cmp - direct.count
python3 -B "$S/verify_distance.py" --source out/spacing_distance.csv --extended
~~~

The default Python test stops literal expansion of individual long witnesses at a size threshold. The extended run reaches the full physical gaps. The [chain calculation](initial_chains.md) is a separate exclusion at the origin of the classical word.

The [rectangle search](spacing_rectangles.md) first enumerates intervals in the two endpoint coordinates, then joins compatible colors. At the current size the maximum necessary height is determined by the word lengths. Larger height limits also work. Modes 0, 1 and 2 differ in the traversal of equally spaced cuts. The second command goes back through every saved high return in reverse order.

~~~sh
n=$(tail -n1 "$S/data/spacing_boxes.csv" | cut -d, -f1)
"$B/spacing_boxes" "$n" 18 9 1 out/spacing_hits.csv >out/spacing_boxes.csv
"$B/spacing_replay" 22 out/spacing_hits.csv
python3 -B "$S/verify_boxes.py" --sweep out/spacing_boxes.csv --hits out/spacing_hits.csv \
  --extended --write --out out/spacing_large.csv
for t in spacing_boxes spacing_hits spacing_large; do cmp "out/$t.csv" "$S/data/$t.csv"; done
python3 -B "$S/verify_distance.py" --extended
python3 -B "$S/million_pair.py" --digits 400575962 80
python3 -B "$S/spacing_example.py" --all
~~~

The last two programs need no data files. The first constructs the million-digit pair. The second checks all the known separations at the longest prefix in each row. For the extra step of finding actual occurrences in the classical sequence, see [lifting and locating spans](#lifting-the-directory-and-locating-spans).

## Error histograms

The [error histogram calculation](error_bins.md) covers all slopes simultaneously. Start with the last included exponent, or reduce it in both runs for a smaller replay. The second scan uses a different word generator and reverses pair enumeration.

~~~sh
b=$(tail -n1 "$S/data/error_bins.csv" | cut -d, -f1)
"$B/error_bins" "$b" out/error_hist.csv >out/error_bins.csv
"$B/error_bins" "$b" reverse_hist.csv reverse >reverse_bins.csv
cmp out/error_bins.csv reverse_bins.csv
cmp out/error_hist.csv reverse_hist.csv
python3 -B "$S/verify_error_bins.py" --extended --ledger out/error_bins.csv \
  --hist out/error_hist.csv --output out/error_entropy.csv --write
for f in error_bins error_hist error_entropy; do cmp "out/$f.csv" "$S/data/$f.csv"; done
~~~

## Mean-square linear fits

The [line calculations](line_scan.md) require dyadic ranges in increasing order. The first command reads the last published exponent. A serial scan at another tile depth checks the first part without using any phase hints. Allow about 3 GiB for depth 25.

~~~sh
b=$(tail -n1 "$S/data/line_fits.csv" | cut -d, -f1)
"$B/line_sums" 25 "$b" 10 "$S/data/word_index.bin" >out/line_sums.csv
cmp out/line_sums.csv "$S/data/line_sums.csv"
s=$((b < 43 ? b : 43))
"$B/line_sums" 22 "$s" 10 >serial-lines.csv
head -n"$(wc -l <serial-lines.csv)" out/line_sums.csv | cmp - serial-lines.csv
python3 -B "$S/verify_lines.py" --extended --binary "$B/word_index" \
  --raw out/line_sums.csv --fits out/line_fits.csv --write
cmp out/line_fits.csv "$S/data/line_fits.csv"
python3 -B "$S/verify_bound.py" --stack 12
python3 -B "$S/verify_line.py" --extended
python3 -B "$S/verify_spread.py" --extended
python3 -B "$S/verify_entropy_rate.py" --extended
python3 -B "$S/verify_log_transfer.py" --extended
~~~

## The odd circles and their rotation trees

The [odd circles](odd_circles.md) have prescribed initial colors. The separate canonical samples in the next section are generated from balanced tours. To reproduce the odd-circle tables, the commands below read the final published cutoffs from the last rows. The direct traversal is a second implementation and becomes expensive at large depths.

~~~sh
J=$(tail -n1 "$S/data/odd_circles.csv" | cut -d, -f1)
m=$((J-12))
"$B/odd_circles" "$m" "$J" >out/odd_circles.csv
cmp out/odd_circles.csv "$S/data/odd_circles.csv"
"$B/odd_circles" direct 17 20 >direct17.csv
head -n19 out/odd_circles.csv | cmp - direct17.csv
python3 -B "$S/verify_odd_circles.py" --binary "$B/word_index" --depth 19 --write out/odd_matches.csv
cmp out/odd_matches.csv "$S/data/odd_matches.csv"
python3 -B "$S/verify_odd_circles.py" --extended --binary "$B/word_index" --depth 20
"$B/rotation_trees" 12 >out/rotation_trees.csv
"$B/rotation_replay" 12 >out/rotation_replay.csv
cmp out/rotation_trees.csv "$S/data/rotation_trees.csv"
cmp out/rotation_replay.csv "$S/data/rotation_replay.csv"
python3 -B "$S/verify_rotations.py" --extended
python3 -B "$S/verify_tree_extensions.py" --extended
~~~

On AVX-512F the faster equivalent of the first scan is `"$B/odd_gather" "$m" "$J" gather`. Changing the literal split does not change the result. The [key incidence calculation](tree_windows.md) descends from one chosen even height, using the counts of whole child tiles to project to all smaller heights. For the smaller jobs a serial pass compares every entry.

~~~sh
last=$(tail -n1 "$S/data/tree_incidence.csv" | cut -d, -f1)
files=()
for ((j=0; j<=last; ++j)); do
  r=$(awk -F, -v j="$j" 'NR>1 && $1==j {r=$2/2} END{print r}' "$S/data/tree_incidence.csv")
  if ((j==24)); then
    "$B/tree_incidence" 24 14 fold >fwd24.csv
    "$B/tree_missing" 24 15 28 lost24.csv fold >rev24.csv 2>axes24.log
    tail -n1 rev24.csv | cmp - <(sed -n '2p' fwd24.csv)
    { head -n3 rev24.csv; tail -n+2 fwd24.csv; } >incidence24.csv
    gzip -dc "$S/data/tree_lost24.csv.gz" | cmp - lost24.csv
    python3 -B "$S/verify_axes.py" --missing lost24.csv --log axes24.log --extended
  else
    "$B/tree_incidence" "$j" "$r" fold >"incidence$j.csv"
  fi
  if ((j<=22)); then
    d=$(( r>12 ? 12 : r ))
    "$B/tree_incidence" "$j" "$d" >"incidence$j.ordinary"
    awk -F, -v h="$((2*d))" 'NR==1 || $2<=h' "incidence$j.csv" | cmp - "incidence$j.ordinary"
  fi
  if ((j<=14)); then
    "$B/tree_incidence" "$j" "$r" serial | cmp - "incidence$j.csv"
  fi
  files+=("incidence$j.csv")
done
python3 -B "$S/verify_tree_averages.py" --extended --merge "${files[@]}" --write --path out/tree_incidence.csv
cmp out/tree_incidence.csv "$S/data/tree_incidence.csv"
python3 -B "$S/tree_witness.py" --check
python3 -B "$S/tree_witness.py" --word 22 27 min >out/missing27.txt
printf 'height,phase,seed,minimum,left,right\n27,248166,1,0,0,0\n' >out/tree27.need
"$B/first_after" 27 3 234593 out/tree27.need "$((128<<27))" out/tree27.hits out/tree27.cuts
"$B/first_replay" 27 out/tree27.hits out/tree27.cuts
grep -Fx '248166,477254170,27115071839454,61294' out/tree27.hits
"$B/word_index" --k --depth 17 --data "$S/data/word_index.bin" digits 27115071767378 201834 | cmp - out/missing27.txt
"$B/word_index" --depth 19 --data "$S/data/word_index.bin" digits 27115071767377 201834 | cmp - out/missing27.txt
~~~

To check the [symmetries](circle_axes.md) and [exceptional words](circle_gaps.md) at round 23, use two reverse scans. The output order for the missing keys can differ, so sort before comparing. The forward comparison assumes the preceding incidence calculation.

~~~sh
"$B/tree_missing" 23 14 27 out/tree_lost23.csv >rev23.csv 2>axes23.log
"$B/tree_missing" 23 14 27 folded23.csv fold >alt23.csv 2>axes23b.log
cmp rev23.csv alt23.csv
head -n3 incidence23.csv | cmp - rev23.csv
sort folded23.csv | cmp - <(sort out/tree_lost23.csv)
cmp out/tree_lost23.csv "$S/data/tree_lost23.csv"
python3 -B "$S/verify_axes.py" --extended --log axes23.log axes23b.log
python3 -B "$S/verify_circle_gaps.py" --lost out/tree_lost23.csv --targets miss23.targets
"$B/span_scan" "$S/data/word_index.bin" miss23.targets 26 9650000000 26 >miss23.hits
python3 -B "$S/verify_circle_gaps.py" --scan miss23.hits --binary "$B/word_index" --depth 22 --extended
~~~

## Changes in all words of a given length

The [individual proof](bulk_pointwise.md) gives a two-thirds bound and the [overlap proof](bulk_sides.md) concerns the whole distribution of digit counts. The published table counts **linear** pairs of consecutive digits. The last four columns are defined in the [algorithm](bulk_counts.md). The sharp-cutoff and linear-weight identities for windows are tested on every admissible string of up to six digits.

~~~sh
python3 -B "$S/check.py" --only changes --extended
"$B/bulk_counts" 21 $(tail -n+2 "$S/data/bulk_changes.csv" | cut -d, -f1) \
  < "$S/data/strong_levels.csv" > changes.csv
cmp changes.csv "$S/data/bulk_changes.csv"
for d in 4 9 15; do
  "$B/bulk_counts" "$d" $(seq 1 250) 400 500 700 1000 \
    < "$S/data/strong_levels.csv" > changes"$d".csv
  cmp changes4.csv changes"$d".csv
done
"$B/bulk_counts" --raw 4 $(seq 1 250) 400 500 700 1000 \
  < "$S/data/strong_levels.csv" | cmp - changes4.csv
~~~

The depth parameter trades memory against time. The last command checks the original four-root recursion independently of the paired traversal and precomputed full levels. The extended Python verification compares all word counts against the histograms, reconstructs the two-to-one maps through length 64 and enumerates the complete set of right-special descendants through eight stages.

## Shortest circles and balance

Use the [overview of the four minima](cover_paths.md) to distinguish allowing extra windows, requiring all windows to be smooth, and the analogous problems on a line. At 52 and 279 there are unbalanced solutions to the local problem. Different maximizing vectors and Euler circuits can give different correct digit strings. Compare their coverage, length and excess. The saved strings and the dual certificates can be checked without repeating the original optimization.

~~~sh
python3 -B "$S/check.py" --only shortest
"$B/cover_tours" 300 tours.txt > tours.csv
cmp tours.csv "$S/data/cover_tours.csv"
python3 -B "$S/verify_tours.py" --through 300 --cert tours.txt
"$B/cover_tree" 300 $(seq 1 300) > tree.csv
cmp tree.csv "$S/data/cover_tree.csv"
"$B/cover_tree" 1019 299 300 301 450 451 452 677 678 679 1017 1018 1019 \
  > tree-large.csv
cmp tree-large.csv "$S/data/cover_large.csv"
for n in 679 1019; do
  gzip -dc "$S/data/cover_$n.txt.gz" | "$B/cover_tree" "$n" --check \
    | cmp - "$S/data/cover_$n.csv"
done
python3 -B "$S/verify_tour_balance.py" --through 300
python3 -B "$S/count_shortest.py" --extended
python3 -B "$S/extreme_local.py" 279 --literal --output local279.txt
gzip -dc "$S/data/unbalanced279.txt.gz" | cmp - local279.txt
H=$(tail -n1 "$S/data/cover_plateau.csv" | cut -d, -f1)
"$B/cover_plateau" "$H" < "$S/data/strong_levels.csv" \
    | cmp - "$S/data/cover_plateau.csv"
python3 -B "$S/verify_plateau.py" --through 17 --extended
python3 -B "$S/count_faces.py" --binary "$B/cover_plateau"
python3 -B "$S/verify_plateau_edges.py" --extra "$S/data/cover_plateau25.csv"
~~~

The command using `count_faces.py` rebuilds the compressed components and verifies the solutions for the listed ranges. The final data columns give each number as an odd part times a power of two. The additional edge check reconstructs only the vertices needed for each negative cycle, and checks the saved first pass at height 25 against the combined table. To regenerate that row and the count table in a fresh output directory, use

~~~sh
"$B/cover_plateau" 25 25 < "$S/data/strong_levels.csv" >out/plateau25.csv
cmp out/plateau25.csv "$S/data/cover_plateau25.csv"
{ head -n25 "$S/data/cover_plateau.csv"; tail -n1 out/plateau25.csv; } >out/through25.csv
python3 -B "$S/count_faces.py" --through 25 --binary "$B/cover_plateau" \
    --levels out/through25.csv --path out --write
cmp out/through25.csv "$S/data/cover_plateau.csv"
cmp out/cover_faces.csv "$S/data/cover_faces.csv"
~~~

For a fresh optimization at 1,019 allow more than 10 GB of free memory and use the selected-order mode.

~~~sh
"$B/cover_tours" 1019 cert1019.txt 1019 > opt1019.csv
"$B/cover_tree" 1019 --check < cert1019.txt | cmp - "$S/data/cover_1019.csv"
tail -n+2 opt1019.csv | cmp - <(head -n1 cert1019.txt)
~~~

## Combining round 24 with a prefix of the classical word

See [height 30](circle30.md), [height 31](circle31.md) and [the supplement](circle_supplement.md). The three Python comparisons with the compiled index replay actual word positions. The reverse runs scan from the opposite end of each checkpoint interval. Use Bash and preserve the full input headers.

~~~sh
python3 -B "$S/check.py" --only supplements
IX="$S/data/word_index.bin"
"$B/two_prefixes" "$IX" 30 3673839902589915 3706040377703682 > two30.csv
{ gzip -dc "$S/data/tree_lost24.csv.gz"; cat two30.csv; } | \
  "$B/range_sets" 30 24 3673839902589915 3706040377703682 > full30.csv
gzip -dc "$S/data/circle30_ranges.csv.gz" | cmp - full30.csv
{ echo N,height,phase,seed,minimum,left,right
  awk -F, 'NR>1{print "32,30," $1 "," $2 "," $4 "," $5 "," $6}' full30.csv
} | "$B/verify_ranges" 21
python3 -B "$S/verify_circle30.py" --raw two30.csv --ranges full30.csv \
  --binary "$B/word_index" --extended
for mode in "" reverse; do
  gzip -dc "$S/data/tree_lost24.csv.gz" | \
    "$B/first_supplement" "$IX" 30 19327348979 $mode > first30"$mode".csv
  gzip -dc "$S/data/supplement_first.csv.gz" | cmp - first30"$mode".csv
done
python3 -B "$S/verify_supplement.py" --first first30.csv --extended \
  --binary "$B/word_index"
"$B/short_minima" 31 671499 > short31.csv
gzip -dc "$S/data/minima31.csv.gz" | cmp - short31.csv
python3 -B "$S/verify_minima31.py" --raw short31.csv --targets need31.csv --extended
for mode in "" reverse; do
  "$B/circle_targets" 24 15 $mode < need31.csv > candidates31"$mode".csv
  gzip -dc "$S/data/circle31_targets.csv.gz" | cmp - candidates31"$mode".csv
done
python3 -B "$S/verify_circle31.py" --raw candidates31.csv --need need31.csv \
  --short short31.csv --binary "$B/word_index" --extended
python3 -B "$S/verify_supplement31.py" --raw candidates31.csv --binary "$B/word_index"
~~~

## Canonical circular samples

Use the [optimal sample construction](circular.md) for exact canonical probabilities. Read a single copy cyclically. The Python script takes a target window size. The C++ command takes the depth. Both include one final newline. Comparing the decompressed digits avoids any dependence on gzip metadata.

~~~sh
python3 -B "$S/canonical_cycle.py" 300 > out/circle300.txt
"$B/circle_census" --digits 11 | cmp - out/circle300.txt
gzip -dc "$S/data/circle300.txt.gz" | cmp - out/circle300.txt
python3 -B "$S/count_circles.py" --stop 11
for h in 10 14 18; do "$B/positive_traces" "$h" 8 > "p$h.csv"; done
"$B/positive_pairs" 20 10 > p20.csv
join_tables p10.csv p14.csv p18.csv p20.csv > out/positive_traces.csv
cmp out/positive_traces.csv "$S/data/positive_traces.csv"
python3 -B "$S/verify_circles.py" --extended
~~~

The [window census](circle_census.md) takes a tile height, a driver depth and the corresponding padded minimum. The code refuses to certify a range if any starting cut uses more driver letters. For the longest job, optional final arguments after 5154 give a half-open range of initial phases from 0 to 1024, followed by a batch size. Put every chunk in a separate file and pass the exact partition to the merge command. Partial ranges with missing phases are rejected. To stop at a smaller height, pass the matching upper limit via `--through` to the verifier and omit all higher input files.

~~~sh
while read -r h d b; do
  "$B/circle_census" "$h" "$d" "$b" > "window$h.csv"
done <<'END'
1 2 5
2 3 9
3 5 24
4 6 37
5 8 87
6 10 199
7 11 300
8 13 678
9 15 1527
10 16 2290
11 18 5154
END
python3 -B "$S/verify_circle_census.py" --extended --merge window{1..11}.csv \
  --write --table out/circle_census.csv
cmp out/circle_census.csv "$S/data/circle_census.csv"
~~~

To locate the four extrema and the three other symmetries of each witness in the actual sequence, use the shipped query directory. The large scanner uses the same near-origin convention as the first-arrival search. For the separate test of first complete prefixes, the ordinary cut files must also be present.

~~~sh
python3 -B "$S/verify_circle_locations.py" --keys out/extreme.csv
awk -F, 'NR>1 && $2<=25 {print $2,$3,$4,$5}' out/extreme.csv | \
  "$B/first_codes" 4000000000 > out/extreme.small
"$B/span_scan" "$S/data/word_index.bin" out/extreme.csv 26 0 25 first > out/extreme.big
python3 -B "$S/verify_circle_locations.py" --index "$B/word_index" --depth 24 \
  --small out/extreme.small --large out/extreme.big --extended
python3 -B "$S/verify_marked_first.py" --index "$B/word_index" --extended
~~~

## Counting marked windows

To replay [the mixed length calculation](marked_counts.md), give the last $h$ steps of each length tree no guard letters. The B family begins with a pair and the C family with a singleton. The final scan uses the same central expansion for all 15 marking depths. It takes substantially longer than the comparison of earlier tables.

~~~sh
mkdir -p "$R/marked"
(
  cd "$R/marked"
  for pair in 1:2 2:4 3:7 4:9 5:12 6:14 7:17 8:20 9:23 10:25 11:28; do
    h=${pair%:*}
    j=${pair#*:}
    d=$((j<24?j:24))
    "$B/complexity" "$((j-1))" "$((d<j?d:j-1))" "b$h.raw" --literal "$h" >"b$h.csv"
    "$B/complexity" "$j" "$d" "c$h.raw" --single --literal "$h" >"c$h.csv"
  done
  "$B/mixed_lengths" 30 24 14 1000000 C >million.csv
)
python3 -B "$S/verify_marked_mass.py" --extended --raw "$R/marked"
~~~

The default check reads the materialized hinge values in the archive. The extended option also constructs small marked windows on circles. The two implementations of the length sums can be compared at any common depth by collecting the weighted length histogram below the chosen window length minus one. In addition, the verifier compares the exact expected positive parts of the scaled height statistic with the formulas in [the physical length analysis](marked_scales.md).

## Three address counts and prefix extrema

Read [the definitions](censuses.md) before comparing the three experiments. The first pass saves one byte per oriented key through height 31. The long scan builds a sparse index of exact cuts of the height-33 expansion. The independent pass uses that index to reconstruct the last two prefixes, four bits per key. It records early occurrences and higher cuts used in the repeat searches.

~~~sh
for n in {2..31}; do
  "$B/global" "$n" "all$n" >"g$n.csv"
done
"$B/long_scan" 33 30 survey survey/cuts33.csv >out/prefix.csv
"$B/wide_counts" 33 29 survey/cuts33.csv all 256 52 >combined33.csv
for n in 32 33; do
  awk -F, -v n="$n" 'NR==1 || $1==n' combined33.csv >"g$n.csv"
done
for n in 31 32 33; do cmp "g$n.csv" "survey/g$n.csv"; done
"$B/sign_census" 33 29 --lanes out/prefix_copy.csv survey/cuts33.csv >out/signs.csv
cmp out/prefix.csv out/prefix_copy.csv
~~~

For the aligned count, each job owns the blocks **starting** between consecutive cuts. For odd height 33 the block size and threshold agree with height 32. Its calculation can reuse the height-32 results. The two ranges of job numbers overlap at the single cut interval straddling the old endpoint. The option `--after-even` takes only new block starts. Split these half-open ranges further for checkpointing and pass all pieces once to `join_aligned.py`.

~~~sh
for n in {2..31}; do
  "$B/aligned" "$n" >"a$n.csv"
  "$B/nested" "all$n" >"z$n.csv"
done
"$B/aligned_lanes" 32 survey/cuts33.csv 0 174763 >large/al32_0.csv
python3 "$S/join_aligned.py" large/al32_*.csv >a32.csv
"$B/aligned_lanes" 33 survey/cuts33.csv 174762 524288 --after-even >large/al33_174762.csv
python3 "$S/join_aligned.py" --prefix a32.csv large/al33_*.csv >a33.csv
for n in 32 33; do
  "$B/nested" "all$n.nib" --batch >"z$n.csv"
done
python3 "$S/collect.py" --raw . --maxima 33 32 33 --data out
python3 "$S/type_profile.py" . --max 33 --data out
~~~

This edition uses all of 32 and a contiguous part of 33. The command above for `a33.csv` computes the optional full extension. To use the saved computation instead, the following commands check the completed parts, regenerate 32, and complete only the missing interval in 33. Use `--maxima 33 33 33` after the full extension. The program checks block numbers on both sides of the shared cut. Leave the continuation file out of the merge if rerunning the full calculation from job 174762.

~~~sh
python3 -B "$S/verify_aligned_jobs.py"
python3 -B "$S/join_aligned.py" "$S/data/aligned_jobs32.csv" >a32.csv
next=$(tail -n1 "$S/data/aligned_jobs33.csv" | cut -d, -f2)
"$B/aligned_lanes" 33 survey/cuts33.csv "$next" 524288 --after-even >large/extra.csv
python3 -B "$S/join_aligned.py" --prefix a32.csv "$S/data/aligned_jobs33.csv" large/extra.csv >a33.csv
~~~

The serial aligned program is simple and slow. A faster equivalent for a large single height is `aligned_lanes` with just the height and a covering cuts file, followed by `join_aligned.py` on its output. To reproduce every witness position use a second index for the smaller heights. The difference between the cut height and the requested height may be at most 19.

~~~sh
"$B/long_scan" 21 19 survey survey/cuts21.csv >survey/prefix21.csv
for n in {2..33}; do
  cuts=survey/cuts33.csv
  if ((n < 14)); then cuts=survey/cuts21.csv; fi
  "$B/locate" "$n" "$cuts" out/witnesses.csv >"survey/pos$n.csv"
done
join_tables survey/pos{2..33}.csv >out/positions.csv
~~~

The [adaptive pair census](adaptive_scan.md) uses three local heights and up to six global heights in each prefix. The program writes the nonempty cells without a header. The default last parameter below comes from the shipped summary. The optional third argument of the scanner is a physical batch width. It must be at least twice three to the power of the largest local height.

~~~sh
mkdir -p "$R/adapt"
P=$(tail -1 data/adaptive_summary.csv | cut -d, -f2)
for i in $(seq 6 "$P"); do
  for w in W K; do
    "$B/adaptive_scan" "$i" "$w" > "$R/adapt/$w$i.csv"
    if test "$i" -le 18; then
      "$B/adaptive_scan" "$i" "$w" "$((2*3**(i/2)+1))" | cmp - "$R/adapt/$w$i.csv"
    fi
  done
done
python3 -B verify_adaptive.py --input "$R/adapt" --through "$P" --write --out "$R/adapt" --extended
cmp "$R/adapt/adaptive.csv" data/adaptive.csv
cmp "$R/adapt/adaptive_summary.csv" data/adaptive_summary.csv
~~~

For [harmonic coverage](harmonic_caps.md), each height is a separate sweep over the prefix. The first sweep also computes results for shorter prefixes at each completed power of three. The direct command below writes all 650 histograms in height order. The separate group implementation evaluates the smallest five heights over the three largest prefixes.

~~~sh
"$B/harmonic" 25 > "$R/harmonic.csv"
"$B/harmonic_groups" 25 17 5 > "$R/groups25.csv"
awk -F, 'NR==1 || ($2>=23 && $3<=5)' "$R/harmonic.csv" | cmp - "$R/groups25.csv"
cmp "$R/harmonic.csv" data/harmonic.csv
python3 -B verify_harmonic.py --extended
~~~

## Lengths, paired counts and two moments of the observed word

The top count excludes a terminal partial tile. Each descent adds exactly the complete children dictated by the relevant endpoint convention. The paired binary stream for height 31 supplies the cross-checks in [the length calculation](length_moments.md). Separate programs marginalize the top list and measure it against independent length and discrepancy traversals.

~~~sh
for n in {2..30}; do "$B/paired" "all$n" >"paired$n.csv"; done
"$B/paired" all31 p31. >paired31.csv
"$B/phase_certificate" 30 all 31 lengths.csv p31. out/moments31.csv >out/phase_certificate.csv
"$B/cut_profile" all 31 >cut31.csv
"$B/observed" all 2 31 24 >observed31.csv
"$B/cut_profile" all 33 32 --nibbles >cut33.csv
"$B/observed" all 32 33 25 --nibbles >observed33.csv
join_tables cut31.csv cut33.csv >out/cut_profile.csv
join_tables observed31.csv observed33.csv >out/observed.csv
for n in 32 33; do
  "$B/wide_moments" "all$n.nib" 25 "extra$n"
  cp "extra$n.moments.csv" "out/moments$n.csv"
done
join_tables paired{2..31}.csv extra{32,33}.paired.csv >out/paired.csv
join_tables lengths.csv extra{32,33}.lengths.csv >out/lengths.csv
~~~

The wide traversal works directly from packed orientations. The secondary argument 25 is the split depth for the lookup table. It has no mathematical significance. For small heights the smoke test compares every column with the byte-based program. Compare the auxiliary phase rows with the last columns of `observed.csv`. The separately named `phase_certificate.csv` ends at 30, which is also the cutoff of some of the original calibrations.

## Coverage, frequencies and records of first arrival

Use a **copy** of the research directory for `S` in this and subsequent examples that include `--write`. Keep the supplied auxiliary tables in the copy while rebuilding one family at a time. Rebuilding cross-checked families in isolation can require the others as inputs. The coverage search records cuts close to both ends of each prefix separately. Project the height-33 cuts to lower heights by ordinal. The last driver position follows the last complete tile.

~~~sh
mkdir -p gaps law series lift again
for n in {5..33}; do
  if ((n<=6)); then h=$n; elif ((n<=14)); then h=$((n-1)); else h=$((n-2)); fi
  end=$(awk -F, -v n="$n" '$1==n {printf "%.0f\n",$3+1}' out/global.csv)
  p=gaps/$n
  project=()
  if ((n < 33)); then project=(--project "$end"); fi
  "$B/coverage" "$n" "$h" survey/cuts33.csv "$p.missing" "$p.edges" \
    "${project[@]}" --counts "law/$n.bin" >"$p.report"
done
python3 "$S/verify_coverage.py" --write --raw gaps --last 33 --direct 13 --exhaustive 8 --classes 6
gzip -cd "$S/data/missing.csv.gz" | "$B/verify_ranges" 14
~~~

The separate [height-32 forward census](coverage.md#6-forward-census-at-the-next-prefix) for prefix parameter 34 uses the two saved directories. The short check reads the compressed file. Repeating the scan costs several gigabytes of memory and a long traversal.

~~~sh
python3 -B "$S/verify_missing34.py"
"$B/cover32" "$S/data/word_index.bin" "$S/data/word_index_long.bin" 32 >out/missing34.csv
gzip -dc "$S/data/missing34_forward.csv.gz" | cmp - out/missing34.csv
~~~

To replay in reverse, append `reverse` after `32`, save to a separate file and compare it to the forward output. The full reverse traversal remains unfinished.

`verify_ranges` tests the four extreme inverse words of every missing class by direct integration. `prefix_law` uses the interior counts, the boundary visits and the cutoffs from the smaller coverage calculations. It computes both the law of a sampled window and the list of short classes required for the all-length appearance search.

~~~sh
awk -F, '$2=="W" && $1>=15 && $1<=33 {print $4,$6}' "$S/data/coverage.csv" >series/input
"$B/prefix_law" 33 31 1001871 law/33.bin gaps/33.edges law/33.levels \
  series/input series/33.short law/33.pairs >law/33.law
python3 "$S/window_law.py" --raw law --N 33 --write
python3 "$S/window_pairs.py" --raw law --N 33 --write
python3 "$S/sharp_windows.py" --write
~~~

For each required height, a first scan records the first occurrence of each requested key. A second program regenerates the driver differently and checks that **all earlier occurrences were excluded**. Its optional outputs measure independent questions on the same interval. The last command of the loop recomputes every end offset.

~~~sh
for n in {15..33}; do
  h=$((n-2))
  p=series/$n
  { cat "gaps/$n.missing"; awk -F, -v d="$h" '$1==d' series/33.short; } >"$p.need"
  end=$(awk -F, '$1==2 {print $2+$4}' "gaps/$n.edges")
  "$B/first_after" "$h" 3 "$end" "$p.need" "$((128<<h))" "$p.hits" "$p.cuts"
  "$B/first_replay" "$h" "$p.hits" "$p.cuts" "lift/$h.csv" "again/$h.csv" >"$p.report"
  { echo N,height,phase,seed,minimum,left,right; tail -n+2 "$p.need" | sed "s/^/$n,/"; } |
    "$B/verify_ranges" 14 --offsets >"$p.margins"
done
python3 "$S/appearance.py" --raw series --N 33 --deep --direct 58 --write
~~~

The first-hit search for the prefix itself uses one key at the small heights. Below height 5 the Python checker enumerates literally. The dyadic and nearby tables have their own small-height generators.

~~~sh
for h in {1..12}; do
  "$B/dyadic" "$h" "lift/$h.csv"
  "$B/raw_early" "$h" 1024 --next "$((64*(1<<h)+4096))" >"again/$h.csv.nearby"
done
mkdir -p small
for h in {5..12}; do
  n=$h
  if ((h>=7)); then n=$((h+1)); fi
  end=$(awk -F, '$1==2 {print $2+$4}' "gaps/$n.edges")
  p=small/$h
  printf 'height,phase,seed,minimum,left,right\n%d,%d,2,0,0,0\n' "$h" "$(((2<<h)-2))" >"$p.in"
  "$B/first_after" "$h" 3 "$end" "$p.in" "$((128<<h))" "$p.hits" "$p.cuts"
  "$B/first_replay" "$h" "$p.hits" "$p.cuts" - "$p.csv"
  cp "$p.csv" "again/$h.csv"
done
python3 "$S/dyadic.py" --raw lift --height 31 --direct 12 --write
python3 "$S/verify_clocks.py" --extended --write
python3 -B "$S/verify_skew.py" --extended --write
python3 -B "$S/verify_relative.py" --extended
mkdir -p marg
for h in {1..29}; do
  "$B/dyadic" "$h" "marg/$h.csv" "marg/$h.hist"
  awk -F, -v n="$((h+4))" 'NR==1 || $1==n' "$S/data/dyadic.csv" | cmp - "marg/$h.csv"
done
python3 -B "$S/verify_forecast.py" --extended --write --raw marg --top 29
python3 -B "$S/verify_phase_poisson.py" --write
python3 -B "$S/verify_count_tails.py" --write
python3 -B "$S/verify_split_information.py" --write
python3 "$S/prefix_repeats.py" --raw again --height 31 --write
python3 "$S/suffix_repeats.py" --raw again --height 31 --write
~~~

## Parity lists and Hamming distances

For the [exceptional lists](count_tails.md), the first two commands emit all positions for the extreme counts, including all ties. The verifier compares the small run to a literal traversal and the endpoint multiplicities to the separately computed histograms. The index options check the recorded positions again. Drop `--all` to check just the unique list with count 643 in the large sample. Drop `--sums` to check images and digits without the extra 23 individual prefix sums per position.

~~~sh
"$B/parity_extrema" "$S/data/word_index.bin" 17 11 9 >tiny.csv
"$B/parity_extrema" "$S/data/word_index.bin" 32 24 22 >top32.csv
python3 -B "$S/verify_parity_extrema.py" --raw tiny.csv top32.csv --extended \
  --index "$B/word_index" --depth 23 --all --sums
~~~

For the exception at height 24 among the first \(2^{33}\) starts, use the same scan with both heights increased by one. The optional index replay here checks all 644 visits to the highest count. Add `--all` for the rest of the endpoints or `--sums` to follow the peak positions by individual prefix sums. Without any flags the verifier checks all three saved samples against the histograms.

~~~sh
"$B/parity_extrema" "$S/data/word_index.bin" 33 25 23 >top33.csv
python3 -B "$S/verify_parity_extrema.py" --next top33.csv --index "$B/word_index" --depth 24
~~~

The [pair calculation](hamming_data.md) uses the complete transform through height 28 and splits it into pieces at higher levels. The first program needs about `12 * 2^N` bytes at its last height. The two programs give the same result where they overlap. Run the verifier without `--raw` to read the saved sums instead.

~~~sh
"$B/parity_spectrum" 2 28 >spec.csv
"$B/split_spectrum" "$S/data/word_index.bin" 29 26 26 >spec29.csv
tail -n+2 spec29.csv >>spec.csv
"$B/split_spectrum" "$S/data/word_index.bin" 30 27 27 >spec30.csv
tail -n+2 spec30.csv >>spec.csv
python3 -B "$S/verify_hamming.py" --extended --raw spec.csv
~~~

## Three equal blocks

[The proof](triple_returns.md) uses the stored smooth-word length histograms, the interval estimates and the exact cut-return table. The following command reproduces the one additional affine length bound and related comparisons. The Python check uses rational arithmetic throughout.

~~~sh
for h in 9 12 15 17; do
    "$B/image_charge" "$h" 11 960 970 975 980 985 990 >"out/image$h.csv"
done
{ cat out/image9.csv; for h in 12 15 17; do tail -n+2 "out/image$h.csv"; done; } >out/image_charge.csv
cmp out/image_charge.csv "$S/data/image_charge.csv"
~~~

For the [finite list](triple_spans.md), the following first enumeration is the expensive step. The input to the first two calls is the same list of even lags. Splitting at 320 gives the row order used for identifiers. For a shorter replay, extract the supplied compressed case table directly into out/threes24.csv and start at the lift.

~~~sh
awk -F, '$2==24 && $8!=$9 {print $1}' "$S/data/returns.csv" >out/lags24
"$B/returns" 24 320 --triples 2 <out/lags24 >out/early24.csv
"$B/returns" 24 1024 --triples 322 <out/lags24 >out/later24.csv
{ cat out/early24.csv; tail -n+2 out/later24.csv; } >out/threes24.csv
"$B/triple_lift" 24 42 23 <out/threes24.csv >out/raised24.csv
"$B/triple_images" 24 34 <out/threes24.csv >out/length3.csv
"$B/triple_windows" out/threes24.csv <out/raised24.csv >out/windows3.csv
python3 -B "$S/verify_triples.py" --raw out --extended
python3 -B "$S/triple_example.py" --all --save out/triple_371402.txt.gz
~~~

A second driver enumeration accepts every even lag and tests the height-ten trajectories while traversing the prefix tree. On a machine without AVX-512 the ordinary loop runs automatically. Defining KOLA_PORTABLE selects that loop on all systems. The two files should agree after sorting.

~~~sh
"$B/triple_driver" 24 2 1024 out/driver.audit >out/driver.csv
LC_ALL=C sort out/driver.csv >out/driver.sorted
LC_ALL=C sort out/threes24.csv >out/threes.sorted
cmp out/driver.sorted out/threes.sorted
~~~

For the [extended calculation](triple_extension.md), preserve the earlier identifiers by appending the new cases. The complete traversal through lag 1,536 can take hours. The level-24 mass comparison covers the first 512 even lags. All 768 also have independent word counts from the strong histograms. To use the saved calculations directly, run the final Python command without `--raw out/long`.

~~~sh
mkdir -p out/long
"$B/triple_driver" 24 2 1536 out/long/driver.audit >out/driver1536.csv
awk -F, 'NR==1 || $1<=1024' out/driver1536.csv | LC_ALL=C sort >out/early.sorted
cmp out/early.sorted out/threes.sorted
{ cat out/threes24.csv; awk -F, 'NR>1 && $1>1024' out/driver1536.csv; } >out/long/threes24.csv
"$B/triple_lift" 24 42 22 <out/long/threes24.csv >out/long/raised24.csv
"$B/triple_images" 24 36 <out/long/threes24.csv >out/long/length3.csv
"$B/triple_windows" out/long/threes24.csv <out/long/raised24.csv >out/long/windows3.csv
python3 -B "$S/verify_triples.py" --long --extended --raw out/long
~~~

A separate replay of the new lags starts over at each eligible endpoint and lifts from height nine. This is substantially slower. The comparison below is an additional check on the prefix traversal.

~~~sh
seq 1026 2 1536 | "$B/returns" 24 1536 --triples 1026 >out/again1536.csv
awk -F, 'NR==1 || $1>1024' out/driver1536.csv | LC_ALL=C sort >out/extra.sorted
LC_ALL=C sort out/again1536.csv | cmp - out/extra.sorted
~~~

For the [packing bound](key_clusters.md), extend all close triples through site 3,076. The two passes track the full list and a shorter list with delayed replay, respectively. Each checks the sum of leaf weights separately at every input. The Python test compares the actual gap integrations and rejects the possible seven-site joins.

~~~sh
gzip -dc "$S/data/triple1536_cases.csv.gz" >out/known1536.csv
"$B/triple_continue" 3076 out/fourth.csv <out/known1536.csv >out/fourth_audit.csv
"$B/triple_continue" 3076 out/replayed.csv --replay <out/known1536.csv >out/replayed_audit.csv
cmp out/fourth.csv out/replayed.csv
cmp out/fourth_audit.csv out/replayed_audit.csv
cmp out/fourth.csv "$S/data/fourth.csv"
cmp out/fourth_audit.csv "$S/data/fourth_audit.csv"
python3 -B "$S/verify_key_clusters.py" --extended
~~~

The separate search for the exact minimum span of four arbitrary height-24 keys uses the lower bound 1,554 and the example at 2,280. The finite packing bound above does not depend on finishing it. To run it, choose the height-eleven initial pass as follows. A small cross-check can use height 16 and lags 2 through 384 in both this binary and the ordinary height-ten binary with `--four`. Compare the sorted result rows and common audit columns.

~~~sh
g++ -O3 -march=native -std=c++17 -DKOLA_KEY_BASE=11 "$S/triple_driver.cpp" -o out/four_driver
out/four_driver 24 1554 2280 out/four2280.audit --four >out/four2280.csv
~~~

The checks of the exhibited classical positions are much faster than the search. The first command reads the three full blocks for each saved occurrence. The second reconstructs all twenty targets. The last two commands are optional. They scan candidate cuts and write examples to a separate directory for comparison. Additional occurrences are possible as the scanned prefix grows.

~~~sh
python3 -B "$S/verify_triple_hits.py" --binary "$B/word_index" --extended
python3 -B "$S/triple_keys.py" out/tri_keys.csv
"$B/span_scan" "$S/data/word_index.bin" out/tri_keys.csv 26 0 25 >out/tri_hits.csv
python3 -B "$S/verify_triple_hits.py" --binary "$B/word_index" --keys out/tri_keys.csv --raw out/tri_hits.csv --out out --write
~~~

## Early cuts, repeated blocks and long comparisons

The medium control at heights 20 and 21 checks the fast algorithm against a direct traversal. The high cuts in `all32.starts` and `all33.starts` and the marker files through height 52 come from `wide_counts` above. The last two heights of the frontier use the early hits. Read [first collisions](first_collisions.md) for the precise stopping rule.

~~~sh
"$B/wide_counts" 21 17 survey/cuts21.csv all 256 >combined21.csv
for n in 20 21; do
  "$B/raw_early" "$n" 256 | cmp - "all$n.starts"
done
for n in 21 33; do python3 "$S/near_origin.py" --raw all --height "$n" --write; done
python3 "$S/frontier.py" --raw again --height 33 --write
python3 "$S/verify_nearby.py" --raw again --height 31 --size 3000000 --direct 45 --write
python3 "$S/record_returns.py" --direct 160 --write
"$B/initial_pairs" 33 52 all pairs.csv spans.csv
python3 "$S/verify_collisions.py" --raw pairs.csv spans.csv --base 33 --direct 500 --literal 13 --write
python3 "$S/verify_billion.py" --cuts series/32.cuts series/33.cuts --bin "$B/window_stream" --write
"$B/sum_queries" 22 17 --powers 9007199254740992 series/32.cuts series/33.cuts >out/scale_orbits.csv
python3 "$S/verify_scales.py" --raw out/scale_orbits.csv --cuts series/32.cuts series/33.cuts \
  --bin "$B/sum_queries" --depth 21 --extended
python3 "$S/verify_bar.py" --cuts series/33.cuts survey/cuts33.csv --bin "$B/window_stream" --write
~~~

The billion-digit and complementary-word programs stream the digits and compare the copies. The default checks in `check.py` use short witnesses, indices and recorded digests. To extend the orbit table through \(2^{54}\) and reproduce the [portable index](word_index.md), use the same two cut files. The last line also works on its own with the supplied index.

~~~sh
python3 "$S/scale_extension.py" --bin "$B/sum_queries" --cuts series/32.cuts series/33.cuts --depth 22 --write
python3 "$S/scale_extension.py" --bin "$B/sum_queries" --cuts series/32.cuts series/33.cuts --depth 21
python3 "$S/verify_index.py" --source series/33.cuts --bin "$B/word_index" --write --extended
python3 "$S/verify_index.py" --bin "$B/word_index" --extended
python3 -B "$S/verify_index_images.py" "$B/word_index" --extended
~~~

The [repeated-cut scan](iterate_scan.md) can run without any large cut files. The optional directory in these commands provides checked starting phases. The final command compares the supplied table with the separate scan. The program accepts a final argument giving a filename prefix for intermediate tables at powers of two.

~~~sh
"$B/iterate_extrema" 22 24 128 "$S/data/word_index.bin" >out/short_iterates.csv
"$B/iterate_extrema" 25 24 64 "$S/data/word_index.bin" >out/iterate_extrema.csv
python3 "$S/verify_iterate_extrema.py" --extended --path out/iterate_extrema.csv \
  --also out/short_iterates.csv --binary "$B/word_index" --depth 21
cmp out/iterate_extrema.csv "$S/data/iterate_extrema.csv"
~~~

For the [moving cuts](split_search.md) capture both output streams separately. Keep the diagnostics free of timing messages. The last sum query uses an inclusive input ceiling. The rare cases requested by the Python program finish within that ceiling.

~~~sh
cuts=(series/32.cuts series/33.cuts)
"$B/split_search" 16777216 30 22 "${cuts[@]}" >out/split_exits.csv 2>out/split_details.csv
"$B/pair_starts" 16777216 15 22 "${cuts[@]}" >out/split_pairs.csv 2>out/split_starts.csv
"$B/split_integers" 16777216 25 21 "${cuts[@]}" >out/split_integers.csv
python3 "$S/verify_split.py" --folder out --request split.req
"$B/sum_queries" 22 17 --trajectories 9713530965254363 "${cuts[@]}" <split.req >out/split_sums.csv
python3 "$S/verify_split.py" --folder out --extended --bin "$B/sum_queries" --depth 21 --cuts "${cuts[@]}"
for f in out/split_*.csv; do cmp "$f" "$S/data/$(basename "$f")"; done
python3 "$S/split_law.py"
~~~

As a second pass replace the two depth arguments for each of the first three commands by 26 and 21, 13 and 21, and 22 and 19 respectively. For the second paired detail file retain the header and rows with at least 15 pairs before comparing. The direct tests with small starting positions are part of the smoke suite.

For the lag calculation use the extra output of the height-31 replay.

~~~sh
python3 "$S/verify_lags.py" --raw again/31.csv.lag --write
python3 "$S/lag_cuts.py" --cuts series/33.cuts --bin "$B/sum_queries" --write
"$B/extend_cuts" 31 series/33.cuts "$S/data/lag_cuts.csv" \
  72981124181 106767878830 109471694522 2 liftcheck >lifted.csv
python3 "$S/lag_paths.py" --raw lifted.csv --bin "$B/fixed_witness" --write
~~~

## Lifting the directory and locating spans

Keep the height-31 cuts from the preceding lag calculation. The [directory builder](long_index.md) appends the two lifted intervals to the regular data, puts a bound on the retained step size and constructs the trailer with the reader. The validation checks a selection of the original cut coordinates, including values omitted from the compressed file.

~~~sh
python3 -B "$S/long_index.py" out/word_index_long.bin liftcheck{1,2}.csv --binary "$B/word_index"
cmp out/word_index_long.bin "$S/data/word_index_long.bin"
python3 -B "$S/verify_long.py" "$B/word_index" out/word_index_long.bin liftcheck{1,2}.csv -n 15 --depth 22
~~~

The [first locations](spacing_positions.md) use the regular index for the full projected scan. The enlarged index is needed for the higher color tests on the much smaller list of survivors. To recheck these locations without the full scan, omit the two C++ search commands and run the verifier against the saved tables with just `--binary "$B/word_index" --depth 22`.

~~~sh
python3 -B "$S/spacing_targets.py" --extended
"$B/span_scan" early "$S/data/spacing_targets.csv" 24 1600000000 26 >spEarly.csv
"$B/span_scan" "$S/data/word_index.bin" "$S/data/spacing_targets.csv" 27 0 26 >spLate.csv
python3 -B "$S/verify_spans.py" --write --binary "$B/word_index" --depth 22 \
  --early spEarly.csv --late spLate.csv --out out --index out/word_index_long.bin
for t in span_hits span_first span_queries; do cmp "out/$t.csv" "$S/data/$t.csv"; done
~~~

### Four prefixes near the end of the new passes

The [prefix counts](high_samples.md) can be checked locally using the [selected cuts](data/high_anchors.csv). The standalone C++17 replay starts with the fixed point 22 and reads no directory or other project headers. The initial gains in speed at larger dictionary sizes come with a higher memory cost. The tested depths 20 and 21 suffice.

~~~sh
python3 -B "$S/verify_high_samples.py"
python3 -B "$S/long_index.py" "$S/data/word_index_four.bin"
python3 -B "$S/verify_high_samples.py" --binary "$B/word_index" --depth 22
for h in 20 21; do
  "$B/high_samples" "$h" <"$S/data/high_anchors.csv" >"out/high_$h.csv"
  cmp "out/high_$h.csv" "$S/data/high_samples.csv"
done
~~~

To reproduce the absolute anchors as well, retain both liftcheck CSV files from above. The batched lifting passes are long computations. The verification compares every saved anchor with its two consecutive raw records and their images on the next pass. It queries the packed directory separately for W and K. The final command also checks positions outside the four selected samples.

~~~sh
"$B/lift_lanes" 31 29 liftcheck2.csv liftcheck3.bin liftcheck4.bin
python3 -B "$S/long_index.py" out/word_index_four.bin liftcheck{1,2}.csv liftcheck{3,4}.bin --binary "$B/word_index"
cmp out/word_index_four.bin "$S/data/word_index_four.bin"
python3 -B "$S/verify_high_samples.py" --raw liftcheck{1,2}.csv liftcheck{3,4}.bin \
  --index out/word_index_four.bin --binary "$B/word_index" --depth 24
python3 -B "$S/verify_long.py" "$B/word_index" out/word_index_four.bin liftcheck{1,2}.csv liftcheck{3,4}.bin -n 10 --depth 22
~~~

### Three free colors

For the [smaller dictionary](three_flips.md), compare all keys at short depths, then selected groups of eight keys at larger depths. These runs also test every record on construction. The Python replay compares literal integrations, irregular input intervals and two successive lifted files.

~~~sh
"$B/check_triple" {10..20} 22 24 26 28 29 >out/triple_dictionary.csv
cmp out/triple_dictionary.csv "$S/data/triple_dictionary.csv"
python3 -B "$S/verify_triple_dictionary.py" --extended --binary "$B/lift_lanes"
~~~

The optional form `"$B/lift_lanes" --compact 31 29 liftcheck2.csv out/liftcheck3.bin` uses the new representation in the first binary pass. As with the ordinary form, the number of streamed levels is one more than the requested height minus the dictionary depth.

## Larger phase matches and physical records

The height-38 base uses all \(2^{27}\) initial positions. A table depth of 27 controls speed and memory independently of this count. The second step uses the height-31 directory to extend the surviving positions. The full physical replay decodes more than 22 billion digits. Without the binary options the verifiers check the saved tables and their relations.

~~~sh
idx="$S/data/word_index_long.bin"
"$B/phase_front" base 38 134217728 27 "$idx" >front38.txt
"$B/phase_front" extend 55 27 "$idx" front38.txt >front38.csv
python3 -B "$S/verify_front.py" --binary "$B/phase_front" --raw front38.csv \
    --query "$B/word_index" --index "$idx"
python3 -B "$S/verify_higher.py" --pilot 12 --binary "$B/phase_widths"
python3 -B "$S/verify_higher.py" --source front38.csv --query "$B/word_index" \
    --index "$idx" --binary "$B/phase_widths" --limit 38034907565647191
python3 -B "$S/verify_long_pairs.py" --bin "$B/window_stream" --index "$idx"
python3 -B "$S/height_returns.py" --direct 7
python3 -B "$S/first_repeat.py" --extended --kind complement --prefix 33354363399333138
~~~

## Squares and large fractional powers

The [independent single-file program](period_certificate.cpp) uses no data or project headers. Its cutoff is \(10^{100}\). The [full calculation](near_squares.md) reaches \(10^{1500}\) using the longer discrepancy searches in the next section. Keep assertions enabled throughout.

~~~sh
"$B/period_certificate" >out/three_halves.csv
cmp out/three_halves.csv "$S/data/three_halves.csv"
python3 -B "$S/verify_squares.py" --extended
python3 -B "$S/verify_squares.py" --words 55 | "$B/small_cuts" 17 55 >out/small_cuts.csv
cmp out/small_cuts.csv "$S/data/small_cuts.csv"
python3 -B "$S/interval_bounds.py" --extended
python3 -B "$S/verify_period_lengths.py" --extended \
  --binary "$B/first_codes" --index "$B/word_index" --search "$B/period_lengths"
~~~

To repeat the small period search alone, run the next three comparisons. Only the first 256 lags enter the proof. The larger direct search checks the first several lifts independently.

~~~sh
"$B/period_lengths" 256 >out/period256.csv
head -n 257 "$S/data/period_lengths.csv" | cmp - out/period256.csv
"$B/period_lengths" 180 58 | cmp - "$S/data/exception180.txt"
awk -F, 'NR>1 {print $1,$3}' out/period256.csv | "$B/period_lengths" 256 --peaks >out/peaks.txt
gzip -dc "$S/data/period_peaks.txt.gz" | awk 'length($1)<=256' | cmp - out/peaks.txt
~~~

For [matches of at least one third of the displacement](four_thirds.md), the two-input verifier reruns the initial search, compares all recorded cuts with the native lifts and integrates the first 20 steps literally. Its stack and slope inputs are documented immediately below. Running without flags checks the supplied lists and the rational inequalities, including every claimed endpoint.

~~~sh
python3 -B "$S/verify_thirds.py" --extended --search "$B/period_lengths" \
  --binary "$B/guarded" --depth 21
~~~

To find the first occurrences of all 1,422 optimal words, use the regular directory. The targets with height through 26 use direct tables. Higher targets use the projected scan with removal of completed requests. The last command also works without the two scan files, using the saved positions to check all 1,422 words against the index.

~~~sh
awk -F, 'NR>1 && $2<=26 {print $2,$3,$4,$5}' "$S/data/third_targets.csv" \
  | "$B/first_codes" 4000000000 >out/third_small.txt
"$B/span_scan" "$S/data/word_index.bin" "$S/data/third_targets.csv" 27 0 26 first \
  >out/third_large.csv
python3 -B "$S/verify_third_hits.py" --index "$B/word_index" --extended \
  --small out/third_small.txt --large out/third_large.csv
~~~

## Global discrepancy bounds

The [fixed-cost proof](fixed_cost.md) and [the prefix argument](departures.md) specify which finite maxima are needed. The following examples give one choice of table split for each search. Use `charged` and `folded` on any supported CPU. On the AVX-512 machine, `gather` and `folded_gather` accelerate the same two calculations. Before trying the large search, the following commands suffice for all four small modes and the word-gap bound.

~~~sh
"$B/smooth_bound" 12 8 240 7 0 2048 2 >out/bound12.csv
"$B/stack_bound" 12 8 400 7 8 0 4096 2 >out/stack12.csv
"$B/charged" final 12 8 240 127 7 9 0 2048 2 >out/fixed_bound12.csv
"$B/charged" stack 12 8 400 381 7 9 0 4096 2 >out/fixed_stack12.csv
"$B/smooth_bound" 16 8 550 11 0 32768 2 >out/gap_bound16.csv
"$B/departures" 15 32029 >out/prefix_records.csv
~~~

The length-based tests at height 28 use two enumeration orders. Compare all ten common columns. The stack test at height 33 covers all entering phases. The height-35 last-row test pairs the two penultimate colors and uses the last-color symmetry. Its input range has length `2^33` and each input yields two outputs, for a total of `2^34` roots before restoring the implicit last color.

~~~sh
"$B/smooth_bound" 28 11 8192 17 0 134217728 8 >out/bound28.csv
"$B/bound_batch" 28 11 8192 17 26 0 134217728 8 >out/batch28.csv
cut -d, -f1-10 out/batch28.csv | cmp - out/bound28.csv
"$B/charged" stack 33 11 32000 1939030 17 31 0 8589934592 8 >out/fixed_stack33.csv
function run_last_row() {
  "$B/folded" 35 11 28000 1454037 17 "$1" "$2" "$3" 8 "$4" --pairs >"part$2.csv"
}
run_last_row 31 0 16777216 2
run_last_row 32 16777216 67108864 2
run_last_row 32 67108864 2516582400 2
run_last_row 33 2516582400 8589934592 4
join_tables part{0,16777216,67108864,2516582400}.csv >all_parts.csv
{ head -1 all_parts.csv; tail -n+2 all_parts.csv | LC_ALL=C sort -t, -k4,4n; } >out/fixed_bound35.csv
~~~

For split jobs preserve starts and lengths divisible by `2^20`. The first argument of `run_last_row` controls the memory footprint. The last part uses roughly 16 GiB for the lower lookup table alone. Reduce the split depth to trade memory for time. The sample executables do depth-first expansion with different phase and driver representations. They accept the height, driver depth, denominator, lookup cutoff, optional toll, then any list of endpoint pairs. The following routine takes only the schedule from the released sample. The verifier checks the schedule includes ranges with both extrema.

~~~sh
function sample_ranges() {
  local table=$1 program=$2
  shift 2
  local ranges=()
  while IFS=, read -r lo hi; do ranges+=("$lo" "$hi"); done < <(
    awk -F, 'NR>1 {print $4 "," $5}' "$S/data/$table"_samples.csv)
  "$B/$program" "$@" "${ranges[@]}" >"out/$table"_samples.csv
}
sample_ranges bound12 bound_sample 12 8 240 10
sample_ranges stack12 stack_sample 12 8 400 10
sample_ranges fixed_bound12 bound_sample 12 8 240 10 127
sample_ranges fixed_stack12 stack_sample 12 8 400 10 381
sample_ranges gap_bound16 bound_sample 16 8 550 13
sample_ranges bound28 bound_sample 28 11 8192 24
sample_ranges fixed_stack33 stack_sample 33 11 32000 25 1939030
sample_ranges fixed_bound35 bound_sample 35 11 28000 26 1454037
~~~

To verify the released bounds run `python3 -B check.py --only bounds --extended` in the research directory. To regenerate a fitted certificate in the disposable copy after changing the inputs use `tower.py --fit --write` and `mesh.py --fit --write`. Checking the saved rational certificates requires no fitter. The degree-eight arithmetic check can also start with a new enumeration via `python3 "$S/perron.py" --bin "$B/perron"`.

## Other direct enumerations

These use the same binaries. See [the results index](claims.tsv) for the Python verifiers. If a native generator writes a histogram, compare the decompressed text including its header. Gzip timestamps are irrelevant.

~~~sh
"$B/raw_pairs" 15 >out/raw_pairs.csv
"$B/raw_pairs" 14 1 --maximal >out/maximal.csv
"$B/complexity" 30 26 strong.csv >out/strong_levels.csv
"$B/complexity" 30 26 single.csv --single >out/single_levels.csv
"$B/complexity" 31 26 single-full.csv --single >out/single-full-levels.csv
awk -F, 'NR==1 || $1==31' out/single-full-levels.csv >out/single31.csv
awk -F, 'NR==1 || $1==31' single-full.csv | gzip -n >out/single31_hist.csv.gz
cmp out/single31.csv "$S/data/single31.csv"
gzip -cd out/single31_hist.csv.gz | cmp - <(gzip -cd "$S/data/single31_hist.csv.gz")
python3 "$S/verify_heights.py" --extended
"$B/complexity" 31 26 strong-full.csv >out/strong-full-levels.csv
awk -F, 'NR==1 || $1==31' out/strong-full-levels.csv >out/strong31.csv
awk -F, 'NR==1 || $1==31' strong-full.csv | gzip -n >out/strong31_hist.csv.gz
cmp out/strong31.csv "$S/data/strong31.csv"
gzip -cd out/strong31_hist.csv.gz | cmp - <(gzip -cd "$S/data/strong31_hist.csv.gz")
python3 -B "$S/verify_endpoints.py" --extended
python3 -B "$S/verify_height_intervals.py" --extended
python3 -B "$S/verify_height_windows.py" --extended
python3 -B "$S/verify_harmonic_ends.py" --extended
"$B/seed_hist" 31 28 seed.csv >out/seed_levels.csv
for stem in single strong seed; do
  gzip -cd "$S/data/$stem"_hist.csv.gz | cmp - "$stem.csv"
done
"$B/odd_pairs" 26 9 >out/odd_pairs.csv
"$B/alternating" 20 7 >alternating20.csv
for k in 0 1 2; do "$B/alternating_blocks" 18 26 "$k" >"alt$k.csv"; done
{ cat alternating20.csv
  awk -F, '$1+0>20' alt{0,1,2}.csv | LC_ALL=C sort -t, -k1,1n -k2,2n
} >out/alternating.csv
~~~

The cut-return enumeration has three implementations, with a common denominator at depth 24. The lifted search can start with a specified first lag. The version using six-letter blocks is preferable for the large lags. The next two generators work on the prescribed driver. The last runs compute the opposite-digit extension of the first-collision search.

~~~sh
"$B/returns" 24 1024 --blocks 2 >out/returns.csv
python3 "$S/fixed_stems.py" 24 | "$B/fixed" 54 23 >out/fixed.csv
"$B/native" 30 survey/cuts33.csv >out/native.csv
"$B/integrals" 591396796 16 33 28 >out/native_witness.csv
"$B/distance_fibres" 33 23 "$S/data/lag16_driver.txt" >out/distance_fibres.csv
"$B/initial_pairs" 33 23 all expanded.csv expanded_spans.csv 48
python3 "$S/verify_complements.py" --extra expanded.csv expanded_spans.csv \
  --cuts series/32.cuts series/33.cuts --bin "$B/sum_queries" --write
~~~

For the deterministic automata bounds leave `BLOCK_SAMPLE_BITS` unset. The small masked runs in the smoke test are for diagnostics. They give no certificate of the full count.

~~~sh
"$B/prefix_motion" 17 28 >out/prefix_motion.csv
"$B/prefix_motion" 17 28 --quarter >out/quarter.csv 2>out/quarter.log
grep '^candidate ' out/quarter.log >out/movement.txt
"$B/motion_follow" 20 10 <out/movement.txt >out/low_motion.csv
awk '$5==0' out/movement.txt | "$B/motion_follow" 19 10 >out/identity_moves.csv
awk -F, 'NR==1 || $4==0' out/low_motion.csv | cmp - out/identity_moves.csv
python3 -B "$S/verify_motion.py" --extended --data out/prefix_motion.csv --quarter out/quarter.csv --rare out/low_motion.csv
for table in prefix_motion quarter low_motion; do cmp "out/$table.csv" "$S/data/$table.csv"; done
unset BLOCK_SAMPLE_BITS
"$B/automaton_blocks" survey/cuts33.csv 22 11118121133111046 131072 177147 100000 >out/automaton_blocks.csv
~~~

## Phase graphs and optional searches

The C++ programs below accumulate integer bounds or exact counts, except for the potential proposed by `phase_projection`. That potential is checked via its integer residual. The solver need not return identical coefficients on all machines.

~~~sh
"$B/phase_powers" 14 96 >out/phase_powers.csv
"$B/weighted_powers" 14 144 >out/weighted_powers.csv
"$B/phase_cycles" 20 >out/phase_cycles.csv
"$B/phase_trace" 17 18 >out/phase_trace.csv
"$B/phase_projection" 22 | python3 "$S/verify_cochains.py" --raw -
python3 "$S/verify_transfer.py" --direct 12
python3 -B "$S/verify_physical_gap.py" --extended
python3 "$S/phase_edge.py"
~~~

The last two checks use the released integer matrices. To search again, install NumPy and SciPy in a separate environment. CVXPY and SCS are also needed by `phase_search.py`. The optional numerical gaps can change in the last digits or use a different vector within a multiple eigenspace. A numerical residual alone does not establish that every vector satisfies a proposed inequality.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$S/phase_numerics.py" 20 >out/phase_numeric.csv
python3 "$S/phase_search.py" --out transfer.json
python3 "$S/verify_transfer.py" --input transfer.json --direct 12
python3 "$S/phase_edge_search.py" --out edge4.json.gz
python3 "$S/phase_edge.py" --input edge4.json.gz
~~~

## Signed trit scores and ordinary factor errors

The [signed scan](orientation_scan.md) compares both orientations sharing the same run positions. For W the output includes signed heights 0 through 26 and one unsigned upper bound. The initial unit for K shifts all right endpoints by one. For K the sweep below checks the same heights. To repeat the initial control without pruning, use parameters 17 0 18 1 0.

~~~sh
"$B/orientation" 25 0 26 1 15 >out/orientation.csv
"$B/orientation" 25 0 26 1 18 --initial >out/orientation_k.csv
"$B/orientation_replay" out/orientation.csv 20
"$B/orientation_replay" out/orientation_k.csv 21 --initial
cmp out/orientation.csv "$S/data/orientation.csv"
cmp out/orientation_k.csv "$S/data/orientation_k.csv"
"$B/orientation_edge" all33.nib 24 64 >out/orientation_edge.csv
cmp out/orientation_edge.csv "$S/data/orientation_edge.csv"
python3 -B "$S/verify_orientation.py" --extended
~~~

The [factor search](factor_scan.md) compares every ordinary word of any length against the canonical probability. It also tests the difference of even and odd starts. Supply a sufficiently high final level to distinguish all the visited codes. The program checks this property. The alternate traversal uses an independent encoding of the word and visits the occurrences in a different order.

~~~sh
"$B/factor_scores" 34 37 >out/factor_scores.csv
"$B/factor_scores" 34 37 --forward >out/second.csv
cmp out/factor_scores.csv out/second.csv
"$B/factor_replay" out/factor_scores.csv >out/factor_starts.csv
python3 -B "$S/verify_factors.py" --extended --data out/factor_scores.csv --starts out/factor_starts.csv --binary "$B/word_index"
cmp out/factor_scores.csv "$S/data/factor_scores.csv"
cmp out/factor_starts.csv "$S/data/factor_starts.csv"
python3 -B "$S/verify_tree.py" --extended
~~~

Optional speed and memory switches for the same search are described in the [score bounds](factor_scan.md). To test both switches against the saved rows, keep assertions enabled.

~~~sh
g++ -std=c++17 -O3 -UNDEBUG -DKOLA_FACTOR_SKIP -DKOLA_FACTOR_COMPACT "$S/factor_scores.cpp" -o "$B/factor_fast"
for k in 18 20 21 22 26
do
    "$B/factor_fast" "$k" 28 --forward >out/fast.csv
    "$B/factor_fast" "$k" 28 >out/fast2.csv
    cmp out/fast.csv out/fast2.csv
    head -n "$((1+6*(k+1)))" "$S/data/factor_scores.csv" | cmp - out/fast.csv
done
~~~

## Joint counts of stopping prefixes

Use the setup at the top of the guide. The third argument to the first scanner sets the table depth. A smaller value costs more time. The second scanner makes two passes for each of two cut conventions and emits all three joint histograms.

~~~sh
"$B/stopping_counts" 0 28 26 >out/stopping_counts.csv
cmp out/stopping_counts.csv "$S/data/stopping_counts.csv"
python3 -B "$S/verify_stopping_counts.py" --extended --binary "$B/word_index"
"$B/joint_stops" 2 27 >out/joint_stops.csv
cmp out/joint_stops.csv "$S/data/joint_stops.csv"
python3 -B "$S/verify_joint_stops.py" --extended --show
python3 -B "$S/verify_stopping.py" --extended
~~~

## Counting forward matches

The six caps at depth $N$ are the integer parts of $s(3/2)^N$ for $1\le s\le6$. The histogram verifier also checks the summaries against the independent uncapped census, the first-appearance records and the two length trees for the full mass spectrum.

~~~sh
"$B/capped_words" 0 28 >out/capped_hist.csv
python3 -B "$S/verify_capped_words.py" --raw out/capped_hist.csv --extended
python3 -B "$S/verify_single_count.py" --through 8
python3 -B "$S/verify_persistent.py" --through 9 --overlap 6
python3 -B "$S/verify_band_counts.py" --extended
~~~

The single-height checker can also run without the summary table, in which case it omits the comparisons against archived rows. The band checker combines the cap summary and the pair table, replays short words independently, and checks both ordinary and shifted tiles.

## A match count and relative tile lengths

The [length test](relative_lengths.md) uses ordinary tiles on the complete part of the sample. Each row of the table counts every height-$h$ tile in that same part. The columns for lengths below half or above two, three and four times the mean count sites, with strict comparisons. The last three columns check counts by key against the earlier paired enumeration. For a short run, replace 27 by 13 and compare just the initial rows.

~~~sh
"$B/relative_lengths" 27 >out/relative_lengths.csv
python3 -B "$S/verify_relative_lengths.py" --extended --data out/relative_lengths.csv
cmp out/relative_lengths.csv "$S/data/relative_lengths.csv"
~~~

The default build checks a 16-bit count on each addition during the first nine levels from the top. All lower counts use 64 bits. Compile with `-DKOLA_RELATIVE_WIDE` to use 64 bits throughout. In either case retain the assertions. All rows through depth 19 were compared in both modes. An upper count exceeding 65,535 stops the default build before narrowing.

Use the [shifted cut table](data/relative_shifted.csv) for full stopping words in §5 of the same proof. Run

~~~sh
"$B/relative_lengths" 27 --shifted >out/relative_shifted.csv
python3 -B "$S/verify_shifted_cuts.py" --extended --data out/relative_shifted.csv
cmp out/relative_shifted.csv "$S/data/relative_shifted.csv"
~~~

The two tables have the same columns. Here the retained part starts at site 1. The leading omitted site and the final partial tile are excluded from all length counts. At a first child the shifted convention reverses the emitted digit. This also changes the initial steps used to look up lengths at lower heights. All entering colors at the first shift are 1 because every iterate of the shifted cut map fixes 1. The checker compares the top count and the omitted tail with [the stopping census](data/stopping_counts.csv). It also rebuilds the lengths and key frequencies at all lower heights directly for small depths. The output gives the depth, sites, top tile count, mean uncapped match count, mean and peak of length divided by (3/2)^h, mean and peak of length divided by its observed mean, and peak uncapped match count. The match counts include every starting site.

## A walk through run boundaries

Starting at site 1 in the row after the initial 1 is deleted, visit either side of the boundary before the run indicated by the current site. The [article](cut_walk.md) proves exponential separation from uniform sampling and a separate estimate for the conditional past. To regenerate [the census](data/cut_walk.csv), including an independent test of all incoming weights, run

~~~sh
"$B/cut_walk" 42 --replay >out/cut_walk.csv
cmp out/cut_walk.csv "$S/data/cut_walk.csv"
python3 -B "$S/verify_cut_walk.py" --extended --data out/cut_walk.csv
~~~

Keep assertions enabled. The two C++ passes together need about 1.2 GB of memory at peak. Omit `--replay` for just the forward pass. Use 20 for a short example and compare the first 22 lines including the header. The Python verifier uses integer arithmetic for all four parts of the proof. It enumerates gap histories to bound the sum of powers, a conditional entropy and the number of paths forcing passage through a common site. It separately generates all twelve integrations of mixed triples for the growth estimate. In extended mode it also reconstructs the census through step 30 by direct prefix sums and enumerates digit and parity histories through step 15 from four initial sites.

### Detecting the walk from forward words

The [second article](walk_words.md) gives a decision rule on a forward string independent of the index. Check the [classical run](data/walk_words.csv) and the [full list of labels](data/walk_all.csv) as follows.

~~~sh
"$B/walk_words" 42 >out/walk_words.csv
"$B/walk_words" 17 --all >out/walk_all.csv
cmp out/walk_words.csv "$S/data/walk_words.csv"
cmp out/walk_all.csv "$S/data/walk_all.csv"
python3 -B "$S/verify_walk_words.py" --extended --data out
python3 -B "$S/verify_walk_words.py" --height 2 --word 2211
~~~

The last line should give score 1 and a negative decision. For other inputs give a height and a sufficiently long prefix of a smooth ray. A sample of length 2^(h+1)−1 always suffices. This option assumes the input is smooth. The verifier also checks the sharp bound, first by local inequalities and then by constructing paths.

In both tables the first six columns give height, threshold, number of offsets, peak score, sum of scores, and number meeting or exceeding the threshold. The first run covers the first three positive shifted tiles. Its last seven columns refer only to the sites reachable from 1. They count sites, sites passing the test, paths, paths passing the test, maximum path multiplicity, sites whose multiplicity itself reaches the threshold, and paths to those sites. The second run counts each shortest string once. For smaller checks use heights 12 and 9 respectively.

### Parity lists along the walk

This [finite experiment](data/walk_phases.csv) concerns information that may survive in lists of successive parities. For each positive site $i$ take the colors at $i,S(i),S^2(i),\ldots$, writing 1 for odd and 2 for even. Encode a color $c$ by the bit $c-1$, first color in the low bit. If the list starts with $c$ and has suffix $v$, the two choices send it to $v$ or $g_{3-c}^{-1}(v)$, where $g_d$ is the [phase permutation](phase_gap.md) for input $d$. The latter step undoes the last digit of the preceding run.

For each mask from 1 through 7, multiply the signs $(-1)^{c-1}$ selected by the set bits. The bit length of the mask is $h$. At step $n$ sum that product over the $2^n$ paths. The sum depends on the first $h+n$ input bits. In each row the maximum is the largest absolute sum over **all** of the $2^{h+n}$ lists, whether realized at a classical site or not. The first attaining index, signed sum there and sum of squares over all lists are recorded as well. Divide the maximum by $2^n$ for a mean sign or by $2^{n+1}$ for the deviation of a sign probability from one half. Decay as $n$ grows is under investigation.

~~~sh
"$B/walk_phases" 25 >out/walk_phases.csv
cmp out/walk_phases.csv "$S/data/walk_phases.csv"
python3 -B "$S/verify_walk_phases.py" --extended --data out/walk_phases.csv
~~~

Each new entry is the old entry at the suffix plus the old entry after the inverse permutation. If the old list of values has squared sum $T$, the new squared sum is $8T$ minus the sum of squared differences over both permutations. The program checks this identity at each step. The checker builds the forward permutations by literal integration through input length 13 and compares signed expectations with direct walks from the first 64 positive sites. For a small run use 12 instead of 25 and compare the rows with $h+n\le12$.

### Independently randomized integration colors

The [six-state law](walk_law.md) concerns the random column in which one new fair color is used for every integration. Its [entropy bounds](data/walk_entropy.csv), [endpoint information](walk_information.md), [simultaneous walks](walk_pressure.md) and [horizontal shifts](walk_shift.md) are distinct from the fixed sequence calculations above.

~~~sh
"$B/walk_entropy" 20 >out/walk_entropy.csv
cmp out/walk_entropy.csv "$S/data/walk_entropy.csv"
python3 -B "$S/verify_walk_law.py" --extended --data out/walk_entropy.csv
python3 -B "$S/verify_walk_law.py" --trits 0202
python3 -B "$S/walk_moments.py" --through 24 --literal 10 >out/walk_moments.csv
cmp out/walk_moments.csv "$S/data/walk_moments.csv"
python3 -B "$S/verify_walk_shift.py" --extended
python3 -B "$S/verify_walk_shift.py" --digit 2 --trits 100202
python3 -B "$S/verify_walk_shift.py" --digit 1 --trits 200202 --step -1
~~~

The entropy computation visits all ternary words separately at every length through the requested one. Its two weighted log sums and final two bounds use scale $2^{52}$. The bounds are on nats per decision. Use length 10 for a short run, keeping just those rows for comparison. The Python verifier reconstructs the integer matrices from literal integrations, compares the trit law against actual paths through seven layers, checks the entropy sums independently through length nine and verifies the enclosure arithmetic for every supplied row. The trit query prints the probability starting from the initial state and from the stationary hidden distribution. It sums over the independent first digit.

In the [collision table](data/walk_moments.csv) the last two columns enclose a Perron root at scale $10^{12}$. Divide that root by $2^{s+1}$ to obtain the exponential rate factor of the probability of $s$ simultaneous walks reaching the same endpoint. The checker also compares the return counts to power sums of literal profiles. To test smaller cases against the saved table run

~~~sh
python3 -B "$S/walk_moments.py" --check "$S/data/walk_moments.csv"
~~~

For shifts the input has a digit and trits in order from the nearest parent. To move right supply trits through the first 1 and then a complete 0202. To move left use the first 2 and then 0202. The example gives a factor of two thirds and its reciprocal. The density is the probability of the translated cylinder divided by the original probability. The extended run checks both directions in all shifted tiles through depth nine, including comparison with actual run derivatives. None of these exponents has been assumed for the fixed classical word.

### Resets without randomizing the colors

The [fixed-column argument](walk_fixed.md) gives local translation densities in every endpoint limit of the fair walk, including the one in the prescribed word. It uses a finite certificate at depth 14. The [native table](data/walk_fixed.csv) continues through 17.

~~~sh
"$B/walk_fixed" 17 >out/walk_fixed.csv
cmp out/walk_fixed.csv "$S/data/walk_fixed.csv"
python3 -B "$S/verify_walk_fixed.py" --extended --data out/walk_fixed.csv
~~~

A case consists of a nonconstant top triple and an entering color at the left shifted cut of every new level. The third column counts cases having at least one path whose endpoint and both following sites all report a reset. The next four columns give the minimum number of such paths, the first minimizing input key, the maximum and the total. The final three columns use just the endpoint, which does not suffice to control later walks. The Python calculation combines shifted tiles as bit sets independently, checking all columns through depth 14. At depth eight it also compares counts from the matrix formula at every position of all three tiles. A short check runs without the extended option.

### Matching phases and path multiplicities

The [four papers](reading/rates.pdf) study the [information retained by phases](walk_tail.md), [odd graph gaps](walk_energy.md), [path multiplicity under canonical sampling](walk_typical.md) and [matches at distinct sites](walk_matches.md). Regenerate their tables with assertions enabled.

~~~sh
"$B/walk_matches" 14 >out/walk_matches.csv
"$B/walk_typical" 21 >out/walk_typical.csv
"$B/walk_columns" 21 >out/walk_columns.csv
"$B/walk_majorant" 18 >out/walk_majorant.csv
for x in matches typical columns majorant; do
  cmp "out/walk_$x.csv" "$S/data/walk_$x.csv"
done
python3 -B "$S/verify_walk_matches.py" --extended --data out/walk_matches.csv
python3 -B "$S/verify_walk_typical.py" --extended --logs out/walk_typical.csv \
  --bits out/walk_columns.csv --majorant out/walk_majorant.csv
"$B/walk_matches" 6 2 >out/walk_plus_two.csv
python3 -B "$S/verify_walk_matches.py" --data out/walk_plus_two.csv --delta 2 --extended
~~~

The [collision census](data/walk_matches.csv) uses n side choices and m remaining colors. The optional last argument sets m minus n, which defaults to zero. The sites column sums the number of reachable positions over the first n colors. The next two columns sum tile widths and squared widths over both seeds as well. Divide coincident by $8^n$, distinct_paths by $2^{3n+m}$ and distinct_sites by $2^{n+m+1}(3/2)^{2n}$ for the three reported statistics. The final two entries give the greatest raw ordered path count in any one column for a match at distinct sites, and the largest set of reachable sites with equal phases. The independent check propagates the path distribution by inverse permutations and also integrates each starting list literally through step seven.

The [row table](data/walk_typical.csv) reports bounds in nats with 48 fractional bits. The [column table](data/walk_columns.csv) reports the finite increments in bits with 40 fractional bits, and the [third calculation](data/walk_majorant.csv) gives upper bounds for the limit on the same binary scale. The verifier checks that both programs computing the increments agree throughout their certified intervals. It also enumerates shorter cases from the integration rule without merging columns or terminating the calculation at resets. The two programs using binary logs share [an interval routine](walk_bits.hpp).

### Which lists and words are reached?

The [reachability proof](walk_language.md) uses all choices of side in a fixed integration column. A target is either k remaining colors, or the letter at the endpoint followed by k minus one colors. The [enumeration](walk_reach.cpp) gives the number of initial lists, the number with any omission, the number of missing ordered input-output pairs and the least number reached. The final two fields give the least input attaining the minimum and its least omitted target, both zero on complete coverage. The earliest color or the seed letter is in the low bit. Each bit is the corresponding digit minus one.

~~~sh
"$B/walk_reach" 8 31 >out/walk_reach.csv
"$B/walk_reach" 8 31 --keys >out/walk_keys.csv
"$B/walk_reach" 9 37 --parts >out/walk_parts9.csv
"$B/walk_reach" 9 37 --key-parts >out/walk_key_parts9.csv
for t in walk_reach walk_keys walk_parts9 walk_key_parts9; do
  cmp "out/$t.csv" "$S/data/$t.csv"
done
"$B/walk_reach" 8 22 --direct >out/whole.csv
"$B/walk_reach" 8 22 | cmp - out/whole.csv
python3 -B "$S/verify_walk_reach.py" --extended
~~~

The second argument caps the total input length. The partitioned commands each test a single k in consecutive groups. The two extra columns give the first low part and the number of low parts before multiplying by the four high-bit pairs. Missing pairs can be totaled across groups. The independent verifier expands the actual row for each reported witness and for all inputs of the small tests. It checks the word counts by differentiation and looks up maxima in the existing singleton tables. To run against regenerated files, pass `--data out` with the four tables above plus `strong_levels.csv`, `single_levels.csv` and `single31.csv`.

## Longer words in every interval

The [third move](walk_padded.md) fills the whole interval from repeated padding at the left cut to that at the right cut, with the right endpoint excluded. The last step has two possible moves. For each target group the code stops at the first step where no input has any omission. In the [two-move table](data/walk_key_parts10.csv) the same method checks a key of one digit and nine colors. The third argument gives the first low part and the fourth the exclusive limit, in multiples of eight. The last three bits range over all eight orientations.

~~~sh
"$B/walk_eight" 10 keys 0 128 >out/walk_key_parts10.csv
for k in 6 7 8 9 10; do
  "$B/walk_eight" "$k" padded 0 "$((1 << (k-3)))" >"out/pad_$k.csv"
done
awk 'FNR>1 || NR==1' out/pad_[6789].csv out/pad_10.csv >out/walk_padded.csv
for t in walk_key_parts10 walk_padded; do
  cmp "out/$t.csv" "$S/data/$t.csv"
done
python3 -B "$S/verify_walk_eight.py" --extended --binary "$B/walk_eight"
~~~

The [padded interval calculation](data/walk_padded.csv) uses a forward and an inverse table of digit actions. The other modes share the inverse. Use about 1.5 GB of free memory for the large key run. The Python test integrates actual letters and follows cut indices through the hierarchy. Its extended mode checks every reported witness, small exhaustive tests and the word counts independently. The binary option also compares small native output with the earlier unpartitioned search.

For the [maxima](padded_extrema.md) use both splits. The first two arguments are the number of upper integrations carried out literally and the final target height. Use `max` or `min` and `single` or `pair` to choose the direction and seeds. The new thresholds use the two discrepancy bounds in [the charge summary](data/slope_summary.csv).

~~~sh
"$B/padded_extrema" 11 34 max single >out/padded_max.csv
"$B/padded_extrema" 12 34 max single >out/padded_second.csv
for t in padded_max padded_second; do
  cmp "out/$t.csv" "$S/data/$t.csv"
done
python3 -B "$S/verify_padded.py" --extended
~~~

The extended test sums the tails of the full length histograms through height 31, checks both sides of each threshold, and reconstructs all the displayed witnesses digit by digit. For a local test of all directions use `6 17` for the two height parameters and compare the extrema to the corresponding earlier full tables. The height for `pair` is counted from the starting pair.

## Partial target groups

The [unfinished tests](walk_padded.md#4-partial-counts-for-the-next-tests) save only groups that ran through the first step with no failures. The final argument is an exclusive endpoint.

~~~sh
"$B/walk_eight" 10 colors 0 88 >out/walk_colors10_partial.csv
"$B/walk_blocks" 11 padded 0 120 >out/walk_padded11_partial.csv
for name in walk_colors10_partial walk_padded11_partial; do
  cmp "out/$name.csv" "$S/data/$name.csv"
done
python3 -B "$S/verify_partial_walk.py" --extended --data out
~~~

To continue from the saved tables, run the first command with endpoints `88 128` and the second with `120 256`, using fresh output files. The short replay without `--data out` uses the saved tables. Neither search certifies coverage of all its targets yet.

## Exact interval thresholds

The [recurrence calculation](recurrence.md) uses an independent traversal of the padded masks in prefix order. It records a pair once per orbit of eight. Within a group it orders inputs by their early colors, then lists the missing targets in numerical order. The last two arguments request all missing pairs at the specified step. The ordinary output still runs to full coverage. Use Bash with `S` the research directory, `B` the build directory and `out` a separate working folder.

~~~sh
mkdir -p out
PYTHONPATH="$S" python3 -B - <<'PY'
from verify_recurrence import small_cases
for k in (4,5):
    with open(f"out/miss_{k}.csv","w") as out:
        print("k,steps,representative,target",file=out)
        for row in small_cases(k):
            print(*row,sep=",",file=out)
PY
for k in {4..10}; do
  n=$((2*k))
  if test "$k" = 4; then n=5; fi
  if test "$k" = 5; then n=8; fi
  if test "$k" -ge 6; then
    "$B/walk_blocks" "$k" padded 0 "$((1<<(k-3)))" "$n" "out/miss_$k.csv" >"out/pad_$k.csv"
    tail -n+2 "out/pad_$k.csv" | cmp - <(awk -F, -v k="$k" '$3==k' "$S/data/walk_padded.csv")
  fi
  "$B/key_gaps" "$k" "$n" "out/miss_$k.csv" >"out/gaps_$k.csv"
done
awk 'FNR>1 || NR==1' out/miss_{4..10}.csv >out/key_omissions.csv
gzip -dc "$S/data/key_omissions.csv.gz" | cmp - out/key_omissions.csv
gzip -nc out/key_omissions.csv >out/key_omissions.csv.gz
awk 'FNR>1 || NR==1' out/gaps_{4..10}.csv >out/key_gaps.csv
cmp out/key_gaps.csv "$S/data/key_gaps.csv"
cp "$S/data/walk_padded.csv" out/
python3 -B "$S/verify_recurrence.py" --data out --write --bin "$B"
cmp out/recurrence.csv "$S/data/recurrence.csv"
~~~

For the shorter test, run `python3 -B "$S/verify_recurrence.py"`. It checks both endpoints of every printed range and reconstructs every lower witness using the literal digits, independently of the movement tables. The full upper certificates require the two C++ enumerations above. The option `--extended` evaluates every length and tests additional omissions. The option `--bin "$B"` also replays the full six-bit enumeration and gap calculation. To compare different sizes of the context, replace the constant `depth=7` in a copy of `key_gaps.cpp` with `depth=6` for the runs at six through ten bits and compare columns 1 through 5. The context numbers themselves change with the encoding width.

## Information for a prescribed integration column

The [uniform bound](walk_limits.md) uses conditional first-side information, the entropy increment at the last step and bounds on all possible subsequent losses. The [column table](data/walk_profiles.csv) reports the last-step increment and estimated loss on each of 256 inputs with the uninflated values rounded down, followed by the two outward bounds. The [simple averages](data/walk_limits.csv) repeatedly apply the phase transition to those bounds for several choices of initial height. The [second bound](data/walk_dual.csv) uses potential functions of the indicated height. Every row certifies two bounds independently. No convergence tolerance is involved. The lower and upper integers must be divided by 268435456 to obtain bits. The sums of the differences are checksums, without a further division by the number of states.

~~~sh
"$B/walk_spread" 18 >out/walk_spread.csv
"$B/walk_limits" 8 8 --profiles >out/walk_profiles.csv
for m in 4 8 12 14 16; do
  "$B/walk_limits" "$m" 23 >"out/averages_$m.csv"
done
awk 'FNR>1 || NR==1' out/averages_4.csv out/averages_8.csv out/averages_12.csv \
  out/averages_14.csv out/averages_16.csv >out/walk_limits.csv
for pair in 8_12 12_17 15_19 16_20 16_22 17_23 18_26; do
  steps=48
  if test "$pair" = 18_26; then steps=56; fi
  "$B/walk_limits" "${pair%_*}" "${pair#*_}" --dual "$steps" >"out/dual_$pair.csv"
done
"$B/walk_limits" 18 27 --ordered 64 >out/dual_18_27.csv
awk 'FNR>1 || NR==1' out/dual_8_12.csv out/dual_12_17.csv out/dual_15_19.csv \
  out/dual_16_20.csv out/dual_16_22.csv out/dual_17_23.csv out/dual_18_26.csv out/dual_18_27.csv >out/walk_dual.csv
for t in walk_spread walk_profiles walk_limits walk_dual; do
  cmp "out/$t.csv" "$S/data/$t.csv"
done
python3 -B "$S/verify_walk_limits.py" --binary "$B/walk_limits" --extended --data out
~~~

Through height 26, for a second traversal replace `--dual` by `--ordered`. It builds the inverse actions in lexicographic order directly from shorter lists, with no use of the eightfold symmetry. The two traversals use the same reward profiles and integer inequalities and should agree byte for byte, including on the smallest witness among ties. The largest saved potential calculation uses about 2.8 GB. The 64 rounds at height 27 use the ordered traversal. The brief alternative is to run the last command without `--data out`, which reads the saved tables. Its independent Python calculation uses decimal logarithms and a forward enumeration of digit actions at small heights. It compares the full endpoint entropies to the increment calculation, replays all 48 potential steps at height 12, and checks extremal columns, bounds and arithmetic in the larger tables. The [spreads](data/walk_spread.csv) report the minimum of lower bounds and maximum of upper bounds, including the first witness in least-significant-bit order.

## Two counts for whole distributions

The [comparison at two fixed heights](fixed_letters.md) and the [random local height](marked_letter.md) use the same Python check. In extended mode it constructs every slot at depths five through eight, compares both kinds of conditional test and checks projections on overlapping trit strings. The global and local string counts in the fixed version use the same sampling rules as the earlier aligned block calculation.

The [interval optimization](interval_choice.md) allows arbitrary substrings at the lower scale. Its verifier compares every short interval with a search over consecutive occurrences and checks how the varying heights are charged on a common string of trits.

The [ordinary tile test](two_samples.md) takes two inclusive depth arguments. The [aligned block test](two_blocks.md) takes the local depth and the final sample depth. Every run emits a header. The [measurements](two_measurements.md) describe the units and bounds for the integer summaries.

~~~sh
python3 -B "$S/verify_marked_letter.py" --extended
python3 -B "$S/verify_interval_choice.py" --extended
"$B/two_samples" 3 28 >out/two_samples.csv
cmp out/two_samples.csv "$S/data/two_samples.csv"
python3 -B "$S/verify_two_samples.py" --path out/two_samples.csv --extended
for h in $(seq 1 9) ; do
    last=$((3*h+2))
    if [ "$last" -gt 27 ]; then last=27; fi
    "$B/block_stops" "$h" "$last" >"out/block-$h.csv"
done
{
    head -n1 out/block-1.csv
    for h in $(seq 1 9) ; do tail -n+2 "out/block-$h.csv"; done
} >out/block_stops.csv
cmp out/block_stops.csv "$S/data/block_stops.csv"
python3 -B "$S/verify_block_stops.py" --path out/block_stops.csv --extended
~~~

To bound the memory used by the transition table, compile the optional version below. It retains the same CSV format. For large runs use it in place of `"$B/two_samples"` above. The short example should agree exactly.

~~~sh
g++ -O3 -std=c++17 -DKOLA_SHORT_TABLE "$S/two_samples.cpp" -o "$B/two_samples_short"
"$B/two_samples_short" 3 12 >out/two_samples_short.csv
head -n11 "$S/data/two_samples.csv" | cmp - out/two_samples_short.csv
~~~

## Fixed lengths in aligned blocks

For a small example run the [ordinary calculator](ordinary_test.py) with `python3 -B ordinary_test.py 10 --histogram`. It generates the actual digits and compares the byte strings. The following command also compares the two complete histograms with the independent tables at each depth. The calculator needs time and memory exponential in the depth.

~~~sh
python3 -B "$S/ordinary_test.py" 13 --through --check "$S/data/plain_tests.csv"
~~~

The [ordinary substring test](plain_substrings.md) uses the first scale of the global capped table at depths where no derivative threshold is reached. It also uses the complete ordinary tile and tail fields in the global census. To rebuild the local histograms and verify the paired table, run

~~~sh
for h in $(seq 1 9) ; do
    last=$((3*h+2))
    if [ "$last" -gt 27 ]; then last=27; fi
    "$B/plain_blocks" "$h" "$last" 1 >"out/plain-$h.csv"
done
{
    head -n1 out/plain-1.csv
    for h in $(seq 1 9) ; do tail -n+2 "out/plain-$h.csv"; done
} >out/plain_blocks.csv
cmp out/plain_blocks.csv "$S/data/plain_blocks.csv"
python3 -B "$S/verify_plain_blocks.py" --path out/plain_blocks.csv --extended
python3 -B "$S/verify_marked_letter.py" --ordinary --extended
python3 -B "$S/verify_before_expansion.py" --extended
python3 -B "$S/verify_local_likelihood.py" --extended
python3 -B "$S/verify_linear_counts.py" --extended
python3 -B "$S/verify_likelihood_bands.py" --extended
python3 -B "$S/verify_persistent.py" --ordinary --through 9 --overlap 6
~~~

## A single pair sum at all block sizes

The [complete pair table](stopped_measurements.md) uses one pass per stopping depth, each of which can be run separately by appending its two inclusive height limits. The independent second program works site by site. Without the two input flags the verifier reads the stored tables. The standalone calculator needs only Python.

~~~sh
"$B/stopped_pairs" 21 >out/rect21.csv
"$B/visible_pairs" 15 >out/vis15.csv
python3 -B "$S/verify_stopped_pairs.py" --raw out/rect21.csv --visible out/vis15.csv --extended
python3 -B "$S/pair_score.py" 9 --test
python3 -B "$S/pair_score.py" 9 --full
~~~

## Offline explorer

The [explorer](reading/explorer.html) runs as a single local HTML file in a browser with BigInt and web workers. It renders a digit block in pages of 64. Downloading the digits writes the whole requested block without a trailing newline. Counts can be saved as CSV. For exact values beyond the safe integer range of spreadsheets, import the large integers as text.

The Python builder embeds the [four-pass index](long_index.md#3-reading-all-four-passes) and local scripts. For a count of the first hundred quadrillion digits choose the last example button. The test restores every byte of the directory and checks both starting conventions against all four saved measurements. No separate JavaScript packages are required. Node.js 18 or later can run the optional cross-checks. Use the first command with `--check` to compare an existing page without rewriting it.

~~~sh
python3 "$S/reading/build_explorer.py"
node "$S/reading/verify_explorer.cjs" --extended
~~~

## Reading edition

Use the same typesetting tools for the short editions and the collected notes.

~~~sh
python3 -B "$S/reading/make_periods.py" --work "$R/periods"
python3 -B "$S/reading/make_count.py" --work "$R/count"
python3 -B "$S/reading/make_blocks.py" --work "$R/blocks"
python3 -B "$S/reading/make_walk.py" --work "$R/walk"
python3 -B "$S/reading/make_rates.py" --work "$R/rates"
python3 -B "$S/reading/make_reach.py" --work "$R/reach"
python3 -B "$S/reading/make_plain.py" --work "$R/plain"
python3 -B "$S/reading/make_cover.py" --work "$R/cover"
python3 -B "$S/reading/make_changes.py" --work "$R/changes"
python3 -B "$S/reading/make_matches.py" --work "$R/matches"
~~~

The documents are readable as Markdown. Typesetting is optional and separate from the mathematical checks. The edition uses Pandoc, XeLaTeX, Noto Serif, Noto Sans and DejaVu Sans Mono. The required TeX packages are listed at the top of the style and report sources. Use a fresh output directory or `--refresh` after editing the conversion rules. Two passes resolve the cross-references.

~~~sh
python3 "$S/reading/build_book.py" --work "$R/book"
python3 "$S/reading/index_notes.py" --book "$R/book"
python3 "$S/reading/report_data.py" "$R/book"
(cd "$R/book" && for pass in 1 2; do
  xelatex -interaction=nonstopmode -halt-on-error -no-shell-escape "$S/reading/report.tex"
done)
~~~

Place the resulting `notes.pdf`, `report.pdf` and `index.html` together in the `reading` directory of the extracted copy to keep every link in the offline index. Its search and filters run locally.
