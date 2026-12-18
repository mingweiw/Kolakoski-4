#!/usr/bin/env python3
"""Run the published-table checks. Does not run the large C++ jobs."""
import argparse
import csv
import gzip
import hashlib
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from collect import summarize

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"


def integrity():
    old = HERE.parent
    lines = (old / "SHA256SUMS").read_text().splitlines()
    for line in lines:
        digest, path = line.split(maxsplit=1)
        assert hashlib.sha256((old / path.lstrip("*")).read_bytes()).hexdigest() == digest, path
    print(f"Verified {len(lines)} archived files")
    subprocess.run([sys.executable, "-B", "reading/index_notes.py"], cwd=HERE, check=True)
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        for name in ("global.csv", "aligned.csv", "nested.csv"):
            shutil.copyfile(DATA / name, d / name)
        summarize(d)
        assert (d / "summary.csv").read_bytes() == (DATA / "summary.csv").read_bytes()
    print("Scan summary matches the source tables")


def compare_batch():
    with (DATA / "bound28.csv").open() as f, (DATA / "batch28.csv").open() as g:
        source = list(csv.reader(f))
        other = list(csv.reader(g))
    assert source == [r[:10] for r in other]
    print(f"Two height-28 enumeration orders match across {len(other)-1} ranges")


def queries(extended):
    import lookup
    from verify_observations import word_and_integral
    table = lookup.read(DATA/"appearance.csv")
    million = gzip.decompress((DATA/"million.txt.gz").read_bytes())
    assert hashlib.sha256(million).hexdigest() == (
        "617ca7b554b71c2f549a054fa939a8155482f38fd863ac89db6ab9e9360aef8e")
    for name, last in (("W", 31518785096253056), ("K", 31518785096253057)):
        e = lookup.entry(table[name], 10**6)
        assert e.start+10**6 == last and e.digits(10**6) == million
        assert lookup.first_missing(table[name], last-1) == 10**6
        assert lookup.first_missing(table[name], last) == 10**6+1
    limit = 58 if extended else 24
    size = max(lookup.entry(t, limit).start+limit for t in table.values())
    w = bytes(word_and_integral(size+2)[0]).translate(bytes.maketrans(b"\1\2", b"12"))
    for name, letters in (("W", w), ("K", b"1"+w)):
        entries = table[name]
        for r in entries:
            assert r.last-r.first <= r.right
            for n in {r.first, r.last}:
                assert lookup.entry(entries, n) == r
                assert lookup.first_missing(entries, r.start+n-1) == n
                target = lookup.first_missing(entries, r.start+n)
                assert target == (None if n == entries[-1].last else n+1)
        for n in range(1, limit+1):
            e = lookup.entry(entries, n)
            assert letters.find(e.digits(n)) == e.start
    print("Appearance queries, inverse intervals and short last-arrival witnesses agree")


def run(group, extended):
    plain = {
        "counts": ["verify.py --direct 10", "verify_observations.py --direct 10", "occupancy.py",
                   "verify_raw.py", "verify_length_matches.py", "verify_cut.py", "verify_observed.py",
                   "verify_projection.py", "verify_maximal.py", "verify_harmonic.py", "verify_adaptive.py"],
        "bounds": ["verify_bound.py", "verify_bound.py --stack",
                   "verify_bound.py --charged", "verify_bound.py --charged --stack",
                   "slope_consequences.py", "fixed_consequences.py", "growth.py", "bellman.py",
                   "prefix_envelope.py", "tower.py", "mesh.py", "finite_energy.py",
                   "phase_information.py", "perron.py", "rank_tests.py",
                   "departures.py"],
        "returns": ["verify_packing.py", "verify_returns.py", "verify_fixed.py", "verify_native.py", "verify_lags.py",
                    "lag_cuts.py", "lag_paths.py", "verify_fibres.py"],
        "words": ["phase_coverage.py", "verify_coverage.py", "appearance.py", "dyadic.py",
                  "window_law.py", "window_pairs.py", "sharp_windows.py",
                  "prefix_repeats.py", "suffix_repeats.py", "frontier.py", "near_origin.py",
                  "return_rigidity.py", "verify_nearby.py", "record_returns.py", "verify_collisions.py",
                  "height_returns.py", "verify_billion.py", "verify_automata.py",
                  "verify_complements.py", "verify_bar.py", "tail_classes.py",
                  "verify_symmetry.py", "verify_network.py", "verify_boundaries.py", "verify_split.py",
                  "split_law.py", "verify_index.py", "scale_extension.py", "verify_initial.py",
                  "verify_stabilized.py", "verify_unbounded.py",
                  "verify_spread.py", "verify_line.py", "verify_prediction.py",
                  "verify_sequential.py", "verify_sampling.py", "verify_iterates.py", "verify_missing34.py"],
        "phases": ["verify_phase.py", "verify_trace.py", "verify_weighted.py", "verify_decay.py",
                   "verify_group.py", "verify_probes.py", "verify_motion.py",
                   "verify_orbits.py", "verify_haar.py", "verify_conjugacy.py",
                   "verify_inputs.py", "verify_haar_words.py", "phase_edge.py",
                   "verify_transfer.py", "verify_physical_gap.py", "phase_losses.py", "verify_cochains.py", "verify_phase_flows.py",
                   "verify_random.py", "verify_law_pressure.py", "verify_paired_growth.py"],
        "residues": ["verify_odd_pairs.py", "verify_alternating.py", "verify_potentials.py",
                     "verify_pair_phases.py", "odd_alphabets.py"],
        "lengths": ["verify_speed.py", "verify_moments.py", "verify_flow.py --through 12",
                    "verify_pressure.py", "verify_complexity.py", "verify_dilation.py",
                    "verify_regular.py", "affine.py", "verify_seed.py", "universal.py",
                    "verify_overlap.py", "verify_mixture.py", "separation.py", "verify_renyi.py",
                    "verify_word_gap.py", "information_profiles.py", "distance_peaks.py",
                    "profile_corners.py", "speed_intervals.py", "growth_support.py",
                    "verify_oscillation.py", "verify_paths.py", "decision.py", "verify_thresholds.py",
                    "verify_posterior.py", "verify_metric.py", "verify_levels.py",
                    "verify_trit_fibres.py", "verify_trit_pressure.py", "verify_orbit_spectrum.py",
                    "verify_durations.py", "verify_drift.py", "verify_counting_restart.py",
                    "verify_moment_thresholds.py"],
    }
    if extended:
        plain["returns"][-1] += " --direct 11"
        plain["bounds"][-1] += " --literal"
        plain["counts"] = ["verify.py --direct 14", "verify_observations.py --direct 14", "occupancy.py",
                           "verify_raw.py --direct 10 --brute 6", "verify_length_matches.py",
                           "verify_cut.py --direct 12 --fair 10", "verify_observed.py --direct 12",
                           "verify_projection.py --through 11", "verify_maximal.py --direct 9 --brute 6",
                           "verify_harmonic.py --extended", "verify_adaptive.py --extended"]
        plain["phases"] = ["verify_phase.py --literal 14 --power 9", "verify_trace.py --literal 9",
                           "verify_weighted.py --direct 11 --power 6", "verify_decay.py --direct 12",
                           "verify_group.py --extended", "verify_probes.py --extended",
                           "verify_motion.py --extended", "verify_orbits.py --extended",
                           "verify_haar.py --extended", "verify_conjugacy.py --extended",
                           "verify_inputs.py --extended", "verify_haar_words.py --extended", "phase_edge.py",
                           "verify_transfer.py --direct 12", "verify_physical_gap.py --extended", "phase_losses.py", "verify_cochains.py --extended",
                           "verify_phase_flows.py --extended", "verify_random.py --extended",
                           "verify_law_pressure.py --extended", "verify_paired_growth.py --extended"]
        plain["lengths"][0] += " --direct 12"
        plain["lengths"][3] += " --direct 12"
        plain["lengths"][4] += " --direct 40 --literal 12"
        plain["lengths"][6] += " --direct 12"
        plain["lengths"][8] += " --direct 12"
        plain["lengths"][10] += " --direct 13"
        plain["lengths"][13] += " --direct 48 --literal 12"
        plain["lengths"][14] += " --sweep"
        plain["lengths"][17] += " --height 9 --words 44"
        plain["lengths"][plain["lengths"].index("growth_support.py")] += " --length 14 --height 9"
        plain["lengths"][plain["lengths"].index("verify_paths.py")] += " --height 10"
        plain["lengths"][plain["lengths"].index("verify_thresholds.py")] += " --height 10 --windows 8"
        plain["lengths"][plain["lengths"].index("verify_levels.py")] += " --extended"
        plain["lengths"][plain["lengths"].index("verify_trit_fibres.py")] += " --extended"
        plain["lengths"][plain["lengths"].index("verify_trit_pressure.py")] += " --extended"
        plain["lengths"][plain["lengths"].index("verify_orbit_spectrum.py")] += " --extended"
        plain["lengths"][plain["lengths"].index("verify_durations.py")] += " --extended"
        plain["lengths"][plain["lengths"].index("verify_drift.py")] += " --extended"
        plain["lengths"][plain["lengths"].index("verify_counting_restart.py")] += " --extended"
        plain["lengths"][plain["lengths"].index("verify_moment_thresholds.py")] += " --extended"
        plain["residues"][0] += " --direct 10"
        plain["residues"][1] += " --direct 9"
        plain["residues"][-1] += " --extended"
        plain["words"][0] += " --height 16 --driver 256 --direct 8"
        plain["words"][plain["words"].index("verify_automata.py")] += " --extended"
        plain["words"][1] += " --direct 13 --exhaustive 8 --classes 6"
        plain["words"][2] += " --direct 58 --deep"
        plain["words"][3] += " --direct 12"
        plain["words"][7] += " --direct 13"
        plain["words"][8] += " --direct 20000000"
        plain["words"][9] += " --exhaustive 36 --starts 50000"
        plain["words"][11] += " --direct 5000"
        plain["words"][12] += " --size 3000000 --direct 45"
        plain["words"][13] += " --direct 160"
        plain["words"][14] += " --direct 500 --literal 13"
        plain["words"][15] += " --direct 7"
        plain["words"][plain["words"].index("verify_complements.py")] += " --direct 500"
        plain["words"][plain["words"].index("tail_classes.py")] += " --literal --radius 2048"
        plain["words"][plain["words"].index("verify_symmetry.py")] += " --extended"
        plain["words"][plain["words"].index("verify_network.py")] += " --extended"
        plain["words"][plain["words"].index("verify_boundaries.py")] += " --extended"
        plain["words"][plain["words"].index("verify_split.py")] += " --extended"
        plain["words"][plain["words"].index("verify_stabilized.py")] += " --extended"
        plain["words"][plain["words"].index("verify_unbounded.py")] += " --extended"
        plain["words"][plain["words"].index("verify_iterates.py")] += " --extended"
        plain["words"][plain["words"].index("verify_spread.py")] += " --extended"
        plain["words"][plain["words"].index("verify_line.py")] += " --extended"
        plain["words"][plain["words"].index("verify_prediction.py")] += " --extended"
        plain["words"][plain["words"].index("verify_sequential.py")] += " --extended"
    plain["counts"].append("verify_aligned_jobs.py")
    plain["counts"].append("verify_clocks.py" + (" --extended" if extended else ""))
    plain["counts"].append("verify_skew.py" + (" --extended" if extended else ""))
    plain["counts"].append("verify_relative.py" + (" --extended" if extended else ""))
    plain["counts"].append("verify_forecast.py" + (" --extended" if extended else ""))
    plain["counts"].append("verify_phase_poisson.py")
    plain["counts"].append("verify_count_tails.py")
    for test in ("verify_hamming.py", "verify_parity_extrema.py"):
        plain["counts"].append(test + (" --extended" if extended else ""))
    plain["counts"].append("verify_split_information.py")
    plain["counts"].append("verify_scales.py" + (" --extended" if extended else ""))
    plain["counts"].append("verify_orientation.py" + (" --extended" if extended else ""))
    for test in ("verify_factors.py", "verify_tree.py"):
        plain["counts"].append(test + (" --extended" if extended else ""))
    plain["counts"].append("verify_joint_stops.py" + (" --extended" if extended else ""))
    for test in ("verify_stopping_counts.py", "verify_capped_words.py", "verify_stopped_pairs.py",
                 "verify_two_samples.py", "verify_block_stops.py", "verify_marked_letter.py",
                 "verify_interval_choice.py", "verify_plain_blocks.py", "verify_before_expansion.py",
                 "verify_local_likelihood.py", "verify_linear_counts.py",
                 "verify_likelihood_bands.py", "verify_relative_lengths.py",
                 "verify_shifted_cuts.py", "verify_cut_walk.py", "verify_walk_words.py",
                 "verify_walk_phases.py", "verify_walk_law.py", "verify_walk_shift.py",
                 "verify_walk_fixed.py", "verify_walk_matches.py", "verify_walk_typical.py",
                 "verify_walk_reach.py", "verify_padded.py", "verify_walk_eight.py",
                 "verify_walk_limits.py", "verify_recurrence.py", "verify_partial_walk.py"):
        plain["counts"].append(test + (" --extended" if extended else ""))
    plain["counts"].append("walk_moments.py --check data/walk_moments.csv" +
                           (" --through 24 --literal 10" if extended else ""))
    plain["counts"].append("ordinary_test.py " + ("13" if extended else "9") +
                           " --through --check data/plain_tests.csv")
    plain["counts"].append("verify_marked_letter.py --ordinary" + (" --extended" if extended else ""))
    plain["counts"].append("verify_single_count.py" + (" --through 8" if extended else ""))
    plain["counts"].append("verify_persistent.py --ordinary" + (" --through 9 --overlap 6" if extended else ""))
    plain["counts"].append("verify_persistent.py" + (" --through 9 --overlap 6" if extended else ""))
    plain["counts"].append("verify_band_counts.py" + (" --extended" if extended else ""))
    for test in ("verify_squares.py", "interval_bounds.py", "verify_period_lengths.py",
                 "verify_thirds.py", "verify_third_hits.py", "verify_prefix_cover.py",
                 "verify_marked_mass.py", "verify_triples.py", "verify_triple_hits.py"):
        plain["words"].append(test + (" --extended" if extended else ""))
    plain["returns"].append("verify_key_clusters.py" + (" --extended" if extended else ""))
    plain["returns"].append("verify_key_times.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_triples.py --long" + (" --extended" if extended else ""))
    for test in ("verify_front.py", "verify_higher.py", "verify_long_pairs.py"):
        plain["words"].append(test)
    plain["words"].append("verify_stopping.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_heights.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_endpoints.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_height_intervals.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_height_windows.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_harmonic_ends.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_iterate_extrema.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_lines.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_siblings.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_sibling_cost.py")
    plain["words"].append("verify_triple_dictionary.py" + (" --extended" if extended else ""))
    plain["words"].extend(["long_index.py data/word_index_long.bin",
                           "long_index.py data/word_index_four.bin","verify_high_samples.py","verify_spans.py",
                           "million_pair.py"])
    for test in ("verify_spacing.py","verify_distance.py","verify_boxes.py",
                 "spacing_targets.py","verify_axes.py","verify_circle_gaps.py"):
        plain["words"].append(test + (" --extended" if extended else ""))
    if extended:
        plain["words"].append("tree_witness.py --check")
        plain["words"].append("spacing_example.py --all")
    plain["words"].append("verify_error_bins.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_entropy_rate.py" + (" --extended" if extended else ""))
    plain["words"].append("verify_log_transfer.py" + (" --extended" if extended else ""))
    for test in ("verify_nested.py", "verify_reciprocal.py", "verify_circles.py",
                 "verify_circle_census.py", "verify_circle_locations.py", "verify_marked_first.py"):
        plain["words"].append(test + (" --extended" if extended else ""))
    plain["phases"].append("verify_sparse_lifts.py" + (" --extended" if extended else ""))
    plain["phases"].append("verify_orbit_share.py" + (" --extended" if extended else ""))
    plain["phases"].append("verify_minimal.py" + (" --extended" if extended else ""))
    plain["phases"].append("verify_orbit_rank.py" + (" --extended" if extended else ""))
    for test in ("verify_odd_circles.py", "verify_rotations.py", "verify_tree_extensions.py",
                 "verify_tree_averages.py", "verify_majorization.py", "verify_periodic_paths.py"):
        plain["phases"].append(test + (" --extended" if extended else ""))
    extra=" --extended" if extended else ""
    plain["changes"]=["verify_dirichlet.py"+extra,
                      "verify_bulk.py --table data/bulk_changes.csv"+extra,
                      "verify_overlaps.py"+extra]
    plain["shortest"]=[
        "verify_tours.py"+(" --through 100" if extended else ""),
        "verify_cover_tree.py"+(" --through 100 --enumerate 40" if extended else ""),
        "verify_tour_balance.py"+(" --through 100" if extended else ""),
        "count_shortest.py"+(extra or " --through 26"),
        "verify_plateau.py"+(" --through 16 --extended" if extended else ""),
        "verify_plateau_edges.py --extra data/cover_plateau25.csv",
        "count_faces.py", "extreme_local.py 279"]
    plain["supplements"]=["verify_circle30.py"+extra, "verify_supplement.py"+extra,
                          "verify_circle31.py"+extra, "verify_supplement31.py",
                          "verify_minima31.py"+extra]
    for name, commands in plain.items():
        if group and name not in group:
            continue
        print(f"\n[{name}]", flush=True)
        if name == "counts":
            integrity()
        if name == "bounds":
            compare_batch()
        if name == "words":
            queries(extended)
        for cmd in commands:
            print(f"Running {cmd}", flush=True)
            subprocess.run([sys.executable, "-B", *cmd.split()], cwd=HERE, check=True)
    print("\nAll requested checks passed. Large ranges use saved counts and selected independent replays.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true", help="increase the size of literal comparisons")
    parser.add_argument("--only", nargs="+", choices=("counts", "bounds", "returns", "words",
                                                    "phases", "residues", "lengths", "changes",
                                                    "shortest", "supplements"))
    options = parser.parse_args()
    run(options.only, options.extended)
