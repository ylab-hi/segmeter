# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

# [Unreleased]

# [0.16.0]
## Changed
- The `genogrove` container is pinned to genogrove v0.28.0 (was v0.26.1) and pygenogrove 0.11.0 (was 0.9.0, now built against v0.28.0); polars-bio is unchanged. Upstream changed the `.gg` format twice (format 0.4 in v0.27.0, a small BED payload in v0.28.0), so an index written by a 0.15.0 image is rejected and `bench/<benchname>/genogrove/idx` must be re-created; `idx` builds the trees with bulk insert, the overlap search skips subtrees that cannot overlap and `isec` writes its rows in blocks. The commands are unchanged: `-k 64` is still passed explicitly, although it is the CLI default since v0.28.0. The measured values of `genogrove` (index time, index size, query time, memory) and `pygenogrove` change, so they are not comparable with results from the 0.15.0 image; on the 1,063,878 ENCODE intervals queried against themselves (one run, emulated amd64) the index step went from 2.5 s, 358 MB RSS and a 14.2 MB index to 1.2 s, 93 MB and 7.9 MB, the query from 1.2 s and 294 MB to 0.7 s and 90 MB, with identical output. The other tools (also those of the other three images) and the simulated data are unchanged ([#82](https://github.com/ylab-hi/segmeter/pull/82))

## Fixed
- The cluster launcher copies the working tree into the frozen run directory but recorded a clean `HEAD` as the run's source commit, so an edited checkout could be archived as that commit; uncommitted changes under `segmeter/`, `containers/` or `scripts/` now mark the recorded commit `<commit>-dirty` with a warning, which `scripts/validate_publication.py` rejects. Without `--account`, `--partition`, `--mem`, `--time`, `--sizes` or a Zenodo dataset the launcher's empty option arrays were unbound variables under `set -u` on bash before 4.4 (RHEL 7 login nodes, macOS); the expansions use the `${array[@]+"${array[@]}"}` form and the launcher test runs a launch without optional flags. The README launcher example and image paragraph point to the published v0.15.0 images. No measured command, default or data changes ([#17](https://github.com/ylab-hi/segmeter/issues/17), [#81](https://github.com/ylab-hi/segmeter/pull/81))

# [0.15.0]
## Changed
- The three container images are pinned to the upstream tool versions of 2026-10 (the `v0.13.x` image tags keep the versions of the published benchmark): `others` on Debian trixie with bedtools 2.31.1, tabix (htslib) 1.21, BEDOPS 2.4.42, bedtk 1.2 (r34), UCSC bedIntersect from kent source 502 (the v503 and v504 archives are not self-contained) and intervaltree 3.2.1; `giggle` on Ubuntu 24.04 with upstream giggle at commit 215bf20 (2026-03, built against the system htslib) instead of the fork of the published benchmark; `rust-tools` with Rust 1.99.0 (gia 0.2.23 and granges 0.2.2 are unchanged upstream, as are IGD and AIList). IGD is built with a one-line patch: `igd create` divides by zero in a progress print for fewer than 10 input files, which the gcc 12 build of the published image compiled away and the gcc 14 build traps on. Upstream giggle requires the input and output directories of `giggle index` to share a parent, so the index is written to `bench/<benchname>/giggle/<label>_index` next to `idx/`, where its size was measured before. The README has a tool version table (current pin, published version, where pinned). The measured values of every tool change with the versions, so results from 0.15.0 images are not comparable with the published ones; the simulated data is unchanged ([#27](https://github.com/ylab-hi/segmeter/issues/27), [#77](https://github.com/ylab-hi/segmeter/pull/77))
- The complex score of a bin is computed on the set of reference intervals instead of the difference of two line totals (expected records vs output lines), in which a missing and an extra pair cancelled and a wrong reference reported the right number of times passed: per bin, `TP`, `FP`, `FN`, `Precision`, `Recall` and `F1` on the reference intervals the queries of the bin cover (found by bisect in the sorted reference, since a complex query runs from the start of one interval to the end of another) vs the distinct intervals in the tool output, and the `distance` as the sum over the intervals of the absolute difference between the reported count and the number of queries covering it, i.e. the number of wrong pairs. The lower part of the precision file is `intvlnum bin TP FP FN Precision Recall F1 distance` (no TN, a complex bin has no negative queries); the count of intervals a query covers is checked against the truth file. The duplicates pass of bedtk, granges and ucsc (#73) also appends the reported references that no query overlaps, so the complex set scores see every reference these tools reported. No measured command or simulated data changes; the complex columns change for every tool with default parameters (`scripts/plots.R` does not read them). `utility.file_linecounter` is removed ([#74](https://github.com/ylab-hi/segmeter/issues/74), [#75](https://github.com/ylab-hi/segmeter/pull/75))
- Continuous benchmarking: the `Benchmark smoke` workflow runs on every pull request and push to `main`, builds the three tool images from the checkout, simulates 10K intervals with seed 1729 and `--max_span 100`, runs every tool three times in the containers and fails on any false positive, missed hit or nonzero complex distance; a PR runs its base commit and its head sequentially on the same runner with the same images, exports each query time as the ratio to bedtools and fails on a slowdown above 25% whose three samples do not overlap the base (`scripts/continuous_benchmark.py`, `scripts/compare_benchmarks.py`); pushes to `main` publish the history to `gh-pages` under `dev/bench/smoke`. The full benchmark runs on a Slurm cluster with Singularity or Apptainer, without GitHub: `scripts/cluster/run-benchmark.sh` loads the site modules, caches the SIF images per tag, optionally downloads the Zenodo archive and verifies its MD5, freezes the checkout and submits `full-benchmark.sbatch`, which runs all sizes and subset bins three times with the container's `/tmp` on disk and saves raw samples, precision files, image hashes, tool versions, package versions, dataset hashes, a source snapshot and the Slurm allocation; `scripts/validate_publication.py` accepts only complete three-repeat runs for archival. The images copy the checked-out `segmeter/` instead of cloning `main` at build time (release workflows build from the tag), embed `containers/tool-versions.json`, pin the remaining helper packages (libhts-dev and tabix in `giggle`, bedtools in `rust-tools`) and install gia and granges to `/usr/local/bin`, since `/root/.cargo/bin` is unreadable for the unprivileged Singularity user; release images up to v0.14.1 therefore cannot run the cluster benchmark. Simulation and benchmark CLI defaults and the simulated data are unchanged ([#17](https://github.com/ylab-hi/segmeter/issues/17), [#78](https://github.com/ylab-hi/segmeter/pull/78))

## Fixed
- The complex score counts one output line per (query, reference) pair, but `granges filter`, `bedIntersect -aHitAny` and the project's awk script printed each reference once however many queries hit it, so their complex distance was the number of missing duplicates, not missed overlaps. `granges` and `ucsc` now get the unmeasured `bedtools intersect -wa` pass that restores the duplicates, as `bedtk` has since v0.13 (none of the three tools has a native per-pair mode), and the awk script prints a reference once per overlapping query; the pass runs on the complex query files only, since bedtools also drops a reported reference that no query overlaps, which would hide a false positive in the basic score (bedtk's pass ran on every query file before; bedtk reported none). `giggle` treats the indexed and the query intervals as closed on both ends, so a reference that merely touches a query is a hit; the query is now shrunk to `[start+1, end-1]` unmeasured, which gives the half-open result (a 1 bp query becomes the point `[start, start]`). The simulated data is unaffected by the giggle change, since a gap query never touches a reference. Changes the complex scores of `granges`, `ucsc` and `awk` with default parameters (the README records the v0.13.x/v0.14.x behaviour) and the awk runtime (it prints more lines); every other measured command is unchanged. The rust-tools image installs bedtools for the pass; `tests/tools/test_query.py` requires every tool to print exactly the pair count on complex queries ([#69](https://github.com/ylab-hi/segmeter/issues/69), [#70](https://github.com/ylab-hi/segmeter/issues/70), [#73](https://github.com/ylab-hi/segmeter/pull/73))

## Removed
- `bedtools_tabix` is no longer a `--tool` choice (deprecated since 0.14.0): it measured `bedtools_sorted` plus a bgzip/tabix index that bedtools cannot use for random access. Removed from the CLI, `BenchBase`, the index and query branches (the `tabix` tool keeps bgzip and tabix), `BenchTool.get_reffiles`, the tests and the README tool tables; the README's published-benchmark rows keep the v0.13.x behaviour. No other tool's command changed, so measured values are unchanged; `bench -t bedtools_tabix` exits with an invalid-choice error ([#45](https://github.com/ylab-hi/segmeter/issues/45), [#71](https://github.com/ylab-hi/segmeter/pull/71))

## Added
- `segmeter sim --seed SEED` for reproducible simulations: the simulator seeds `random` once before the first draw, so the same seed and parameters give byte-identical data; without `--seed` a random seed is drawn, as before. The seed used, the Python version and the parameters of the run (`intvlnums`, `intvlsize`, `gapsize`, `max_chromlen`, `max_span`) are written to `DATADIR/sim/SIMNAME/BED/<INTVLNUM>_parameters.txt` next to the data of each size (replaced with the data when a size is simulated again, kept when another size is added later), so any simulation can be repeated. The basic-query subsets are sampled with `random.sample` (in random order, as `shuf -n` gave them) instead of GNU `shuf`, so the simulator no longer needs coreutils and the subsets follow the seed; `utility.sort_BED` (the unmeasured sorted copies of the simulator and of the real-data target) runs `sort` with `LC_ALL=C`, so scaffolds sort on every machine as in the containers. The reference, truth and query files are generated exactly as before, and the published data is untouched. README: the simulation paths read `DATADIR/sim/simname/BED` (as written), the chromlens file is `_chromlens.txt`. `tests/core/test_simulator.py` runs `sim -n 10` with and without a seed and checks that the recorded seed reproduces the files ([#15](https://github.com/ylab-hi/segmeter/issues/15), [#72](https://github.com/ylab-hi/segmeter/pull/72))
- `tests/tools/test_query.py` also checks the complex-query invariant: every tool is run a second time on the queries that have hits (like the simulated complex queries) and the raw line count of its output, which `get_precision` scores complex queries by, must equal the number of overlapping (query, reference) pairs of the oracle. The test records two tool behaviours as expected values: `awk`, `ucsc` and `granges` report a reference once however many queries hit it (like `bedtk flt` before its bedtools step), so their complex distance is the number of missing duplicates, and `giggle` treats intervals as closed on both ends, so a reference that touches the query is a hit (the simulator leaves a gap between intervals, so this never affects a simulated score). Test only; the tool commands, the data and the measured values are unchanged ([#34](https://github.com/ylab-hi/segmeter/issues/34), [#68](https://github.com/ylab-hi/segmeter/pull/68))
- `--tool genogrove`, `pygenogrove` and `polars_bio`. `genogrove` is index-based: the index step runs `genogrove idx REF -o REF.gg -k 64` (index time and `.gg` size recorded) and the query `genogrove isec -q QUERY -i REF.gg`, which loads the index and prints the reference of every hit; the tree order is 64, since the CLI default of 3 degenerates the tree (at 100K 0.15 s and a 1.8 MB index against 0.45 s and 10 MB). `pygenogrove` and `polars_bio` run as wrapper scripts in `segmeter/tools/`, like `intervaltree`: the pygenogrove script inserts the reference into a `BedGrove` of order 64 and intersects every query as the closed interval `[start, end-1]` with the strand wildcard; the polars-bio script tags both frames 0-based half-open (an untagged frame counts as 1-based closed, which also reports touching intervals) and runs `overlap(REF, QUERY, overlap_output="left")`, one line per overlapping query, with polars and DataFusion pinned to one thread like every other tool. A fourth container `genogrove` (Ubuntu 24.04: genogrove needs GCC 13, polars-bio Python 3.11+) holds genogrove v0.26.1 built with `-DBUILD_CLI=ON` against the system htslib, pygenogrove 0.9.0 and polars-bio 0.36.2; it is built by the smoke workflow and a `docker-release-genogrove` workflow, and the cluster scripts pull four SIF files. The runner benchmarks only the containers a source checkout has and the PR comparison reports cases without a baseline instead of aborting, so a PR can add a container; the compare step runs under `bash`, so its exit status survives the `tee` into the step summary. The simulated data, the other tools' commands and the measured values with default parameters are unchanged ([#5](https://github.com/ylab-hi/segmeter/issues/5), [#8](https://github.com/ylab-hi/segmeter/issues/8), [#79](https://github.com/ylab-hi/segmeter/pull/79))

# [0.14.1]
## Changed
- The container images are built for `linux/amd64` only: the arm64 images up to v0.14.0 shipped the x86_64 release binaries of BEDOPS, which run only where Docker translates x86_64 (Rosetta on Docker Desktop), and benchmark numbers are only meaningful on Linux x86_64 anyway; on Apple Silicon run the images with `--platform linux/amd64` ([#28](https://github.com/ylab-hi/segmeter/issues/28), [#66](https://github.com/ylab-hi/segmeter/pull/66))

# [0.14.0]
## Added
- `tests/core/test_calls.py` checks the step accounting of `index_call` for every tool with a stubbed `tool_call`: runtime summed, memory maxed over the steps, index size summed over the index files (`giggle` and `igd` excepted until #61) ([#52](https://github.com/ylab-hi/segmeter/issues/52), [#62](https://github.com/ylab-hi/segmeter/pull/62))
- Added tests for the measurement path: `tests/core/test_calls.py` checks that `tool_call` reports 0 MB when the `/usr/bin/time` output has no RSS line, and `tests/tools/test_query.py` runs every tool of `query_call` (with `index_call` for the index-based tools) on a random target/query pair and checks the reported reference intervals against a pure-Python oracle, skipping tools that are not installed; tests are split into `tests/core/` (tool-agnostic) and `tests/tools/` ([#12](https://github.com/ylab-hi/segmeter/issues/12), [#32](https://github.com/ylab-hi/segmeter/pull/32))
- Added optional `--max_span` (a multiple of 10) to `segmeter sim` to limit the number of intervals covered by a complex query, which otherwise makes the expected output grow quadratically with the intervals per chromosome; off by default, so the simulated data is unchanged ([#14](https://github.com/ylab-hi/segmeter/issues/14), [#23](https://github.com/ylab-hi/segmeter/pull/23))

## Fixed
- The index size of `giggle` and `igd` is the sum of the files below their index directory, instead of `os.stat` of the directory, which is the size of the directory entry (1024 and 160 bytes, whatever the data). Changes the measured `index_size(MB)` of both tools with default parameters (1K intervals: giggle 0.02925 instead of 0.00098, igd 0.02205 instead of 0.00015, the `.igd` plus `<label>_index.tsv`); a missing or empty index raises instead of reporting 0; time, memory, scores and the other tools are unchanged ([#61](https://github.com/ylab-hi/segmeter/issues/61), [#63](https://github.com/ylab-hi/segmeter/pull/63))
- The `bedops` and `bedmaps` queries read the sorted reference written by their index step instead of the simulator's unmeasured sorted copy, so the output of the measured index step is used, as for `bedtools_sorted` and `bedtk_sorted` since #42; `tests/tools/test_query.py` asserts it. Same file content, so measured values and scores are unchanged; the README's tool table says "no separate index" for the four sort-only index steps ([#58](https://github.com/ylab-hi/segmeter/issues/58), [#59](https://github.com/ylab-hi/segmeter/pull/59))
- On macOS the memory of a tool call is converted from bytes: `/usr/bin/time -l` reports the resident set size in bytes, GNU time in kilobytes, and the fixed division by 1024 reported macOS memory about 1024 times too high (`true`: 1200 MB, now 1.17 MB). Linux and the containers, hence the published values, are unchanged ([#10](https://github.com/ylab-hi/segmeter/issues/10), [#55](https://github.com/ylab-hi/segmeter/pull/55))
- `tool_call` checks the exit code of the measured command (`/usr/bin/time` passes it through, 127 when the binary is missing) and raises with the code, the command and its stderr, which also lands in `log.txt` (closed on failure too): a tool that crashes, rejects its input (e.g. `granges filter` on BED3) or is not installed now aborts the benchmark instead of yielding a runtime, a memory value and an empty result. An empty query file (an empty complex bin, which occurs for small interval counts) runs no tool and reports 0 s / 0 MB, because `granges filter`, `gia intersect` and `gia sort` exit non-zero on an empty file and `tabix -R` dumps the whole reference; this changes the measured values of empty-bin rows for every tool (previously the tool's start-up on an empty file), their precision was already skipped ([#9](https://github.com/ylab-hi/segmeter/issues/9), [#54](https://github.com/ylab-hi/segmeter/pull/54))
- The `bedops` query folds the memory of its query sort into the reported query memory with `max`, as every other sorted variant does (its runtime was already counted). Changes the measured bedops query memory wherever the sort was the peak (the reported value was too low); runtime, precision and the other tools are unchanged. `tests/core/test_calls.py` runs every tool branch of `query_call` with a stubbed `tool_call` and checks that each step's runtime is added and its memory folded in ([#11](https://github.com/ylab-hi/segmeter/issues/11), [#51](https://github.com/ylab-hi/segmeter/pull/51))
- `query_call` no longer leaves temporary files behind: the intermediate files of a query (sorted query, raw output of bedtk/igd/ailist, granges' `.tsv` copies and genome file, giggle's sorted query) are written to one `tempfile.mkdtemp()` directory removed at the end of the call, and `BenchTool.query_intervals` unlinks the tool's output once it is scored (the real-data mode already moves it to `result.bed`); the tool commands are unchanged. `tests/tools/test_query.py` asserts after every tool that its temporary directory is empty ([#2](https://github.com/ylab-hi/segmeter/issues/2), [#50](https://github.com/ylab-hi/segmeter/pull/50))
- The `granges` query copies the reference and query into temporary files created with the `.tsv` suffix and closes them, instead of copying to `<name>.tsv` next to two empty temporary files that were never closed or removed (two files fewer per query in `$TMPDIR`; unlinking the remaining temporary files is #2), and `intersect_intervaltree.py` closes its output file when the query returns instead of at interpreter exit; the granges command and the tool output are unchanged ([#40](https://github.com/ylab-hi/segmeter/issues/40), [#49](https://github.com/ylab-hi/segmeter/pull/49))
- `granges` now reads a copy of the genome file in natural chromosome order (numbers, then X, Y, M), written unmeasured before the query: granges 0.2.2 labels its query trees in that order but reads the genome file in file order, so the simulator's random chromosome order made it compare the wrong chromosomes (a local 100K run scored precision 0.56 and recall 0.85 instead of 1.0). The simulated data is unchanged; the measured granges values with more than one chromosome change, so granges should be re-run. `tests/tools/test_query.py` writes the simulated chromosome lengths in reverse order to pin this ([#36](https://github.com/ylab-hi/segmeter/issues/36), [#46](https://github.com/ylab-hi/segmeter/pull/46))
- `bedtools_sorted`, `bedtools_tabix` and `bedtk_sorted` now query the output of their index step: the `_sorted` variants index with a sort only (no bgzip of an unread file) and read the sorted reference, `bedtools_tabix` reads the bgzipped, tabix-indexed reference, and both bedtools variants run `bedtools intersect -sorted -g` with the sorted query and a genome file in the order of the sorted data (`bedtools_tabix` used the unsorted query before); the `_sorted` variants report an index size of 0 like the other sort-only index steps. Changes the measured index and query values of these three tools; the README records the v0.13.x behavior ([#39](https://github.com/ylab-hi/segmeter/issues/39), [#42](https://github.com/ylab-hi/segmeter/pull/42))
- Fixed the real-data mode (`bench --target --query`): the target was queried against itself instead of the query file, and the sorted target and chromosome lengths that `bedtools_sorted`, `bedtools_tabix`, `bedmaps`, `bedtk_sorted` and `granges` read were never created, so they returned empty output; `BenchTool` now writes `target_sorted.bed` and `target_chromlens.txt` (in the chromosome order granges expects, numbers then X, Y, M), the simulation directory is no longer required in this mode, the tool's overlaps are kept as `bench/<benchname>/<tool>/result.bed`, and `bedops` reads that sorted target instead of sorting the reference inside the measured query (which its index step already measures) ([#19](https://github.com/ylab-hi/segmeter/issues/19), [#33](https://github.com/ylab-hi/segmeter/issues/33), [#37](https://github.com/ylab-hi/segmeter/pull/37))

## Refactored
- Audit leftovers: `index_call` and `query_call` accumulate each measured command through a local `step()` (runtime summed, memory maxed), so the per-branch accounting lines are gone and a forgotten `max` cannot recur; `tool == "a" or tool == "b"` chains are tuple membership; the stats files in `benchmark.py` are written with `with` (`save_query_stats` never closed its handle); no behavior change, all 28 measured commands are unchanged ([#4](https://github.com/ylab-hi/segmeter/issues/4), [#64](https://github.com/ylab-hi/segmeter/pull/64))
- Removed the unreachable `gia_sorted` variant (never a `--tool` choice): gia 0.2.23's `intersect --sorted` numbers the chromosomes of each file by order of appearance and silently drops overlaps when one file lacks a chromosome of the other ([gia#120](https://github.com/noamteyssier/gia/issues/120)), so the variant is not benchmarked; no behavior change ([#53](https://github.com/ylab-hi/segmeter/issues/53), [#57](https://github.com/ylab-hi/segmeter/pull/57))
- Removed dead code found by a Python audit: unused simulator methods (`det_rightmost_start`, `update_leftgap`, `close_datafiles_complex`) and never-written file handles, the unused `num` argument of `index_call`/`query_call`, the never-read `reffiles["ref"]`, the unused `datatype` arguments of `get_query_group` and `sort_datafiles`, unread locals, imports and an unreachable guard, and the unused `--format`/`--stats` options of `intersect_intervaltree.py`; the scaffold branch of `select_chrom` is pinned by a test; no behavior change (seeded simulator output identical) ([#3](https://github.com/ylab-hi/segmeter/issues/3), [#38](https://github.com/ylab-hi/segmeter/pull/38))
- Cleanup from the Python audit: removed `SimBase` (a wrapper around `SimBED` behind the single-choice `--format`, which stays) and the `BenchTool.create_index`/`query_interval_file` wrappers, and the unreachable guard around `validate()`; one `utility.BASIC_QUERIES` table replaces three copies of the basic query types; `det_intvlnums` is one loop, `gapsize` is parsed once, the `igd` post-processing streams line by line; variables that shadowed builtins (`chr`, `dir`, `bin`, `sorted`) are renamed; `main.py` only runs `main()` when executed, so `tests/core/test_benchmark.py` can check `det_intvlnums`, `validate`, the negatives file and the recorded time and memory of `query_intervals`; no behavior change (seeded simulator output and bench results identical) ([#41](https://github.com/ylab-hi/segmeter/issues/41), [#48](https://github.com/ylab-hi/segmeter/pull/48))

## Changed
- README: new "Benchmarked tools" section with a table of every `--tool` (measured index step, measured query command, what is prepared or converted unmeasured), replacing the prose on the sorted variants, and a note on why `gia intersect --sorted` is not benchmarked: gia 0.2.23 numbers the chromosomes of each file by order of appearance and drops overlaps when one file lacks a chromosome of the other ([gia#120](https://github.com/noamteyssier/gia/issues/120)) ([#53](https://github.com/ylab-hi/segmeter/issues/53), [#56](https://github.com/ylab-hi/segmeter/pull/56))
- Deprecated `bedtools_tabix`: `bench -t bedtools_tabix` prints a warning on stderr, since the variant measures `bedtools_sorted` plus a tabix index that bedtools cannot use; the tool stays available until 0.15.0 ([#43](https://github.com/ylab-hi/segmeter/issues/43), [#44](https://github.com/ylab-hi/segmeter/pull/44))
- README: the "Published benchmark" table records the v0.13.x granges behavior (genome file in the simulator's random chromosome order, so the published granges precision and recall are an artifact of the genome-file order; corrected from 0.14.0) ([#36](https://github.com/ylab-hi/segmeter/issues/36), [#47](https://github.com/ylab-hi/segmeter/pull/47))
- README: the "Published benchmark" section moved to the end and refers to the last patch release of v0.13.x; Singularity instructions pull a versioned image instead of the stale unqualified `latest` tag; argument tables corrected (`--tool` lists all 16 tools, bench-only options moved to the bench table, `awk` in the container table) ([#31](https://github.com/ylab-hi/segmeter/pull/31))

# [0.13.2]
## Changed
- Pinned the tool versions in the containers to those of the published benchmark (bedtools 2.30.0, tabix 1.16, UCSC bedIntersect built from kent source 482, bedtk/IGD/AIList from their upstream repositories at the snapshot commits, giggle 0.6.3, gia 0.2.23 and granges 0.2.2 with Rust 1.87.0; `others` on `python:3.10-slim-bookworm`), build each image from the release tag it is named after, and replaced the deprecated `set-output` in the release workflows ([#17](https://github.com/ylab-hi/segmeter/issues/17), [#26](https://github.com/ylab-hi/segmeter/pull/26))
- Added the README section "Published benchmark" with the citation, the segmeter version (v0.13.x), the containers and tool versions, the Zenodo dataset, the commands and parameters of the published benchmark, and v0.13.2 as the release to redo it with ([#24](https://github.com/ylab-hi/segmeter/pull/24))
- Release workflows tag the giggle image by version and build it for arm64; the rust-tools image is tagged `rust-tools-latest` instead of `latest`; README documents `-r/--simdata`, `--query`, `--target` and the tools of each container image
- Removed unused `save_index_time` (`utility.py`) and a no-op memory comparison (`calls.py`); collapsed repeated max-memory blocks into `max()` calls
- Added `.gitignore` for `__pycache__`, `.pyc`, `.DS_Store`, `.Rhistory`

## Fixed
- Fixed the `segmeter` entry point in the containers, which failed with `from: command not found` because `main.py` had no shebang ([#25](https://github.com/ylab-hi/segmeter/issues/25), [#29](https://github.com/ylab-hi/segmeter/pull/29))
- Fixed quadratic precision scoring (tool results are looked up in a set) and count complex-query results without loading the output into memory; fixed the crash of `bench -r` since v0.13.1 (`querydirs` condition inverted when `--realdata` became `--simdata`) ([#13](https://github.com/ylab-hi/segmeter/issues/13), [#21](https://github.com/ylab-hi/segmeter/issues/21), [#22](https://github.com/ylab-hi/segmeter/pull/22))
- Fixed four correctness bugs in the measurement path: scaffold-name filter, bedops temp-file redirect, negative RSS sentinel, and unchecked bedtk dedup exit code ([#1](https://github.com/ylab-hi/segmeter/issues/1), [#7](https://github.com/ylab-hi/segmeter/pull/7))
- Fixed `file_linecounter` which always returned 1 instead of counting lines

# [0.13.1]
## Changed
- Renamed `--realdata` to `-r/--simdata`; added `--query` and `--target` for benchmarking arbitrary query/target files

## Fix
- Changed build container of rust-tools to new tag

# [0.13.0]
## Features
- Added support for intersection with awk
- Added support for intersection with interval tree (https://pypi.org/project/intervaltree/)

# [0.12.0]
## Features
- Added logfile to output in benchmark for each tool
- final version for manuscript

# [0.11.0]
## Features
- Added support for individual sim/bench runs (output defined by name)
- Renamed outputdir to datadir

# [0.10.0]
## Fix
- Benchmarking name can be specified (to allow multiple benchmarks)

# [0.9.2]
## Fix
- Changed base image in Github action for giggle to ubuntu:20.04

# [0.9.1]
## Fix
- Use internal sort function for gia (rather than unix sort)

# [0.9.0]
## Features
- Added support for GIA (unsorted and sorted)
- Added support for bedtk (unsorted and sorted)
- Added support for igd
- Added support for AIList
- Added support for gia (unsorted and sorted)
- Sort output of bench into label subfolders

# [0.8.0]
## Features
- Added support for granges (https://github.com/vsbuffalo/granges)

# [0.7.13]
## Fix
-  modify the Dockerfile to use the relative path from the root

# [0.7.12]
## Fix
- made some changes to the Dockerfile for giggle and its corresponding action

# [0.7.11]
## Fix
- context for giggle action within giggle container

# [0.7.10]
## Fix
- Adjust path in giggle index (it generates it in parent folder)

# [0.7.9]
## Fix
- another change in the context

# [0.7.8]
## Fix
- testing Dockerfile for dir content /segmeter

# [0.7.7]
## Fix
- added report in giggle action

# [0.7.6]
## Fix
- changed context of github action for giggle container - this ensures that only the segmeter path is added (rather than the whole repo path)

# [0.7.5]
## Fix
- added correct call to giggle

# [0.7.4]
## Fix
- Changed context for giggle docker action

# [0.7.3]
## Fix
- Fixed path in giggle docker action

# [0.7.2]
## Fix
- Fixed bug in Dockerfile for giggle

# [0.7.1]
## Fix
- Fixed bug in non-overlapping intervals
- Changed output format to be more readable

# [0.7.0]
## Features
- Separate subsets of the benchmark can be run using the `--subset` parameter

# [0.6.2]
## Fix
- Added missing Dockerfile for giggle-specific container

# [0.6.1]
## Fix
- It helps if the correct action is uploaded

# [0.6.0]
## Features
- added giggle to benchmark (in docker)

# [0.5.3]
## Fix
- Fixed wrong call in bedtools using random access with tabix

# [0.5.2]
## Fix
- fixed wrong call in bgzip to pipe the output

# [0.5.1]
## Fix
- f-string wrongly formatted caused file not found error

# [0.5.0]
## Feature
- added bedtools (with tabix and on sorted files) to benchmark
- code cleanup

# [0.4.0]

## Feature
- added bedops to benchmark

# [0.3.2]

## Fix
- reffiles subscriptable error fixed

# [0.3.1]

## Fix
- bedtools benchmark was missing the unsorted reference file

# [0.3.0]
- added bedtools to benchmark

# [0.2.9]

## Fix
- use parameter -R in tabix (for fairness) which specifies whole files

# [0.2.8]

## Fix
- fixed bug for single entries in intvlsize

# [0.2.7]

## Fix
- fixed bug with missing BenchTabix class

# [0.2.6]

## Fix
- fixed bug when only one number is provided (no multiple in comma separated list)

# [0.2.5]

- removed unnecessary print statements

# [0.2.4]

## Fix

- code refactoring for better modularization (finalize tabix benchmark)

# [0.2.3]

## Fix

- removed psutil

# [0.2.2]

## Fix

- removed wrong lib import

# [0.2.1]

## Fix

- added install instruction to time in Dockerfile

# [0.2.0]

## Feature

- minimum and maximum of the randomly generated gapsizes can be specified as paramter (--gapsize)
- minimum and maximum of the randomly generated interval sizes can be specified as paramter (--intvlsize)
- included memory measurements for tabix benchmark

# [0.1.2]

## Fix

- removed wrong import statements and logger

# [0.1.1]

## Fix

- added symlink in docker container and added missing files

# [0.1.0]

## Features

- Initial release
- Simulate 'simple' interval data
- Benchmark with tabix
