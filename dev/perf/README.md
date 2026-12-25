# Timing tool (A/B/A)

This tool times two builds of NetGraph-Core against each other. Use it to support any claim that a
change makes the library faster, or that it does not make it slower. It is a developer tool: it is
not part of the wheel or the source archive, and CI runs only its own tests, never a timing. Check
that results are correct with the test suites first. A time means nothing for a build that computes
something else.

An A/B/A comparison runs the reference build A, the candidate B and then A again, each in a fresh
process, and repeats this for seven triples by default. The candidate's time is divided by the mean
of the two reference times around it, which cancels most of the slow drift of a machine that warms
up or gets busier. A bootstrap interval over the triples shows how uncertain the ratio is.

| File | Role |
| --- | --- |
| `build.sh` | builds one harness binary against the Core of a revision or of the working tree |
| `harness.cpp`, `aba_rows.hpp`, `aba_api.hpp` | the harness: its workloads, called rows, and the adapter that maps them to the public Core API |
| `aba.py` | runs a comparison and writes the report |
| `queries/` | the frozen inputs of some rows, with their `SHA256SUMS` |
| `test_tool.py` | the tests of the tool |

## Quick start

Compare the working tree with a revision on a machine that does nothing else:

```sh
bash dev/perf/build.sh HEAD build/perf/aba/ref
bash dev/perf/build.sh worktree build/perf/aba/cand
venv/bin/python dev/perf/aba.py \
    --old-bin build/perf/aba/ref/harness --new-bin build/perf/aba/cand/harness \
    --old-label ref --new-label cand --rows "kernel.*,maxflow.*" --out build/perf/aba/run
```

`aba.py` needs Python 3.10 or newer. Before the first timed block it prints how long each row will
take, and then one line per finished row. The output directory, by default
`dev/perf/results/<timestamp>/`, which git ignores, receives these files:

| File | Contents |
| --- | --- |
| `summary.md` | the verdict and a table of the rows; read this first |
| `report.json` | the same with all details |
| `blocks.csv` | every timed block |
| `meta.txt` | the hashes of the binaries and of the tool's sources |

A run is accepted when it is **conforming**, which means that it followed the full
[protocol](#protocol), and its verdict is `pass`. Both are at the top of `summary.md`. The exit
status only says whether the run took place:

| Exit status | Meaning |
| --- | --- |
| 0 | the run completed, whatever its verdict |
| 1 | the run was aborted after the first block had started |
| 2 | an input was refused, or something failed, before the first block |
| 130 | Ctrl-C before the first block |

An aborted or refused run also writes `summary.md` and `report.json`. They give the reason and show how
far each selected row got: `not run`, `warm-up`, `planned`, `timing` or `measured`. No report is written if the output
directory cannot be used, the disk is full or the process is killed.

The two builds must give identical results, because each row compares a digest of what it computed.
If a change alters results on purpose, compare only the rows it leaves alone, and check the new
behaviour with the test suites.

### Comparing across an API change

The adapter `aba_api.hpp` is written for the current public API. It also calls two private functions,
`detail::bucket_width` and `detail::uses_buckets`, to check which search queue the library chose. An
older revision may lack any of these and then does not compile.

In that case, check out the older revision, adapt its driver to its API with the same rows, and build
there with `bash dev/perf/build.sh worktree OUT_DIR`. Move the resulting `harness.json` away, because
the run refuses a build record that names a different driver, and pass the binary as `--old-bin`.
Both harnesses still have to list the same rows.

## Building the two sides

`bash dev/perf/build.sh REV OUT_DIR` compiles the harness of this checkout against the Core sources of
`REV`. This is either a git revision, which is extracted into `OUT_DIR/src`, or `worktree` for the
current `include/` and `src/` with their uncommitted changes. `OUT_DIR` must be absent or empty. It
receives the binary `harness` and the build record `harness.json`.

The script needs `bash`, `git`, `tar`, `python3` and a compiler, by default `clang++` from `PATH`. `CXX`
selects another one, for which the script adds the SDK path on macOS. Both sides should be built with
the same compiler and flags. The flags are in the first `flags=` line of the script. They enable neither
`-march=native` nor profile-guided optimization, and they are independent of the flags used for the
released wheels. If the compiler fails, neither file is written, and a second attempt needs an empty
`OUT_DIR`.

### Build records

`harness.json` records what the binary was built from. `aba.py` refuses a binary whose hash, or whose
driver, differs from its record. A binary without a record is accepted and reported as such.

| Field | Meaning |
| --- | --- |
| `binary`, `binary_sha256` | the path and hash of the binary |
| `rev`, `commit`, `dirty_core_paths` | the revision asked for, its commit, and the number of changed paths under `include/` and `src/` for `worktree` |
| `core_sources_sha256` | one hash over all the files of `include/` and `src/` that were compiled |
| `driver_sha256` | the hash of `harness.cpp` and of each header in this directory |
| `compiler`, `compiler_path`, `cxx_env` | the compiler's version line, its path, and `CXX` if set |
| `flags`, `isysroot` | the flags, and the SDK path among them if there was one |
| `sdk` | the SDK named by `xcrun` and the value of `SDKROOT` |
| `deployment_target` | the requested `MACOSX_DEPLOYMENT_TARGET`, and the minimum OS and SDK version read back from the binary with `vtool`, if available |
| `built_by` | `dev/perf/build.sh` |

Values that do not apply or could not be read are null. Building the same sources again gives the same
binary hash only if the compiler, the SDK, the deployment target and the name of the output file are
the same too. The name matters on macOS because the linker's signature contains it.

## Protocol

### Blocks and iteration counts

A block is one process that runs one row. It prepares the input, runs one untimed iteration to obtain
the reference digest, and then times every one of a fixed number of iterations. The value of a block
is its median iteration time. If an iteration returns a different digest, the harness fails and the
run is aborted.

Each row starts with one warm-up block per side, which is not counted and serves to choose the
iteration counts. Each side gets its own count, so that its blocks last about `--target-seconds`
(2 by default) plus `--calibration-margin` (10% by default), even if one side is much faster. Then the
triples A1, B, A2 follow. The warm-up blocks of all rows run before the first triple.

### Statistics and verdicts

For each triple the tool computes `B / mean(A1, A2) - 1`. The statistic of the row is the median over
the triples, with a 95% interval from 10,000 bootstrap resamples of whole triples. The drift is the median
of `|A1 / A2 - 1|`. A row passes if all these checks pass:

| Check | Rule |
| --- | --- |
| Time | the upper end of the interval is at most `--tolerance` (0.03 by default); if the drift is above the tolerance, the row is `inconclusive` |
| Block length | every timed block lasted at least the target |
| Clusters | the sorted block times of a side have no gap above the tolerance with two or more blocks on each side of it; such a side is `bimodal` |
| Memory | the peak of B is within the [allowance](#memory) |
| Digests | all blocks of both sides report the same digest |

A failed check makes the row `fail`, even if its time is inconclusive. The verdict of the run is that of
its worst row.

A run is conforming if it was not aborted, has at least seven triples of blocks that reached a target
of at least 2 seconds, and ran in a [normal allocator environment](#allocator-environment).
`--allow-short` permits fewer triples and shorter blocks for a quick look, and such a run is never
conforming.

### Memory

The candidate's peak resident memory may not exceed the larger of 1.10 times the reference and the
reference plus 8 MiB (`--budget`, `--rss-floor-mib`). The tool compares the largest peak of the B blocks
with the largest peak of the A1 blocks. It uses maxima because the macOS allocator keeps freed large
blocks resident at random, which puts the peaks of one and the same binary on two levels about 10 MiB
apart. Medians could fall on different levels by chance, while the maxima of both sides normally reach
the upper one. The peak of the A2 blocks is reported and not used. The harness stores its timings in a
buffer whose size does not depend on the iteration count, so a faster build is not charged for running
more iterations.

### Allocator environment

`aba.py` passes its environment to the harness unchanged. Variables that change the allocator can hide
a larger peak, so a run is not conforming if one is set: any name that starts with `Malloc` or
`MALLOC_`, and `DYLD_INSERT_LIBRARIES`, `LD_PRELOAD` and `GLIBC_TUNABLES`.

### Provenance

The tool hashes both binaries before and after every block and aborts if one changes. To repeat an
earlier comparison, pass its `meta.txt` as `--expect-meta`: the run is refused unless all hashes are
the same. The summary also records the load of the machine and its busiest processes at the start and at
the end.

### Selecting rows

`--rows` takes comma-separated patterns that match row names or groups, for example `construct.*`,
`kernel` or `all`. A pattern that matches nothing is refused, and the message lists the groups. The
report shows which rows of the selected groups were left out.

`--iters row=N` fixes the iteration count of a row for both sides, and `--iters row=NA:NB` for each side.
`--seed` and `--resamples` control the bootstrap. `aba.py --help` lists all options.

### Names

Row and group names consist of 1 to 64 lower-case letters, digits, `.`, `_` and `-`. The labels of the two
sides must differ and have 1 to 32 of the same characters without the dot. If a block writes to
stderr, the text is kept in `blocks/<row>.<label>.<mode>.stderr`.

### Inputs

`aba.py` checks everything it reads and refuses what it does not recognise, so that a damaged file or
response never becomes a measurement:

- Option names must be written in full and given once. Numbers must be finite and within their range.
  Paths may contain only printable characters.
- A harness must answer with exactly the expected JSON lines, without unknown, repeated or missing fields.
  Both harnesses must list the same rows.
- A build record and a `meta.txt` must be complete and contain no unknown fields.
- A value calculated from the blocks that is not finite aborts the run before a verdict is formed.

## Rows

`harness aba-list` prints every row with its group and a description of its input and work. The generators
and seeds are in `aba_rows.hpp`. The groups are:

| Group | What its rows measure |
| --- | --- |
| `spf` | full, targeted and reverse shortest-path searches and the canonical single path, on random graphs, grids and Clos fabrics, with the bucket queue and with the heap |
| `construct` | building a graph: ordinary inputs, very long and very short rows, an empty graph, sorted and reversed input, and both sides of the limit of 65,536 distinct costs |
| `kernel` | placement on fixed shortest-path DAGs with each route allocation |
| `capacity` | the capacity of `ShortestPaths` over 32 failure states |
| `maxflow` | maximum flow with totals only and with detailed outputs |
| `sensitivity` | `evaluate_edge_failures` for controllers and for `ShortestPaths`; rows that end in `.w2` use two workers |
| `pooled` | `ShortestPaths` demands with several sources, `from_dag` programs, weighted splits and repeated `LOSSY` calls |
| `global` | `CentralizedTE` with equal and weighted sources and with a support |
| `program` | forwarding, replaying and incrementing installed programs, including a cyclic loss calculation |
| `batch` | eight demands as separate calls, as an `ORDERED` list and as a `SIMULTANEOUS` list, and 64 demands on a ring |
| `ledger` | results without optional outputs, reading records, copying a ledger and a complete policy life cycle |
| `result` | the same call with each combination of the `program` and `by_source` outputs |
| `t1`, `t2` | tunnel setup, forwarding, sizing and the choice of a tunnel count |
| `msd` | a search for the largest demand multiplier, with new ledgers and with one reused ledger |
| `ksp` | K shortest paths with long common prefixes, ties, parallel links and `k = 1` |
| `cache` | lookups in an empty, a filled and a frozen cache |
| `eligibility` | building and intersecting masks |
| `concurrency` | very short calls on one policy, and two ledgers used one after the other and in parallel |

Row names are fixed because saved reports and frozen inputs refer to them. In a name, `proportional`
and `prop` mean `OPTIMIZED` route allocation, `eb` and `ecmp` mean `EQUAL`, and `lossy` marks `LOSSY`
admission. In the `program`, `global` and `sensitivity` groups, `weighted` refers to declared source
weights.

### Rows with their own limits

`aba.py` applies the 3% tolerance to every row. For some rows this is not the right question, and the
result has to be read differently:

- The calls in `concurrency.place_zero`, `concurrency.delivered` and `concurrency.program` and the lookups
  in `cache.warm` and `cache.frozen.reads` take so little time that a percentage says little. Accept up to
  0.1 microseconds more per call than the reference. `concurrency.config` and `cache.cold` keep the
  3% tolerance.
- `concurrency.two_ledgers_serial` and `concurrency.two_ledgers_parallel` do the same work and start the
  same number of threads. Compare the two rows of the candidate with each other: the parallel one
  should be at least 1.5 times as fast. The `.scaled` pair repeats this with more work per thread and has
  no limit.
- `batch.simultaneous.ring` does the work of `program.ring.lossy` with 64 policies in place of one. It may take
  up to twice as long.
- `ledger.record_read.*` and `pooled.from_dag_build.clos` have no limit. They show the cost of operations
  that are expected to change with the design.

### Frozen inputs

The targets of some searches and the inputs of the storage rows, that is, the large `construct` and `spf` rows,
are frozen in `queries/` and compiled into the harness through `aba_rows.hpp`. A row checks that its
generator still produces the frozen input and otherwise fails with exit status 4. The rows on both sides
of the bucket limit also check that the library chose the expected queue. No tool regenerates these
files. If you change a generator on purpose, update the JSON files, their `SHA256SUMS` and
`aba_rows.hpp` together.

### Running the harness directly

`harness aba-run ROW N` runs `N` iterations of a row, and `harness aba-calibrate ROW SECONDS` finds a count.
Exit status 1 means a failure inside an iteration, 2 a wrong argument or an unknown row, 3 a digest that
changed between iterations, and 4 an input that failed its check.

## The tool's own tests

```sh
make perf-tool-test          # or: venv/bin/python -B dev/perf/test_tool.py -v
```

Run them after any change under `dev/perf/`. CI runs them in one macOS job, because a change to the
library's API can break the adapter. They need Python 3.10 or newer, `git`, `tar` and `clang++`, and they
time nothing. They run `aba.py` against scripts that imitate a harness, `build.sh` with a fake
compiler, and one iteration of every row of the real harness, and they compare the frozen files with the
compiled values. For the pooled and weighted rows they also check the results against independent
calculations.
