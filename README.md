![earlGreyIcon](https://user-images.githubusercontent.com/46785187/136248346-21e980ee-1154-48c2-9398-70938bbe2404.png)

[![DOI](https://zenodo.org/badge/412126708.svg)](https://zenodo.org/badge/latestdoi/412126708) [![Anaconda-Server Badge](https://anaconda.org/bioconda/earlgrey/badges/version.svg)](https://anaconda.org/bioconda/earlgrey) [![Anaconda_downloads](https://anaconda.org/bioconda/earlgrey/badges/downloads.svg)](
https://anaconda.org/bioconda/earlgrey) [![Anaconda_platforms](https://anaconda.org/bioconda/earlgrey/badges/platforms.svg)](https://anaconda.org/bioconda/earlgrey) [![Anaconda-Server Badge](https://anaconda.org/bioconda/earlgrey/badges/latest_release_relative_date.svg)](https://anaconda.org/bioconda/earlgrey)

# Earl Grey

Earl Grey is a full-automated transposable element (TE) annotation pipeline, leveraging the most widely-used tools and combining these with a consensus elongation process to better define _de novo_ consensus sequences when annotating new genome assemblies.

# Contents

[Changes in Latest Release](#changes-in-latest-release)

[Test Your Installation](#test-your-installation)

[Example Run](#example)

[References and Acknowledgements](#references-and-acknowledgements)

[Usage Without Installation](#usage-without-installation)

[Recommended Installation](#recommended-installation-with-conda-or-mamba)

[Docker Container](#docker-container)

<!-- toc -->

# Important Considerations

Earl Grey v7.5.0 uses Dfam 4.0 through the FamDB package. After installation, you MUST download the required Dfam partitions before running analyses. Earl Grey will generate a helper script (`configure_dfam40.sh`) and provide guidance when you run it for the first time. Choose partitions carefully, as the selected subset can influence annotation results and disk usage.

# Notes / Updates

## IMPORTANT
Recent updates to RepeatModeler `2.0.9` bring large changes to Dfam. Please ensure you are happy to use Dfam 4.0 and latest tool versions if you want to use Earl Grey 7.5.0. If you want to ensure reproducibility with earlier analyses, use Earl Grey 7.2.6 with Dfam 3.9.

We often get questions related to runtime. TE curation and annotation remains resource and time intensive. Fast is not necessarily better, and runtime is highly dependent on genome size, complexity, and repeat content. Runs will likely take longer than you might expect. As generic benchmarks, a 40Mb genome can take anywhere from a few hours to a day, 400Mb up to around 4-5 days, a 3Gb genome ~a week, and a 25Gb genome several weeks. Each step checkpoints, so if you have server limits, you can resubmit the same script with the same parameters. `TEstrainer` and the final `divergence calculator` can use substantial memory. Check logs carefully for OOM errors.

### TEstrainer memory controls

`earlGrey` and `earlGreyLibConstruct` accept `-B` (TEstrainer memory budget in GiB, default 64) and `-J` (override for maximum concurrent MAFFT jobs, default `auto`). Automatically, the number of MAFFT jobs is the smaller of `-t` and one job per 8 GiB of usable memory, with at least one job. This is a conservative scheduling heuristic, not a guarantee of how much an individual family needs. An explicit `-J` remains capped by `-t` and available memory; for example, `-B 32 -J 1` gives one alignment job a larger share of a 32 GiB budget. Preparation is limited to four concurrent jobs; each MAFFT uses one CPU thread. This may increase runtime compared with earlier releases. The budget applies to TEstrainer, not the other Earl Grey stages or other concurrently running assemblies.

At startup TEstrainer considers the requested budget, available host memory and detected Linux cgroup memory limits, and reserves one eighth for overhead. It divides the remainder between concurrent jobs and monitors each job's process-group RSS. RSS counts shared pages more than once, and sampling cannot prevent every sudden allocation or account for all filesystem cache. **This is not a hard memory limit**: request adequate memory from the scheduler and use its cgroup limit as a backstop. If a family exceeds its share during iterative TRF, preparation, alignment or trimming, TEstrainer logs a warning, retains the sequence entering that round, and skips its remaining alignment rounds. The retained sequence still undergoes final repeat filtering and classification, which can alter its sequence or classification. Memory-limit failures in whole-library or final-processing stages, and other errors, still stop the run. To refine more families instead of using this fallback, try `-J 1` or a larger `-B` within the scheduler allocation. The standalone wrapper retains `-M` as GNU parallel's free-memory threshold; it is not the memory budget.

The guard runs locally and in Slurm jobs on Linux. It detects applicable cgroup limits when available, but does not read Slurm allocation variables directly. Set `-B` below the Slurm memory request to leave headroom for other processes and unmonitored memory; the scheduler may still terminate a job before a sudden spike is detected.

By default, both alignments use MAFFT `--large --localpair`, retaining the local-pair strategy while moving some intermediate data to disk. The `--large` option can change gap placement and resulting consensus sequences compared with earlier releases. Set `MAFFT_TMPDIR` to a writable disk-backed scratch directory with sufficient free space; otherwise the TEstrainer temporary directory is used. MAFFT 7.525 was used to test these options. For particularly large families, `-A fast` explicitly selects MAFFT's progressive `--6merpair --memsave` mode and faster direction detection. This mode can also change alignments and consensus sequences; it is not an automatic fallback. Start a fresh run when changing alignment mode rather than mixing modes across resumed rounds. The chunked BLAST hit selection resolves equal-score ties in input order, which can select different hits from earlier releases.

Failed runs retain their intermediate files for diagnosis. Copy the interrupted working directory before resuming if those files are needed: resume restarts and removes the interrupted round.

If mreps reports too many ambiguous bases in a sequence, TEstrainer warns that its mreps results may be incomplete and continues with any partial results alongside TRF and SA-SSR. Other mreps failures stop the run.

We have been made aware of some instability in repeat annotation percentages when high numbers of CPUs are employed in certain server environments. Please be sure to check logs carefully for instances of interruption. Known cases so far will show the following message:

```
OpenBLAS blas_thread_init: pthread_create failed for thread X of X: Resource temporarily unavailable
OpenBLAS blas_thread_init: ensure that your address space and process count limits are big enough (ulimit -a)
OpenBLAS blas_thread_init: or set a smaller OPENBLAS_NUM_THREADS to fit into what you have available
```

TEstrainer limits BLAS/OpenMP threads to one per subprocess. If this message appears in another stage, try rerunning with fewer threads.

# Changes in Latest Release
Earl Grey v7.5.0 adds `-u yes` to include uncurated Dfam families when using `-r`, in all three entry points. Curated families remain the default. Uncurated families can contain misclassified elements, non-TE sequences, and many unknowns; interpret annotations accordingly.

### Previous Changes
Earl Grey v7.4.3 fixes a TEstrainer failure when trimming leaves empty sequences ([#340](https://github.com/TobyBaril/EarlGrey/issues/340)):

- **Empty sequences no longer stop TEstrainer** (`scripts/TEstrainer/scripts/TEtrim.py`): copies that are empty after trimming are excluded before BLAST, which previously failed with `Sequence contains no data`. If too few non-empty copies remain, or the new consensus is empty, the current consensus is retained for that iteration. If the original consensus itself is empty, the raw input consensus is kept. These families are listed in `sequences_to_check.tsv` in the TEstrainer output directory so they can be reviewed. Other BLAST errors still fail the run.

Earl Grey v7.4.2 fixes filtered summaries and improves resume and installation behaviour:

- **Short TE filtering applied to filtered summaries** ([#338](https://github.com/TobyBaril/EarlGrey/pull/338), `scripts/mergeRepeats.R`): when `-m yes`, TEs of 100 bp or shorter are now excluded from `filteredRepeats.summary`, matching `filteredRepeats.bed`. With `-m no`, short TEs remain in the summary.
- **Safer resumes:** result-affecting option changes are rejected, and checksum-enabled runs preserve old outputs and rebuild from the changed input genome.
- **Library and merge fixes:** custom and curated libraries can both be used for initial masking; resumed custom-library runs retain the library. Strict-merge fallback now feeds downstream analyses, and divergence can be rerun on resume.
- **Container releases:** the Docker image is built from the current conda recipe, with a release workflow for publishing versioned images.

Earl Grey v7.4.1 fixes repeat summary double-counting of SINE subclasses ([#335](https://github.com/TobyBaril/EarlGrey/issues/335)).

Earl Grey v7.4.0 reduces TEstrainer memory pressure and adds controls for large families:

- **Memory-aware scheduling**: `-B` sets a TEstrainer budget, and MAFFT concurrency scales with `-t` and usable memory unless overridden with `-J`.
- **Per-family fallback**: when a monitored iterative job exceeds its memory share, its round-input sequence is retained and excluded from subsequent alignment rounds, with a warning.
- **Lower-memory processing**: local-pair MAFFT uses disk-backed `--large`; `-A fast` opts into progressive alignment. BLAST preparation and trimming use less memory, and failed jobs are reported rather than silently accepted.
- **Resumable processing**: completed rounds are checkpointed, intermediate files are retained on failure, and alignment modes cannot be mixed when resuming.

Earl Grey v7.3.2 fixes annotation-only startup and several issues in curation and repeat summaries:

- **Annotation-only startup fixed** ([#328](https://github.com/TobyBaril/EarlGrey/issues/328)): a missing closing brace caused `earlGreyAnnotationOnly` to fail with an unexpected end-of-file syntax error.
- **Annotation-only divergence calculation fixed**: when using a custom library without a RepeatMasker species, the divergence calculation now uses the supplied library instead of a nonexistent combined library.
- **TEstrainer invocation corrected** (`earlGrey`): the optional quiet-bar argument is separated from the minimum-sequence argument.
- **Penelope-like repeat summaries updated**: repeat classifications beginning with `PLE` are included in Penelope summaries and excluded from LINE summaries, including nested repeats.

Earl Grey v7.3.1 focuses on installation and first-run robustness while retaining the Dfam 4.0 / FamDB workflow introduced in v7.3.0.

- **FamDB path resolution hardened** (`earlGrey`, `earlGreyLibConstruct`, `earlGreyAnnotationOnly`): path detection now supports both layouts seen in active installations: standalone FamDB under `share/famdb-*/Libraries/famdb/` and legacy embedded libraries under `share/RepeatMasker/Libraries/famdb/`. This prevents false "famdb directory not found" failures when tools are installed from newer Bioconda recipes.
- **Dfam first-run check stabilized** (`earlGrey`, `earlGreyLibConstruct`, `earlGreyAnnotationOnly`): the configuration marker file is now written to a concrete resolved directory rather than a wildcard path, preventing first-run failures like `touch: cannot touch ... famdb-*/Libraries/.earlgrey.config.complete`.
- **LTR_FINDER_parallel now uses environment Perl** (`scripts/LTR_FINDER_parallel`): shebang changed to `#!/usr/bin/env perl`, ensuring conda environments provide the Perl modules used by the wrapper (`Thread::Queue`), rather than defaulting to `/usr/bin/perl`.

Earl Grey v7.3.0 updates all scripts for compatibility with RepeatMasker 4.2.4 and RepeatModeler 2.0.9, which use Dfam 4.0. The Dfam 4.0 release includes a new database structure and new TE families, which may affect the results of Earl Grey runs. Users should be aware that results may differ from previous versions of Earl Grey due to these changes. In addition, these new versions require the database to be configured with the FamDB package, which is a new dependency and method of storing required libraries externally.

Version 7.3.0 also includes many fixes and small improvements submitted by @hyphaltip. Full release details can be found in the release notes.

Earl Grey v7.2.6 patches the Dfam 3.9 download URL in the installation helper script generated by all three pipelines (`earlGrey`, `earlGreyLibConstruct`, `earlGreyAnnotationOnly`):

- **Dfam 3.9 download URL fixed** (`earlGrey`, `earlGreyLibConstruct`, `earlGreyAnnotationOnly`): the URL embedded in the generated `configure_dfam39.sh` helper script previously pointed to `https://dfam.org/releases/current/families/FamDB/`. The `current` symlink on the Dfam server now resolves to a later release, causing the generated `curl` command to download the wrong database version. Both the warning message and the generated `curl` command now point to the explicit versioned path `https://dfam.org/releases/Dfam_3.9/families/FamDB/`, ensuring correct and reproducible downloads.

Earl Grey v7.2.5 fixes a thread-count double-division bug in TEstrainer (issue #304), adds the `-q` quiet-bar flag to `earlGreyLibConstruct`, and adds a test dataset for verifying installations:

- **Test dataset added** (`test/`): chromosome 1 of the Monarch Butterfly (*Danaus plexippus*) is now provided in the `test/` directory alongside a compressed archive of expected summary outputs (`test_summaryFiles.tar.gz`). Users can run Earl Grey on this genome with default options and compare their results against the reference outputs to verify that their installation is working correctly. See the [Test Your Installation](#test-your-installation) section for full instructions.
- **TEstrainer thread-count fix** (`earlGrey`, `earlGreyLibConstruct`, issue [#304](https://github.com/TobyBaril/EarlGrey/issues/304)): `earlGrey` and `earlGreyLibConstruct` were dividing the user-requested thread count by 4 (`strainthreads=$(( ProcNum / 4 ))`) before passing it to TEstrainer, which then performs its own internal `/4` division to compute `MAFFT_THREADS`. This double-divide meant that at 30 requested threads only 1 parallel MAFFT job ran (4 CPU threads) instead of the correct 7 (28 threads). The pre-division was a legacy artefact from a since-removed memory-heavy fork process; TEstrainer already has its own RAM-cap guard. Both scripts now pass `${ProcNum}` directly.
- **`-q` quiet-bar flag added to `earlGreyLibConstruct`**: the `-q yes` flag to suppress the TEstrainer GNU parallel progress bar (introduced in v7.2.3 for `earlGrey`) was not propagated to `earlGreyLibConstruct`. Users running library-construction-only jobs can now pass `-q yes` to suppress the progress bar in batch/sbatch log files.

Earl Grey v7.2.4 improves pipeline robustness and RepeatModeler handling for small or fragmented genomes:

- **Proactive RepeatModeler sampling cap** (`earlGrey`, `earlGreyLibConstruct`): the `deNovo1` function previously used a nested retry loop that ran RepeatModeler up to three times, falling back to progressively smaller `-genomeSampleSizeMax` values after each failure. It is now replaced by a single proactive run. The samplable genome size (sum of contigs ≥ 40 kb, the threshold below which RepeatModeler discards contigs) is computed upfront using `awk`, and the appropriate `-genomeSampleSizeMax` cap is derived from the cumulative RECON round thresholds (none for ≥ 363 Mb; 81 Mb for ≥ 120 Mb; 27 Mb for ≥ 39 Mb; 9 Mb for ≥ 12 Mb; 3 Mb for < 12 Mb). RepeatModeler runs exactly once with the correct flag, eliminating wasted compute on small or fragmented genomes.
- **`set -eo pipefail`** added to `earlGrey`, `earlGreyLibConstruct`, and `earlGreyAnnotationOnly`: any command that fails mid-pipeline now immediately aborts execution, preventing downstream stages from running with missing or corrupt intermediate files.
- **`expr` replaced with `$(( ))`** throughout all three scripts: `expr N / 4` returns exit code 1 when the result is 0 (i.e. fewer than 4 threads requested), which would abort the pipeline under `set -e` before any tool was invoked. All thread-division expressions now use bash arithmetic `$(( ProcNum / 4 ))`.
- **`ls | head -n 1` pipelines guarded with `|| true`**: under `pipefail`, `ls` receives SIGPIPE (exit 141) when `head` exits after reading one line. All affected pipelines now append `|| true` to suppress this expected signal.

Earl Grey v7.2.3 fixes five bugs reported by users:


- **Off-by-one chunking in divergence_calc.py** ([#290](https://github.com/TobyBaril/EarlGrey/issues/290)): The previous floor-division chunking could produce one extra chunk when the row count was not evenly divisible by the thread count, causing the final chunk to run serially after all parallel workers had finished (effectively doubling wall-clock time in the worst case). Chunking now uses `np.array_split`, which always produces exactly `num_processes` chunks and distributes any remainder one row at a time.
- **OSError: AF_UNIX path too long in divergence_calc.py** ([#294](https://github.com/TobyBaril/EarlGrey/issues/294)): `pybedtools.set_tempdir()` sets Python's `tempfile.tempdir` globally. The `forkserver` start method creates its Unix domain socket under `tempfile.tempdir`, so deeply-nested output paths could exceed the 108-character AF_UNIX socket limit. The divergence calculator is now passed a short per-species path in `/tmp` via `-tmp`, keeping the socket path well within the limit regardless of output directory depth.
- **Crash when no nested TEs are found** ([#292](https://github.com/TobyBaril/EarlGrey/issues/292)): `filteringOverlappingRepeats.R` crashed with `object 'nested' not found` on genomes with low TE content where no fully-nested elements were detected. When the nesting-detection loop exits without finding any nesting, `bind_rows()` produces a zero-row data frame that lacks the `nested` and `nesting_round` columns, causing the downstream `mutate()` to fail. The fix guards the mutate block with an `nrow()` check — if no nested TEs are found the unnested output is written directly.
- **Temp file path errors in divergence_calc.py under Singularity and other environments** ([#289](https://github.com/TobyBaril/EarlGrey/issues/289)): All path constructions in `divergence_calc.py` used string concatenation (e.g. `temp_dir + "/qseqs"`), which produces double slashes when `temp_dir` already has a trailing slash. This is particularly common in Singularity where bound paths are often passed with trailing slashes. All 13 affected path constructions have been replaced with `os.path.join()`, which correctly handles trailing slashes and redundant separators in all environments.
- **TEstrainer parallel progress bar cluttering batch job logs** ([#293](https://github.com/TobyBaril/EarlGrey/issues/293)): A new `-q yes` flag on `earlGrey` (and `-q` on `TEstrainer_for_earlGrey.sh` directly) suppresses the GNU `parallel --bar` progress bar. This is particularly useful for `sbatch`/HPC log files where the animated bar produces thousands of redundant lines.

Earl Grey v7.2.1 patches a bug where the curated library directory was not created when an existing library was supplied via `-l` (without `-r`). In this case, `earlGreyAnnotationOnly` could fail when attempting to change into the directory during the final masking step. The directory is now created with `mkdir -p` before use, matching the fix already applied to the main `earlGrey` script.

Earl Grey v7.2.0 introduced memory-management changes in TEstrainer and divergence_calc.py. The TEstrainer controls in that release did not guarantee prevention of OOM kills.

**TEstrainer / TEstrainer_for_earlGrey.sh:**
- The default `MEM_FREE` threshold raised from `200M` to `1G`. The previous value was lower than the startup cost of a single Python interpreter with heavy scientific libraries, making the guard ineffective.
- All GNU `parallel` calls in the BEAT curation loop (trf, initial_mafft_setup, mafft, TEtrim) now carry `--memfree ${MEM_FREE}`, throttling job dispatch when free RAM drops below the threshold.
- A RAM-cap guard is applied at startup: the requested thread count is capped based on available RAM (`free -m`) at an estimate of 800 MB per concurrent job, with a warning printed if a cap is applied.

**divergence_calc.py:**
- Switched from the default `fork` multiprocessing start method to `forkserver`. On Linux, `fork` duplicates the full parent address space (including the GFF DataFrame) into every worker; `forkserver` workers start clean and receive only a file path, eliminating N-fold GFF copies in RAM.
- GFF chunks are now serialised to temp TSV files on disk before the pool is created. The parent DataFrame is freed before any workers are launched, reducing parent RSS during the pool run.
- `pool.imap_unordered` replaces `pool.map`, allowing workers to be retired as they finish rather than all buffering results simultaneously.
- `maxtasksperchild=1` forces worker process restart after each chunk, releasing accumulated pybedtools handles and BioPython caches between chunks.
- Periodic `pybedtools.cleanup()` every 500 rows prevents temp-file accumulation in long-running workers.
- A pre-existing bug was fixed: `os.remove(query_path)` was called unconditionally in both cleanup branches even when the file was never created (e.g. when `pybedtools.sequence()` raised a samtools exception). Both removal calls are now guarded with `if exists(query_path)`.

The earlier TEstrainer benchmark measured the maximum RSS of an individual process, not the simultaneous peak of the entire process tree; it does not establish a workflow memory ceiling.

Earl Grey v7.1.1 patches a small bug in TEstrainer where consensus sequences comprised of tandem repeats were triggering a warning due to the change to `pandas >2.0`. The output results were not affected. The codebase has now been updated to handle these cases without throwing warnings, with the same expected behaviour and handling of tandem repeats as before.

Earl Grey v7.1.0 removes the dependency on Python 3.9, which is no longer supported. Earl Grey can now be built and run with Python 3.10 and above. This change was made to ensure that Earl Grey remains compatible with newer versions of Python and to remove the reliance on an unsupported version.

Earl Grey v7.0.3 fixes an issue with final calculation tables which did not count _other_ repeats towards total repeat content.

Earl Grey v7.0.2 adds RepeatLandscapes for _Penelope_-like elements and SINEs. Importantly, the `-norna` option in RepeatMasker is no longer invoked as default behaviour, which will improver the detection and masking of small tRNA-derived SINEs.

Earl Grey v7.0.1 patches the summary table generation, where LINEs and Penelopes were being counted in both categories for nested repeats only.

☕ Earl Grey v7.0.0 is here!

Some long-awaited changes in this release—thank you for your patience while I found the time to properly test and implement them.

🐞 RepeatCraft fixes
First, I’ve fixed an issue in RepeatCraft where distal TEs could be grouped erroneously. This occurred in rare edge cases where the internal counter failed to iterate when new distal copies of an existing TE were detected on the same contig. This should now be fully resolved.

🧬 Fully nested TE handling (major update)
I’ve also completely revamped the Earl Grey post-processing and summary steps to properly deal with Fully Nested TEs.
Partially overlapping TEs are handled as before, following the approach described in the original Earl Grey paper.
Fully nested TEs are now identified using a new iterative process:
The GFF is scanned for nested TEs
These are labelled and stored in a separate file
The nested TE is removed and the GFF is re-scanned to detect deeper (multi-level) nesting
This continues until no new nested TEs are found

📊 Changes to coverage and summaries (important)
Nested TEs are no longer included in the TE coverage calculation used to generate the pie chart in the `summaryFiles` directory.

Instead:
Summary tables now include new categories showing how many base pairs are comprised of nested TEs
These base pairs are not counted toward Total Interspersed Repeats, as doing so would result in double-counting genomic space.

⚠️ This represents a substantial change from previous versions, so please be aware of this difference when upgrading to v7.

The output table summary now has the following format:

```
|TE Classification                                 | Coverage (bp)|Copy Number   | % Genome Coverage| Genome Size| TE Family Count|
|:-------------------------------------------------|-------------:|:-------------|-----------------:|-----------:|---------------:|
|DNA                                               |         80886|326           |         0.7607795|    10631990|             326|
|DNA-nested                                        |          1449|29            |         0.0136287|    10631990|              29|
|Rolling Circle                                    |          8022|31            |         0.0754515|    10631990|              31|
|Rolling Circle-nested                             |             0|0             |         0.0000000|    10631990|              NA|
|Penelope                                          |        112822|812           |         1.0611560|    10631990|             812|
|Penelope-nested                                   |          1268|13            |         0.0119263|    10631990|              13|
|LINE                                              |        132133|426           |         1.2427871|    10631990|             426|
|LINE-nested                                       |          1268|13            |         0.0119263|    10631990|               4|
|SINE                                              |             0|0             |         0.0000000|    10631990|              NA|
|SINE-nested                                       |             0|0             |         0.0000000|    10631990|              NA|
|LTR                                               |             0|0             |         0.0000000|    10631990|              NA|
|LTR-nested                                        |             0|0             |         0.0000000|    10631990|              NA|
|Other (Simple Repeat, Microsatellite, RNA)        |        189999|4241          |         1.7870502|    10631990|            4241|
|Other (Simple Repeat, Microsatellite, RNA)-nested |          1225|34            |         0.0115218|    10631990|              34|
|Unclassified                                      |        274026|1291          |         2.5773726|    10631990|            1291|
|Unclassified-nested                               |             0|0             |         0.0000000|    10631990|              NA|
|Total Interspersed Repeat                         |        607889|2886          |         5.7175468|    10631990|              NA|
|Non-Repeat                                        |      10024101|notApplicable |        94.2824532|    10631990|              NA|
```

In the final GFF output, nested TEs are clearly labelled with a `nested=FULLY_NESTED` attribute in column 9, enabling quick identification and downstream filtering.

```
NC_045808.1	Earl_Grey	Simple_repeat	51840	51871	14	+	.	ID=(CGCA)N_33;Name=(CGCA)N;tstart=1;tend=31;shortte=F;nested=FULLY_NESTED-ROUND1
```

As always, thank you to the TE community for your enthusiasm in using Earl Grey, and for your invaluable feedback and bug reports. I’ll continue to incorporate improvements and fixes as quickly—and carefully—as possible.

Happy New Year! 🎉

Earl Grey v6.3.6 patches a RepeatCraft bug that arises extremely rarely in specific genomes, linked to dictionary initialisation. 

Earl Grey v6.3.5 patches the annotation only pipeline to use the correct divergence calculator when a custom library is used without a RepBase term.

Earl Grey v6.3.4 adds small patches to correct TE family count table, which was previously using ID rather than Name. Also, a new awk one-liner has been added to clean the final GFF to make all attributes compliant with genometools, geneious etc.

Earl Grey v6.3.3 adds small updates to improve user-friendliness when installing and running for the first time.

Earl Grey v6.3.0 makes some important changes. Firstly, RepeatMasker now runs without checking for IS element contamination `-no_is`. In final GFF files, each insertion is now given a unique ID with `ID=`. The TE family is designated with `Name=`. This should enable parsing with Geneious or other visualisers. Other script changes are related to this change in field designation.

Earl Grey v6.2.0 now includes better checkpoints for TEstrainer. In the event of an interrupted run, resubmit your `earlGrey` command with _exactly_ the same parameters and Earl Grey will skip successfully completed steps. With this new update, TEstrainer intermediate files will no longer be deleted and a new run started from scratch. Now, TEstrainer can be recovered mid-run to save time and resources.

Earl Grey v6.1.1 patches a bug where threads set to <4 caused TEstrainer to crash (only present in 6.1.0 and not earlier versions)

Earl Grey v6.1.0 reintroduces the `--curated` flag when known elements are used to pre-mask your input genome. As usual, unless a good quality TE library already exists for your species of interest, or a _very_ closely related one, we do not recommend pre-masking your input genome with known repeats. This reduces the amount of information available for _de novo_ annotation, and can lead to overestimations of TE divergence and lower-quality consensus sequences. If in doubt, leave this option out!

Earl Grey v6.0.3 reduces CPU usage for TEstrainer to reduce memory pressure.

Earl Grey v6.0.2 patches an issue where the use of existing libraries did not work with the new `famdb` formats. 

Earl Grey v6.0.1 contains small bug fixes to verify installed RepeatMasker Libraries correctly. There is now a Docker container for Earl Grey v6.0.1 that contains all partitions of Dfam (so it is BIG!).

*Earl Grey v6.0.0 is here!* 

There are some relatively large changes in this release, resulting in the jump to v6.0.0. 

Importantly, Earl Grey has been updated to use *Dfam version 3.9*, with RepeatMasker 4.1.8 and famdb 2.0.1. This means that there is some extra configuration required to get the pipeline running. Upon first installation and running of Earl Grey, the pipeline will check whether RepeatMasker has been configured with the correct Dfam database partitions. If not, it will warn you, generate a script that you can modify and run to configure RepeatMasker, and provide instructions to `stdout` if you want to do this yourself.

Please take care to configure Earl Grey v6 with ALL required partitions. More information on the partitioning can be found at [Dfam.org](https://dfam.org/releases/current/families/FamDB/README.txt).

Earl Grey v5.1.1 will continue to work for those who are happy with Dfam v3.7, but we recommend upgrading to v6.0.0 to keep up to date with the latest improvements to the database.

Earl Grey v5.1.1 contains very small patches to improve compatibility with publicly available genome sequencing data. In rare instances, strange characters in fasta headers were causing issues preventing the pipeline from running. These have been resolved in the preparation step. 

In addition, new _pretty_ tables are now generated in the `summaryFiles` directory and at the end of a successful run. These contain the same information as the `txt` tables, but in the familiar pipe format for readability. These can be added to markdown files if required. One is produced for the high level count as well as for the family level count. Below is an example of the table that is printed at the end of Earl Grey runs as of `v5.1.1`:

```
|TE Classification                          | Coverage (bp)| Copy Number| % Genome Coverage| Genome Size| TE Family Count|
|:------------------------------------------|-------------:|-----------:|-----------------:|-----------:|---------------:|
|DNA                                        |         69284|         190|         0.6516560|    10631990|               9|
|Rolling Circle                             |         71788|         316|         0.6752076|    10631990|              12|
|Penelope                                   |        139334|         869|         1.3105167|    10631990|               6|
|LINE                                       |        141841|         491|         1.3340964|    10631990|              22|
|SINE                                       |         44137|         191|         0.4151339|    10631990|               1|
|Other (Simple Repeat, Microsatellite, RNA) |        191645|        4235|         1.8025318|    10631990|             940|
|Unclassified                               |        155836|         905|         1.4657275|    10631990|              35|
|Non-Repeat                                 |       9818125|          NA|        92.3451301|    10631990|              NA|
```

Earl Grey v5.1.0 contains small changes that drastically improve memory usage in the divergence calculator. We have replaced the use of EMBOSS `water` with EMBOSS `matcher`, which reduces memory consumption on large alignments whilst remaining rigorous. For more information, please see the notes section in the [EMBOSS Manual](https://www.bioinformatics.nl/cgi-bin/emboss/help/matcher). This should prevent jobs running out of memory, particularly when using queuing systems and shared resources. 

Big changes in the latest release!

*Earl Grey v5.0.0 is here!* 

This release incorporates the incremental improvements made throughout the life of version 4. 

It is now possible to run some subroutines in Earl Grey (run either of these new commands with `-h` to see a list of options):
- `earlGreyLibConstruct` can be used to run Earl Grey for _de novo_ TE detection, consensus generation, and improvement through the BEAT process. The output will be the strained TE consensus sequences, which can then be used for subsequent annotation. This is useful when you want to make a combined library from the libraries of several different genomes, where it is no longer required to waste time running annotations. Once the libraries are generated and you have curated them, you can then run the next step in isolation (next point!).
- `earlGreyAnnotationOnly` can be used to run the final annotation and defragmentation steps in Earl Grey. This is useful if you have already run the BEAT process and have a library of _de novo_ TE consensus sequences that you would like to use to annotate a given genome. This script is also compatible with the `-r` flag to take known repeats from the databases used to configure RepeatMasker in addition to the custom repeat library.
- *EXPERIMENTAL FEATURE:* I have also added an option to run [HELIANO](https://github.com/Zhenlisme/heliano) for improved detection of Helitrons, which are notoriously difficult to detect and classify using homology methods. This can be implemented by adding `-e yes` to the command line options after upgrading to v5.0.0. Currently, HELIANO annotations replace those which they overlap following the RepeatMasker run, which is performed during defragmentation (in a similar way to full-length LTRs being dealt with in `RepeatCraft`). Feedback is welcomed on this implementation, and I am continuing to test and improve the implementation of HELIANO within Earl Grey.
- The settings used for HELIANO are: `--nearest -dn 6000 -flank_sim 0.5 -w 10000`. These can be modified in the earlGrey script of your specific installation.
- *RESUME BEHAVIOUR:* Runs record result-affecting options and custom library checksums. A mismatch stops the run: use a fresh output directory to change these settings. Existing runs made before this manifest cannot be verified and also require a fresh output directory. Thread count, memory controls, progress display and `-d` may be changed when resuming. `earlGrey` still skips existing stages by default and does not check the genome (`-v no`). With `-v yes`, it prepares an independent genome copy in the output directory and checks the input genome checksum. If it changed, prior stage outputs are preserved under `.earlGrey_previous.*` and the pipeline starts those stages afresh. Enabling `-v` on an existing unverified run also starts fresh stages. `earlGreyLibConstruct` and `earlGreyAnnotationOnly` also prepare an output-local copy, check the input genome as part of their run manifest, and require a fresh output directory if it changes.

Thank you for your continued support and enthusiasm for Earl Grey!

# Test Your Installation

To verify that your Earl Grey installation is working correctly, a test dataset is provided in the `test/` directory of this repository. The test genome is chromosome 1 of the Monarch Butterfly (*Danaus plexippus*), and expected output files from a successful run with default options are provided as a compressed archive.

> **Note:** Due to the stochastic sampling nature of RepeatModeler, a degree of variation between your results and the reference outputs is expected. The overall patterns — TE classifications, approximate copy numbers, and genome coverage estimates — should be broadly similar, but exact values may differ between runs.

### Running the test

```bash
# Remember to activate the conda environment before running
conda activate earlgrey

# Run Earl Grey on the test genome (chromosome 1 of the Monarch Butterfly).
# This should complete in ~30 minutes on a typical desktop with 8 threads.
earlGrey -g test/test.fasta -s test -o test/output_dir -t 8
```

### Checking your results

Once the run is complete, extract the reference summary files and compare your outputs to those provided:

```bash
# Extract the expected results
tar -xzf test/test_summaryFiles.tar.gz -C test/

# The expected files will be extracted to test/test_summaryFiles/
# Your results will be in test/output_dir/test_EarlGrey/test_summaryFiles/
# check the example results extracted correctly using the md5 checksums provided in the tar archive
(cd test/test_summaryFiles && md5sum -c checksums.md5)

# Use these files to compare summaries and annotations. The best overview to check a successful run is to compare your high level count summary table to `test/test_summaryFiles/test.highLevelCount.kable`. 
```

Because RepeatModeler performs random sampling of the genome to seed consensus building, the exact sequences in `test-families.fa.strained` and consequently the precise repeat coordinates in the GFF/BED files may vary between runs. If your results show broadly similar TE classifications and genome coverage values to the reference, your installation is working correctly. If the run fails to complete or the output is substantially different in overall TE content, please check the Earl Grey log files and consult the [issues page](https://github.com/TobyBaril/EarlGrey/issues).

# Example

Given an input genome, Earl Grey will run through numerous steps to identify, curate, and annotate transposable elements (TEs). We recommend running earlGrey within a tmux or screen session, so that you can log off and leave Earl Grey running.

When both `-r` and `-l` are supplied to `earlGrey` or `earlGreyLibConstruct`,
the initial mask uses both the selected Dfam sequences and the custom library.
In `earlGrey`, both are also included in the final annotation library.

All three commands (`earlGrey`, `earlGreyLibConstruct`, and
`earlGreyAnnotationOnly`) use curated Dfam families by default (`-u no`). Add `-u yes` with
`-r` to include uncurated families in the Dfam library and any species-based
initial mask. For example, `earlGreyAnnotationOnly -g genome.fa -s sample -o results -r arthropoda -u yes`.
The installed Dfam partitions determine which families are available. **Warning:**
uncurated families may contain misclassified elements, non-TE sequences, and many unknowns, which
can affect annotations. `-u` does not alter a custom `-l` library and has no
effect without `-r`. Changing this setting with `-r` requires a fresh output
directory rather than resuming an existing run. The existing
`[speciesName]_Curated_Library` directory name is retained even with `-u`.

There are several required and optional parameters for your Earl Grey run:
```
Required Parameters:
		-g == genome.fasta
		-s == species name
		-o == output directory

	Optional Parameters:
		-t == Number of Threads (DO NOT specify more than are available)
		-r == RepeatMasker search term (e.g arthropoda/eukarya)
		-u == Include uncurated Dfam families with -r (yes/no, Default: no)
		-l == Starting consensus library for an initial mask (in fasta format)
		-i == Number of Iterations to BLAST, Extract, Extend (Default: 10)
		-f == Number flanking basepairs to extract (Default: 1000)
		-c == Cluster TE library to reduce redundancy? (yes/no, Default: no)
		-m == Remove annotations of 100bp or shorter? (yes/no, Default: no)
		-d == Create soft-masked genome at the end? (yes/no, Default: no)
		-n == Max number of sequences used to generate consensus sequences (Default: 20)
		-a == minimum number of sequences required to build a consensus sequence (Default: 3)
		-B == TEstrainer memory budget in GiB (Default: 64)
		-J == Override maximum concurrent TEstrainer MAFFT jobs (Default: auto)
		-A == TEstrainer alignment mode: localpair or fast (Default: localpair)
		-e == Run HELIANO as an optional step to detect Helitrons (yes/no, Default: no)
		-q == Suppress TEstrainer parallel progress bar (yes/no, Default: no, useful for batch/sbatch jobs)
		-v == Validate resume by genome checksum: rerun a stage if the input genome changed since it last completed (yes/no, Default: no)
		-h == Show help
```

```
# remember to activate the conda environment before running (NOTE: depending on your install, the environment name might vary)

conda activate earlgrey

# run earl grey with minimum command options

earlGrey -g [genome.fasta] -s [speciesName] -o [outputDirectory]

# e.g

earlGrey -g myzusPersicae.fasta -s myzusPersicae -o ./earlGreyOutputs

```

Following this, Earl Grey will run through several processes depending on the options selected. The general pipeline is illustrated below:

![Figure1_earlGreyFlow](https://github.com/TobyBaril/EarlGrey/assets/46785187/ba039063-9111-4264-84b6-e3580dc340ae)

For a more in-depth description of Earl Grey's steps, please refer to the implementation section in the [manuscript](https://academic.oup.com/mbe/article/41/4/msae068/7635926).

The runtime of Earl Grey will depend on the repeat content of your input genome. Once finished, you will notice that a number of directories have been created by Earl Grey. The most important results are found within the "summaryFiles" folder, however intermediate results are kept in case you wish to use alignments for further manual curation or investigation, for example. NOTE: RepeatModeler2 remains the rate-limiting step, with runtimes leading into several days, or even weeks, with large repeat-rich genomes. This is normal. 

Directories created by earl grey:
```
[speciesName]EarlGrey/
    |
    |---[speciesName]_RepeatMasker/                          [OPTIONAL: only created with -r or -l flags]
    |		+ Results of the initial RepeatMasker run used to pre-mask previously characterised TEs
    |---[speciesName]_Database/
    |		+ BLAST database built from the (optionally pre-masked) genome, used by RepeatModeler
    |		+ RepeatModeler2 consensus output ([speciesName]-families.fa, [speciesName]-families.stk, [speciesName]-rmod.log)
    |---[speciesName]_RepeatModeler/
    |		+ RepeatModeler2 working directory (RM_* subdirectory with per-round outputs and intermediate consensi)
    |---[speciesName]_strainer/
    |		+ TEstrainer working directory (TS_* subdirectory) containing BEAT curation intermediate files
    |		+ Strained consensus library ([speciesName]-families.fa.strained)
    |---[speciesName]_Curated_Library/                       [OPTIONAL: only created with -r or -l flags]
    |		+ Known repeat library extracted from the configured database ([speciesName].RepeatMasker.lib)
    |		+ Combined _de novo_ and known repeat library ([speciesName]_combined_library.fasta)
    |---[speciesName]_heliano/                               [OPTIONAL: only created with -e yes flag]
    |		+ HELIANO Helitron detection results (HEL_* subdirectory)
    |---[speciesName]_RepeatMasker_Against_Custom_Library/
    |		+ Results of RepeatMasker run against the final curated repeat library (.out, .tbl, .cat.gz, .masked)
    |---[speciesName]_RepeatLandscape/
    |		+ Divergence-annotated GFF ([speciesName].filteredRepeats.withDivergence.gff)
    |		+ Repeat landscape PDFs (classification landscape, split-class landscape, superfamily divergence plot)
    |		+ Divergence summary table ([speciesName]_summary_table.tsv)
    |---[speciesName]_mergedRepeats/
    |		+ looseMerge/ subdirectory containing:
    |		  - LTR_FINDER full-length LTR results (ltrfinder GFF and working subdirectory)
    |		  - RepeatCraft TE defragmentation output (RepeatCraft working subdirectory, merged GFFs and BEDs)
    |		  - Final filtered and merged repeat annotations (filteredRepeats.bed, filteredRepeats.gff, filteredRepeats.summary)
    |---[speciesName]_summaryFiles/
    		+ Final TE annotations in GFF3 format ([speciesName].filteredRepeats.gff)
    		  (fully nested TEs labelled with 'nested=FULLY_NESTED' attribute in column 9)
    		+ Final TE annotations in BED format ([speciesName].filteredRepeats.bed)
    		+ High-level TE quantification table (tab-delimited .txt and markdown-formatted .kable)
    		+ Family-level TE quantification table (tab-delimited .txt and markdown-formatted .kable)
    		+ Divergence summary table ([speciesName]_divergence_summary_table.tsv)
    		+ Pie chart of genome repeat content ([speciesName].summaryPie.pdf)
    		+ Repeat landscape PDFs (classification landscape, split-class landscape, superfamily divergence plot)
    		+ _de novo_ strained TE library ([speciesName]-families.fa.strained)
    		+ Combined repeat library ([speciesName]_combined_library.fasta) [OPTIONAL: only with -r or -l flags]
    		+ Soft-masked genome FASTA ([speciesName].softmasked.fasta) [OPTIONAL: only with --softMask yes]
```

As of `v4.4.5`, there is an option to generate _de novo_ TE libraries without running subsequent annotation. To run this option, use `earlGreyLibConstruct` with the same command-line options as `earlGrey`. This will run everything up to the end of TEstrainer, and leave you a `families-fa.strained` library file in the `summaryFiles` directory, which you can then use for manual curation, or for pangenome studies.

### Example Outputs (NOTE: example data has been used here):

- Pie chart summarising TE content in input genome

![image](https://user-images.githubusercontent.com/46785187/140897482-fc80c30a-3e5f-4bf6-99b0-0f18b11b33d1.png)

- RepeatLandscapes summarising relative TE activity using Kimura 2-Parameter Divergence (recent activity towards the RHS)

<img width="849" alt="Screenshot 2024-08-12 at 13 55 06" src="https://github.com/user-attachments/assets/5e1b18b6-a84a-47e9-bc6d-6f341a2297ec">

- TE annotations - These are in standard genomic information formats to be compatible with downstream analyses. NOTE: TE divergence calculated using Kimura 2-Parameter distance is now supplied for each insertion in column 9 of the GFF3 file:

```
# BED format
NC45808.1     4964941 4965925 LINE/Penelope   5073    +
NC45808.1     7291353 7291525 LINE/L2 1279    +
NC_045808.1     8922477 8923791 DNA/TcMar-Tc1   11957   +


# GFF3 format
scaffold_1	Earl_Grey	DNA/Mariner	71618	71814	892	+	.	TSTART=13;TEND=233;ID=RND-1_FAMILY-1;SHORTTE=F;KIMURA80=0.2141
scaffold_1	Earl_Grey	Unknown	81757	81927	785	-	.	TSTART=16;TEND=194;ID=RND-1_FAMILY-0;SHORTTE=F;KIMURA80=0.2037
```

# References and Acknowledgements

This pipeline has been designed to be used and shared openly by the community.

### When using Earl Grey, please cite:

Baril, T., Galbraith, J.G., and Hayward, A., Earl Grey: A Fully Automated User-Friendly Transposable Element Annotation and Analysis Pipeline, Molecular Biology and Evolution, Volume 41, Issue 4, April 2024, msae068 [doi:10.1093/molbev/msae068](https://doi.org/10.1093/molbev/msae068)

Baril, Tobias., Galbraith, James., and Hayward, Alexander. (2023) Earl Grey. Zenodo [doi:10.5281/zenodo.5654615](https://doi.org/10.5281/zenodo.5654615)

### This pipeline makes use of scripts from:

[RepeatCraft](https://github.com/niccw/repeatcraftp) - Wong WY, Simakov O. RepeatCraft: a meta-pipeline for repetitive element de-fragmentation and annotation. Bioinformatics 2018;35:1051–2. https://doi.org/10.1093/bioinformatics/bty745.

### The following open source software are utilised by this pipeline:

Smit AFA, Hubley RR, Green PR. RepeatMasker Open-4.0. Http://RepeatmaskerOrg 2013.

Flynn, J.M., Hubley, R., Goubert, C., Rosen, J., Clark, A.G., Feschotte, C. and Smit, A.F. RepeatModeler2 for automated genomic discovery of transposable element families. Proceedings of the National Academy of Sciences 2020;17;9451-9457. https://doi.org/10.1073/pnas.1921046117

Bao Z, Eddy SR. Automated De Novo Identification of Repeat Sequence Families in Sequenced Genomes. Genome Res 2002;12:1269–76. https://doi.org/10.1101/gr.88502.

Price AL, Jones NC, Pevzner PA. De novo identification of repeat families in large genomes. Bioinformatics 2005;21:i351–8.

Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, et al. BLAST+: Architecture and applications. BMC Bioinformatics 2009;10: 1–9. https://doi.org/10.1186/1471-2105-10-421.

Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7: Improvements in performance and usability. Mol Biol Evol 2013;30:772–80. https://doi.org/10.1093/molbev/mst010.

Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T. trimAl: A tool for automated alignment trimming in large-scale phylogenetic analyses. Bioinformatics 2009;25:1972–3. https://doi.org/10.1093/bioinformatics/btp348.

Rice P, Longden L, Bleasby A. EMBOSS: The European Molecular Biology Open Software Suite. Trends Genet 2000;16:276–7. https://doi.org/10.1016/S0168-9525(00)02024-2.

Xu Z, Wang H. LTR_FINDER: an efficient tool for the prediction of full-length LTR retrotransposons. Nucleic Acids Res 2007;35:W265–8. https://doi.org/10.1093/nar/gkm286.

Ou S, Jiang N. LTR_FINDER_parallel: parallelization of LTR_FINDER enabling rapid identification of long terminal repeat retrotransposons. BioRxiv 2019:2–6.

# Usage without installation
If you would like to try Earl Grey, or prefer to use it in a browser, you can do this through [gitpod](https://gitpod.io). You can get 50 hours free per month and use Earl Grey within a preconfigured environment. Simply select this repository by pasting the repository URL, and the system will be automatically configured for you. You can then upload your genome of interest, and run Earl Grey as you would on the command line. 

<img width="1919" alt="Screenshot 2023-09-29 at 13 38 43" src="https://github.com/TobyBaril/EarlGrey/assets/46785187/7dd2f2de-3c13-4553-b13a-007fdd8d94d6">

# Recommended Installation with Conda or Mamba

Once Earl Grey v7.5.0 is available from the `bioconda` channel, install it with its required dependencies using:
```
# With conda
conda create -n earlgrey -c conda-forge -c bioconda earlgrey=7.5.0

# With mamba
mamba create -n earlgrey -c conda-forge -c bioconda earlgrey=7.5.0

# Then run
earlGrey

# first run will print instructions and generate configure_dfam40.sh in your current directory
# run that helper to download required Dfam 4.0 partitions via download_dfam.py
```

# Recommended Installation on ARM-based Mac Systems (M chips) Using Docker

It is possible to install x86-based Docker environments on M-chip Mac systems using Rosetta. The below form a guide that should work, but please reach out if you have any trouble!

Please first follow the Docker on Mac installation [instructions here](https://docs.docker.com/desktop/setup/install/mac-install/). Ensure you have installed Rosetta2, as this is required to get Earl Grey to behave as expected.

Next, we will create aliases to switch between arm and rosetta:

We want a simple way to activate the x86 architecture. We can do this by adding the following to `~/.zshrc`:
```
alias arm="env /usr/bin/arch -arm64 /bin/zsh --login"
alias intel="env /usr/bin/arch -x86_64 /bin/zsh --login"
```

Then close the terminal and open a new one.

To activate the intel/rosetta environment, run the following in a new terminal:
```
intel
```

Next, get the Docker installation and run in an interactive terminal following the instructions in the next section below. You will only need to pull the container once, then can use it for all your Earl Grey needs.

After this, you are ready to go! Just remember to activate the _intel_ terminal before starting the interactive container and running Earl Grey. 

# Docker Container 

A public Docker image is available without pre-downloaded Dfam partitions. Once
the v7.5.0 image is published, use
the versioned tag for reproducible analyses, or `latest-nodfam` to follow the
latest published release:

To run interactively, bind the host directory containing your genome to
`/data`. Replace `/path/to/your/data` with the absolute path to your existing
data directory:

```bash
docker run -it -v "/path/to/your/data:/data" \
  --entrypoint /bin/bash tobybaril/earlgrey:7.5.0-nodfam

# Inside the container, download the required Dfam 4.0 partitions:
download_dfam.py

# Run the analysis using files in the bound directory:
cd /data
earlGrey -g /data/GENOME.fasta -s mySpecies -o /data/ -t 8
exit
```

Outputs written to `/data` persist on the host, but the Dfam partitions are
stored in the container. See the [Docker instructions](Docker/README.md) for
reusing the configured container, direct runs, and optional local builds. For
Singularity, see the [Singularity instructions](Singularity/README.md).

