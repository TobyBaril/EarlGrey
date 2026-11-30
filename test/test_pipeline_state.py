import os
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
STATE = ROOT / "scripts/run_state.sh"
MERGE = ROOT / "scripts/merge_selection.sh"


class RunStateTests(unittest.TestCase):
    def run_state(self, root, genome, checksum, *options):
        env = os.environ.copy()
        env.update(OUTDIR=str(root), species="sample", genome=str(genome),
                   checksumResume=checksum)
        return subprocess.run(
            ["bash", "-ec", 'source "$1"; shift; prepareRunState "$@"',
             "bash", str(STATE), *options],
            env=env, text=True, capture_output=True,
        )

    def test_options_and_legacy_runs_are_not_silently_reused(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            genome = root / "genome.fa"
            genome.write_text(">a\nACGT\n")
            output = root / "out"
            self.assertEqual(self.run_state(output, genome, "no", "no", "no").returncode, 0)
            self.assertEqual(self.run_state(output, genome, "no", "no", "no").returncode, 0)
            mismatch = self.run_state(output, genome, "no", "yes", "no")
            self.assertNotEqual(mismatch.returncode, 0)
            self.assertIn("fresh output directory", mismatch.stderr)
            self.assertEqual(self.run_state(output, genome, "no", "no", "no").returncode, 0)
            legacy = root / "legacy"
            legacy.mkdir()
            (legacy / "existing").write_text("data")
            result = self.run_state(legacy, genome, "no", "no", "no")
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("no options manifest", result.stderr)
            self.assertEqual((legacy / "existing").read_text(), "data")

    def test_changed_genome_preserves_previous_stages_and_prepares_new_input(self):
        source = (ROOT / "earlGrey").read_text()
        prep = source[source.index("prepGenome()\n"):source.index("# Subprocess getRepeatMaskerFasta")]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            genome = root / "genome.fa"
            genome.write_text(">chr\nAAAA\n")
            output = root / "out"
            self.assertEqual(self.run_state(output, genome, "yes", "settings").returncode, 0)
            env = os.environ.copy()
            env.update(OUTDIR=str(output), species="sample", genome=str(genome),
                       checksumResume="yes", SCRIPT_DIR=str(ROOT / "scripts"))
            first = subprocess.run(["bash", "-ec", f'source "{STATE}"\n' + prep + '\nprepGenome; cat "$genome"'],
                                   env=env, capture_output=True, text=True)
            self.assertEqual(first.returncode, 0, first.stderr)
            self.assertIn("AAAA", first.stdout)
            stage = output / "sample_Database"
            stage.mkdir()
            (stage / "result").write_text("old output")
            genome.write_text(">chr\nCCCC\n")
            changed = self.run_state(output, genome, "yes", "settings")
            self.assertEqual(changed.returncode, 0, changed.stderr)
            self.assertFalse(stage.exists())
            backups = list(output.glob(".earlGrey_previous.*"))
            self.assertEqual(len(backups), 1)
            self.assertEqual((backups[0] / "sample_Database/result").read_text(), "old output")
            second = subprocess.run(["bash", "-ec", f'source "{STATE}"\n' + prep + '\nprepGenome; cat "$genome"'],
                                    env=env, capture_output=True, text=True)
            self.assertEqual(second.returncode, 0, second.stderr)
            self.assertIn("CCCC", second.stdout)
            self.assertNotIn("AAAA", second.stdout)

    def test_enabling_checksum_after_unchecked_run_starts_fresh(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            genome = root / "genome.fa"
            genome.write_text(">a\nACGT\n")
            output = root / "out"
            self.assertEqual(self.run_state(output, genome, "no", "settings").returncode, 0)
            stage = output / "sample_Database"
            stage.mkdir()
            (stage / "result").write_text("old")
            self.assertEqual(self.run_state(output, genome, "yes", "settings").returncode, 0)
            self.assertFalse(stage.exists())
            self.assertEqual(len(list(output.glob(".earlGrey_previous.*"))), 1)

    def test_prepared_copy_ignores_stale_input_sidecars(self):
        for entrypoint in ("earlGrey", "earlGreyLibConstruct", "earlGreyAnnotationOnly"):
            with self.subTest(entrypoint=entrypoint), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                genome = root / "genome.fa"
                genome.write_text(">chr\nCCCC\n")
                Path(str(genome) + ".prep").write_text(">old\nAAAA\n")
                Path(str(genome) + ".dict").write_text("old\n")
                source = (ROOT / entrypoint).read_text()
                start = source.index("prepGenome()\n")
                end = source.index("# Subprocess ", start)
                prep = source[start:end]
                env = os.environ.copy()
                env.update(OUTDIR=str(root / "output"), genome=str(genome),
                           checksumResume="yes", SCRIPT_DIR=str(ROOT / "scripts"))
                result = subprocess.run(
                    ["bash", "-ec", f'source "{STATE}"\n' + prep + '\nprepGenome; cat "$genome"'],
                    env=env, text=True, capture_output=True,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("CCCC", result.stdout)
                self.assertNotIn("AAAA", result.stdout)


class MergeSelectionTests(unittest.TestCase):
    def test_loose_and_strict_selection_and_resume(self):
        for fail_loose in (False, True):
            with self.subTest(fail_loose=fail_loose), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                scripts = root / "scripts"
                scripts.mkdir()
                for name in ("rcMergeRepeatsLoose", "rcMergeRepeats"):
                    executable = scripts / name
                    executable.write_text(
                        "#!/bin/bash\n"
                        "while getopts f:s:u:q:t:b:m:e:d: opt; do\n"
                        '  case "$opt" in d) dir="$OPTARG";; m) margin="$OPTARG";; esac\n'
                        "done\n"
                        'printf "%s\\n" "$margin" >> "$TEST_ARGS"\n'
                        + ("exit 7\n" if fail_loose and name.endswith("Loose") else
                           'printf "chr\\tx\\tDNA\\t1\\t101\\t.\\t+\\t.\\tid=x\\n" > "$dir/sample.filteredRepeats.gff"\n'
                           'touch "$dir/sample.filteredRepeats.bed" "$dir/sample.filteredRepeats.summary"\n')
                    )
                    executable.chmod(0o755)
                env = os.environ.copy()
                env.update(OUTDIR=str(root), SCRIPT_DIR=str(scripts), species="sample",
                           genome="/tmp/genome.prep", ProcNum="4", dict="/tmp/dict",
                           margin="yes", helitron_gff="", TEST_ARGS=str(root / "args"))
                result = subprocess.run(
                    ["bash", "-ec", 'source "$1"; mergeRep; selectMergeDir; printf "%s\\n" "$mergeDir"',
                     "bash", str(MERGE)], env=env, text=True, capture_output=True,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                selected = root / "sample_mergedRepeats"
                if not fail_loose:
                    selected = selected / "looseMerge"
                self.assertEqual(result.stdout.strip().splitlines()[-1], str(selected))
                self.assertEqual((root / ".earlGrey_merge").read_text().strip(),
                                 "strict" if fail_loose else "loose")
                self.assertTrue(all(arg == "yes" for arg in (root / "args").read_text().splitlines()))
                self.assertIn("ID=X", (selected / "sample.filteredRepeats.beforeDivergence.gff").read_text())

    def test_both_merges_failing_does_not_publish_selection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            scripts = root / "scripts"
            scripts.mkdir()
            for name in ("rcMergeRepeatsLoose", "rcMergeRepeats"):
                executable = scripts / name
                executable.write_text("#!/bin/sh\nexit 1\n")
                executable.chmod(0o755)
            env = os.environ.copy()
            env.update(OUTDIR=str(root), SCRIPT_DIR=str(scripts), species="sample",
                       genome="/tmp/genome.prep", ProcNum="4", dict="/tmp/dict",
                       margin="no", helitron_gff="")
            result = subprocess.run(["bash", "-ec", 'source "$1"; mergeRep',
                                     "bash", str(MERGE)],
                                    env=env, text=True, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("strict merge also failed", result.stderr)
            self.assertFalse((root / ".earlGrey_merge").exists())


class LibraryTests(unittest.TestCase):
    def test_initial_and_final_libraries_survive_resume(self):
        for entrypoint in ("earlGrey", "earlGreyLibConstruct"):
            for use_species in (False, True):
                with self.subTest(entrypoint=entrypoint, use_species=use_species), \
                        tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    (root / "sample_RepeatMasker").mkdir()
                    (root / "sample_Curated_Library").mkdir()
                    custom = root / "custom.fa"
                    custom.write_text(">custom\nAAAA\n")
                    source = (ROOT / entrypoint).read_text()
                    initial = source[source.index("# Step 2 - initial annotation"):source.index("# Step 3 -")]
                    env = os.environ.copy()
                    env.update(OUTDIR=str(root), species="sample", startCust=str(custom),
                               RepSpec="taxon" if use_species else "", CAPTURE=str(root / "mask.fa"))
                    harness = """
sleep() { :; }
runningTea() { :; }
stageStamp() { :; }
stageStale() { return 1; }
getRepeatMaskerFasta() {
  RepSub="$OUTDIR/sample_Curated_Library/taxon.fa"
  printf '>curated\\nCCCC\\n' > "$RepSub"
}
firstMaskCustomLib() {
  cat "$RepSub" > "$CAPTURE"
  touch "$OUTDIR/sample_RepeatMasker/input.masked"
}
firstMask() { return 99; }
"""
                    for _ in range(2):
                        final = ""
                        if entrypoint == "earlGrey":
                            final_start = source.index("maskLibrary=$latestFile")
                            final_end = source.index("if [ ! -f ${OUTDIR}/${species}_RepeatMasker_Against_Custom_Library/", final_start)
                            final = source[final_start:final_end]
                            (root / "strained.fa").write_text(">denovo\nGGGG\n")
                            env["latestFile"] = str(root / "strained.fa")
                        result = subprocess.run(
                            ["bash", "-ec", harness + initial + final + '\nprintf "%s\\n" "$RepSub"'],
                            env=env, text=True, capture_output=True,
                        )
                        self.assertEqual(result.returncode, 0, result.stderr)
                        self.assertIn(">custom", (root / "mask.fa").read_text())
                        rep_sub = Path(result.stdout.strip().splitlines()[-1])
                        self.assertIn(">custom", rep_sub.read_text())
                        if use_species:
                            self.assertIn(">curated", rep_sub.read_text())
                        if entrypoint == "earlGrey":
                            combined = (root / "sample_Curated_Library/sample_combined_library.fasta").read_text()
                            self.assertIn(">denovo", combined)
                            self.assertIn(">custom", combined)
                            if use_species:
                                self.assertIn(">curated", combined)


class DownstreamMergeTests(unittest.TestCase):
    def test_selected_merge_and_library_are_used(self):
        for entrypoint in ("earlGrey", "earlGreyAnnotationOnly"):
            for strict in (False, True):
                with self.subTest(entrypoint=entrypoint, strict=strict), \
                        tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    species = "egtest" + root.name.replace("-", "")
                    scripts = root / "scripts"
                    scripts.mkdir()
                    pie = scripts / "autoPie.sh"
                    pie.write_text('#!/bin/bash\nprintf "%s\\n" "$@" > "$PIE_ARGS"\n')
                    pie.chmod(0o755)
                    merge = root / f"{species}_mergedRepeats"
                    if not strict:
                        merge = merge / "looseMerge"
                    merge.mkdir(parents=True)
                    (merge / f"{species}.filteredRepeats.bed").write_text("chr\t0\t101\n")
                    (merge / f"{species}.filteredRepeats.gff").write_text("chr\tx\tDNA\t1\t101\t.\t+\t.\tNAME=x\n")
                    (merge / f"{species}.filteredRepeats.beforeDivergence.gff").write_text("chr\tx\tDNA\t1\t101\t.\t+\t.\tNAME=x\n")
                    (merge / f"{species}.filteredRepeats.summary").write_text("summary\n")
                    (root / f"{species}_RepeatLandscape").mkdir()
                    (root / f"{species}_summaryFiles").mkdir()
                    library = root / "library.fa"
                    library.write_text(">x\nACGT\n")
                    source = (ROOT / entrypoint).read_text()
                    functions = source[source.index("charts()\n"):source.index("# Subprocess runningTea")]
                    env = os.environ.copy()
                    env.update(OUTDIR=str(root), SCRIPT_DIR=str(scripts), species=species,
                               genome="/tmp/genome.prep", genOrig="/tmp/genome", ProcNum="1",
                               mergeDir=str(merge), latestFile=str(library), maskLibrary=str(library),
                               RepSpec="taxon", startCust="", PIE_ARGS=str(root / "pie_args"),
                               DIV_ARGS=str(root / "div_args"))
                    harness = """
python() {
  printf '%s\\n' "$@" > "$DIV_ARGS"
  while [ "$#" -gt 0 ]; do
    case "$1" in -i) input="$2"; shift;; -o) output="$2"; shift;; esac
    shift
  done
  cp "$input" "$output"
}
Rscript() {
  touch "$OUTDIR/${species}_RepeatLandscape/plot.pdf"
  touch "$OUTDIR/${species}_RepeatLandscape/result_summary_table.tsv"
}
"""
                    result = subprocess.run(["bash", "-ec", harness + functions +
                                             "\ncharts; calcDivRL; sweepUp; calcDivRL"],
                                            env=env, text=True, capture_output=True)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    args = (root / "div_args").read_text().splitlines()
                    self.assertEqual(args[args.index("-i") + 1], str(merge / f"{species}.filteredRepeats.beforeDivergence.gff"))
                    self.assertEqual(args[args.index("-l") + 1], str(library))
                    self.assertIn(str(merge / f"{species}.filteredRepeats.summary"),
                                  (root / "pie_args").read_text().splitlines())
                    self.assertTrue((root / f"{species}_summaryFiles" / f"{species}.filteredRepeats.bed").exists())

    def test_softmask_uses_selected_merge(self):
        for entrypoint in ("earlGrey", "earlGreyAnnotationOnly"):
            with self.subTest(entrypoint=entrypoint), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = (ROOT / entrypoint).read_text()
                block = source[source.index("# Stage 8.5 Optional Softmask"):source.index("# Stage 9")]
                env = os.environ.copy()
                env.update(OUTDIR=str(root), species="sample", genome=str(root / "genome.prep"),
                           softMask="yes", mergeDir=str(root / "strict"), ARGS=str(root / "args"))
                harness = """
runningTea() { :; }
sleep() { :; }
gunzip() { :; }
gzip() { :; }
bedtools() { printf '%s\\n' "$@" > "$ARGS"; }
"""
                result = subprocess.run(["bash", "-ec", harness + block], env=env,
                                        text=True, capture_output=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                args = (root / "args").read_text().splitlines()
                self.assertEqual(args[args.index("-bed") + 1],
                                 str(root / "strict/sample.filteredRepeats.bed"))


if __name__ == "__main__":
    unittest.main()
