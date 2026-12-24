# Test plan

Index: [Levels](#levels) - [How to run](#how-to-run) - [Known limits](#known-limits) - [Follow-up issues](#follow-up-issues) - [Table: level and test of each script](#table-level-and-test-of-each-script)

Stephane Plaisance - VIB Nucleomics Core - 2026-12-23 v1.0 (#15), v1.1: level 3 of the FASTA Perl tools (#21), v1.2: level 3 of the circular genome Perl tools (#22), v1.3: level 3 of the small text shell tools (#23), v1.4: level 3 of the Python tools (#24), v1.5: level 3 of the GC and density shell tools (#25)

This plan says how each script of the repo is tested. One command, `tests/run_all.sh`, runs all the tests that exist now. The runner checks that each script has a row in the table at the end of this file.

## Levels

| Level | What it checks | Who gets it |
|---|---|---|
| 1. Syntax | `bash -n` and `shellcheck -S error` (.sh), `perl -c` (.pl), `py_compile` (.py), R `parse()` (.R, .r), `gawk -o-` (.awk), `gcc` or `g++ -fsyntax-only` (C, C++) | each script |
| 2. Usage text | `-h` prints the usage text, gives the exit code of the code, and makes no file. It runs in an empty temp folder. | only the scripts whose code stops at `-h` before any work (listed in `tests/run_all.sh`) |
| 3. Output on small data | The script runs on a few lines of lower case DNA. The output equals the expected files in `tests/data/`. | scripts with light tools. Done for the fixed issues (`tests/test_issue*.sh`). The other groups have a follow-up issue. |
| 4. Wrappers of large tools | Level 1, and level 2 where it applies. These scripts need big references, a GPU, a cluster or a download. | DeepVariant, GATK, STAR, funannotate, Slurm jobs, downloads, and so on |

The level in the table is the highest level that applies. "4 (1+2)" means: a wrapper, tested at level 1 and 2. "1+3 (planned)" means: level 3 has a follow-up issue.

## How to run

```
bash tests/run_all.sh                 # the Mac
bash -lc 'bash tests/run_all.sh'      # pacbio01: the login profile puts the tools on PATH
RUN_ALL_QUIET=1 bash tests/run_all.sh # print only FAIL, SKIP and the totals
RUN_ALL_DIR=/path/to/copy bash tests/run_all.sh   # levels 0 to 2 on another copy of the scripts
```

The runner prints PASS, FAIL or SKIP for each check, then the totals. It exits with 1 when a check FAILS. A missing tool or module (BioPerl, samtools, zlib) gives SKIP, not FAIL. Level 0 checks that each script is in the table below. Level 3 runs each `tests/test_issue*.sh` and adds its PASS, FAIL and SKIP lines to the totals.

Do not name a variable `SCRIPTS`: the login profile on pacbio01 sets it. Keep test sequences in lower case: the commit hook reads upper case DNA as keys.

## After a merge

1. About 10 minutes after a merge to main, run `bash tests/botthom_scan_check.sh` on the Mac.
   Exit 2 means the scan is not there yet. Run it again later.
   Exit 0 means the scan is clean.
2. Run the full suite on pacbio01 from a copy of main. Make the copy with `git archive`, in a new folder in `/tmp`. Run `bash -lc 'bash tests/run_all.sh'` in that folder.
   Expect 0 FAIL.
3. The owner removes the copy folders in `/tmp` on pacbio01. A hook blocks `rm` over ssh for the agent.

## Known limits

- `shellcheck -S error` skips the rules that `.botthom/verdicts.yaml` excuses for a file (false alarms, see the verdicts of #9). The skipped rules show in the check name.
- `fastq2metrics.awk` starts with the note line `NOT OK - TO BE CHECKED`. This is valid awk (it is a pattern), so the syntax check passes. The code has a test in `tests/test_issue4_no_shell.sh`, which removes the first line.
- `tests/botthom_p1_check.sh` is not a test of the runner. It needs docker over ssh. Only level 1 runs on it.
- `tests/botthom_scan_check.sh` is not a test of the runner. It reads the live Bot'Thom database over ssh (read-only). Only level 1 runs on it. Run it by hand after a merge: exit 0 means the scan of `origin/main` shows no open CRITICAL, HIGH or MEDIUM Finding.
- Level 2 leaves out `get_ENSembl_ref.sh` and `run_Hifiasm_meta.sh`: both check for tools before they read `-h`, so the result depends on the host. `download_Refseq_NR.sh`, `fastaSplit.pl`, `splitreads.sh`, the `run_quast*.sh` scripts and `run_whatshap_parallel.sh` do not handle `-h`.
- `tests/test_issue9_shellcheck.sh` prints a SKIP line for each SC2328 verdict when shellcheck is older than 0.10 (pacbio01 has 0.9.0, which does not know SC2328). The test probes the installed shellcheck with a sample first (issue #19).
- On pacbio01, the fix of issue #20 links `/usr/local/bin/bgzip` and `/usr/local/bin/tabix` to htslib 1.24 in `/opt/biotools/samtools/bin`. The test of issue #13 uses a stand-in `bgzip` only when `bgzip` does not run.
- `tests/test_issue21_fasta_tools.sh` runs each FASTA tool on an input file in the current folder, in a subfolder and on an absolute path. It also checks `-o`, the value 0 (`-b 0`, `-m 0`) and a break past the end (no output file left). It leaves out `fastastats.pl -x`. Bug found while writing it and still open: #32 (wrong N50 and N90 in `fastastats.pl`, `-x` filters on the N count). The output path bug (#33) is fixed.
- `tests/test_issue22_circ_tools.sh` turns one record for each run of `circ-perm.pl`: with two records that match, the first record sets the end of all the next records (#35). Its expected files for `addflancs2circ.pl` hold the correct flanks (fixed in #36), with a check of two records of different lengths, the short one first.
- `tests/test_issue23_text_tools.sh` leaves out two cases of `splitreads.sh` (#38): no argument (the script does not stop), and an input with no `_1` pair suffix (wrong chunk names). It gives SKIP for `revcomp_sequence.sh` when `bash` is older than 4. When `/bin/bash` is older than 4 (the Mac), it checks that the script stops with a message on stderr and exit code 1 (#39). On the Mac, `splitreads.sh` runs with `gsplit` as `split` and a `zcat` that runs `gzip -dc`. No host has the conda env `fastqsplitter`: a stand-in checks the command that `fastqsplit.sh` makes.
- `tests/test_issue24_python_tools.sh` gives SKIP for `find_Nregions.py` when python3 has no Biopython (the MacPorts python3 on the Mac). `find_Nregions.py` finds only upper case `N`: the test writes an upper case copy of its lower case FASTA file in a temp folder. It leaves out two cases of `nexus2phy.py` (#48): a taxon on the line of the closing `;` is dropped, and a file with no matrix gives a traceback.
- `tests/test_issue25_gc_density.sh` gives SKIP for the runs on small data when `bioawk`, `bedtools` or `gawk` is missing (the Mac). No host has `igvtools`: a stand-in writes its arguments, and the test checks the command that `gcpercent.sh` makes. It leaves out three defects (#50): the `.igv` files have no header row, `bed2density.sh` with a BED file of 3 columns exits 0 with an empty track, and `gcpercent.sh` with no `-i` stops before its message.
- `tests/test_issue26_filter_n_seq.sh` builds the 3 `filter_N_seq` programs from source in a temp folder (SKIP when `gcc`, `g++` or zlib is missing) and runs them and `filter_N_seq/bin/filter_N_seq.sh`. It does not run the binaries in `filter_N_seq/bin/`. The tool finds only upper case `N`: the test writes upper case copies of its lower case FASTA file and expected files. The shell script drops a record with no sequence and removes the input extension from the output names: it has its own expected file. It leaves out the defects of #52: with a missing input file, the C and C++ programs still make two empty output files, and the shell script writes its messages to stdout.
- Files that are not scripts: the headers `lib/kseq.h`, `filter_N_seq/lib/kseq.h`, `filter_N_seq/lib/kstring.h` (they build with the `.c` files), the binaries in `filter_N_seq/bin/`, the images, the Markdown files and the YAML files.

## Follow-up issues

One issue for each group of level 3. The parent is #15.

| Issue | Group |
|---|---|
| #21 (done: `test_issue21_fasta_tools.sh`) | FASTA Perl tools: `fasta2merge.pl`, `fastaCleanHeader.pl`, `fastaConsensusFilter.pl`, `fastaSplit.pl`, `fastabreak.pl`, `fastarotate.pl`, `fastastats.pl` |
| #22 (done: `test_issue22_circ_tools.sh`) | Circular genome Perl tools: `circ-perm.pl`, `addflancs2circ.pl` |
| #23 (done: `test_issue23_text_tools.sh`) | Small text shell tools: `tsv2md.sh`, `revcomp_sequence.sh`, `fastqsplit.sh`, `splitreads.sh` |
| #24 (done: `test_issue24_python_tools.sh`) | Python tools: `nexus2phy.py`, `find_Nregions.py` |
| #25 (done: `test_issue25_gc_density.sh`) | GC and density shell tools: `gcpercent.sh`, `bed2density.sh` |
| #26 (done: `test_issue26_filter_n_seq.sh`) | `filter_N_seq` (C, C++, shell) |

## Table: level and test of each script

| Script | Level | Test |
|---|---|---|
| `DownsampleBam_x.sh` | 4 (1+2) | syntax and `-h` |
| `Eukaryome_classify_ITS.sh` | 4 (1+2) | syntax and `-h` |
| `GATK_Variant_Analysis.sh` | 4 (1) | syntax |
| `S04_slurm_deepvariant_germline_l40.sh` | 4 (1) | syntax |
| `Unite_build_db.sh` | 4 (1) | syntax |
| `Unite_classify_ITS.sh` | 4 (1+2) | syntax and `-h` |
| `Unite_classify_ITS_bck.sh` | 4 (1+2) | syntax and `-h` |
| `VCF_to_PCA.R` | 1 | syntax |
| `addflancs2circ.pl` | 1+3 (done) | `test_issue22_circ_tools.sh`, syntax |
| `asm2cvg.sh` | 4 (1+2) | `test_issue9_shellcheck.sh`, syntax and `-h` |
| `asm2dotplot.sh` | 4 (1+2) | syntax and `-h` |
| `asm2mosaic.r` | 1 | syntax |
| `asm2mosaic_old.r` | 1 | syntax |
| `bcftoolsParallel.sh` | 4 (1+2) | `test_issue9_shellcheck.sh`, syntax and `-h` |
| `bed2density.sh` | 1+3 (done) | `test_issue25_gc_density.sh`, syntax |
| `blast_assembly2NT.sh` | 4 (1) | `test_issue9_shellcheck.sh`, syntax |
| `buildContrifugeDB.sh` | 4 (1) | syntax |
| `circ-perm.pl` | 1+3 (done) | `test_issue22_circ_tools.sh`, syntax |
| `cmpasm2vcf.sh` | 4 (1+2) | syntax and `-h` |
| `compare_all2all.sh` | 4 (1) | syntax |
| `consensusQualFilter.sh` | 1+3 (done) | `test_issue4_no_shell.sh`, syntax |
| `create_xenome-idx_all.sh` | 4 (1) | syntax |
| `download_Refseq_NR.sh` | 4 (1) | `test_issue9_shellcheck.sh`, syntax |
| `fasta2consensus.sh` | 4 (1+2) | syntax and `-h` |
| `fasta2merge.pl` | 1+2+3 (done) | `test_issue21_fasta_tools.sh`, syntax and `-h` |
| `fastaCleanHeader.pl` | 1+2+3 (done) | `test_issue13_no_shell_seqio.sh`, `test_issue21_fasta_tools.sh`, syntax and `-h` |
| `fastaConsensusFilter.pl` | 1+2+3 (done) | `test_issue21_fasta_tools.sh`, syntax and `-h` |
| `fastaSplit.pl` | 1+3 (done) | `test_issue4_no_shell.sh`, `test_issue21_fasta_tools.sh`, syntax |
| `fastabreak.pl` | 1+2+3 (done) | `test_issue21_fasta_tools.sh`, syntax and `-h` |
| `fastarotate.pl` | 1+2+3 (done) | `test_issue21_fasta_tools.sh`, syntax and `-h` |
| `fastastats.pl` | 1+2+3 (done) | `test_issue12_three_arg_open.sh`, `test_issue13_no_shell_seqio.sh`, `test_issue21_fasta_tools.sh`, syntax and `-h` |
| `fastp_benchmark.sh` | 4 (1) | syntax |
| `fastq2metrics.awk` | 1+3 (done) | `test_issue4_no_shell.sh`, syntax |
| `fastq2metrics.cpp` | 1 | syntax |
| `fastq2metrics60.cpp` | 1 | syntax |
| `fastq2motif.py` | 1 | syntax |
| `fastqsplit.sh` | 1+3 (done) | `test_issue23_text_tools.sh`, syntax |
| `filter_N_seq/bin/filter_N_seq.sh` | 1+3 (done) | `test_issue26_filter_n_seq.sh`, syntax |
| `filter_N_seq/filter_N_seq.c` | 1+3 (done) | `test_issue26_filter_n_seq.sh`, syntax |
| `filter_N_seq/filter_N_seq.cpp` | 1+3 (done) | `test_issue26_filter_n_seq.sh`, syntax |
| `filter_N_seq/filter_N_seq2.cpp` | 1+3 (done) | `test_issue26_filter_n_seq.sh`, syntax |
| `filter_pe_fastp_sequential.sh` | 4 (1) | syntax |
| `filtermappings.pl` | 1+3 (done) | `test_issue12_three_arg_open.sh`, syntax |
| `find_Nregions.py` | 1+3 (done) | `test_issue24_python_tools.sh`, syntax |
| `gcpercent.sh` | 1+2+3 (done) | `test_issue25_gc_density.sh`, syntax and `-h` |
| `genmap_mappability.sh` | 4 (1+2) | syntax and `-h` |
| `gepard_plot.sh` | 4 (1+2) | syntax and `-h` |
| `getCosmic.sh` | 4 (1) | syntax |
| `getCosmicVCF.sh` | 4 (1) | syntax |
| `get_ENSembl_ref.sh` | 4 (1) | `test_issue9_shellcheck.sh`, syntax |
| `gffRename.sh` | 1 | syntax |
| `gffRenameGM.pl` | 1 | syntax |
| `gtf2lengc/GTF_to_exons.R` | 1 | syntax |
| `gtf2lengc/longest_transcript_GC_percent.sh` | 1 | syntax |
| `joinFastqPair.pl` | 1+2+3 (done) | `test_issue12_three_arg_open.sh`, syntax and `-h` |
| `lendist.R` | 1+3 (done) | `test_issue4_no_shell.sh`, syntax |
| `logUsageGPU.sh` | 1 | syntax |
| `makeENSref.sh` | 4 (1+2) | `test_issue9_shellcheck.sh`, syntax and `-h` |
| `mappability.sh` | 4 (1+2) | syntax and `-h` |
| `mapped2fastx.sh` | 4 (1+2) | syntax and `-h` |
| `mappedlongreads.sh` | 4 (1+2) | syntax and `-h` |
| `mappedpairedreads.sh` | 4 (1+2) | syntax and `-h` |
| `mauve_reorder.sh` | 4 (1+2) | syntax and `-h` |
| `merge2multiVCF.sh` | 4 (1+2) | syntax and `-h` |
| `mummer_biplot.sh` | 4 (1+2) | syntax and `-h` |
| `nexus2phy.py` | 1+3 (done) | `test_issue24_python_tools.sh`, syntax |
| `pafCoordsDotPlotly_SP.R` | 1 | syntax |
| `pafCoordsDotPlotly_dplyr.R` | 1 | syntax |
| `phylip-tree_to_COR.R` | 1 | syntax |
| `plot_read_metrics.R` | 1 | syntax |
| `pool2_calculator.py` | 1 | syntax |
| `prep_HiFi-MAG-Pipeline.sh` | 4 (1) | syntax |
| `prepare_eukaryome_qiime.sh` | 4 (1) | syntax |
| `replace_quality_scores_gt.cpp` | 1 | syntax |
| `revcomp_sequence.sh` | 1+3 (done) | `test_issue23_text_tools.sh`, syntax |
| `run_Deepvariant.sh` | 4 (1+2) | syntax and `-h` |
| `run_GLnexus.sh` | 4 (1+2) | syntax and `-h` |
| `run_Hap_py.sh` | 4 (1+2) | syntax and `-h` |
| `run_Hifiasm_meta.sh` | 4 (1) | syntax |
| `run_StarAlign2pass.sh` | 4 (1) | syntax |
| `run_StarBuildRef.sh` | 4 (1+2) | syntax and `-h` |
| `run_assemblytics.sh` | 4 (1+2) | syntax and `-h` |
| `run_chopchop.sh` | 4 (1) | syntax |
| `run_clumpify.sh` | 4 (1+2) | syntax and `-h` |
| `run_freebayes.sh` | 4 (1+2) | syntax and `-h` |
| `run_funAnnotate.sh` | 4 (1+2) | syntax and `-h` |
| `run_hostile_hs_decontamination.sh` | 4 (1) | syntax |
| `run_mm2PMDeepvariant.sh` | 4 (1+2) | `test_issue9_shellcheck.sh`, syntax and `-h` |
| `run_ngmerge.sh` | 4 (1) | syntax |
| `run_quast.sh` | 4 (1) | syntax |
| `run_quast_nogenepred.sh` | 4 (1) | syntax |
| `run_whatshap_parallel.sh` | 4 (1) | syntax |
| `splitreads.sh` | 1+3 (done) | `test_issue23_text_tools.sh`, syntax |
| `tests/botthom_p1_check.sh` | 1 | this is a test (level 1 on the file itself) |
| `tests/botthom_scan_check.sh` | 1 | this is a test (level 1 on the file itself) |
| `tests/test_issue12_three_arg_open.sh` | 1 | this is a test (level 1 on the file itself) |
| `tests/test_issue13_no_shell_seqio.sh` | 1 | this is a test (level 1 on the file itself) |
| `tests/test_issue21_fasta_tools.sh` | 1 | this is a test (level 1 on the file itself) |
| `tests/test_issue4_no_shell.sh` | 1 | this is a test (level 1 on the file itself) |
| `tests/test_issue9_shellcheck.sh` | 1 | this is a test (level 1 on the file itself) |
| `tsv2md.sh` | 1+2+3 (done) | `test_issue23_text_tools.sh`, syntax and `-h` |
| `varscan2mpileup2cns.sh` | 4 (1+2) | syntax and `-h` |
| `varscan2mpileup2somatic.sh` | 4 (1+2) | syntax and `-h` |
| `varscan2mpileup2trio.sh` | 4 (1+2) | syntax and `-h` |
| `vcf2binary.pl` | 1+2+3 (done) | `test_issue12_three_arg_open.sh`, syntax and `-h` |
| `vcf2index.sh` | 4 (1) | syntax |
