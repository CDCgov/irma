# IRMA Changelog

## [1.5.2]: TBD

### Fixes

- Consensus rewriting now honors the configured `MIN_TCC` instead of using the
  default depth threshold (usually 100).
- VCF output now includes called insertions and deletions at positions without a
  minority base. Records with multiple alternate alleles retain all indel depths
  and report error bounds in allele order. VCF export now applies `MIN_F` and
  `AUTO_F` consistently with the variants table. Consensus alleles no longer
  affect the automatic cutoff.

## [1.5.1]: 2026-12-09

### Fixes

- Fixes a pathological memory issue for non-segmented genomes (e.g., CoV) that could
  quadruple RAM usage.

## [1.5.0]: 2026-12-07

### Added

- Provided supplemental documentation for the updated phasing methods used to
  assign phase groups.
- Added the `--use-env-tmp` flag to use the `TMP` environment variable for the
  working directory. It sets `ALLOW_TMP=1` and takes precedence over all
  configuration files, including `-c`. Without the flag, `TMP` from the environment
  is ignored as in previous versions. If `TMP` is unset or empty, the flag
  falls back to the configured `TMP`.

### Changes

- Figures now default to SVG instead of PDF. See [IRMA-viz] for more details.
- IRMA-core pinned to v0.12.1. IRMA now uses the `phase` process to calculate
  and write variant phase distance matrices.
- LABEL pinned to v0.7.4

### Fixes

- Improves BLAT error handling for earlier aborting.
- Prevent empty partition edge cases.
- External configuration values (`-c`) are now always quoted before being
  applied, so unquoted values with spaces (e.g., `ALIGN_PROG=SAM BLAT`) are set
  correctly instead of being executed as commands.

## [1.4.0]: 2026-09-30

### Features

- IRMA now generates figures with [IRMA-viz]. Figure generation defaults can be
  overriden in the [TOML configuration file](./IRMA_RES/irma-viz-config.toml).
  In the next minor release we expect to change output from PDF to SVG as well
  as remove some little used plots.
- External configuration passing can now be semi-colon separated. Value checking
  is more exact.

### Changes

- Thanks to previous work with variant phasing and figure generation, R is no longer
  an IRMA dependency.
- Quality scores are now used to break plurality consensus ties.
- The `allAlleles` table now reports canonical total depths (AGTC + '-') for all
  alleles. Statistics for 'N' consensus alleles are not calculated nor are minor variant
  calculations considered for 'N' consensus sites to avoid confusion.

### Fixes

- Makes variant phase numbering deterministic by bumping to IRMA-core v0.11
- Removes many non-determinisms throughout reference editing, classification,
  and consensus callings.
- Fixes latent bugs for large read-gathering rounds and final reference passing.

### Removed

- Removes *internal* unused options for `call.pl` and cleans up calling
- Removes *experimental* feature `MIN_DROPOUT_EDGE_DEPTH`
- Removes *experimental* "slim" ubi8-micro Dockerfile

## [1.3.5]: 2026-07-06

### Changes

- Dockerfile provenance attestations are now included for container image
  artifacts. The deployment image is now based on Debian 13 (trixie).

### Fixes

- DPKG metadata is no longer incorrectly deleted for container images (bug
  exposed in v1.3.2)
- The FLU_AD module now matches FLU for ALLOW_TMP (crashes containers) and
  MIN_AMBIG in its defaults.

## [1.3.4]: 2026-06-05

### Changes

- macOS + Intel (in IRMA-core) now assumes AVX2 is available

### Fixes

- Fixes an error with FASTQ deduplication / inflation for when tabs are in FASTQ
  headers. In particular, this resolves issues related to FASTQ created under
  [ONT v26.01](https://software-docs.nanoporetech.com/output-specifications/26.01/read_formats/fastq/).

## [1.3.3]: 2026-05-14

### Fixes

- Regression fixed for zero alternative match data affecting post-processing
- Fix working directory path error for when image user isn't found

## [1.3.2]: 2026-03-27

### Changes

- IRMA-core pinned to v0.9.1 which integrates a new `phase` process to replace
  the relevant R/Perl scripts
- Dockerfile uses a hardened, rootless image (requires dhi.io login)

### Fixes

- `NO_SORT_REFS` is now only allowed for `ASSEM_REF` as intended.
- Disk check now properly evaluates if a `gz` file is used.
- Fixes warnings for sparse PE samples where the partitions were less than pairs
  of data

### Experimental

- Added `CORE` as an experimental option to `ASSEM_PROG`.

## [1.3.1]: 2025-09-26

### Fixes

- `LOCAL_PROCS_OVERRIDE` will now be sanitized if passed via an external config
- Some rows from the run_info log used spaces as a delimiter incorrectly.
- Fixes CIGARs in merged reads to reflect the actual hard-clipped bases.

### Changes

- Updated to IRMA-core v0.6.1: preprocess error messages are improved + CIGAR fix above.
- Updated to LABEL v0.7.2: Shogun is now natively compatible with Apple silicon.

## [1.3.0] : 2025-06

### Added

- Created a Dockerfile for building Linux x86_64 and aarch64 containers
- Added Github actions for generating containers and packaged binaries on release

### Changes

- IRMA has been relicensed under Apache 2. We have more clearly separated third
  party software that is distributed with IRMA under other licenses and
  conditions. See <IRMA_RES/third_party/MANIFEST.md> for more details.
- LABEL v0.7.0+ is now required to run IRMA.
- IRMA-core is now required to run IRMA and is packaged with it from now on.
  Certain read preprocessing and merging steps are now handled by IRMA-core.
- IRMA now provides automatic core detection for local execution mode.
  `SINGLE_LOCAL_PROC` can be still be used up to the available cores.
  `LOCAL_PROCS_OVERRIDE` can be set to pick any number of cores.
- Third-party binaries have been standardized to newer versions and generally
  support Linux, macOS on both aarch64 and x86_64. Use of LABEL classification
  on macOS still requires Rosetta.
- IRMA's updated, third-party SSW (v1.2.5M for modified) now provides soft
  clipping. This can slightly increase the size of intermediate data.
- Documentation has been updated for Github
- IRMA's QC_log.txt has been completely re-formatted and updated.

### Fixes

- IRMA no longer uses `which`, which could sometimes cause warnings in some
  environments.
- The previously pinned version of SSW had a bug that shifted quality scores in
  reverse-complemented reads that were also clipped by the alignment (<8%
  observed). The newest version fixes this bug and another rare alignment
  correctness error (<0.01%).

### Deprecations and Removals

- `DOUBLE_LOCAL_PROC` has been *removed* and will only issue a warning if set.
- `USE_IRMA_CORE` is *deprecated* and will be removed in a future version.

### New Known Issues

- Some users have noted H1 swine misclassification via BLAT (LABEL can be used
  as a workaround). We will address this with a reference seed update.
- Merged-pair BAM files do not show clipping information. We will add clipping
  information for merged-pair reads in a future release.

## v1.2.1 : 2024-10

### Fixes

- The S-gene only SC2 configuration now has consensus padding turned off. The module is not compatible with this feature.
- IRMA had reported reads passing only the length filter as the observed raw reads. This has been fixed.

## v1.2.0 : 2024-08

### Feature

- First-party support for RSV has been added and tested. See [acknowledgements](IRMA_RES/modules/RSV/ACKNOWLEDGEMENTS.md).

## v1.1.5 : 2024-04

### Fixes

- Fixes an edge case where merging the read-pair quality scores of an 'N' and '-' allele could cause BAM file creation to fail.
- Upon disk size check failure, IRMA now reports the path it is checking for its scratch disk space to allow for better debugging and configuration.
- At the read level, IRMA now converts ambiguous base calls to 'n' or 'N' so that it will be handled properly downstream.

## v1.1.4 : 2024-02

### Fixes

- Fixes a memory bottleneck for segmented modules (FLU) processing a large number of reads. Many thanks to T. Stark, K. Lacek, and M. Scotch for helping to diagnose the issue.

## v1.1.3 : 2023-11

### Fixes

- Fixes regression (fixed in v1.1.1 but reintroduced in v1.1.2) of the FASTQ header length issue for single-ended assemblies that can cause BAM files to not be written.

## v1.1.2 : 2023-10

### Fixes

- SRA format (with or without read side identifiers in the ID) now processes correctly without user FASTQ SEQNAME manipulation. IRMA still expects paired-end FASTQ files to be in split format and processes Illumina format as usual. Note: SRA read-side identifiers are order-based and their distribution may not be preserved between the original and SRA "standardized" sample.
- IRMA now correctly processes legacy Illumina format (FASTQ SEQNAME ends in '/1' and '/2') with respect to paired-end reads.
- IRMA no longer underlines FASTQ headers in the 'intermediate/4-ASSEMBLY-*/' sub-folder, which is sometimes used for submitting to SRA. Sorting is still by gene segment as needed and paired-end reads are still interleaved. The read set is also still adapter-trimmed as needed.

## v1.1.1 : 2023-09

### Config Changes

- Config file for "CoV-minion-long-reads" now uses `BLAT` instead of `SAM` for rough alignment during the read gathering phase. Results were similar in recent tests and performance is improved. If you need more sensitivity, use the "CoV-minion-sensitive" config file.

### Fixes

- Clarify semantic versioning standards established in v1.0.6 for program/module (minor) vs config file levels (patch)
- Single-ended assemblies no longer underscore spaces in the FASTQ SEQNAME as it can cause failures in SAM to BAM conversion due to excess length (aligners typically remove SEQNAME descriptions from the QNAME). The BAM specification limits the QNAME field to 254 bytes. If needed for paired-end, IRMA now truncates excess FASTQ header (SEQNAME) length.
- IRMA adds warning messages upon SAMTOOLS failure and for when FASTQ headers need to be truncated pre-emptively.
- The final BAM files were not being sorted and indexed as expected due to usage errors on Linux; this has been corrected.

## v1.1.0 : 2023-08

### Features

- Adds checked external configuration parsing using the `--external-config <FILE>` or `-c <FILE>` option. Example:

```bash
## Takes -c or --external-config at the beginning or end of the argument list
## Note that process substitution will not work with Docker!
./IRMA FLU ../flu-amd/tests/test2.fastq.gz S1 -c <(echo 'PARAM_FILE_AUTHOR="Wile E. Coyote"')
./IRMA FLU ../flu-amd/tests/test2.fastq.gz S1 --external-config config.sh
```

- Adds **opt-in** configuration `USE_IRMA_CORE` to run the *mergeSAMpairs* and *fastQ_converter* tasks more efficiently. This is currently most helpful for paired-end samples with a higher quantity of reads. The `irma-core_<OS>` binary must be in the *IRMA_RES/scripts* folder or in the `PATH`, otherwise the configuration will be turned back off. Example:

```bash
./IRMA FLU R1.tar.gz R2.tar.gz S1 -c <(echo 'USE_IRMA_CORE=1')
```

### Removed

- Deletes the obsolete defaults back-up file
- Removes superfluous configs in the defaults file and from loggers

### Fixes

- Removes an erroneous tab character from the line ends of the insertion tables. Can cause issues downstream when `ALIGN_AMENDED` is enabled (Thanks to K. Lacek).
- Fixed bug related to observed read-pair insertion discrepancies being ignored when calculating estimated insertion error.

## v1.0.6 : 2023-05

- When `ALLOW_TMP` is set but `TMP` is unset, adds an error and aborts to avoid writing to unintended directories.
- With IRMA v1.0.6 and beyond attempt we will attempt to follow *semantic versioning* (v Major.Minor.Patch) more closely:
  - **Major**: breaking changes to the CLI, output, configurations, and supported inputs
  - **Minor**: changes that break undocumented/unintended behaviors for generating data without altering format, adding new features, and changes in module or program configuration defaults
  - **Patch**: fix bugs, minor performance improvements, non-breaking updates to dependencies, log or error improvements, changes in config file defaults

## v1.0.5 : 2022-10

- Performs more efficient fuzzy adapter matching within IRMA for Illumina configurations.
- Provides a fix to actually allow turning off the default median read quality filter and instead use the average read quality filter as expected.  Configuration logs now correctly display USE_MEDIAN status.
- Adds more uniform and updated defaults to the CoV module configurations (thanks to K. Lacek).

## v1.0.4 : 2022-09

- Added new option "PACKAGED_FASTQ" (default on). One can now optionally turn off packaging together sorted assembly fastq as a "tar.gz" and instead gzip up each fastq separately.

## v1.0.3 : 2022-09 (thanks for contributions from K. Lacek & B. Rambo-Martin)

- Configuration tweaks for CoV
- Added S-gene ONLY configurations + references (v1.0.2p1; thanks to K. Lacek)
- Added unstable feature MIN_DROPOUT_EDGE_DEPTH (v1.0.2p1; off and may be removed, not recommended for regular use)
- Resolved a major memory issue with CoV assembly and Illumina paired-end read merging (v1.0.2p2)
- Added recombinant configurations + references for CoV (v1.0.2p3; thanks to K. Lacek)
- Updated samtools to v1.14 (Linux) that does not rely on ncurses
- Updated SSW to v0.1.5M (Linux+MacOS) and provided build script to repo fork: adds memory safety improvements
- Updated BLAT to v35 (Mac) and re-compiled for 64-bit

## v1.0.2 : 2021-03-11

- When available, left join HMM coordinates and alignment states from the coverage.a2m.txt file to the variants, allAlleles, insertions, and deletions table.  Many thanks to K. Lacek for assistance.

## v1.0.1 : 2021-03-03

- Refined amplicon dropout padding for greater accuracy; added plurality global alignment and coverge tables for A2M and padded data. Many thanks to K. Lacek for assistance.

## v1.0.0 : 2021-02-16 (many thanks for suggestions and feedback to T. Stark, K. Lacek, B. Rambo-Martin, C. Paden, and J. Tognarelli)

- Added SARS-CoV-2 to the experimental CoV module and performed optimization for MiSeq 2x150 PE reads.
- Added ENFORCE_CLIPPED_LENGTH to enforce minimum read length during QC post IRMA adapter trimmed Illumina PE reads.
- Added MIN_BLAT_MATCH to filter the BLAT matches during read gathering to the minimum length. Default progrm settings result in about 30bp even if set lower.
- Added MIN_CONS_SUPPORT to control total ambiguation ('N') of the amended consensus based on the plurality allele count.
- Added MIN_CONS_QUALITY to control total ambiguation ('N') of the amended consensus based on the plurality allele average quality.
- Added INS_T_DEPTH, the minimum insertion coverage depth, that allows insertion editing given INS_T (frequency minimum) isalso satisfied.
- Added DEL_T_DEPTH, the minimum deletion coverage depth, that allows deletion editing given DEL_T (frequency minimum) is also satisfied. The deletion must also be the plurality allele.
- Added more control for deletion editing (see DEL_TYPE)
- Added ALIGN_AMENDED option to do a global sequence of the amended consensus using the HMM profile.
- Added experimental support for minimap2 for the final assembly (ASSEM_PROG="MINIMAP2"). Helpful for long genomes + reads that Smith-Waterman can't handle so well. Split chains not yet supported.
- Added output directory (relative to working directory or absolute path) specification in the RUN argument.
- Updated version of GNU Parallel to 20200422 (more stable)
- Fixed bug with annotated (curly brackets) fastq, fuzzy adapter trimming in rare cases, and an issue affecting VCF file underreporting when AUTO_F=1 (variant tables remain correct).
- Fixed bug that could affect the performance and accuracy of BLAT alignment (though retroactively corrected in following rounds of read-gathering)
- Other bug fixes and stability improvements.

## v0.9.4 : 2019-12-04

- Heatmap defaults are now statically determined for consistency with later version of R (3.6+)

## v0.9.3 : 2019-09-12

- Increased local alignment end repair (read-gathering phase) from 7 to 9 bases (SAM/BLAT).

## v0.9.2 : 2019-09-06

- For direct RNA sequencing, always convert Uracil to Thymine to avoid unexpected side-effects
- Prevent whitespace in paths and inputs from crashing IRMA, improved error handling

## v0.9.1 : 2019-05-08

- Added the "FLU_AD" module, capable of assembling influenza C and D in addition to A and B
- Allow for more flexible LABEL module and SORT_GROUP specification; bug fixes

## v0.9.0 : 2019-03-20

- Added new options for "residual" and "secondary" assembly (currently on type and subtype level). Please read more.
- improved clean up code

## v0.8.4 : 2018-09-25

- Fixed Perl regex deprecation issue

## v0.8.3 : 2018-09-18

- Added variable "FUZZY_ADAPTER" (default ON) to trim library adapters with up to 1 mismatch

## v0.8.2 : 2018-07-09

- Simplified temporary directory randomization TOKEN to Perl only

## v0.8.1 : 2018-06-05

- Added variable "SILENCE_COMPLEX_INDELS" to silence reads with 4 or more indels within the final assembly

## v0.8.0 : 2018-03-23

- Adds new variable "GRID_PATH" for custom grid working directory

## v0.7.2 : 2018-03-23

- Fixes issues related to phase assignment, MATCH phase

## v0.7.1 : 2018-02-12

- IRMA can run in /tmp even if noexec set

## v0.7.0 : 2018-02-02

- Revised the EXPENR phase association measure to be more robust
- Added SNV phase assignment numbers to the variants files

## v0.6.8 : 2017-04-27

- Added disk space check based on fastq size to avoid running on a small disk
- Added fail-over from /tmp to the project directory

## v0.6.7 : 2017-04-14

- added parallelization for zipping files via pigz. If not compatible, defaults to gzip.
- updated the Ebola and CoV modules to use MERGE_SECONDARY=1

## v0.6.6 : 2017-04-13

- added "MERGE_SECONDARY" option, puts secondary data into the unmatched read pool for round 2. Recommended if lineage references are close, and for non-segmented viruses where co-infection is unlikely.
- added "GENE_GROUP" variable for customizable two-stage sorting with BLAT performing rough sorting during MATCH step and before the SORT step. Example: influenza "LABEL-trio" in the paper

## v0.6.5 : 2016-12-02

- added experimental configuration file "FLU-minion" for MinION R7/R9 chemistries
- fixed VCF bug that prevented correct VCF creation

## v0.6.4 : 2016-11-04

- added plurality consensus script to IRMA_RES/scripts folder to aid in new module creation

## v0.6.3 : 2016-08-12

- added failovers to local node computation when grid computation doesn't work

## v0.6.2 : 2016-06-01

- optimized indel calling algorithm for performance
- added flexible segment numbering option for module init.sh (see SEG_NUMBERS in configuration, and SORT_GROUPS in primary vs. secondary)
- added NO_SORT_REFS option for custom reference sorting into LABEL classes
- added experimental MERS CoV module
- changed NextTera adapter masking back to adapter clipping but without length penalization (see ADAPTER in configuration)
- fixed bug with flexible parameter file naming

## v0.6.1 : 2016-04-01

- added name + hashing to allow for multiple concurrent projects
- tweaked reference elongation algorithm
- changed ADAPTER clipping to masking

## v0.6.0 : 2016-03-09  (test release)

<!-- Versions -->

[1.5.2]: https://github.com/CDCgov/irma/compare/v1.5.1...v1.5.2
[1.5.1]: https://github.com/CDCgov/irma/compare/v1.5.0...v1.5.1
[1.5.0]: https://github.com/CDCgov/irma/compare/v1.4.0...v1.5.0
[1.4.0]: https://github.com/CDCgov/irma/compare/v1.3.5...v1.4.0
[1.3.5]: https://github.com/CDCgov/irma/compare/v1.3.4...v1.3.5
[1.3.4]: https://github.com/CDCgov/irma/compare/v1.3.3...v1.3.4
[1.3.3]: https://github.com/CDCgov/irma/compare/v1.3.2...v1.3.3
[1.3.2]: https://github.com/CDCgov/irma/compare/v1.3.1...v1.3.2
[1.3.1]: https://github.com/CDCgov/irma/compare/v1.3.0...v1.3.1
[1.3.0]: https://github.com/CDCgov/irma/compare/v1.2.1...v1.3.0

[IRMA-viz]: https://github.com/cdcgov/irma-viz
