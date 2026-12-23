## v2.0.0

SingleM v2 integrates weebill k-mer profiling of known genomes with marker-based profiling of novel lineages. Upgrading users should note these breaking changes, detailed below:

* `pipe` on reads now runs weebill (`weebill >=0.4.0` must be installed) and needs a metapackage that bundles a weebill database, such as the new default S7.5.1-R232 (metapackage format v7). Pass `--no-weebill` to profile with the markers alone.
* Short reads are no longer searched with DIAMOND in frameshift mode, which makes `pipe` and `renew` considerably faster on them. Give long reads (e.g. Nanopore, PacBio) with the new `--long-reads`; reads that look long are treated as such with a warning. Frameshift repair is on by default for long reads and genomes (`--no-repair-frameshifts` to disable).
* Archive OTU tables are written at version 6. Code that parses their JSON directly needs updating.
* The ANNOY, SCANN and nmslib sequence search methods are removed.
* New dependencies: weebill >=0.4.0, duckdb, scipy, zstandard and zenodo_backpack >=0.5.0. DIAMOND >=2.2.9 is now required.

### Added

* `pipe`: Add `--long-reads`, for long reads e.g. Nanopore or PacBio HiFi. These are searched with DIAMOND in frameshift mode (`--frameshift 15`) in both the prefilter and the taxonomy assignment, and their frameshifts are repaired. Short reads given with `-1`/`--forward` are no longer searched in frameshift mode. Reads given with `-1` and no `-2` whose first 5 reads have a mean length >500 bp, and `--sra-files` whose first 5 spots are unpaired reads of that length, are treated as long reads with a warning. Genome input is still searched in frameshift mode. `renew` gains `--long-reads` too, and detects long reads from those in the input archive OTU table in the same way.
* `lyrebird pipe`: Run weebill by default when the metapackage bundles a weebill database and the input is reads, profiling known phage at their weebill coverage and condensing only the marker coverage they do not explain as novel phage (as `lyrebird condense --weebill-residual`). Weebill genomes are mapped to taxonomy by file name, matched to the genome IDs in the metapackage's read names. A metapackage bundling no weebill database gives the marker-only profile with a warning, rather than the error `singlem pipe` raises. Add `--no-weebill` to skip it.
* `lyrebird condense`: Add `--weebill-profile` and `--weebill-residual`, which profile phage from a weebill k-mer profile as well as the markers. Known phage are reported at their weebill coverage, the marker coverage they explain is removed, and only the remainder is condensed as novel phage, at genus level or above. Unlike the joint mode, this needs no estimate of total community coverage, which phage, lacking universal markers, cannot give. `--weebill-residual-ceiling` controls how much excess coverage on a known phage's marker (e.g. a gene shared with an unknown phage) is tolerated before it counts as novel. Without `--weebill-residual`, phage that weebill detects but the markers missed are added to the marker-based profile.
* `pipe`/`condense` add joint SingleM + weebill taxonomic profiling. With `--weebill-profile`, `condense` uses the same defaults as `pipe` (`--joint --alpha 1 --joint-pin-weebill-species --joint-novel-budget`). Joint profiling allocates each taxon's coverage once per marker. Use `--no-joint` for standard EM with weebill-only species injection, or `--allow-eff-cov --fit-alpha` to accept and calibrate uncorrected weebill coverages. Both `singlem condense` and `lyrebird condense` require `True_cov` from `weebill -u` unless `--allow-eff-cov` is set. `pipe`/`renew` run weebill automatically whenever the metapackage bundles a weebill database; disable with `--no-weebill`. Add `--output-weebill-sketch`/`renew --input-weebill-sketch` to save/reuse a weebill read sketch without keeping the raw reads. Metapackage format bumped to v7 to bundle a two-stage weebill database (`metapackage --weebill-db`/`--weebill-c`).
* Archive OTU tables version 6 also add a `read_unaligned_sequence_variants` field. `read_unaligned_sequences` now holds each read as modified by frameshift repair, and this field records the modifications as VCF-style `[POS, REF, ALT]` variants, so that the read as sequenced can be recreated. Extended (`--output-extras`) OTU tables gain the same column, written as `POS:REF>ALT`. With `--context-window`, the shortening of the read to the region around the hit is not recorded as a variant.
* `pipe`: Add frameshift repair, on by default for long reads and genomes (i.e. when DIAMOND is run in frameshift mode), which uses the frameshifts DIAMOND reports during the prefilter to restore the reading frame of each read before it is aligned to the HMM, so reads carrying single base indels still yield a window. Substantially improves window recovery on Nanopore data, where indels rather than substitutions are the dominant error. Where a repaired deletion leaves a base of unknown identity, it is taken from the most abundant window within `--max-frameshift-repair-divergence` mismatches. When processing one chunk of a dataset with `--read-chunk-number`, these bases are left ambiguous so that the chunks combine into the result the whole dataset would have given; resolve them when combining chunks with `summarise --resolve-ambiguous-windows`. Disable with `--no-repair-frameshifts`.
* `summarise`: Add `--resolve-ambiguous-windows` (and `--max-frameshift-repair-divergence`), which resolves those bases while archive OTU tables are combined, where every chunk is present. Use it when combining the chunks of a dataset processed with `pipe --read-chunk-size`. A window resolved to one already present takes that window's taxonomic assignment, as it would have had the whole dataset been processed at once.
* Add `prefilter-pad` mode (expert), which creates a prefilter FASTA with each on-target sequence padded to a fixed length with the window in a consistent position.
* `supplement`: When the input metapackage bundles a weebill database, add the new genomes to it (using `weebill db-add`, which needs weebill >=0.4.0), so that they appear in the joint profile. Only genomes that contribute a marker sequence are added. `--no-weebill` drops the database instead, and `--weebill-db-base`/`--weebill-c` add one to a metapackage that has none.
* weebill genomes are matched to metapackage taxonomy by genome key, i.e. the versioned GCA_/GCF_ accession if there is one, else the FASTA file name with its extension(s) removed, so that genomes added with `supplement`, and compressed Lyrebird genomes, are matched. The coverages of several genomes of one species are summed, and weebill genomes that cannot be matched are warned about. v7 metapackages store a `genome_taxonomy` table so this lookup is fast; `extras/add_genome_taxonomy_table.py` adds it to an existing metapackage.
* `summarise`: Add `--output-cami-iii-gtdb-profile`, which converts a taxonomic profile into the [CAMI III GTDB taxonomic profiling format](https://cami-challenge.org/file-formats/#taxonomic-profiling), for benchmarking against other profilers with e.g. OPAL. Requires `--input-taxonomic-profiles`.

### Changed

* `pipe`/`renew`: Run DIAMOND with `--masking 0` in the prefilter and taxonomy assignment, which roughly halves the time it takes with little effect on what is found. It can be turned back on by giving `--masking` in the DIAMOND performance parameters.
* `pipe`/`renew`: Append `-b 0.02` to the DIAMOND taxonomy assignment performance parameters, which avoids DIAMOND issue #1008. A value given with `--diamond-taxonomy-assignment-performance-parameters` is used as is.
* `pipe`: Decompress gzip input outside of DIAMOND during the prefilter, since DIAMOND's own gzip reading is slow (a 20M read FASTQ.gz file took 219s to prefilter, 92s when decompressed outside of DIAMOND).
* `pipe`: Read each sample's full read sequences from the prefilter once, rather than once per package, which matters for long reads.
* `pipe`: Remove an unconditional 5 second sleep.
* `renew`: Scan SQLite read name stores (metapackage format <v7) sequentially when looking up more than 2,000 read names, rather than one random read per name. `renew` of SRR1926147 against S5.4 went from 680s to 169s.
* Default metapackage updated to S7.5.1-R232, which bundles a weebill database for joint SingleM + weebill profiling (metapackage format v7).
* Lyrebird database updated to v0.4.0, which bundles a weebill database for profiling known phage. Its markers and taxonomy are unchanged from v0.3.1.
* `pipe`: Speed up the steps after the DIAMOND prefilter, which each did work in proportion to the number of packages times the number of prefilter hits. The prefilter hits are now split by package once, rather than every package's read extraction re-reading all of them, and each sample's full read sequences are read once rather than once per package. On a 4M read pair metagenome with the Lyrebird metapackage, read extraction went from 2m47s to 42s and the step after taxonomic assignment from 2m57s to 6s. Output is unchanged.
* `pipe`: With more than one thread, run the DIAMOND prefilter on two read files (e.g. the forward and reverse reads, or two samples) at a time, since a single DIAMOND process leaves many of its threads idle against the small prefilter database. On two single-ended 4M read samples with the Lyrebird metapackage, this took the prefilter from 4m51s to 3m04s.
* `pipe`: Raise an error if a taxonomic profile is requested and the metapackage bundles no weebill database, unless `--no-weebill` is given.
* Archive OTU tables are now written at version 6, which stores the OTUs column-wise, stores fields that are constant across every OTU once rather than per OTU, and dereplicates read sequences into a shared list. Versions 1-4 are still read, and `ArchiveOtuTable` presents the same list of rows whichever version it read, but code that parses the JSON itself rather than going through `ArchiveOtuTable` needs updating - see the Archive OTU table entry in the glossary for the layout.
* `pipe`: `--read-chunk-number` is incompatible with running weebill, which would profile the whole of the reads rather than the chunk. Pass `--no-weebill`.
* `summarise`: `--collapse-to-sample-name` and `--collapse-paired-with-unpaired-archive-otu-table` now combine archive OTU tables of different versions, rather than rejecting them. The output takes the newest version's fields, and OTUs from an older archive have no value for the fields that version lacked. Previously an archive made before this release could not be combined with one made after it.
* `pipe`: Deduplicate identical read windows before sending them to the DIAMOND blastx fallback, cutting DIAMOND calls in proportion to sample redundancy.
* deps: Require DIAMOND >=2.2.9 (fixes issues with earlier versions).
* deps: Add weebill >=0.4.0 (k-mer profiling), duckdb (the v7 metapackage read name store), scipy and osqp (`--joint` deconvolution) and zstandard, and require zenodo_backpack >=0.5.0 (to download `.tar.zst` metapackages).
* deps: Work with polars 2.0, which removed `DataFrame.pivot(columns=)` and `GroupBy.count()` used by `summarise`, `condense` and `supplement`.
* `singlem` and `lyrebird` now restart themselves with `PYTHONHASHSEED=0` when it is not already set, so that output does not vary between runs of the same input. A seed set by the user is kept.
* `update_metapackage`: Migrate the Snakefile fully to pixi environments, removing the old per-rule conda envs.
* `update_metapackage`: Build a weebill database from `gtdb_genome_reps` and bundle it in the metapackage.

### Removed

* `pipe`: Remove the `annoy`, `scann`, `annoy_then_diamond`, `scann_then_diamond` and `scann_naive_then_diamond` assignment methods.
* `makedb`/`query`: Remove the `annoy`, `scann`, `scann-naive` and `nmslib` sequence database methods, and `makedb --num-annoy-nucleotide-trees`/`--num-annoy-protein-trees`. `smafa-naive` remains the default.

### Fixed

* `condense` (when not `--joint`, e.g. `pipe --no-weebill`, genome input, `renew` without a weebill sketch, and `lyrebird`): Fix the `--min-taxon-coverage` test counting a taxon's deeper descendants more than once, so that taxa above genus whose total coverage was below the threshold were kept rather than having their coverage moved up to their ancestor.
* `pipe`: Fix both reads of a pair being counted when each was detected for the same marker, which happened when the reference sequences of the prefilter database were not named `<marker>~<id>` (e.g. some custom packages), since the two mates then carried different suffixes. Thanks @SNH-star (#336).
* `summarise --cluster`: Fix the default clustering divergence being 1 mismatch rather than the intended 2. The default `--cluster-id` (58/60, i.e. 96.67%) was converted to a number of mismatches with floating point error ((1 - 58/60) * 60 = 1.9999...) and then rounded down to 1. It is now 2, matching species-level divergence elsewhere in SingleM, so `summarise --cluster` output with default settings will have fewer, larger clusters than before. Thanks @AroneyS (#335).
* `data` (and `lyrebird data`): Download the metapackage version this release was built for, rather than the newest one on Zenodo. Previously, once a newer metapackage was uploaded to Zenodo ahead of a SingleM release, `singlem data` in the installed release downloaded a metapackage it could not use. Thanks @anw54 for reporting #337.
* `pipe`: Fix the `nucleotides_aligned` of an archive OTU table being ordered independently of `read_names` and `read_unaligned_sequences`, which were sorted by read name while it was not. The two orders only differ when the reads of one OTU do not all have the same aligned length, which takes an insert column inside the window's span that is a gap in some of them, so this was rarely visible - but `renew` reads the three as parallel.
* `condense`: Fix `condense.py` assuming a bacteria/archaea metapackage, so it now works with eukaryote and other non-standard (e.g. plastid marker) SingleM packages. Thanks @Andyargueasae (#272).
* `condense`: Fix a `ZeroDivisionError` when calculating the trimmed mean for a taxon whose domain has no genes listed.
* `pipe`: Fix a deadlock where DIAMOND failure left background chunking/decompression processes blocked writing to a FIFO nobody was reading. Streaming processes now run in their own process group, and the whole group is killed on any exception.
* `pipe`: Use `awk` rather than `tail`/`head` for read chunking, avoiding a hang when the last chunk is shorter than the requested chunk size.
* `pipe`/`query`/`appraise`: Open SingleM sequence databases (`.sdb`) read-only and immutable, so SQLite takes no file locks. This should fix `sqlite3.OperationalError: disk I/O error` on HPC filesystems where locking does not work, such as some Lustre and BeeGFS mounts on cluster compute nodes (#293).
* `pipe`/`query`: Fix multiple threads sharing one database connection when looking up hits with smafa-naive, which is not thread-safe. Each thread now uses its own connection.
* `query`/`makedb`: Fix `--threads` being read as a string, which made `query --threads N` crash for any N.

## v0.21.4

* `pipe`: Avoid a potential deadlock during DIAMOND prefiltering of large metagenomes by safely capturing DIAMOND's stderr output.
* `pipe`: Improve compatibility with recent DIAMOND versions by building temporary prefilter databases from a FASTA file rather than stdin.
* `pipe`: Report a clearer error when malformed DIAMOND output may indicate corrupted FASTA/FASTQ input. Thanks @CarloCroci for reporting #301.
* `pipe`: Correct the OTU count and percentage logged when DIAMOND is used as a fallback after smafa taxonomic assignment.

## v0.21.3

* Fix PyPI dependency list by generating `admin/requirements.txt` in CI before the wheel build; previous releases shipped without dependencies because the generated file was never committed to release tags.

## v0.21.2

* Fix PyPI dependency list structurally, and include bird_tool_utils.

## v0.21.1

* Fix PyPI dependency list

## v0.21.0

* Default metapackage updated to GTDB R232 (S6.5.0-R232)
* `pipe`: Substantially improved logging, including progress bars for prefilter, hmmsearch and DIAMOND assignment steps. Thanks @thepatientwait.
* `pipe`: Parallelised DIAMOND taxonomic assignment for faster runs. Thanks @thepatientwait.
* `pipe`: Add optional `--context-window` if the entire query sequence is too large for output size.
* `pipe`: Add zstd input support in places, including with `--read-chunk-size`/`--read-chunk-num` and `prokaryotic_fraction`
* `pipe`: Restore v0.19.0 orfm+mux pipeline for genome input, restoring performance lost in v0.20
* `pipe`: Use DIAMOND `--frameshift` when assigning taxonomy
* `pipe`: `--sra-files`: Numerous fixes and refinements to chunked SRA extraction, including detection of `kingfisher` failures and stripping of `.sra` suffix from sample names
* `pipe`/`renew`: Bugfix for missing sequences with Lyrebird
* `supplement`: Add `--output-matched-faa` to output matched protein sequences, with marker name included in sequence IDs
* `renew`: Accept zipped gzip archive OTU tables as input
* `lyrebird`: Add `extras/lyrebird_metapackage_creation` snakemake workflow for building Lyrebird metapackages from scratch
* `data`: Report DOI when database download or acquisition fails
* Switch internal data handling from pandas to polars
* Updated citation for `prokaryotic_fraction`
* docs: Improved GlobDB documentation (#267)
* Add `AGENTS.md` and `SKILL.md` to assist agentic coding tools
* Assorted bug fixes, test improvements, and documentation updates

Thanks @thepatientwait, @rzhao-2, @AroneyS, @EisenRa and others for contributions and testing, and thanks to @MCeciC (#269) and @magicprotoss (#267) for raising issues.

## v0.20.3

Minor bugfix release. Rare sequences tripped a bug in `pipe` mode.

Thanks to @asuq for reporting #265.

## v0.20.0 / 0.20.1 / 0.20.2

Major new function - Long-read input support (Nanopore >= R10.4.1 or PacBio HiFi recommended), thanks to @thepatientwait.

* Lyrebird database updated to v0.3.1, improving exclusion of off-target (non-phage) sequences
* `microbial_fraction` subcommand renamed to `prokaryotic_fraction` (old name retained as synonym)
* More flexible options for specifying genome input in `pipe` mode
* `appriase` mode: Add `--stream-inputs`
* [GlobDB R226 metapackage](https://fileshare.lisc.univie.ac.at/globdb/globdb_r226/taxonomic_profiling/globdb_r226_SingleM_metapackage.tar.gz) released

Thanks to @AroneyS, @rzhao-2, @EisenRa, @thepatientwait, @dspeth, @Anna-MarieSeelen, @luigallucci, @ilnamkang and others for contributions and testing.

## v0.19.0
Major new function - profiling of Caudoviricetes (aka "Caudovirales") phage communities (Lyrebird), thanks to @rzhao-2.

![Lyrebird](https://raw.githubusercontent.com/wwood/singlem/refs/tags/v0.19.0/docs/_include/lyrebird_resized.png?raw=1)

Other changes:
* Update default metapackage to GTDB R226
* admin: Use pixi instead of conda
* Use of diamond v2.1.10 specifically, to avoid segfault issues with diamond v2.1.11
* Clarify non-standard metapackage usage (#220)
* doc: Improve summarise --cluster (#210)

Thanks @rzhao-2 @AroneyS @ilnamkang Phil Hugenholtz @pchaumeil @zackhenny @thepatientwait

## v0.18.3
A small patch release

* `summarise`: Fix a regression
* docs: Minor fixes

## v0.18.1
A small patch release.

* Updates to singlem `supplement` and other modes for polars >1.0
* Pin dependencies to help future proof singlem

## v0.18.0
Combined changelog for v0.17.0 and 0.18.0

* Use of GTDB R220 reference metapackage by default
* `pipe`/`condense`: Improve algorithm by delaying some filtering steps, leading to more accurate taxonomic profiles
* `pipe`: update to [smafa](https://github.com/wwood/smafa) v0.8.0 for substantial speed improvement
* `microbial_fraction`: Remove `%` from column data and add average genome size estimation
* `supplement`: Change command line options in backwards incompatible way, clarifying their meaning
* `summarise`: Add `--output-taxonomic-profile-with-extras` output to add relative abundance etc. to taxonomic profiles
* `summarise`: Add `--output-species-by-site-relative-abundance-prefix` to create taxon-level specific relative abundances from taxonomic profiles
* `summarise`: Add `--output-taxonomic-level-coverage` to show how much coverage and number of taxa assigned to each level
* `pipe`: Faster processing when many genome fasta files are input
* `seqs`: Prioritise high-info HMM positions.
* dist: Fix singularity container
* assorted bug and documentation fixes

Thanks @AroneyS @EisenRa @jakobnissen @rzhao-2 @rrohwer @shaze @ellyyuyang @VadimDu @adityabandla @luispedro, and anonymous reviewers, among others.

The `microbial_fraction` mode now has its own citation - https://www.biorxiv.org/content/10.1101/2024.05.16.594470v1

## v0.16.0
This version tweaks the method which assign taxonomy to OTUs (increasing the species-level threshold) and the method which summarises the OTUs to create a final taxonomic profile (very low abundance lineages are given lower taxonomic resolution, rather than ignored completely). This improves the rate over "overclassification" i.e. when novel species are classified wrongly to the species level, and improves the `read_fraction` (now called `microbial_fraction`) estimates in complex / shallowly sequenced metagenomes.

We suggest recomputing community profiles using `renew` or `pipe` modes.

* pipe/renew: Change default species-level assignment from 3bp or closer, to 2bp or closer.
* pipe/renew/condense: Assign sub-min-taxon-coverage higher.
* read_fraction mode renamed to microbial_fraction

Thanks to Yu Yang, Caitlin Singleton, @MadsAlbertsen @EisenRa @BigDataBiology

## v0.15.1
Mostly minor bugfixes

* pipe: extract: Apply --evalue to hmmsearch thresholding.
* Fix for appraise --plot
* pipe: Dedup hmmsearch results during diamond package assignment.
* pipe/renew/condense: Prevent no_assign_taxonomy and taxonomic profile output.

Thanks @kalonji08 @AroneyS @harmonydouwes

## v0.15.0
* Genomes that encode proteins with translation table 4 are now supported. This
  works by assuming all genomes have translation table 4, since regular sequence
  similarity search excludes inappropriately translated sequences from genomes
  which use table 11 (the standard bacterial table). Thanks to Dr. Andy Leu for
  useful test cases. NOTE: The `renew` mode is not sufficient for detecting
  these lineages, `pipe` must be run again from scratch.
* new_package_creation (beta): A snakemake pipeline included in the `extras`
  directory used to create new SingleM metapackages from scratch. In
  development. Thanks for @harmonydouwes @tvtv195 @JemmaSun for testing.
* Version S3.2.1 of the default metapackage released, which includes updated
  genome sizes for GTDB genomes (for use with `read_fraction`), now corrected
  based on CheckM v2 estimates of completeness and contamination. Thanks to
  @EisenRa for collaboration.
* `seqs`: Output the best window position to STDOUT.
* Other assorted bug fixes and documentation updates.

## v0.14.0
This release is a huge step forward for the SingleM software, comprising >750 git commits and several years work (particularly from @AroneyS and @EisenRa and @rzhao-2) since v0.13.2. 

There are so many changes that generating a CHANGELOG would take too long.

This release is equivalent to 1.0.0beta8, and is intended as a pre-release for version 1.0.0, but using a standard version number allows for a more streamlined release process.

## v0.10.0 to v0.13.2
(undocumented)

 ## v0.9.0
* Appraise can now generate 'appraisal plots'
* Use of smafa / SQLite rather than BLAST+ / VSEARCH for 'query' and clustering. SingleM
  databases (.sdb) will need to be regenerated.
* SingleM databases can now be queried via taxonomy or sample name
* Overhaul of command line help messages
* Appraise can now appraise assemblies as well as genomes
* Various bug fixes and enhancements

## v0.8.2
* Fix for installation through PyPI.

## v0.8.1
* Fix bug in singlem query where some results were omitted.
* Detect when max_target_seqs has been reached in singlem query.

## v0.8.0
* Overhauled makedb/query. Database creation is now faster and querying more accurate, especially for OTUs with gaps. Old databases should be re-generated.
* summarise: Added BIOM and wide format outputs - props to Steve Robbins and Louis Monaghan for the suggestions.
* appraise: Default to genus-level similarity cutoff.

## v0.7.1
* Now installable via pip / PyPI.

## v0.7.0
* Speed improvements for singlem query
* Memory improvements for singlem makedb
* db: Use and require the new diamond version / database format
* summarise: Only output to a single html for --krona where possible
