# nf-core/metatdenovo: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.2.0dev - [date]

### `Added`

- [#692](https://github.com/nf-core/metatdenovo/pull/692) - `--skip_orf_source_counts` counts reads only for the consolidated loci when there are several ORF sources, which saves one featureCounts run per sample and source. The counts tables and overall statistics of the individual sources are then not written. Closes [#549](https://github.com/nf-core/metatdenovo/issues/549) (@erikrikarddaniel)
- [#691](https://github.com/nf-core/metatdenovo/pull/691) - Add subworkflow tests for `METAEUK`. (@tranphuongminh2346)
- [#690](https://github.com/nf-core/metatdenovo/pull/690) - Add subworkflow tests for `FASTQC_TRIMGALORE`. (@tranphuongminh2346)
- [#682](https://github.com/nf-core/metatdenovo/pull/682) - Add module tests for `KOFAMSCAN_DOWNLOAD` and `EGGNOG_DOWNLOAD`. Closes [#552](https://github.com/nf-core/metatdenovo/issues/552) (@tranphuongminh2346)
- [#676](https://github.com/nf-core/metatdenovo/pull/676) - Add module tests for `INTERPROSCAN_DATABASE`. Part of [#552](https://github.com/nf-core/metatdenovo/issues/552) (@tranphuongminh2346)
- [#675](https://github.com/nf-core/metatdenovo/pull/675) - Add module tests for `WRITESPADESYAML`. Part of [#552](https://github.com/nf-core/metatdenovo/issues/552) (@tranphuongminh2346)
- [#672](https://github.com/nf-core/metatdenovo/pull/672) - Add module tests for `SEQTK_HMMHITFAAS`. Part of [#552](https://github.com/nf-core/metatdenovo/issues/552) (@tranphuongminh2346)
- [#671](https://github.com/nf-core/metatdenovo/pull/671) - Add a pipeline test for protein consolidation with a non-default `--cluster_min_seq_id`. Closes [#533](https://github.com/nf-core/metatdenovo/issues/533) (@AravindSuresh-Bio)
- [#670](https://github.com/nf-core/metatdenovo/pull/670) - The featureCounts section of the MultiQC report says that with several ORF sources its numbers are those for the consolidated loci (@erikrikarddaniel)
- [#669](https://github.com/nf-core/metatdenovo/pull/669) - Add module tests for `FORMATSPADES`. Part of [#552](https://github.com/nf-core/metatdenovo/issues/552) (@tranphuongminh2346)
- [#668](https://github.com/nf-core/metatdenovo/pull/668) - The MultiQC report shows, for each sample, mapping statistics from `samtools stats` and how featureCounts assigned the reads. With several ORF sources, the featureCounts numbers are those for the consolidated loci. Closes [#563](https://github.com/nf-core/metatdenovo/issues/563) (@erikrikarddaniel, reviewed by @vagkaratzas)
- [#667](https://github.com/nf-core/metatdenovo/pull/667) - Add module tests for `FORMAT_PRODIGAL_GFF`. Part of [#552](https://github.com/nf-core/metatdenovo/issues/552) (@tranphuongminh2346)
- [#666](https://github.com/nf-core/metatdenovo/pull/666) - Add module tests for `EGGNOG_FORMAT`. Part of [#552](https://github.com/nf-core/metatdenovo/issues/552) (@tranphuongminh2346)
- [#665](https://github.com/nf-core/metatdenovo/pull/665) - Add module tests for `DBCAN_FORMAT`. Part of [#552](https://github.com/nf-core/metatdenovo/issues/552) (@tranphuongminh2346)
- [#664](https://github.com/nf-core/metatdenovo/pull/664) - Add pipeline tests for user-supplied ORFs, given with `--user_orfs` or with `--user_orfs_gff` and `--user_orfs_faa`. Closes [#662](https://github.com/nf-core/metatdenovo/issues/662) (@erikrikarddaniel)
- [#655](https://github.com/nf-core/metatdenovo/pull/655) - The mapping rate of each sample is printed to the log, for example `[BBMap] sample1: 26.3716% mapped`, as soon as its alignment finishes, so that a long run can be watched while it is going. Closes [#542](https://github.com/nf-core/metatdenovo/issues/542) (@erikrikarddaniel)

### `Changed`

- [#685](https://github.com/nf-core/metatdenovo/pull/685) - The summary tables are also written as Parquet by default; `--skip_parquet` turns it off. In the Parquet files, names such as `1.10` are no longer changed to `1.1`: only counts, scores and the like are numbers, other columns, including `start` and `end` in the counts tables, are text, and a late unexpected value in a text column no longer fails the conversion. The EUKulele table is now named `*.eukulele.taxonomy.parquet`, like its TSV. Closes [#541](https://github.com/nf-core/metatdenovo/issues/541) (@erikrikarddaniel)
- [#686](https://github.com/nf-core/metatdenovo/pull/686) - Move `FORMAT_EUKULELE_TAX` onto the shared pinned R 4.5.3 container, dropping the last legacy mulled R container. Closes [#543](https://github.com/nf-core/metatdenovo/issues/543) (@tranphuongminh2346)
- [#683](https://github.com/nf-core/metatdenovo/pull/683) - Move cross-parameter checks into `PIPELINE_INITIALISATION` and simplify protein consolidation guards. Closes [#562](https://github.com/nf-core/metatdenovo/issues/562) (@tranphuongminh2346)
- [#681](https://github.com/nf-core/metatdenovo/pull/681) - The tables of ranked HMMER hits, `summary_tables/*.hmmrank.tsv.gz`, are made with DuckDB instead of R, which needs less memory on large inputs. The columns are unchanged, but the rows are sorted by ORF and rank instead of by score, and numbers are written slightly differently, for example a score of `80.0` instead of `80`, and a name containing `#` is in quotes. A FASTA header that is not valid UTF-8 now stops the run, where it before gave a wrong row in the table. Closes [#537](https://github.com/nf-core/metatdenovo/issues/537) (@erikrikarddaniel)
- [#661](https://github.com/nf-core/metatdenovo/pull/661) - With a single ORF source, featureCounts runs once per sample instead of twice, since the consolidated loci would only repeat the counts of that source. The tables have the same content, but `featurecounts/<sample>.locus_consolidate.featureCounts.tsv` and its `.summary` are no longer written in that case. Part of [#549](https://github.com/nf-core/metatdenovo/issues/549) (@erikrikarddaniel)
- [#660](https://github.com/nf-core/metatdenovo/pull/660) - The ORF statistics in the MultiQC report (number of ORFs, total and mean protein length for Prodigal, TransDecoder and MetaEuk) are computed in a task with SeqKit, instead of by the Nextflow head job reading every protein file. The tables are unchanged. Closes [#561](https://github.com/nf-core/metatdenovo/issues/561) (@erikrikarddaniel)
- [#659](https://github.com/nf-core/metatdenovo/pull/659) - A task in a Docker container that runs out of time on the local executor is retried once with a longer time limit, as for a task that runs out of memory. With Singularity this already worked. This needs Nextflow 26.10 or later. (@erikrikarddaniel, reviewed by @vagkaratzas)
- [#658](https://github.com/nf-core/metatdenovo/pull/658) - The Diamond taxonomy tables, `summary_tables/*.diamond.taxonomy.tsv.gz` and `summary_tables/*.taxonomy-taxdump.tsv.gz`, are written by reading the lineages row by row. Memory use of `FORMAT_DIAMOND_TAX_RANKLIST` no longer grows with the number of ORFs, and that of `FORMAT_DIAMOND_TAX_TAXDUMP` only with the number of different lineages, so it asks for 6 GB instead of 36 GB. The tables are unchanged, except that E-values and lineages are written as they were given: `3.70e-102` instead of `3.7e-102`, and a double quote in a taxon name is no longer doubled. Very small E-values, below about `1e-307`, were also altered by the old code and are now kept. `FORMAT_DIAMOND_TAX_TAXDUMP` is retried with more memory if it is killed for lack of it. Closes [#604](https://github.com/nf-core/metatdenovo/issues/604) (@erikrikarddaniel, reviewed by @vagkaratzas)
- [#657](https://github.com/nf-core/metatdenovo/pull/657) - The Prokka annotation table, `summary_tables/*.prokka-annotations.tsv.gz`, is written by reading the GFF row by row, so the memory use of `PROKKAGFF2TSV` no longer grows with the size of the assembly. The table is unchanged, except that an attribute value containing `=` is kept whole instead of cut at the second `=`, and a GFF without features gives a table with only a header instead of an error. Closes [#579](https://github.com/nf-core/metatdenovo/issues/579) (@erikrikarddaniel)
- [#652](https://github.com/nf-core/metatdenovo/pull/652) - Making the counts tables for loci and protein clusters, and picking the best KofamScan hit per ORF, read their input row by row instead of holding it in memory, so their memory use no longer grows with the size of the assembly. The rows of `summary_tables/*.locus_consolidate.counts.tsv.gz` are grouped by locus instead of by sample, and the numbers in `summary_tables/*.kofamscan-uniq.tsv.gz` are written as KofamScan wrote them. Closes [#605](https://github.com/nf-core/metatdenovo/issues/605) (@erikrikarddaniel)
- [#651](https://github.com/nf-core/metatdenovo/pull/651) - Counting the reads of annotated ORFs for `summary_tables/*.overall_stats.tsv.gz` is one step per ORF source, `CUSTOM_COUNTANNOTATED`, and its memory use no longer grows with the size of the counts table. It replaces `EGGNOG_SUM`, `KOFAMSCAN_SUM`, `DBCAN_SUM`, `INTERPROSCAN_SUM`, `SUM_DIAMONDTAX`, `SUM_EUKULELE_TAXONOMY` and `MERGE_TABLES`; remove these names from your own configuration files. A sample with counted reads, but none on annotated ORFs, gets 0 instead of `NA`, and `n_eggnog` includes ORFs with `NA` in one of the annotation columns. Database names in `--diamond_dbs` that differ only in case are no longer accepted. Closes [#580](https://github.com/nf-core/metatdenovo/issues/580) (@erikrikarddaniel)
- [#650](https://github.com/nf-core/metatdenovo/pull/650) - Memory use for the `summary_tables/*.overall_stats.tsv.gz` tables no longer grows with the size of the counts tables. Closes [#578](https://github.com/nf-core/metatdenovo/issues/578) (@erikrikarddaniel)
- [#649](https://github.com/nf-core/metatdenovo/pull/649) - `SAMTOOLS_IDXSTATS` asks for 12 GB of memory instead of 6 GB, so that it succeeds on very large assemblies. The [large datasets page](docs/usage/large_datasets.md) has a new section on the memory and CPUs that mapping and counting use. Closes [#557](https://github.com/nf-core/metatdenovo/issues/557) (@erikrikarddaniel)
- [#648](https://github.com/nf-core/metatdenovo/pull/648) - The small steps that reformat tables and sequence files run in one container with GNU awk, sed, grep and coreutils, instead of the BusyBox tools of the gzip container, so they behave the same with Docker, Singularity and Conda. The output is unchanged, but a run resumed from an earlier version repeats these steps. Closes [#590](https://github.com/nf-core/metatdenovo/issues/590) (@erikrikarddaniel)
- [#647](https://github.com/nf-core/metatdenovo/pull/647) - Merging the calls of several ORF callers into loci, and picking one protein per locus, sort on disk instead of holding everything in memory, which is many times faster and uses much less memory on large assemblies. The proteins reach MMseqs2 in another order than before, so a few protein clusters can have other members than in earlier versions. Closes [#573](https://github.com/nf-core/metatdenovo/issues/573) and [#560](https://github.com/nf-core/metatdenovo/issues/560) (@erikrikarddaniel, reviewed by @pinin4fjords)
- [#642](https://github.com/nf-core/metatdenovo/pull/642) - EUKulele runs on batches of proteins, in parallel and resumable per batch (`--eukulele_batchsize`). The directories in `eukulele/` are one per batch, named `<assembly_name>.<orfcaller_name>.<database>.<nnnnn>`. Closes [#574](https://github.com/nf-core/metatdenovo/issues/574) (@erikrikarddaniel, reviewed by @piplus2)
- [#642](https://github.com/nf-core/metatdenovo/pull/642) - EUKulele's `taxonomy_counts` tables are no longer published, since [EUKulele mixes up the taxonomic ranks in them](https://github.com/AlexanderLabWHOI/EUKulele/issues/70). The files in `summary_tables/` are not made from them (@erikrikarddaniel, reviewed by @piplus2)
- [#641](https://github.com/nf-core/metatdenovo/pull/641) - Prodigal runs on batches of contigs, in parallel and resumable per batch (`--prodigal_batchsize`). In assemblies larger than one batch, the `ID`s in `prodigal/*.prodigal.gff.gz` are not unique; use `*.prodigal_format.gff.gz` instead. Closes [#577](https://github.com/nf-core/metatdenovo/issues/577) (@erikrikarddaniel, reviewed by @apeltzer)
- [#640](https://github.com/nf-core/metatdenovo/pull/640) - eggNOG-mapper runs on batches of proteins, in parallel and resumable per batch (`--eggnog_batchsize`). The files in `eggnog/` are one set per batch. Closes [#576](https://github.com/nf-core/metatdenovo/issues/576) (@erikrikarddaniel, reviewed by @piplus2)
- [#639](https://github.com/nf-core/metatdenovo/pull/639) - The KofamScan, InterProScan and Diamond taxonomy output files, one per batch of proteins, are numbered with five digits instead of three, so that they sort correctly in runs with more than 999 batches (@erikrikarddaniel, reviewed by @FelixKrueger)
- [#638](https://github.com/nf-core/metatdenovo/pull/638) - dbCAN runs on batches of proteins, in parallel and resumable per batch (`--dbcan_batchsize`). Closes [#575](https://github.com/nf-core/metatdenovo/issues/575) (@erikrikarddaniel, reviewed by @FelixKrueger)

### `Fixed`

- [#694](https://github.com/nf-core/metatdenovo/pull/694) - EUKulele uses only the CPUs of its task, instead of every core of the machine, and no longer waits for plot windows to be closed when run with conda on a desktop. Closes [#595](https://github.com/nf-core/metatdenovo/issues/595) (@erikrikarddaniel)
- [#689](https://github.com/nf-core/metatdenovo/pull/689) - Fail with an error when a non-empty plain or gzipped FASTA contains no sequences, instead of silently dropping the caller after `splitFasta`. Part of [#636](https://github.com/nf-core/metatdenovo/issues/636) (@tranphuongminh2346)
- [#688](https://github.com/nf-core/metatdenovo/pull/688) - A `--user_orfs` sheet in TSV, JSON or YAML format, or with quoted column names, no longer stops the run at launch with an error about duplicate or missing names. Closes [#684](https://github.com/nf-core/metatdenovo/issues/684) (@erikrikarddaniel)
- [#687](https://github.com/nf-core/metatdenovo/pull/687) - Type the remaining numeric parameters in `main.nf` so values passed on the command line are coerced from strings. Part of [#636](https://github.com/nf-core/metatdenovo/issues/636) (@tranphuongminh2346)
- [#680](https://github.com/nf-core/metatdenovo/pull/680) - The per-profile FASTA files in `hmmer/hits/` no longer include sequences that only hit another profile with a similar name, such as one starting with the name of that profile, and profiles whose names start with `profile` now get a file. Closes [#674](https://github.com/nf-core/metatdenovo/issues/674) (@erikrikarddaniel)
- [#679](https://github.com/nf-core/metatdenovo/pull/679) - MultiQC no longer fails with `--orf_caller metaeuk` and a downloaded UniProt database, such as the default UniRef50: `metaeuk_db` in the software versions is now the first line of the database's version file, plus the release if the file states one on a `Release:` line. Closes [#678](https://github.com/nf-core/metatdenovo/issues/678) (@erikrikarddaniel)
- [#677](https://github.com/nf-core/metatdenovo/pull/677) - Report `retrieved=unknown` instead of `1970-01-01` for `EUKULELE_DB` when the database directory does not exist yet. Part of [#636](https://github.com/nf-core/metatdenovo/issues/636) (@tranphuongminh2346)
- [#673](https://github.com/nf-core/metatdenovo/pull/673) - The E-values in `summary_tables/*.kofamscan.tsv.gz` and `*.kofamscan-uniq.tsv.gz` no longer depend on `--kofamscan_batchsize`: they are rescaled to the whole protein set, and differ between batch sizes only by rounding. When KofamScan ran in several batches, they are higher than in version 2.1.0, so revisit E-value cutoffs. Closes [#591](https://github.com/nf-core/metatdenovo/issues/591) (@erikrikarddaniel)
- [#663](https://github.com/nf-core/metatdenovo/pull/663) - `-stub` runs report the R package versions of the containers instead of hard-coded ones. Closes [#566](https://github.com/nf-core/metatdenovo/issues/566) (@tranphuongminh2346)
- [#656](https://github.com/nf-core/metatdenovo/pull/656) - The default `--interproscan_db_url` is an `ftp://` URL, since `ftp.ebi.ac.uk` sometimes refuses the `https://` connection when Nextflow stages the InterProScan database (@erikrikarddaniel)
- [#654](https://github.com/nf-core/metatdenovo/pull/654) - With `--featurecounts_fraction`, the counts of annotated ORFs in `summary_tables/*.overall_stats.tsv.gz` are rounded to two decimals, so a sum of fractional counts no longer shows rounding noise such as `10000.0000000188` (@erikrikarddaniel)
- [#653](https://github.com/nf-core/metatdenovo/pull/653) - Sample names that look like numbers (`1`), booleans (`T`) or `NA` no longer make `CUSTOM_COLLECTSTATS` fail or lose columns when it joins the annotation counts to the overall statistics (@erikrikarddaniel)
- [#652](https://github.com/nf-core/metatdenovo/pull/652) - Quotes in KO definitions are the same in `summary_tables/*.kofamscan-uniq.tsv.gz` as in `summary_tables/*.kofamscan.tsv.gz`, instead of doubled once more (@erikrikarddaniel)
- [#652](https://github.com/nf-core/metatdenovo/pull/652) - Making the counts tables for loci and protein clusters, and picking the best KofamScan hit per ORF, stop with an error if their gzipped input is cut short, instead of giving an incomplete table (@erikrikarddaniel)
- [#651](https://github.com/nf-core/metatdenovo/pull/651) - The `diamondtax_*` columns in `summary_tables/*.overall_stats.tsv.gz` count only reads of ORFs that Diamond found a taxon for. With databases of more than about 2 billion amino acids, they were the count of all ORFs, and with smaller ones they could include a few ORFs without a taxon. The numbers are lower than in earlier versions (@erikrikarddaniel)
- [#651](https://github.com/nf-core/metatdenovo/pull/651) - The KofamScan tables in `summary_tables/` include hits to KOs with a `#` in their definition, such as K17548. The run no longer stops if KofamScan finds no hits for an ORF source (@erikrikarddaniel)
- [#650](https://github.com/nf-core/metatdenovo/pull/650) - With `--featurecounts_fraction`, the read count per ORF source in `summary_tables/*.overall_stats.tsv.gz` is the sum of the fractional counts, instead of `NA` (@erikrikarddaniel)
- [#647](https://github.com/nf-core/metatdenovo/pull/647) - An ORF in `--user_orfs` whose ID is on more than one contig counts as one call per locus in `n_calls`, not as one per contig. The run no longer stops when it belongs to different loci on these contigs (@erikrikarddaniel, reviewed by @pinin4fjords)
- [#646](https://github.com/nf-core/metatdenovo/pull/646) - The rank columns in `summary_tables/*.eukulele.taxonomy.tsv.gz` change for three databases, so that each holds the rank it is named after. With PhyloDB and MarRef-MMETSP there is a new `supergroup` column, and every column after `domain` used to hold the rank above. With MMETSP, the first column is called `supergroup` instead of `domain`. Do not combine these tables with tables from earlier versions. Tables made with GTDB and EukProt are unchanged. Closes [#643](https://github.com/nf-core/metatdenovo/issues/643) (@erikrikarddaniel, reviewed by @piplus2)
- [#645](https://github.com/nf-core/metatdenovo/pull/645) - Tools that split the same file in batches of the same size no longer share batch files, which could make one of them miss sequences without an error. TransDecoder and MetaEuk did this with default settings. A resumed run repeats the batched steps. Closes [#644](https://github.com/nf-core/metatdenovo/issues/644) (@erikrikarddaniel, reviewed by @piplus2)
- [#642](https://github.com/nf-core/metatdenovo/pull/642) - EUKulele works with a user-provided database (`--eukulele_dbpath` without `--eukulele_db`) and with `--eukulele_method mags`; both always failed after EUKulele had finished. Without any database, the pipeline stops at the start (@erikrikarddaniel, reviewed by @piplus2)
- [#642](https://github.com/nf-core/metatdenovo/pull/642) - EUKulele's database is downloaded and indexed once, before the searches, so that parallel searches do not write to it at the same time (@erikrikarddaniel, reviewed by @piplus2)
- [#641](https://github.com/nf-core/metatdenovo/pull/641) - The total and mean amino acid lengths of Prodigal, TransDecoder and MetaEuk ORFs in the MultiQC report are correct also above 2.1 billion amino acids (@erikrikarddaniel, reviewed by @apeltzer)

### `Dependencies`

| Tool                            | Previous version | New version |
| ------------------------------- | ---------------- | ----------- |
| bedtools                        | 2.31.1           |             |
| coreutils                       |                  | 9.12        |
| gawk                            | 5.3.0            | 5.4.2       |
| grep                            |                  | 3.12        |
| gzip                            | 1.11             | 1.15        |
| r-base (`FORMAT_EUKULELE_TAX`)  | 4.2.3            | 4.5.3       |
| r-dplyr (`FORMAT_EUKULELE_TAX`) | 1.1.2            | 1.2.1       |
| r-readr (`FORMAT_EUKULELE_TAX`) | 2.1.4            | 2.2.0       |
| r-tidyr (`FORMAT_EUKULELE_TAX`) | 1.3.0            | 1.3.2       |
| sed                             |                  | 4.10        |

### `Deprecated`

- [#685](https://github.com/nf-core/metatdenovo/pull/685) - `--save_parquet` is deprecated and has no effect, since Parquet is now written by default (@erikrikarddaniel)

## v2.1.0 - [2026-12-11]

### `Breaking changes`

- [#598](https://github.com/nf-core/metatdenovo/pull/598) - Nextflow `>=26.04.0` is required, and a parameter the pipeline does not define is an error instead of a warning, so a run on an older Nextflow, or one that sets a removed parameter (see `Deprecated`), fails at launch (@danilodileo, reviewed by @erikrikarddaniel, @mashehu)

### `Added`

- [#599](https://github.com/nf-core/metatdenovo/pull/599) - Reference database versions, or retrieval dates where a database has no version, are reported with the software versions: the release of the EggNOG and MetaEuk databases, and the source and date of the local copy of the KofamScan, dbCAN and user-supplied EUKulele databases. InterProScan's data version is its software version, and the Diamond taxonomy database is not reported. Closes [#184](https://github.com/nf-core/metatdenovo/issues/184) (@danilodileo, reviewed by @erikrikarddaniel)
- [#597](https://github.com/nf-core/metatdenovo/pull/597) - Diamond taxonomy runs on batches of proteins, in parallel and resumable per batch (`--diamond_batchsize`); its raw output in `diamond_taxonomy/` is now one file per batch (@erikrikarddaniel, reviewed by @danilodileo)
- [#589](https://github.com/nf-core/metatdenovo/pull/589) - KofamScan runs on batches of proteins, in parallel and resumable per batch (`--kofamscan_batchsize`); batching makes KofamScan's reported E-values depend on the batch size, so they are no longer comparable to earlier releases' or to a run using a different `--kofamscan_batchsize`, see [#591](https://github.com/nf-core/metatdenovo/issues/591) (@erikrikarddaniel, reviewed by @LouisLeNezet)
- [#593](https://github.com/nf-core/metatdenovo/pull/593) - Add InterProScan annotation, Pfam and PANTHER by default (`--interproscan_applications`), batched with `--interproscan_batchsize` and skipped with `--skip_interproscan`, addresses [#413](https://github.com/nf-core/metatdenovo/issues/413) (@danilodileo, reviewed by @erikrikarddaniel)

### `Changed`

- [#624](https://github.com/nf-core/metatdenovo/pull/624) - Template updated to nf-core/tools 4.2.2 (@danilodileo, reviewed by @erikrikarddaniel)
- [#616](https://github.com/nf-core/metatdenovo/pull/616) - All nf-core modules and subworkflows updated to their latest versions (@danilodileo, reviewed by @mashehu)
- [#614](https://github.com/nf-core/metatdenovo/pull/614) - Template updated to nf-core/tools 4.2.1 and FastQC updated to 0.13.0 (@erikrikarddaniel, reviewed by @danilodileo)
- [#609](https://github.com/nf-core/metatdenovo/pull/609) - The default `--kofamscan_batchsize` is 50 million residues, so a KofamScan batch finishes within the default time limit (@erikrikarddaniel, reviewed by @danilodileo)
- [#608](https://github.com/nf-core/metatdenovo/pull/608) - `--save_parquet` reads `NA` as missing, so missing values are NULL in the Parquet tables instead of the text `NA`, and an `NA` in a numeric column no longer fails or turns the column into text (@erikrikarddaniel, reviewed by @danilodileo)

### `Fixed`

- [#632](https://github.com/nf-core/metatdenovo/pull/632) - All boolean parameters are typed in `main.nf`, so `--skip_interproscan false` no longer skips InterProScan; the manual InterProScan database recipe in the usage docs puts the data where the pipeline looks for it (@erikrikarddaniel, reviewed by @FelixKrueger)
- [#631](https://github.com/nf-core/metatdenovo/pull/631) - EUKulele no longer hangs forever under conda, where newer pandas broke it, or in a non-English locale (@erikrikarddaniel)
- [#623](https://github.com/nf-core/metatdenovo/pull/623) - BAM headers are trimmed for featureCounts from 512 MiB of idxstats instead of 1 GiB, because featureCounts already fails at about 40 million contigs, not 75 million (@erikrikarddaniel, reviewed by @FelixKrueger)
- [#622](https://github.com/nf-core/metatdenovo/pull/622) - With `--save_bam`, `samtools/*.sorted.bam` is no longer replaced by the copy with a trimmed header that featureCounts reads, which did not match its `.bai` (@erikrikarddaniel, reviewed by @danilodileo)
- [#621](https://github.com/nf-core/metatdenovo/pull/621) - EUKulele failures stop the pipeline with EUKulele's own error message, instead of an unrelated `gzip` error (@erikrikarddaniel, reviewed by @danilodileo)
- [#617](https://github.com/nf-core/metatdenovo/pull/617) - Move the `diamondtax` subworkflow's two local format modules to `modules/local/format/diamond/tax/{ranklist,taxdump}`, matching the naming nf-core lint expects from their process names, clearing two `meta_include` warnings (@danilodileo, reviewed by @d4straub)
- [#606](https://github.com/nf-core/metatdenovo/pull/606) - Launch the AWS tests with `seqeralabs/action-seqera-launch` and the v2 syntax parser, and stop uploading the debug log as an artifact (@erikrikarddaniel, reviewed by @piplus2)
- [#603](https://github.com/nf-core/metatdenovo/pull/603) - KofamScan no longer fails at random with "Not in GZIP format" when some protein files are gzipped and others not (@erikrikarddaniel, reviewed by @danilodileo)
- [#598](https://github.com/nf-core/metatdenovo/pull/598) - Boolean parameters and some numeric ones (including `--trim_nextseq`) are typed in `main.nf`, so a value given on the command line such as `--bbnorm false` or `--trim_nextseq 20` is accepted and a wrong one is rejected at launch (@danilodileo, reviewed by @erikrikarddaniel, @mashehu)
- [#594](https://github.com/nf-core/metatdenovo/pull/594) - dbCAN uses only the CPUs it was given, instead of every core on the machine (@erikrikarddaniel, reviewed by @piplus2)
- [#588](https://github.com/nf-core/metatdenovo/pull/588) - A task that fails again after its last retry no longer kills other running tasks; they now finish first (@erikrikarddaniel, reviewed by @vagkaratzas)
- [#587](https://github.com/nf-core/metatdenovo/pull/587) - Protein-cluster count summary uses far less memory on large assemblies (@erikrikarddaniel, reviewed by @d4straub)
- [#581](https://github.com/nf-core/metatdenovo/pull/581) - Fix the step that tidies TransDecoder ORF names in count tables running out of memory on large runs (@erikrikarddaniel, reviewed by @nschan, @vagkaratzas)

### `Dependencies`

| Tool                                                    | Previous version | New version |
| ------------------------------------------------------- | ---------------- | ----------- |
| fastqc                                                  | 0.12.1           | 0.13.0      |
| interproscan                                            |                  | 5.59_91.0   |
| wget (`INTERPROSCAN_DATABASE`)                          |                  | 1.21.4      |
| awscli (`INTERPROSCAN_DATABASE`)                        |                  | 2.36.42     |
| tar (`INTERPROSCAN_DATABASE`)                           |                  | 1.35        |
| gzip (`INTERPROSCAN_FORMAT`)                            |                  | 1.11        |
| gawk (`INTERPROSCAN_FORMAT`)                            |                  | 5.3.0       |
| r-base (`INTERPROSCAN_SUM`)                             |                  | 4.2.3       |
| r-tidyverse (`INTERPROSCAN_SUM`)                        |                  | 2.0.0       |
| r-dplyr (`INTERPROSCAN_SUM`)                            |                  | 1.1.2       |
| r-purrr (`INTERPROSCAN_SUM`)                            |                  | 1.0.1       |
| r-readr (`INTERPROSCAN_SUM`)                            |                  | 2.1.4       |
| r-stringr (`INTERPROSCAN_SUM`)                          |                  | 1.5.0       |
| r-tidyr (`INTERPROSCAN_SUM`)                            |                  | 1.3.0       |
| r-dtplyr (`INTERPROSCAN_SUM`)                           |                  | 1.3.1       |
| r-data.table (`INTERPROSCAN_SUM`)                       |                  | 1.14.8      |
| samtools                                                | 1.24             | 1.25        |
| htslib                                                  | 1.24             | 1.25        |
| nft-utils                                               | 1.2.0            | 1.2.1       |
| nft-bam                                                 |                  | 0.7.0       |
| r-base (`custom/collectstats`)                          | 4.3.1            | 4.5.3       |
| r-dplyr (`custom/collectstats`)                         | 1.1.4            | 1.2.1       |
| r-readr (`custom/collectstats`)                         | 2.1.5            | 2.2.0       |
| r-stringr (`custom/collectstats`)                       | 1.5.2            | 1.6.0       |
| gzip (`FORMAT_STRIPCDSPREFIX`, replaces its R packages) |                  | 1.11        |
| busco (EUKulele, now pinned)                            |                  | 5.8.3       |
| diamond (EUKulele, now pinned)                          |                  | 2.1.11      |
| joblib (EUKulele, now pinned)                           |                  | 1.5.0       |
| multiprocess (EUKulele, now pinned)                     |                  | 0.70.18     |
| numpy (EUKulele, now pinned)                            |                  | 2.2.5       |
| pandas (EUKulele, now pinned)                           |                  | 2.2.3       |
| python (EUKulele, now pinned)                           |                  | 3.12.10     |

### `Deprecated`

- [#598](https://github.com/nf-core/metatdenovo/pull/598) - `--clip_r1`, `--clip_r2`, `--three_prime_clip_r1` and `--three_prime_clip_r2` are removed; they were never wired into any option (@danilodileo)

## v2.0.0 - [2026-10-07]

Better support for mixed communities and mixed data types.
Several ORF callers, including MetaEuk for eukaryotes, can run in one go, together with your own ORFs.
Their calls are merged into loci and clustered into proteins, giving one count table across all sources.

### `Breaking changes`

- [#558](https://github.com/nf-core/metatdenovo/pull/558) - `samtools idxstats` files are no longer published by default, since they get very large for fragmented assemblies; use `--save_idxstats` to keep them, closes [#550](https://github.com/nf-core/metatdenovo/issues/550) (@erikrikarddaniel, reviewed by @piplus2, @vagkaratzas)
- [#558](https://github.com/nf-core/metatdenovo/pull/558) - `--skip_qc` is removed; it only skipped FastQC, which `--skip_fastqc` also does (@erikrikarddaniel, reviewed by @piplus2, @vagkaratzas)
- [#501](https://github.com/nf-core/metatdenovo/pull/501) - With more than one ORF source, only the protein-cluster representatives are annotated by default; set `--annotate_only_consolidated false` to annotate every source's full protein set (@erikrikarddaniel)
- [#491](https://github.com/nf-core/metatdenovo/pull/491) - TransRate is removed; assembly statistics now come from QUAST, in `quast/` and its own MultiQC section (@erikrikarddaniel)
- [#488](https://github.com/nf-core/metatdenovo/pull/488), [#504](https://github.com/nf-core/metatdenovo/pull/504) - Columns in `<assembly>.<caller>.overall_stats.tsv.gz` are renamed and reordered, so read them by name (@erikrikarddaniel, reviewed by @nschan, @piplus2)
- [#479](https://github.com/nf-core/metatdenovo/pull/479) - `--bbmap_ambiguous all` now requires `--featurecounts_fraction` or `--skip_protein_consolidation`, since it would otherwise count a multi-mapping read more than once in the consolidated table (@erikrikarddaniel)
- [#466](https://github.com/nf-core/metatdenovo/pull/466) - `featurecounts/` file names include the ORF caller, e.g. `SAMPLE1.prokka.featureCounts.tsv` (@erikrikarddaniel)

### `Added`

- [#555](https://github.com/nf-core/metatdenovo/pull/555) - Document how to mount `$TMPDIR` into Singularity and Apptainer containers, which some tools, such as Prokka, fail without (@erikrikarddaniel)
- [#534](https://github.com/nf-core/metatdenovo/pull/534) - Add a pipeline test for the `test_bbnorm` profile, checking that normalised reads are used only for the assembly (@erikrikarddaniel)
- [#532](https://github.com/nf-core/metatdenovo/pull/532) - Add a test that runs Prokka on more than one batch (@erikrikarddaniel)
- [#526](https://github.com/nf-core/metatdenovo/pull/526) - Add `--save_parquet` to also write every `summary_tables/` table as Parquet, closes [#473](https://github.com/nf-core/metatdenovo/issues/473) (@erikrikarddaniel)
- [#506](https://github.com/nf-core/metatdenovo/pull/506) - Add a `-stub` pipeline test that runs several ORF callers with every annotation tool, addresses [#476](https://github.com/nf-core/metatdenovo/issues/476) (@erikrikarddaniel)
- [#505](https://github.com/nf-core/metatdenovo/pull/505) - Document how to resume a Megahit assembly that stopped partway through, in the new [large datasets](docs/usage/large_datasets.md) page (@erikrikarddaniel)
- [#504](https://github.com/nf-core/metatdenovo/pull/504) - Add featureCounts' `Unassigned_*` read categories as columns in `<assembly>.<caller>.overall_stats.tsv.gz`. The column order changes, so read columns by name, addresses [#451](https://github.com/nf-core/metatdenovo/issues/451) (@erikrikarddaniel, reviewed by @piplus2)
- [#502](https://github.com/nf-core/metatdenovo/pull/502) - Download and build a MetaEuk reference database (`--metaeuk_db_name`, default `UniRef50`) when `--metaeuk_db` is not set, addresses [#485](https://github.com/nf-core/metatdenovo/issues/485) (@erikrikarddaniel)
- [#501](https://github.com/nf-core/metatdenovo/pull/501) - Add `--annotate_only_consolidated` (default `true`): with more than one ORF source, annotate only the protein-cluster representatives instead of every source's full protein set (@erikrikarddaniel)
- [#494](https://github.com/nf-core/metatdenovo/pull/494) - User-supplied ORFs (`--user_orfs_gff`/`--user_orfs_faa`, or several named sets in a `--user_orfs` CSV) can be combined with `--orf_caller` and take part in consolidation (@erikrikarddaniel)
- [#492](https://github.com/nf-core/metatdenovo/pull/492) - Run MetaEuk and TransDecoder on batches of contigs (`--metaeuk_batchsize`, `--transdecoder_batchsize`) to limit memory use. TransDecoder trains its coding model per batch, addresses [#486](https://github.com/nf-core/metatdenovo/issues/486) (@erikrikarddaniel)
- [#481](https://github.com/nf-core/metatdenovo/pull/481) - Add `--save_eukulele_alignments`. EUKulele's large Diamond alignment file is no longer published by default, addresses [#475](https://github.com/nf-core/metatdenovo/issues/475) (@erikrikarddaniel, reviewed by @leapicard)
- [#479](https://github.com/nf-core/metatdenovo/pull/479) - Add protein consolidation: cluster the proteins from all ORF sources into `<assembly>.protein_consolidate_<identity>.counts.tsv.gz` (`--cluster_min_seq_id`, `--cluster_coverage`, `--skip_protein_consolidation`), addresses [#460](https://github.com/nf-core/metatdenovo/issues/460) (@erikrikarddaniel)
- [#469](https://github.com/nf-core/metatdenovo/pull/469) - Add `--save_bbduk_removed_fastq` to keep the reads that BBDuk removes, addresses [#17](https://github.com/nf-core/metatdenovo/issues/17) (@danilodileo, reviewed by @erikrikarddaniel)
- [#468](https://github.com/nf-core/metatdenovo/pull/468) - Add `--bbmap_ambiguous` and `--featurecounts_fraction` to control how reads that map to more than one place are counted, addresses [#464](https://github.com/nf-core/metatdenovo/issues/464) (@erikrikarddaniel)
- [#467](https://github.com/nf-core/metatdenovo/pull/467) - Add locus consolidation: with more than one ORF source, merge overlapping calls from different sources into loci in `<assembly>.locus_consolidate.counts.tsv.gz`, addresses [#463](https://github.com/nf-core/metatdenovo/issues/463) (@erikrikarddaniel)
- [#466](https://github.com/nf-core/metatdenovo/pull/466) - Run more than one ORF caller in the same run, e.g. `--orf_caller prokka,transdecoder`, addresses [#462](https://github.com/nf-core/metatdenovo/issues/462) (@erikrikarddaniel)
- [#465](https://github.com/nf-core/metatdenovo/pull/465) - Add MetaEuk as a splice-aware ORF caller for eukaryotes, addresses [#459](https://github.com/nf-core/metatdenovo/issues/459) (@erikrikarddaniel, reviewed by @danilodileo)
- [#461](https://github.com/nf-core/metatdenovo/pull/461) - Document how to build a taxonomy-aware Diamond database with nf-core/createtaxdb, addresses [#412](https://github.com/nf-core/metatdenovo/issues/412) (@erikrikarddaniel)
- [#458](https://github.com/nf-core/metatdenovo/pull/458) - Add Prodigal and TransDecoder ORF statistics to the MultiQC report, addresses [#456](https://github.com/nf-core/metatdenovo/issues/456) (@erikrikarddaniel, reviewed by @tracelail)
- [#457](https://github.com/nf-core/metatdenovo/pull/457) - Add dbCAN CAZyme annotation (`--skip_dbcan`, `--dbcan_dbpath`), addresses [#60](https://github.com/nf-core/metatdenovo/issues/60) and [#430](https://github.com/nf-core/metatdenovo/issues/430) (@erikrikarddaniel)
- [#455](https://github.com/nf-core/metatdenovo/pull/455) - Add hidden Megahit k-mer and `--megahit_min_count` params for large datasets, addresses [#453](https://github.com/nf-core/metatdenovo/issues/453) (@erikrikarddaniel)
- [#452](https://github.com/nf-core/metatdenovo/pull/452) - Add tests for `--diamond_dbs` and KofamScan (@erikrikarddaniel, reviewed by @vagkaratzas)

### `Changed`

- [#565](https://github.com/nf-core/metatdenovo/pull/565) - Resource guidance for protein consolidation on very large assemblies, in the large datasets documentation (@erikrikarddaniel, reviewed by @vagkaratzas)
- [#558](https://github.com/nf-core/metatdenovo/pull/558) - `--kofam_dir` is renamed `--kofam_dbpath`, matching the other database location parameters. `--kofam_dir` still works, with a deprecation warning (@erikrikarddaniel, reviewed by @piplus2, @vagkaratzas)
- [#558](https://github.com/nf-core/metatdenovo/pull/558) - Update the metro map in the README to show the 2.0 workflow (@erikrikarddaniel, reviewed by @piplus2, @vagkaratzas)
- [#527](https://github.com/nf-core/metatdenovo/pull/527) - KofamScan and eggNOG database downloads no longer need network access on the compute node, addresses [#365](https://github.com/nf-core/metatdenovo/issues/365) (@erikrikarddaniel)
- [#491](https://github.com/nf-core/metatdenovo/pull/491) - Replace TransRate with QUAST for assembly statistics, addresses [#487](https://github.com/nf-core/metatdenovo/issues/487) (@erikrikarddaniel)
- [#489](https://github.com/nf-core/metatdenovo/pull/489) - Use the shared nf-core module `custom/collectfeaturecounts` for count tables, with unchanged output (@erikrikarddaniel)
- [#488](https://github.com/nf-core/metatdenovo/pull/488) - Use the shared nf-core module `custom/collectstats`. The count column in `<assembly>.<caller>.overall_stats.tsv.gz` is named after the ORF caller (e.g. `prodigal`) instead of `n_feature_count` (@erikrikarddaniel, reviewed by @nschan)
- [#483](https://github.com/nf-core/metatdenovo/pull/483) - Move TransDecoder ORF-name cleanup into its own module, with unchanged output (@erikrikarddaniel, reviewed by @Joon-Klaps)
- [#466](https://github.com/nf-core/metatdenovo/pull/466) - `featurecounts/` file names include the ORF caller, e.g. `SAMPLE1.prokka.featureCounts.tsv` (@erikrikarddaniel)
- [#454](https://github.com/nf-core/metatdenovo/pull/454) - Template update to nf-core/tools 4.1.0 and software updates (@erikrikarddaniel)
- [#452](https://github.com/nf-core/metatdenovo/pull/452) - Replace several local modules with nf-core/modules equivalents, addresses [#445](https://github.com/nf-core/metatdenovo/issues/445) (@erikrikarddaniel, reviewed by @vagkaratzas)
- [#450](https://github.com/nf-core/metatdenovo/pull/450) - Template update to nf-core/tools 4.0.3 and software updates (@erikrikarddaniel)

### `Fixed`

- [#551](https://github.com/nf-core/metatdenovo/pull/551) - Fix `--prokka_batchsize`, `--metaeuk_batchsize` and `--transdecoder_batchsize` rejecting sizes with units, such as `100.MB` (@erikrikarddaniel, reviewed by @LuisHeinzlmeier)
- [#548](https://github.com/nf-core/metatdenovo/pull/548) - Fix featureCounts failing on assemblies with more than about 75 million contigs, with `--trim_bam_header_above` setting the BAM header size above which the header is trimmed, fixes [#547](https://github.com/nf-core/metatdenovo/issues/547) (@erikrikarddaniel, reviewed by @vagkaratzas)
- [#545](https://github.com/nf-core/metatdenovo/pull/545) - Fix the eggNOG-mapper version reported by conda runs, which was the pipeline's own release tag instead of the tool's version (@erikrikarddaniel)
- [#527](https://github.com/nf-core/metatdenovo/pull/527) - Fix the eggNOG database download URL (@erikrikarddaniel)
- [#525](https://github.com/nf-core/metatdenovo/pull/525) - Fix eggNOG, KofamScan and dbCAN database downloads to an `s3://` directory on AWS Batch, and `--eukulele_dbpath` on `s3://`, addresses [#471](https://github.com/nf-core/metatdenovo/issues/471) (@danilodileo, reviewed by @erikrikarddaniel)
- [#524](https://github.com/nf-core/metatdenovo/pull/524) - Fix BBNorm under Singularity/Apptainer when the host's `$TMPDIR` is not mounted in the container, addresses [#516](https://github.com/nf-core/metatdenovo/issues/516) (@erikrikarddaniel)
- [#523](https://github.com/nf-core/metatdenovo/pull/523) - Fix an out-of-date test snapshot, addresses [#522](https://github.com/nf-core/metatdenovo/issues/522) (@erikrikarddaniel)
- [#521](https://github.com/nf-core/metatdenovo/pull/521) - Leave memory headroom for the JVM in BBMap align, BBDuk and index, as BBNorm already did, addresses [#520](https://github.com/nf-core/metatdenovo/issues/520) (@danilodileo, reviewed by @erikrikarddaniel)
- [#519](https://github.com/nf-core/metatdenovo/pull/519) - Without `--save_bam`, no BAM files are published; samtools' sorted BAMs were published regardless, addresses [#474](https://github.com/nf-core/metatdenovo/issues/474) (@danilodileo)
- [#509](https://github.com/nf-core/metatdenovo/pull/509) - Fix MetaEuk output supplied via `--user_orfs_gff`/`--user_orfs_faa` merging separate loci into one, closes [#508](https://github.com/nf-core/metatdenovo/issues/508) (@erikrikarddaniel, reviewed by @Joon-Klaps)
- [#506](https://github.com/nf-core/metatdenovo/pull/506) - Fix five `-stub` failures in the annotation modules, addresses [#476](https://github.com/nf-core/metatdenovo/issues/476) (@erikrikarddaniel)
- [#503](https://github.com/nf-core/metatdenovo/pull/503) - Boolean and integer params such as `--skip_eggnog false` or `--min_contig_length` now work from the command line, addresses [#478](https://github.com/nf-core/metatdenovo/issues/478) (@erikrikarddaniel, reviewed by @nschan)
- [#483](https://github.com/nf-core/metatdenovo/pull/483) - Round `tpm` to 6 decimals so count tables computed separately agree, closes [#484](https://github.com/nf-core/metatdenovo/issues/484) (@erikrikarddaniel, reviewed by @Joon-Klaps)
- [#481](https://github.com/nf-core/metatdenovo/pull/481) - Fix the EUKulele `-stub` run (@erikrikarddaniel, reviewed by @leapicard)
- [#480](https://github.com/nf-core/metatdenovo/pull/480) - Fix TransDecoder.Predict failing on `-resume`, addresses [#477](https://github.com/nf-core/metatdenovo/issues/477) (@erikrikarddaniel, reviewed by @piplus2)
- [#479](https://github.com/nf-core/metatdenovo/pull/479) - Run eggNOG-mapper for every ORF caller, not only the first (@erikrikarddaniel)
- [#479](https://github.com/nf-core/metatdenovo/pull/479) - Fix the MultiQC ORF statistics crashing when an ORF caller finds no proteins (@erikrikarddaniel)
- [#466](https://github.com/nf-core/metatdenovo/pull/466) - Fix a crash when an HMM search finds no hits (@erikrikarddaniel)
- [#458](https://github.com/nf-core/metatdenovo/pull/458) - Fix Prokka statistics in the MultiQC report merging into one sample when an assembly has more than one Prokka batch, addresses [#456](https://github.com/nf-core/metatdenovo/issues/456) (@erikrikarddaniel, reviewed by @tracelail)
- [#452](https://github.com/nf-core/metatdenovo/pull/452) - Fix `EGGNOG_FORMAT` naming the ORF column `Lorf` instead of `orf` (@erikrikarddaniel, reviewed by @vagkaratzas)

### `Dependencies`

| Tool          | Previous version | New version |
| ------------- | ---------------- | ----------- |
| bedtools      |                  | 2.31.1      |
| dbcan         |                  | 5.2.9       |
| duckdb-cli    |                  | 1.5.5       |
| eggnog-mapper | 2.1.9            | 2.1.13      |
| metaeuk       |                  | 6.a5d39d9   |
| mmseqs2       |                  | 18.8cc5c    |
| prokka        | 1.14.6           | 1.15.6      |
| quast         |                  | 5.3.0       |
| samtools      | 1.23.1           | 1.24        |
| seqkit        |                  | 2.13.0      |
| transrate     | 1.0.3            |             |
| trim-galore   | 2.1.0            | 2.3.0       |
| nft-utils     | 0.0.3            | 1.2.0       |

## v1.4.1 - [2026-09-15]

### `Fixed`

- [#517](https://github.com/nf-core/metatdenovo/pull/517) - Fix BBNorm failing under Singularity/Apptainer when the host's `$TMPDIR` isn't bind-mounted into the container, closes issue [#513](https://github.com/nf-core/metatdenovo/issues/513) (@erikrikarddaniel)

## v1.4.0 - [2026-06-26]

### `Added`

- [#439](https://github.com/nf-core/metatdenovo/pull/439) - Add paper citation(@erikrikarddaniel)

### `Changed`

- [#442](https://github.com/nf-core/metatdenovo/pull/442) - Increase default memory for Megahit process (@erikrikarddaniel)
- [#440](https://github.com/nf-core/metatdenovo/pull/440) - Remove "uncl." from taxon names in EUKulele `summary_tables` output (@erikrikarddaniel)
- [#440](https://github.com/nf-core/metatdenovo/pull/440) - Make R-package versions specific and move containers to Seqera-hosted (@erikrikarddaniel)
- [#439](https://github.com/nf-core/metatdenovo/pull/439) - Update more software versions (@erikrikarddaniel)
- [#439](https://github.com/nf-core/metatdenovo/pull/439) - Move pipeline to topic channels for versions and better syntax compliance (almost "strict") (@erikrikarddaniel)
- [#435](https://github.com/nf-core/metatdenovo/pull/435) - Template update 4.0.2 (@danilodileo)
- [#430](https://github.com/nf-core/metatdenovo/pull/430) - Nextflow lint (@danilodileo)
- [#429](https://github.com/nf-core/metatdenovo/pull/429) - Module update to nf-core tools 3.5.2 (@danilodileo)
- [#428](https://github.com/nf-core/metatdenovo/pull/428) - Template update to nf-core tools 3.5.2 (@danilodileo)
- [#416](https://github.com/nf-core/metatdenovo/pull/416) - Better content pipeline integration tests (@danilodileo)

### `Fixed`

- [#440](https://github.com/nf-core/metatdenovo/pull/440) - Add database name to eukulele process labels, closes issue [#417](https://github.com/nf-core/metatdenovo/issues/417) (@erikrikarddaniel)
- [#440](https://github.com/nf-core/metatdenovo/pull/440) - Remove "cds." from transdecoder orf names in counts summary table, closes issue [#418](https://github.com/nf-core/metatdenovo/issues/418) (@erikrikarddaniel)
- [#440](https://github.com/nf-core/metatdenovo/pull/440) - Make sure FastQC output is included in the MultiQC report, closes issue [#422](https://github.com/nf-core/metatdenovo/issues/422) (@erikrikarddaniel)
- [#440](https://github.com/nf-core/metatdenovo/pull/440) - Improve documentation of input samplesheet fields (@erikrikarddaniel)
- [#439](https://github.com/nf-core/metatdenovo/pull/439) - Fix download of eggnog database as mentioned in [#423](https://github.com/nf-core/metatdenovo/issues/423) (@erikrikarddaniel)
- [#439](https://github.com/nf-core/metatdenovo/pull/439) - Remove dependency of `versions.yml` presence for eggnog and kofamscan databases (@erikrikarddaniel)

### `Dependencies`

| Tool         | Previous version | New version |
| ------------ | ---------------- | ----------- |
| cat          | 2.3.4            | 2.8         |
| samtools     | 1.21             | 1.23.1      |
| nf-schema    | 2.4.2            | 2.7.2       |
| subread      | 2.0.6            | 2.1.1       |
| trim-galore  | 0.6.10           | 2.1.0       |
| r-base       |                  | 4.5.3       |
| r-dplyr      |                  | 1.2.1       |
| r-readr      |                  | 2.2.0       |
| r-purrr      |                  | 1.2.2       |
| r-tidyr      |                  | 1.3.2       |
| r-stringi    |                  | 1.8.7       |
| r-stringr    |                  | 1.6.0       |
| r-data.table | 1.14.8           | 1.17.8      |
| r-dtplyr     | 1.3.1            | 1.3.3       |
| multiqc      | 1.3.0            | 1.3.5       |

(R packages without previous versions above were used but did not have specified versions as they were used as dependencies of r-tidyverse 2.0.0 which led to drifts in versions.)

### `Deprecated`

## v1.3.0 - [2025-08-29]

### `Added`

### `Changed`

- [#406](https://github.com/nf-core/metatdenovo/pull/406) - Updating modules and removing warnings before release 1.3.0 (@danilodileo)
- [#405](https://github.com/nf-core/metatdenovo/pull/405) - Upgrade EUKulele to 2.1.2. This appears to fix problems with downloads of certain databases (@erikrikarddaniel)
- [#404](https://github.com/nf-core/metatdenovo/pull/404) - Added new reference for SPAdes in CITATIONS.md (@danilodileo)
- [#394](https://github.com/nf-core/metatdenovo/pull/394) - allow unzipped input files (@erikrikarddaniel)
- [#389](https://github.com/nf-core/metatdenovo/pull/389) - template update to nf-core tools 3.3.2 plus module updates (@erikrikarddaniel)

### `Fixed`

- [#402](https://github.com/nf-core/metatdenovo/pull/402) - improve documentation for download of FigShare Diamond files (@erikrikarddaniel)
- [#402](https://github.com/nf-core/metatdenovo/pull/402) - allow the BBNorm process to only use 0.8 of the allocated memory not to fail on oversubscription of memory (@erikrikarddaniel)
- [#400](https://github.com/nf-core/metatdenovo/pull/400) - fix problems with `COLLECT_STATS` when single end reads are used; closes [#396](https://github.com/nf-core/metatdenovo/issues/396) (@erikrikarddaniel)
- [#398](https://github.com/nf-core/metatdenovo/pull/398) - make sure the EUKulele database directory is created if it doesn't exist (@erikrikarddaniel)
- [#391](https://github.com/nf-core/metatdenovo/pull/391),[#392](https://github.com/nf-core/metatdenovo/pull/392) - update the documentation and fix some inconsistencies in which output files are saved (@erikrikarddaniel)
- [#390](https://github.com/nf-core/metatdenovo/pull/390) - remove resource limits on full scale AWS tests to make it work (@erikrikarddaniel)

### `Dependencies`

### `Deprecated`

## v1.2.0 - [2025-06-18]

### `Added`

- [#373](https://github.com/nf-core/metatdenovo/pull/373) - Add module to save tsv with unique ORF Kofamscan hits to `<outdir>/summary_tables` (@erikrikarddaniel)
- [#366](https://github.com/nf-core/metatdenovo/pull/366) - Save amino acid sequences for HMMER hits (@erikrikarddaniel)

### `Changed`

- [#368](https://github.com/nf-core/metatdenovo/pull/368) - Added eukulele database name in filenames (@m3hdad)
- [#367](https://github.com/nf-core/metatdenovo/pull/367) - Gzip Transdecoder output (@erikrikarddaniel)
- [#359](https://github.com/nf-core/metatdenovo/pull/359) - Updated some descriptions and error messages in the json schema for better readability. Also made the input validation stricter in the hopes of preventing more errors during the pipeline run. (@herich0)
- [#352](https://github.com/nf-core/metatdenovo/pull/352) - Updated some modules (@erikrikarddaniel)

### `Fixed`

- [#380](https://github.com/nf-core/metatdenovo/pull/380) - Fix malformatted versions in two modules (@erikrikarddaniel)
- [#378](https://github.com/nf-core/metatdenovo/pull/378) - Add more nf-test tests (@erikrikarddaniel)
- [#377](https://github.com/nf-core/metatdenovo/pull/377) - Updated default nf-test (@erikrikarddaniel)
- [#376](https://github.com/nf-core/metatdenovo/pull/376) - Template update to nf-core tools 3.3.1 (@erikrikarddaniel)
- [#372](https://github.com/nf-core/metatdenovo/pull/372) - Fix bug in overall stats table creation for certain sample names (@erikrikarddaniel)
- [#371](https://github.com/nf-core/metatdenovo/pull/371) - Template update to nf-core tools 3.2.1 (@erikrikarddaniel)
- [#363](https://github.com/nf-core/metatdenovo/pull/363) - Handle duplicate names in taxonomies better (@erikrikarddaniel)
- [#362](https://github.com/nf-core/metatdenovo/pull/362) - Ensure correct Transdecoder publishing and test assertions (@m3hdad)
- [#361](https://github.com/nf-core/metatdenovo/pull/361) - Ensure `COLLECT_STATS` executes properly when trimming is skipped (@m3hdad).

### `Dependencies`

### `Deprecated`

## v1.1.1 - [2025-03-13]

### `Added`

### `Changed`

- [#364](https://github.com/nf-core/metatdenovo/pull/364) - Use `wget` not `gnu-wget` to fetch KofamScan database to improve arm64 support (@dslarm)
- [#352](https://github.com/nf-core/metatdenovo/pull/352) - Updated some modules (@erikrikarddaniel).

### `Fixed`

- [#352](https://github.com/nf-core/metatdenovo/pull/352) - Assign less memory to BBNorm to avoid getting killed (@erikrikarddaniel).

### `Dependencies`

### `Deprecated`

## v1.1.0 - [2025-02-25]

### `Added`

- [#331](https://github.com/nf-core/metatdenovo/pull/331) - Added nf-tests.
- [#320](https://github.com/nf-core/metatdenovo/pull/320) - added taxonomy directly with Diamond, part 2
- [#312](https://github.com/nf-core/metatdenovo/pull/312) - added taxonomy directly with Diamond, see `--diamond_dbs`.
- [#286](https://github.com/nf-core/metatdenovo/pull/286) - added an option to save the fasta file output from formatspades.nf module.
- [#285](https://github.com/nf-core/metatdenovo/pull/285) - added nf-test for default settings.
- [#280](https://github.com/nf-core/metatdenovo/issues/280) - Added minid option to bbmap_align module. Now the threshold for mapping a read to a contig is an identity of 0.9. The previous version of nf-core/metatdenovo used the default for BBMap, 0.76. This version might hence give slightly different results than the previous.
- [#271](https://github.com/nf-core/metatdenovo/issues/271) - Added flavor to SPADES modules.

### `Changed`

- [#332](https://github.com/nf-core/metatdenovo/pull/332) - Rearranged tree structure for local modules and local subworkflows.
- [#330](https://github.com/nf-core/metatdenovo/pull/330) - Update Usage.md.
- [#326](https://github.com/nf-core/metatdenovo/pull/326) - Clean up overall stats table.
- [#323](https://github.com/nf-core/metatdenovo/pull/323) - Modified param names for input of assembly and ORFs; added name params for output file naming.
- [#323](https://github.com/nf-core/metatdenovo/pull/323) - Removed default for `assembler` and `orf_caller` parameters.
- [#318](https://github.com/nf-core/metatdenovo/pull/318) - Template 3.2.0 update.
- [#311](https://github.com/nf-core/metatdenovo/pull/311) - Update modules and subworkflows.
- [#295](https://github.com/nf-core/metatdenovo/pull/295) - Update documentation.
- [#292](https://github.com/nf-core/metatdenovo/pull/292) - Specify memory to Megahit process.
- [#290](https://github.com/nf-core/metatdenovo/pull/290) - Template update to v2.14.1.
- [#283](https://github.com/nf-core/metatdenovo/pull/283) - Updated documentation about download databases manually.
- [#268](https://github.com/nf-core/metatdenovo/pull/268) - Don't save so many intermediate Megahit files by default.

### `Fixed`

- [#328](https://github.com/nf-core/metatdenovo/pull/328) - Fix BBDuk was passing only one sample.
- [#326](https://github.com/nf-core/metatdenovo/pull/326) - Fix resources for test cases.
- [#326](https://github.com/nf-core/metatdenovo/pull/326) - Fix output file names for Eukulele and Kofamscan.
- [#321](https://github.com/nf-core/metatdenovo/pull/321) - Fix how params.sequence_filter was called in BBDuk module.
- [#305](https://github.com/nf-core/metatdenovo/pull/305) - Make EUKulele counts output optional as it's not always created.
- [#269](https://github.com/nf-core/metatdenovo/pull/269) - Make Transdecoder work better with `-resume`.

### `Dependencies`

### `Deprecated`

## v1.0.1 - [2024-04-02]

### `Fixed`

- [#277](https://github.com/nf-core/metatdenovo/pull/277) - Fix mistake in how `--eukulele_db` parameter is handled. Remove possibility to use a list of dbs in the same run.
- [#277](https://github.com/nf-core/metatdenovo/pull/277) - Gzip user provided assembly files to avoid overwriting by assuming they're already zipped.

## v1.0.0 - [2024-02-15]

Initial release of nf-core/metatdenovo, created with the [nf-core](https://nf-co.re/) template.
