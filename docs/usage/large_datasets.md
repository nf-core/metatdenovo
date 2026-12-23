# nf-core/metatdenovo: Coping with large datasets

## Introduction

Large projects -- many samples, deep sequencing, or both -- can push Megahit past the memory available on a given system.
This page gives concrete starting points for three params that can bring memory use back down, in the order we'd suggest trying them, with the caveat below.
Later sections cover protein consolidation and mapping and counting on very large assemblies, with measured numbers.

Before any of that: the choice of assembler itself matters most.
Megahit (the pipeline's default, `--assembler megahit`) is substantially less memory-hungry than Spades (`--assembler spades`) for the same data, so if you're running Spades and hitting memory limits, switching to Megahit is the single biggest lever available -- try that before reaching for any of the three params below.

> [!WARNING]
> Only one of the assembly numbers below (`--bbnorm_target 50`) comes from real, reported experience.
> The rest are either Megahit's own documented presets or educated-guess starting points, not yet backed by our own benchmarks.
> Treat them as a first attempt, not a tuned recommendation, and please report back what worked (or didn't) for your dataset via a [GitHub issue](https://github.com/nf-core/metatdenovo/issues) -- that's how this page will get more precise over time.

## The order we'd suggest trying these in

1. **Digital normalization** (`--bbnorm`) -- reduces the total volume of read data going into the assembler, so it's the biggest single lever and the one to reach for first if you're far over budget.
2. **`--megahit_min_count`** -- a smaller, more surgical adjustment to Megahit's own graph construction; try this if normalization alone doesn't get you far enough, or if you'd rather not touch the input reads at all.
3. **`--megahit_k_min` / `--megahit_k_max` / `--megahit_k_step`** -- the most aggressive option, since it skips Megahit's most sensitive (and most memory-hungry) low-k iterations entirely. Treat this as a last resort.

See [Usage: Digital normalization](../usage.md#digital-normalization) and [Usage: Assembler options](../usage.md#assembler-options) for what each param does; this page is just about what values to try.

### 1. Digital normalization

Defaults are `--bbnorm_target 100` and `--bbnorm_min 5`.
In one >90-sample project combining metagenomics and metatranscriptomics, the default target of 100 was not enough to bring the assembly within reach -- lowering `--bbnorm_target` to `50` was needed to get close to a passing assembly.

Suggested ladder: try the default (100) first; if that's not enough, try 50; if still not enough, go lower still, expecting progressively more loss of low-abundance signal as you do.
We don't yet have a confirmed value below 50.
`--bbnorm_min` hasn't been tuned in practice yet -- lowering it (below the default of 5) would retain more of the low-abundance tail rather than discarding it, which is the opposite direction from lowering `--bbnorm_target`, so the two params can be adjusted somewhat independently.

### 2. `--megahit_min_count`

Megahit's own default is 2.
Megahit's presets don't offer a "large dataset" value for this one -- its `meta-sensitive` preset actually lowers it to 1 (for more sensitivity on small assemblies, the opposite goal).
As a starting hint, try 3 as a first, modest step up; we don't have a confirmed value for large datasets yet.

### 3. `--megahit_k_min` / `--megahit_k_max` / `--megahit_k_step`

Megahit itself documents a `meta-large` preset for this scenario -- `--k-min 27 --k-max 127 --k-step 10` -- described in its own `--help` text as intended for "large & complex metagenomes, like soil".
That's the best starting point we have, since it comes from Megahit's own authors rather than from our own testing.
Expect a real trade-off in sensitivity to low-coverage or short reads at these settings -- this is why it's the last lever to reach for, not the first.

## Recovering a Megahit run that was killed partway through

A large assembly can run for days, and Megahit steps up through an increasing series of k-mer sizes as it goes -- so a walltime limit, an out-of-memory kill, a spot-instance eviction, or any other hard stop can land partway through, after real progress has already been made.

`-resume` does not help here: Nextflow caches only tasks that finished, so a killed `MEGAHIT` task reruns from scratch.
Megahit itself, however, keeps checkpoints in its output directory and can continue from the last one with `megahit --continue`.
This section uses that, then hands the finished assembly back to the pipeline as a user-provided assembly (see [Assembler options](../usage.md#assembler-options)).

> [!WARNING]
> Don't run `nextflow clean` on the run, and don't move or delete the work directory, before completing the recovery below.
> Megahit records every input read file's absolute path at the time it started, and expects the exact same paths (the ones Nextflow staged as symlinks in the task's own work directory) to still resolve when it resumes.

### 1. Find the failed task's work directory

If the run just failed, Nextflow prints it directly in the error output:

```console
Error executing process > 'NFCORE_METATDENOVO:METATDENOVO:MEGAHIT (megahit_assembly)'
...
Work dir:
  /path/to/work/3f/8a1b2c...
```

If you're coming back to this later, or the run is still going and you want to check without stopping it, look it up instead:

```bash
nextflow log <run-name-or-session-id> -f hash,process,status,workdir | grep MEGAHIT
```

(`nextflow log` with no arguments lists recent run names/session IDs.)

### 2. Confirm there's a checkpoint to resume from

```bash
cd /path/to/work/3f/8a1b2c...
ls megahit_out/
```

When running, nf-core/metatdenovo doesn't set Megahit's `-o` explicitly, so Megahit always writes to `megahit_out/` inside the task's own work directory. If you see `checkpoints.txt`, `options.json` and a populated `intermediate_contigs/`, there's a checkpoint to resume from. `tail megahit_out/log` shows how far it got -- e.g. a last line like `Extracting solid (k+1)-mers and building sdbg for k = 69` means every earlier k was completed and only that in-progress step needs to be redone.

If `checkpoints.txt` doesn't exist yet, Megahit hadn't reached its first checkpoint -- there's nothing to resume, and a fresh run is the only option (in practice rare, since the first checkpoint comes early relative to the k-mer stages that take days).

### 3. Make sure the recovery environment has enough resources

`megahit --continue` re-reads every original setting -- including `-t`/`-m` -- from `megahit_out/options.json` and ignores anything passed alongside `--continue` on the command line, so you can't scale threads/memory down for the resume. Whatever machine you run it on needs at least as much CPU and RAM as the original task had (the pipeline's `process_high` label, `conf/base.config` -- 12 CPUs / 72 GB by default, more if the task had already retried).

### 4. Resume Megahit itself, from inside the work directory

Use the exact same container the task used, so the Megahit version matches -- find it in that same work directory's `.command.run` (search for the image reference, e.g. `grep -o '"[^"]*megahit[^"]*"' .command.run`, or for whichever container line your executor prints).

Docker:

```bash
docker run --rm -v "$(pwd)":/data -w /data <image-from-.command.run> megahit --continue -o megahit_out
```

Singularity/Apptainer:

```bash
singularity exec -B "$(pwd)":/data --pwd /data <image-from-.command.run> megahit --continue -o megahit_out
```

Or, if you have the exact same Megahit version available natively (e.g. via conda), just run `megahit --continue -o megahit_out` directly -- no container needed.

Megahit logs `passing check point N` for every step it skips before it gets back to real work, so you'll see immediately whether it picked up where it left off rather than starting over.

### 5. Hand the finished assembly back to the pipeline

Once it finishes, the assembly is `megahit_out/<prefix>.contigs.fa` (uncompressed -- the pipeline's own `.gz` step hasn't run yet, and doesn't need to; `--user_assembly` accepts either). Copy it somewhere durable, then start a **new** pipeline run pointing at it instead of `--assembler megahit`:

```bash
nextflow run nf-core/metatdenovo -profile docker --outdir results/ --input samples.csv \
    --user_assembly /path/to/megahit_assembly.contigs.fa \
    --user_assembly_name megahit_assembly
```

This is a fresh run, not a `-resume` of the original session.
`--user_assembly` skips the reads-to-assembly steps (read merging, digital normalization, the assembler itself), so nothing upstream of the assembly is redone.

## Protein consolidation on very large assemblies

Protein consolidation runs by default.
Its first steps, `FORMAT_LOCUSCONSOLIDATE` and `FORMAT_LOCUSFAA`, sort on disk instead of in memory, so they need free space in the work directory: a few times the size of the uncompressed proteins.
`COLLECT_PROTEINCONSOLIDATE` and `COLLECT_LOCUSCONSOLIDATE`, which make the counts tables, also sort on disk.
On an assembly of 82 million contigs with three ORF sources and 95 samples, they took 1.7 and 1.1 hours and needed 4 GB of memory each.

`MMSEQS_CREATETSV`, later in the clustering, needed 15 GB on the same assembly, more than its default allowance of 6 GB, doubled on one retry.
Give it more memory in a config file passed with `-c`:

```groovy
process {
    withName: '.*:MMSEQS_FASTA_CLUSTER:MMSEQS_CREATETSV' {
        memory = 24.GB
    }
}
```

Or turn the step off with `--skip_protein_consolidation`; see [Protein consolidation](../usage.md#consolidating-calls-for-the-same-gene) for what that costs.

## Mapping and counting on very large assemblies

The defaults suit most assemblies.
On very large ones, mapping and counting need more than the defaults, and some steps need much less than they ask for.
These peaks are from an assembly of 82 million contigs, with reads from 95 samples.
That run gave `BBMAP_ALIGN` and `SAMTOOLS_SORT` 48 CPUs and 400 GB, and the other `process_medium` steps 24 CPUs and 200 GB, so the CPU column is out of those:

| Process                               | Default (CPUs / memory) | Peak memory              | CPUs used (median) |
| ------------------------------------- | ----------------------- | ------------------------ | ------------------ |
| `BBMAP_ALIGN`                         | 6 / 36 GB               | 320–339 GB               | 47 of 48           |
| `SAMTOOLS_SORT`                       | 6 / 36 GB               | 48–74 GB (at 48 threads) | 3.7 of 48          |
| `FEATURECOUNTS_CDS`                   | 6 / 36 GB               | 42–68 GB                 | 1.2 of 24          |
| `SAMTOOLS_TRIMHEADER`                 | 6 / 36 GB               | 25–29 GB                 | 4.1 of 24          |
| `SAMTOOLS_IDXSTATS`                   | 1 / 12 GB               | 15–17 GB                 | 1                  |
| `SAMTOOLS_INDEX`                      | 2 / 12 GB               | 9–12 GB                  | 2.5                |
| `SAMTOOLS_STATS`, `SAMTOOLS_FLAGSTAT` | 1 / 6 GB                | 5.5–5.7 GB               | ≤ 1                |

Memory is doubled on one retry after a task runs out of it, so with the defaults `SAMTOOLS_IDXSTATS` and `FEATURECOUNTS_CDS` succeed on their second attempt here.
BBMap's peak is close to the Java heap it was given, 90% of the task's memory, so it shows what the run allowed, not what BBMap needed.

Three things matter when you set these in a config file passed with `-c`:

- Nextflow reserves what a task requests, not what it uses.
  A step that asks for as much as `BBMAP_ALIGN` waits for a whole mapping slot to free up.
  By default, `SAMTOOLS_SORT`, `SAMTOOLS_TRIMHEADER` and `FEATURECOUNTS_CDS` share the `process_medium` label with `BBMAP_ALIGN`, so raising that label for BBMap raises them too.
  On one run, sorts queued behind the mapping for days and then delayed the last mapping tasks by about 5 hours.
  Ask for what the step uses, so that it can run beside the mapping.
- `samtools sort` uses at least 768 MB per thread, its default `-m`, so more CPUs raise its memory without making it much faster.
  Here it used 1.0–1.5 GB per thread.
  `featureCounts` also used little more than one CPU.
- On `-resume`, a step runs again if a resource its script uses changes.
  For `SAMTOOLS_SORT` and `FEATURECOUNTS_CDS` that is `cpus`, not `memory`; for `BBMAP_ALIGN` it is both.

For example:

```groovy
process {
    withName: 'BBMAP_ALIGN' {
        cpus   = 48
        memory = 400.GB
    }
    withName: 'SAMTOOLS_SORT' {
        cpus   = 8
        memory = { 48.GB * task.attempt }
    }
    withName: 'FEATURECOUNTS_CDS' {
        cpus   = 2
        memory = { 80.GB * task.attempt }
    }
}
```

### Watching the mapping rate

The pipeline prints each sample's mapping rate when its alignment finishes, for example `[BBMap] sample1: 26.3716% mapped`.
On a long run, `grep '\[BBMap\]' .nextflow.log` shows how the samples map so far.
A low rate means that the assembly does not represent the sample well, and with 15% against 60% it can be worth stopping the run early.
A resumed run prints the rate of every sample that is cached again.
