# Genomics Batch Runner v03

A simple way to process one or more sequencing samples from **FASTQ or BAM to annotated VCFs**. The runner asks a few questions, shows the input files it found, and processes samples one at a time.

## Quick start

Keep these scripts in the same folder:

- `genomics_batch_runner_v03.sh` - interactive batch controller
- `samtools_create_bam_v04.sh` - aligns paired FASTQs and creates a sorted, duplicate-marked, indexed BAM
- `comprehensive_variant_pipeline_v13.sh` - calls and annotates variants across the selected assay
- `selective_variant_pipeline_v06.sh` - calls and annotates variants for selected genes or regions
- `prioritize_variants_v02.sh` - optional filtering of finalized VCFs by novelty and ClinVar significance

You also need the required bioinformatics programs installed and a compatible **hg19 or hg38 reference bundle** with dbSNP, ClinVar, and Ensembl annotation files.

Start the interactive runner:

```bash
chmod +x genomics_batch_runner_v03.sh
./genomics_batch_runner_v03.sh
```

## What to enter

1. **Choose samples:** one sample, multiple samples, or a CSV list. For direct entry, use sample prefixes separated by commas, such as `./sampleA, ../reads/sampleB`. The runner searches only the specified directory, **not subdirectories**, and shows the matched FASTQ pairs before starting. You can also point to an existing BAM (for example, `./sampleA.bam`).
2. **Choose reference:** hg19 or hg38, then enter the matching reference-bundle directory.
3. **Choose assay:** WGS, WES, or targeted.
4. **Choose pipeline:** comprehensive or selective.
   - **Comprehensive** performs general variant calling. You can enter an optional assay target BED (`.bed` or `.bed.gz`), which **restricts** calling to those intervals.
   - **Selective** calls only the genes, gene lists, regions, and/or BED you specify. These are **combined** (union), so a BED entered here is **added** to the genes and regions. Do not enter a whole-exome capture BED here unless you want the whole exome called.
5. **Review options:** 8 threads, structural variants `auto`, copy-number variants off, and prioritization off by default. The runner passes `--fast-qc` to the variant pipelines to skip time-consuming full-BAM QC, **not** FASTQ quality analysis.
6. **Choose output folder:** review all resolved inputs and settings, then confirm to start.

**Structural variants (SV):** `auto` uses each pipeline's own default. That means DELLY runs for comprehensive WGS and is off for comprehensive WES/targeted and for selective runs. Choose `yes` to force it on or `no` to force it off; the review screen shows what will actually run. In selective mode, DELLY runs **genome-wide**, not just in your selected regions.

**Note:** Annotation with dbSNP, ClinVar, and Ensembl is always part of the variant pipelines. CNV processing is not available in this runner until a validated model is configured.

## Example: multiple samples

When prompted for multiple direct inputs:

```text
./sampleA, ./sampleB, ../other_reads/sampleC
```

The runner looks for matching paired FASTQs (including `_R1/_R2`, `.R1/.R2`, `_1/_2`, and `-1/-2` styles), or an existing BAM for each sample. It displays the files it found so you can check them before processing.

For CSV input, use either:

```csv
sample,bam
sampleA,/path/to/sampleA.bam
```

or paired FASTQ columns (add more `r1_lN,r2_lN` pairs for more lanes):

```csv
sample,r1_l1,r2_l1
sampleA,/path/to/sampleA-1.fq.gz,/path/to/sampleA-2.fq.gz
```

## Outputs and logs

For a sample named `sampleA`, output is organized under your chosen root directory:

```text
results/
├── sampleA_bam/                 # Created when starting from FASTQs
├── sampleA_vcf_comp/            # Or sampleA_vcf_sel/ for selective mode
├── sampleA_vcf_prioritized/     # Only when prioritization is enabled
└── batch_logs/
    └── batch_<timestamp>/
        ├── batch_runner.log
        ├── batch_summary.tsv
        ├── batch_config.json    # settings, runner version, script paths, resolved SV behavior
        └── <sample-specific logs>
```

The VCF directory contains the annotated VCF, PASS VCF, SNP/indel subsets, and applicable additional outputs. Prioritization defaults to **PASS variants without a dbSNP rs identifier OR variants classified Pathogenic/Likely pathogenic in ClinVar**. It does not prioritize SV or CNV files.

If a sample fails, the runner logs the error and continues with the next sample. It does **not** overwrite existing outputs. Check `batch_summary.tsv` and `batch_runner.log` after each run.

## Command-line use (optional)

The wizard is easiest, but the runner also accepts command-line arguments:

```bash
./genomics_batch_runner_v03.sh --sample ./sampleA --bundle /path/to/hg19_bundle --build hg19 --assay targeted --pipeline comprehensive -t ./panel_targets.bed -o ./results --yes
```

Run `./genomics_batch_runner_v03.sh --help` for the full argument list. Use `--yes` only after checking that your inputs and settings are correct.

## What changed from v02

- Uses `comprehensive_variant_pipeline_v13.sh` and `selective_variant_pipeline_v06.sh` (3.3), whose small-variant calls are identical at any thread count.
- SV default is now `auto` (see above). v02 labelled SV as "on", but it only ran for comprehensive WGS, and it ran genome-wide for every selective run.
- The BED question now comes after the pipeline choice and explains whether the BED restricts or adds loci. Unsupported BED types are rejected before any alignment starts.
- Comma-separated gene-list paths in the wizard are now handled correctly.
- Child scripts can no longer consume the remaining sample list from standard input.
- 3.2: uses `samtools_create_bam_v04.sh`, which makes alignments independent of the thread count.
- 3.1: dot-separated FASTQ names such as `HG002.novaseq.pcr-free.35x.R1.fastq.gz` are recognized. Clearer errors when a directory does not exist or no FASTQ matches the prefix.

For full details on every script, see [`README_Genomics_Pipeline_v07.md`](README_Genomics_Pipeline_v07.md).
