# Genomics processing pipeline - complete README

**Scripts documented:** `genomics_batch_runner_v03.sh`, `samtools_create_bam_v04.sh`, `comprehensive_variant_pipeline_v13.sh`, `selective_variant_pipeline_v06.sh`, and `prioritize_variants_v02.sh`.

**README version:** v07, for the release containing runner v03, BAM creator v04, comprehensive v13 and selective v06.

This README documents the script implementations, including their defaults, commands, expected inputs, and output conventions. Internal version strings now match the release filenames (see Section 9).

## 1. Start here

### What each script does

| Script | Input | Purpose | Main output |
|---|---|---|---|
| `genomics_batch_runner_v03.sh` | One or more FASTQ pairs or existing BAMs | Interactive or command-line orchestration of the entire workflow | Per-sample BAM/VCF folders, batch logs and status summary |
| `samtools_create_bam_v04.sh` | Paired-end FASTQs | Align reads with BWA-MEM, combine lanes, fix mates, sort, mark duplicates and index | Coordinate-sorted, duplicate-marked `.bam` and `.bam.bai` |
| `comprehensive_variant_pipeline_v13.sh` | Prepared BAM | Call and annotate small variants across the applicable assay scope; optional SV/CNV stages | Annotated VCF, PASS-only VCF, gVCF, subsets, QC |
| `selective_variant_pipeline_v06.sh` | Prepared BAM plus genes, regions, list or BED | Call and annotate small variants within the **union** of selected loci | Same major VCF products, limited to selected loci |
| `prioritize_variants_v02.sh` | Annotated small-variant VCF | Select records without a dbSNP rs ID and/or with ClinVar P/LP annotations | Prioritized VCF, index, audit and summary |

**Recommended workflow:** Use the batch runner for routine processing. Run the individual scripts when you need more control, are testing one stage, or want to prioritize an existing VCF.

### Quick start A: batch runner (recommended)

Place the five scripts in the same directory, using the exact release filenames above, then run:

```bash
chmod +x *.sh
./genomics_batch_runner_v03.sh
```

Follow the interactive prompts to choose samples, reference build, reference bundle, assay, comprehensive/selective pipeline, options and output root. Review the resolved FASTQ pairs/BAMs and final settings before confirming.

**For a shorter, operator-focused guide, see [`README_genomics_batch_runner_v03.md`](README_genomics_batch_runner_v03.md).**

### Quick start B: run scripts individually

The commands below are examples. Replace `SAMPLE`, filenames and reference paths with your own. **Use the reference build against which the BAM was aligned.**

**1. FASTQ to BAM:**

```bash
./samtools_create_bam_v04.sh -s SAMPLE -r /references/hg38.analysisSet.fa -r1 SAMPLE-1.fq.gz -r2 SAMPLE-2.fq.gz -o ./SAMPLE_bam -p 8
```

**2. BAM to annotated VCF (comprehensive):**

```bash
./comprehensive_variant_pipeline_v13.sh -s SAMPLE -b ./SAMPLE_bam/SAMPLE.bam --bundle /references/genomic_reference_bundle_hg38 -a wgs -o ./SAMPLE_vcf_comp -p 8 --fast-qc --skip-cnv
```

**Or BAM to VCF (selected genes):**

```bash
./selective_variant_pipeline_v06.sh -s SAMPLE -b ./SAMPLE_bam/SAMPLE.bam --bundle /references/genomic_reference_bundle_hg38 -a wgs -g BRCA1 BRCA2 -o ./SAMPLE_vcf_sel -p 8 --fast-qc
```

**3. Prioritize the annotated PASS variants:**

```bash
./prioritize_variants_v02.sh -i ./SAMPLE_vcf_comp -o ./SAMPLE_vcf_prioritized --mode combined -p 8
```

The BAM-to-VCF scripts **do not perform alignment**; supply a previously aligned, coordinate-sorted, duplicate-marked BAM. The prioritization script **does not call variants**; supply an annotated VCF from a prior run.

## 2. Requirements and preparation

### System tools

Use Linux with Bash, Python 3 and the command-line bioinformatics tools required by the chosen stages:

| Tool | Used for |
|---|---|
| `bwa` | FASTQ alignment in BAM creator |
| `samtools` | BAM sorting, mate correction, duplicate marking, indexing, header inspection and QC |
| `bcftools` | Small-variant calling, annotation, filtering, VCF indexing and VCF operations |
| `python3` | Batch input resolution, interval/probe logic, metadata and prioritization |
| `delly` | Optional structural variant discovery |
| `gatk` | Optional gCNV processing when properly configured |

Some script stages also use common Unix utilities (`awk`, `sort`, `grep`, etc.) and Python standard-library modules. Optional tools and reference resources affect which stages can execute. Inspect each script's `--help` and its startup validation when setting up a new environment.

### Reference bundle

The variant pipelines accept `--bundle DIR`, which automatically resolves reference and annotation files for one genome build. **Do not mix hg19 and hg38 resources in the same bundle.**

| Resource | hg38 bundle example | hg19 bundle example |
|---|---|---|
| FASTA | `hg38.analysisSet.fa` (recommended) or `hg38.p14.fa` | `hg19.fa` |
| dbSNP | `dbsnp.GRCh38.p14.UCSC.vcf.gz` | `dbsnp.GRCh37.UCSC.vcf.gz` |
| ClinVar | `clinvar.GRCh38.p14.UCSC.vcf.gz` | `clinvar.GRCh37.hg19_compatible.UCSC.vcf.gz` |
| Ensembl annotation | `Homo_sapiens.GRCh38.116.UCSC.sorted.gff3.gz` | `Homo_sapiens.GRCh37.87.UCSC.sorted.gff3.gz` |
| gnomAD genomes/exomes | Optional, compatible normalized VCFs | Optional, compatible normalized VCFs |

**Choosing the hg38 FASTA.** Use `hg38.analysisSet.fa`, the GRCh38 no-alt analysis set: primary chromosomes, unlocalized and unplaced contigs, and the Epstein–Barr virus decoy, without alt haplotypes or fix patches, and with the chrY pseudoautosomal regions masked. `hg38.p14.fa` also contains 351 alt and 166 fix contigs. Because BWA is not run in ALT-aware mode, reads in the regions those contigs duplicate receive mapping quality 0 and are excluded from calling. The annotation files are shared by both FASTAs, because the primary chromosomes are identical.

The bundle must have an indexed FASTA (`.fai`), and compressed VCFs should have compatible indexes. BAM creation additionally requires the BWA index for the FASTA. Contig names, coordinates, reference alleles and annotations must agree with the selected build. In the batch runner, dbSNP, ClinVar and Ensembl GFF3 resources are mandatory. Optional gnomAD files add population annotations when available.

**Important hg19 caveat:** The variant scripts intentionally omit mitochondrial dbSNP/ClinVar annotation for hg19 because the UCSC hg19 mitochondrial reference differs from the annotation reference.

### Verify sample ID in an existing BAM

The variant scripts normally require `-s` to match the BAM `@RG SM` field, which may **not** match the BAM filename. For example, `6466054.genome.bam` can contain `SM:6466054`.

```bash
samtools view -H SAMPLE.bam | grep '^@RG'
```

Use the value following `SM:` for `-s`. The batch runner reads and uses the unique `@RG SM` automatically for variant calling, while retaining the input prefix for its directory names. `--allow-sample-mismatch` exists for individual variant scripts but should not be the routine fix for inconsistent sample names.

## 3. Batch runner: `genomics_batch_runner_v03.sh`

### Purpose and behavior

The batch runner coordinates FASTQ-to-BAM creation (when needed), comprehensive or selective variant calling, and optional prioritization. It handles multiple samples **sequentially**, using the configured number of threads within each sample. It records individual failures and continues to later samples. It does not overwrite existing outputs; it can reuse an existing valid BAM and an existing finalized VCF directory.

### Interactive mode

```bash
./genomics_batch_runner_v03.sh
```

The wizard asks for:

1. Input mode: one sample prefix, comma-separated sample prefixes, or a CSV manifest.
2. Reference build: hg38 or hg19; and matching bundle directory.
3. Assay: WGS, WES or targeted.
4. Variant pipeline: comprehensive or selective. Comprehensive then asks for an optional **assay target BED**, which restricts calling. Selective asks for at least one gene, gene list, region or **BED selector**; all selectors are combined as a **union**.
5. Options: threads, SV (`auto`/`yes`/`no`), CNV and prioritization.
6. Output root, then input and settings confirmation.

**Batch defaults:** 8 threads per sample; SV `auto`; CNV disabled; prioritization disabled; prioritization mode `combined` if enabled. The batch runner always passes `--fast-qc` to the variant pipeline, which skips expensive whole-BAM QC tasks. It is **not** the external FastQC application.

**SV policy.** `auto` passes no SV flag, so each pipeline's own default applies. `--enable-sv` forces DELLY on and `--skip-sv` forces it off. The review screen and `batch_config.json` both state what will actually happen:

| Pipeline / assay | `auto` (default) | `--enable-sv` | `--skip-sv` |
|---|---|---|---|
| Comprehensive WGS | DELLY on | on | off |
| Comprehensive WES / targeted | off | on (exploratory) | off |
| Selective (any assay) | off | on, **genome-wide** (not restricted to the selected loci) | off |

**BED meaning depends on the pipeline.** In comprehensive mode, `-t` is the assay target BED (`.bed` or `.bed.gz`) and restricts calling. In selective mode, `-t` is an extra selector (uncompressed `.bed`) that is **added** to the genes and regions. Do not supply a whole-exome capture BED to selective mode unless you want the whole exome called. The runner rejects BED types the chosen pipeline cannot read before any alignment starts.

**CNV warning:** Although a CNV menu option exists, enabling CNV in this batch runner currently terminates with an explicit error because a validated gCNV model has not been integrated. For gCNV preparation/CASE processing, use the individual variant scripts with appropriate models.

### Direct sample prefixes and FASTQ matching

For direct input, supply the **sample prefix**, not the complete read filename:

```text
./SAMPLE
```

Examples of recognizable paired filenames in the same directory include:

```text
SAMPLE-1.fq.gz       SAMPLE-2.fq.gz
SAMPLE_1.fastq.gz    SAMPLE_2.fastq.gz
SAMPLE_R1.fastq.gz   SAMPLE_R2.fastq.gz
SAMPLE.R1.fastq.gz   SAMPLE.R2.fastq.gz
SAMPLE_L001_R1_001.fastq.gz   SAMPLE_L001_R2_001.fastq.gz
```

The prefix you enter must be the **entire filename stem** before the read tag. For `HG002.novaseq.pcr-free.35x.R1.fastq.gz`, enter `path/to/HG002.novaseq.pcr-free.35x`. The FASTQ-derived sample ID becomes the BAM `@RG SM` and the VCF basename. Use a CSV manifest to assign shorter IDs such as `HG002`.

The matcher is **nonrecursive**. It searches the directory containing the supplied prefix, recognizes complete R1/R2 pairs, and rejects ambiguous or incomplete pairs. A direct input ending in `.bam` is treated as an explicit BAM path; a prefix whose corresponding `PREFIX.bam` exists also selects that BAM. A trailing `-` on a FASTQ prefix is normalized, but omitting it is clearer.

For multiple samples, enter comma-separated prefixes at the prompt, or repeat `--sample` on the command line.

### CSV manifest input

**Existing BAMs:**

```csv
sample,bam
SAMPLE_A,/data/SAMPLE_A.bam
SAMPLE_B,/data/SAMPLE_B.bam
```

**FASTQ pairs:**

```csv
sample,r1_l1,r2_l1,r1_l2,r2_l2
SAMPLE_A,/data/A_L001_R1.fq.gz,/data/A_L001_R2.fq.gz,/data/A_L002_R1.fq.gz,/data/A_L002_R2.fq.gz
SAMPLE_B,/data/B_R1.fq.gz,/data/B_R2.fq.gz,,
```

Manifest paths are interpreted relative to the CSV file's directory when not absolute. R1/R2 columns must form complete pairs. A manifest uses one input type per CSV. Duplicate sample IDs are rejected.

### Noninteractive examples

**Two FASTQ samples, comprehensive:**

```bash
./genomics_batch_runner_v03.sh --sample /data/SAMPLE_A --sample /data/SAMPLE_B --bundle /references/genomic_reference_bundle_hg38 --build hg38 --assay targeted --pipeline comprehensive -o ./batch_results -p 8 --yes
```

**BAM manifest, selective genes:**

```bash
./genomics_batch_runner_v03.sh --manifest ./samples.csv --bundle /references/genomic_reference_bundle_hg19 --build hg19 --assay wes --pipeline selective -g BRCA1 -g BRCA2 -o ./selective_batch --skip-sv --yes
```

**Comprehensive with prioritization:**

```bash
./genomics_batch_runner_v03.sh --sample ./SAMPLE --bundle /references/genomic_reference_bundle_hg38 --build hg38 --assay wgs --pipeline comprehensive --prioritize --priority-mode combined -o ./results --yes
```

`--yes` bypasses both confirmation prompts. Use it only after verifying inputs and paths. For the full CLI option list:

```bash
./genomics_batch_runner_v03.sh --help
```

### Batch options reference

| Option | Meaning |
|---|---|
| `--sample PATH` | Direct BAM path or FASTQ/BAM sample prefix; repeatable |
| `--manifest FILE` | CSV sample manifest; alternative to `--sample` |
| `--bundle DIR`, `--build hg19\|hg38` | Reference bundle and expected build |
| `--assay wgs\|wes\|targeted` | Assay category |
| `--pipeline comprehensive\|selective` | Variant pipeline choice |
| `-t, --targets BED` | Comprehensive: assay target BED (`.bed`/`.bed.gz`) restricting calling. Selective: extra BED selector (`.bed`), unioned with other selectors |
| `-g, --gene SYMBOL` | Selective gene; repeatable |
| `--list FILE` | Selective gene-list CSV/TSV; repeatable |
| `--region REGION` | Selective genomic region; repeatable |
| `--gene-padding N` | Expand selected gene loci |
| `-p, --threads N` | Threads per sample; default 8 |
| `--skip-sv`, `--enable-sv` | Force SV off/on; default `auto` follows each pipeline (see SV policy) |
| `--skip-cnv`, `--enable-cnv` | CNV option; enabling currently rejected in batch mode |
| `--prioritize` | Run prioritizer after successful variant calling |
| `--priority-mode MODE` | Choose one of five prioritization modes |
| `--include-nonpass` | Prioritize canonical VCF including non-PASS records |
| `-o, --outdir DIR` | Output root; default `./results` |
| `--bam-script FILE`, `--comprehensive-script FILE`, `--selective-script FILE`, `--prioritization-script FILE` | Override script paths |
| `--yes` | Noninteractive confirmation |

### Batch output layout

```text
batch_results/
├── SAMPLE_A_bam/                 # FASTQ input only
│   ├── SAMPLE_A.bam
│   └── SAMPLE_A.bam.bai
├── SAMPLE_A_vcf_comp/            # or SAMPLE_A_vcf_sel/
│   ├── SAMPLE_A.vcf.gz
│   ├── SAMPLE_A.pass.vcf.gz
│   ├── SAMPLE_A.g.vcf.gz
│   ├── SAMPLE_A.snps.vcf.gz
│   ├── SAMPLE_A.indels.vcf.gz
│   ├── QC/
│   └── ...
├── SAMPLE_A_vcf_prioritized/     # only if enabled
│   └── ...
└── batch_logs/
    └── batch_YYYYMMDD_HHMMSS_PID/
        ├── batch_runner.log
        ├── batch_summary.tsv
        ├── batch_config.json
        └── SAMPLE_A.vcf.log
```

Actual VCF basenames follow the BAM `@RG SM`, which may differ from the input prefix used for the folder. `batch_config.json` records the settings, runner version, the exact script paths used, and the resolved SV behavior. The `batch_summary.tsv` records `sample`, `input_type`, `bam_status`, `vcf_status`, `priority_status`, `result`, and `message`. Per-sample BAM, VCF and prioritization logs are written when those stages execute.

## 4. FASTQ to BAM: `samtools_create_bam_v04.sh`

### Required arguments

| Argument | Description |
|---|---|
| `-s, --sample SAMPLE` | Sample ID and BAM basename; written to BAM `SM` read-group field |
| `-r, --reference REF.FA` | Matching reference FASTA with `.fai` and BWA index |
| `-r1, --read1 ...` | One or more R1 FASTQs, in lane order |
| `-r2, --read2 ...` | Matching R2 FASTQs, same lane order |
| `-o, --outdir DIR` | Output directory |
| `-p, --threads N` | Threads, default 8 |
| `--library ID` | Shared library ID; default `SAMPLE.lib1` |

### One-lane and multi-lane examples

```bash
./samtools_create_bam_v04.sh -s HG002 -r /references/hg38.analysisSet.fa -r1 HG002_L001_R1.fastq.gz -r2 HG002_L001_R2.fastq.gz -o ./HG002_bam -p 8
```

```bash
./samtools_create_bam_v04.sh -s HG002 -r /references/hg38.analysisSet.fa -r1 HG002_L001_R1.fastq.gz HG002_L002_R1.fastq.gz -r2 HG002_L001_R2.fastq.gz HG002_L002_R2.fastq.gz -o ./HG002_bam -p 8
```

### Processing details

Each R1/R2 pair is aligned separately with `bwa mem` and its own read group. BWA-MEM runs with a fixed input batch size (`-K 100000000`), so the BAM is identical for any `-p`; only the `@PG` command lines differ. The script names lanes by input order (`L001`, `L002`, etc.) and uses read-group fields `ID`, `SM`, `LB`, `PL=ILLUMINA`, and `PU`. It name-sorts alignments, merges lanes **before** mate correction, runs `samtools fixmate -m`, coordinate-sorts, and performs `samtools markdup`. Duplicates are **marked**, not removed. The final BAM is indexed and checked with `samtools quickcheck`.

**Multiple libraries:** This version uses one shared `LB` for all input lanes. Do not mix independently prepared libraries under one `LB`; the script does not accept a separate library ID per lane.

**Outputs:** `OUTDIR/SAMPLE.bam` and `OUTDIR/SAMPLE.bam.bai`. The script refuses to overwrite an existing final BAM or index. Successful runs remove temporary work files; failed runs retain a temporary working directory for diagnosis.

## 5. Comprehensive BAM to VCF: `comprehensive_variant_pipeline_v13.sh`

### When to use

Use comprehensive processing for a prepared BAM when you want the pipeline's general small-variant callset for the specified assay. A BED is optional. For WGS, WES and targeted assays, choose the correct `-a` value. A supplied `-t` BED constrains small-variant calling to those intervals.

**Target BED handling (v12+).** The BED is validated, sorted in reference order, and merged (overlapping and abutting intervals are combined) into `intermediate/SAMPLE.calling_targets.bed`, which is used for calling. Intervals on contigs absent from the reference are dropped with a warning and listed in `QC/SAMPLE.calling_targets_dropped.tsv`. If no interval matches the reference (for example `1` versus `chr1` naming), the run stops. Coverage QC and CNV use the BED as supplied.

### Required and common arguments

| Argument | Description |
|---|---|
| `-s, --sample SAMPLE` | BAM `@RG SM` sample name |
| `-b, --bam FILE` | Coordinate-sorted, duplicate-marked BAM |
| `-a, --assay wgs\|wes\|targeted` | Assay type |
| `--bundle DIR` | Preferred reference/annotation input |
| `-o, --outdir DIR` | Output directory; standalone default `SAMPLE_variants` |
| `-p, --threads N` | Threads; standalone default 4 |
| `-t, --targets BED` | Optional target BED (`.bed` or `.bed.gz`); validated, sorted and merged before calling |
| `--fast-qc` | Skip full-BAM flagstat, stats and coverage QC |
| `--sequential-calling` | Run one contig at a time instead of `-p` at once (same output; much slower, normally not needed) |
| `--skip-sv` | Disable DELLY discovery |
| `--enable-sv` | Enable exploratory DELLY discovery for WES/targeted |
| `--skip-cnv` | Disable GATK CNV stage |
| `--skip-annotation` | Disable dbSNP/ClinVar/Ensembl annotation |

### Examples

**WGS, annotation and small variants, without CNV:**

```bash
./comprehensive_variant_pipeline_v13.sh -s HG002 -b ./HG002_bam/HG002.bam --bundle /references/genomic_reference_bundle_hg38 -a wgs -o ./HG002_vcf_comp -p 8 --fast-qc --skip-cnv
```

**Targeted assay with BED, no SV or CNV:**

```bash
./comprehensive_variant_pipeline_v13.sh -s T001 -b ./T001.bam --bundle /references/genomic_reference_bundle_hg19 -a targeted -t ./panel_targets.bed -o ./T001_vcf_comp -p 8 --skip-sv --skip-cnv
```

### Key workflow stages

1. Validate the BAM, reference build, annotation inputs and sample identity.
2. Perform BAM/assay QC and independent sex/ploidy inference using built-in exonic gene probes (see below). Uncertain inference is reported rather than terminating the run.
3. Call small variants using `bcftools mpileup` and `bcftools call`, with whole-contig parallel partitioning when applicable. With a target BED, each parallel worker receives only the merged intervals on its own contigs. Produce a gVCF, check it for duplicate variant records (the run stops if any are found), and derive variant calls.
4. Annotate with dbSNP, ClinVar, Ensembl consequence information and optional gnomAD population fields.
5. Apply **soft filters**; retain filtered variants in the canonical VCF and separately export PASS-only records.
6. Export SNP, indel and mitochondrial subsets when applicable. Optionally run DELLY SV discovery and GATK CNV preparation/CASE calling.

### Variant filtering defaults

| Option | Default | Meaning |
|---|---:|---|
| `--min-qual` | 20 | Site QUAL soft-filter threshold |
| `--min-dp` | 5 | Site depth soft-filter threshold |
| `--max-mq0f` | 0.10 | Maximum zero-mapping-quality fraction |
| `--max-sp` | 60 | Strand-bias threshold |
| `--min-plgq` | 20 | PL-derived genotype confidence threshold for SNVs |
| `--min-plgq-indel` | 0 (off) | Same for indels; off by default because PLGQ does not separate true from false bcftools indels |

The scripts retain native bcftools `GQ` but use `FORMAT/PLGQ` for the specified confidence filtering. HWE, ExcessHet and MAF are not reported as single-sample inference metrics.

### SV, CNV and ploidy details

**SV:** DELLY discovery defaults on for comprehensive WGS, but WES/targeted data need `--enable-sv`. DELLY results are exploratory and may be poorly supported in sparse capture assays. The output is a **raw SV discovery** callset, not a clinically curated SV interpretation.

**CNV:** The comprehensive standalone script exposes `--skip-cnv`, `--enable-cnv`, `--gcnv-model` and `--ploidy-model`. A trained, compatible gCNV model is needed for CASE calling. Without a model, preparation/read-count artifacts may be produced without a final CNV VCF. WES/targeted CNV needs target intervals; WGS can use 1-kb bins. The **batch runner explicitly disables CNV**.

**Sex/ploidy:** Inference uses probes tiled across coding exons of 30 X-linked and 8 Y-linked genes, plus 10 autosomal control genes selected automatically from the bundle GFF3. No BED input is used and there are no tunable thresholds.

- **WGS** combines Y-gene coverage, the X/autosome depth ratio (mean- and median-based estimates must agree within 20%), and X heterozygosity.
- **WES** classifies XX-like / XY-like from Y-gene coverage only.
- **Targeted** assays are not inferred.

Only unambiguous calls set sex-specific calling ploidy. Everything else is recorded as UNKNOWN and called with X=2, Y=1. Reports are written to `QC/SAMPLE.sex_ploidy_v07/` and `QC/SAMPLE.sex_ploidy_inference.tsv`.

**Removed in v12 / v05:** `--y-unique-bed`, `--x-ploidy-bed`, `--min-y-bases`, `--min-y-regions`, `--min-x-bases`, `--min-x-probe-hets`, `--min-x-hets`, `--x-depth-haploid-max` and `--x-depth-diploid-min`. They had no effect on inference in earlier versions. Passing any of them now stops the script with an explanatory error.

### Main outputs

| Output | Contents |
|---|---|
| `SAMPLE.vcf.gz` | Annotated, soft-filtered canonical small-variant VCF, including non-PASS records |
| `SAMPLE.pass.vcf.gz` | PASS-only small-variant VCF |
| `SAMPLE.g.vcf.gz` | gVCF with reference-confidence blocks |
| `SAMPLE.snps.vcf.gz` | SNP subset of canonical callset |
| `SAMPLE.indels.vcf.gz` | Indel subset |
| `SAMPLE.mt.vcf.gz` | Mitochondrial subset, when present; **not** specialized heteroplasmy analysis |
| `SAMPLE.sv.raw.vcf.gz` | Optional raw DELLY SV calls |
| `SAMPLE.cnv.vcf.gz` | Optional model-based CNV calls when successfully produced |
| `QC/`, `SV/`, `CNV/`, intermediate directories | Stage-specific reports, intermediate products and logs |

Compressed VCFs are indexed. Exact auxiliary QC files depend on enabled stages and available resources. `QC/SAMPLE.provenance.tsv` records the pipeline version, script filename, command line, thresholds and (when used) the merged calling BED; `QC/SAMPLE.resource_manifest.tsv` records SHA-256 checksums. The Ensembl `BCSQ` consequence field is not assigned to chrM in these scripts.

### Advanced reference and analysis options

Instead of `--bundle`, the standalone variant script supports explicit `-r/--reference`, `--dbsnp`, `--clinvar`, `--gff3`, `--gnomad-genomes`, and `--gnomad-exomes`. These must be normalized and build-compatible. `--allow-sample-mismatch` permits but logs an SM mismatch. `--sequential-calling` disables whole-contig parallel calling. For a complete option inventory:

```bash
./comprehensive_variant_pipeline_v13.sh --help
```

## 6. Selective BAM to VCF: `selective_variant_pipeline_v06.sh`

### When to use

Use selective processing when you need variants only in specified genes, gene lists, genomic regions or BED intervals. The selectors are **additive**: the script builds their **union**, not their intersection. It resolves gene loci from the Ensembl GFF3 in the reference bundle, then normalizes and merges the selected intervals. The independent sex/ploidy inference probes are not restricted to those selected loci.

### Required and selector arguments

The script shares `-s`, `-b`, `-a`, `--bundle`, `-o`, `-p`, `--fast-qc`, annotation options, filtering thresholds and most advanced controls with comprehensive. **At least one selector is mandatory:**

| Selector | Meaning |
|---|---|
| `-g, --genes GENE ...` | One or more gene names or quoted wildcard patterns |
| `--list FILE` | CSV/TSV gene list; first column is read; repeatable |
| `--region, --regions chr:start-end ...` | One or more 1-based inclusive genomic intervals |
| `-t, --targets BED` | BED intervals combined with other selectors |
| `--gene-padding N` | Expand selected gene loci by N bp on each side; default 0 |

### Examples

**Two genes:**

```bash
./selective_variant_pipeline_v06.sh -s HG002 -b ./HG002.bam --bundle /references/genomic_reference_bundle_hg38 -a wgs -g BRCA1 BRCA2 -o ./HG002_vcf_sel -p 8 --fast-qc
```

**Gene list plus genomic interval:**

```bash
./selective_variant_pipeline_v06.sh -s HG002 -b ./HG002.bam --bundle /references/genomic_reference_bundle_hg38 -a wes --list ./genes.csv --region chr7:55000000-55300000 --gene-padding 100 -o ./HG002_vcf_sel -p 8 --skip-cnv
```

**BED only:**

```bash
./selective_variant_pipeline_v06.sh -s HG002 -b ./HG002.bam --bundle /references/genomic_reference_bundle_hg38 -a targeted -t ./targets.bed -o ./HG002_vcf_sel -p 8
```

### Selective-specific behavior

- Gene matching uses Ensembl gene records and full gene loci by default; wildcard patterns such as `'LDLR*'` must be quoted so the shell does not expand them.
- `--region` coordinates are 1-based inclusive; BED coordinates use the BED convention. Ensure contig names match the reference (`chr1` versus `1`).
- Small-variant calling is limited to the merged selector BED. Each parallel worker receives only the selected intervals on its own contigs, and the merged gVCF is checked for duplicate variant records before annotation.
- A `-t` BED selector must be an uncompressed `.bed`.
- Optional DELLY SV discovery is **not internally region-limited**, so enabling SV does not guarantee a region-restricted SV result.
- SV and CNV stages are **off by default** in standalone selective mode; use `--enable-sv` or `--enable-cnv` deliberately.
- The standalone default thread count is 4; the batch runner supplies 8 unless changed.
- Outputs have the same main naming pattern as comprehensive: `SAMPLE.vcf.gz`, `SAMPLE.pass.vcf.gz`, `SAMPLE.g.vcf.gz`, SNP/indel/mitochondrial subsets, and applicable QC/optional SV/CNV products.

**Important distinction:** `-a targeted` describes the assay; `-t targets.bed` or another selector defines **which loci** the selective script calls. The assay label alone does not supply target coordinates.

Full options:

```bash
./selective_variant_pipeline_v06.sh --help
```

## 7. Variant prioritization: `prioritize_variants_v02.sh`

### Purpose

The prioritizer filters an **already annotated** small-variant VCF using dbSNP rs-ID status and ClinVar clinical significance. It does not rank by pathogenicity probability, use phenotype evidence, perform clinical interpretation or re-call variants.

### Basic commands

**PASS-only VCF from a comprehensive or selective output directory:**

```bash
./prioritize_variants_v02.sh -i ./SAMPLE_vcf_comp -o ./SAMPLE_vcf_prioritized --mode combined -p 8
```

**Explicit file:**

```bash
./prioritize_variants_v02.sh -i ./SAMPLE_vcf_comp/SAMPLE.pass.vcf.gz -o ./priority_output --mode clinvar_pl
```

**Include non-PASS records from the canonical VCF:**

```bash
./prioritize_variants_v02.sh -i ./SAMPLE_vcf_comp/SAMPLE.vcf.gz -o ./priority_all_filters --mode combined --include-nonpass
```

### Modes

| Mode | Record retained when... |
|---|---|
| `combined` (default) | No dbSNP rs ID **OR** ClinVar Pathogenic/Likely pathogenic |
| `pathogenic` | ClinVar Pathogenic |
| `clinvar_pl` | ClinVar Pathogenic **OR** Likely pathogenic |
| `novel` | No dbSNP rs ID |
| `novel_and_clinvar` | No dbSNP rs ID **AND** ClinVar Pathogenic/Likely pathogenic |

**Novel** means no rs identifier in the available `DBSNP_RS` or VCF `ID` annotations. It does **not** prove the variant has never been observed. Conflicting ClinVar classifications are excluded from P/LP selection. Selection is at the **VCF record level**, not per allele for multiallelic records. The variant pipelines already decompose multiallelic sites into biallelic records, so this matters only for VCFs from other sources.

### Input validation and defaults

- `-i, --input PATH` is required. An explicit `.vcf.gz`, `.vcf` or `.bcf` is processed as specified. SV, CNV, gVCF, mitochondrial and already-prioritized file types are rejected.
- A directory input must contain **exactly one** `*.pass.vcf.gz` in that directory; the script does not recursively search and does not automatically select SNP/indel subsets.
- Input VCF headers must define `INFO/CLNSIG` and `INFO/DBSNP_RS`. Missing annotations are errors rather than evidence of novelty.
- Only `FILTER=PASS` records are considered by default. `--include-nonpass` permits other filter values in the **specified input file**; it does not change which file is chosen for directory input.
- `-p, --threads` controls bcftools compression; default 8.
- `-o, --outdir` is optional; the default is a sibling `SAMPLE_vcf_prioritized` directory. Existing output paths are never overwritten.

### Prioritization outputs

For an input `SAMPLE.pass.vcf.gz`, the output directory contains files resembling:

```text
SAMPLE_vcf_prioritized/
├── SAMPLE.pass.prioritized.vcf.gz
├── SAMPLE.pass.prioritized.vcf.gz.csi
├── SAMPLE.pass.prioritization_audit.tsv
├── SAMPLE.pass.prioritization_summary.tsv
└── prioritization.log
```

The VCF is BGZF-compressed and indexed. The audit records each input record and why it was retained or excluded. The summary counts input records, PASS/non-PASS records, retained records, novelty/ClinVar categories and multiallelic retained records. The script streams original VCF records rather than rewriting genotype/INFO fields.

Full options:

```bash
./prioritize_variants_v02.sh --help
```

## 8. Reading and checking results

### Common inspection commands

**Check a BAM and its read-group sample name:**

```bash
samtools quickcheck -v ./SAMPLE_bam/SAMPLE.bam && samtools view -H ./SAMPLE_bam/SAMPLE.bam | grep '^@RG'
```

**Count all canonical small-variant records and PASS records:**

```bash
bcftools view -H ./SAMPLE_vcf_comp/SAMPLE.vcf.gz | wc -l
```

```bash
bcftools view -H ./SAMPLE_vcf_comp/SAMPLE.pass.vcf.gz | wc -l
```

**Inspect the first annotated records:**

```bash
bcftools view -H ./SAMPLE_vcf_comp/SAMPLE.vcf.gz | head -5
```

**Inspect annotation definitions:**

```bash
bcftools view -h ./SAMPLE_vcf_comp/SAMPLE.vcf.gz | grep -E '^##INFO=<ID=(CLNSIG|DBSNP_RS|BCSQ|GNOMAD_)'
```

**Find the batch summary:**

```bash
find ./batch_results/batch_logs -name batch_summary.tsv -print
```

### Troubleshooting

| Symptom | Likely cause / action |
|---|---|
| No FASTQs found in direct mode | Supply the prefix and correct directory; verify recognized `_R1/_R2`, `.R1/.R2`, `_1/_2` or `-1/-2` naming. Search is nonrecursive. The error message states if the directory does not exist, or if FASTQs are present but none match the prefix. |
| R1/R2 pair ambiguous | Duplicate mate names, missing read, or unmatched lanes. Inspect resolved input preview. |
| BAM `SM` mismatch | Inspect `samtools view -H BAM | grep '^@RG'`; use the actual `SM` for standalone variant scripts. |
| Reference/build mismatch | BAM aligned to a different FASTA, wrong hg19/hg38 bundle, or inconsistent contig naming. |
| Missing annotation resource | Check dbSNP, ClinVar, Ensembl GFF3 and indexes in the selected bundle. |
| Selective pipeline refuses to start | Provide at least one gene, gene list, region or BED selector. |
| `ERROR: --min-x-hets was removed in v12` (or similar) | The sex-inference threshold and BED options were removed; delete them from the command line. |
| `-t/--targets must be a BED file` | Comprehensive accepts `.bed` or `.bed.gz`; selective accepts uncompressed `.bed`. Convert interval lists to BED. |
| `no targets BED intervals fall on reference contigs` | Contig naming differs from the reference (e.g. `1` vs `chr1`). Rename the BED contigs. |
| Target-interval warning / `calling_targets_dropped.tsv` not empty | Some BED intervals are on contigs absent from the reference; they were skipped. |
| `the chromosome "chrN_..._alt" is not present in ... gff3` | You are running v13.0–13.1 or v12 with bcftools 1.23 or later. Use v13.2 / v6.2, which only sends contigs with GFF features to `csq`. |
| `Does the file "...bed" really contain a list of files` (comprehensive with `-t`) | Bug in v12–13.3 target-coverage QC. Use v13.4. |
| `required INFO/DP is absent ... refusing to apply a filter` | False alarm in v13.0–13.2 with large VCF headers. Use v13.3 / v6.3. |
| `duplicate variant records detected in gVCF` | The run stopped before annotation to protect output integrity. Please report it with the worker logs in `intermediate/SAMPLE.parallel_calling/`; `--sequential-calling` is a workaround. |
| Selective run called far more loci than expected | A whole-exome BED was supplied as a selective selector; BED selectors are **unioned** with genes/regions. |
| No SV VCF | SV is off by default except for comprehensive WGS (batch `auto`); otherwise DELLY is unavailable or produced no output. Check logs. |
| No CNV VCF | Batch CNV intentionally unavailable; standalone CNV may need compatible gCNV/ploidy models. |
| Existing output conflict | Scripts protect previous outputs; choose a new output directory or inspect the existing result before any cleanup. |
| Prioritizer reports missing `CLNSIG`/`DBSNP_RS` | Input VCF lacks required annotation headers. Re-run or inspect annotation stage. |
| Batch reports a failed/skipped sample | Inspect `batch_summary.tsv`, then that sample's BAM/VCF/prioritization log. Other samples may have completed successfully. |

### Important interpretation limits

These are **research bioinformatics workflows**, not validated clinical diagnostic systems. A `PASS` call is not automatically a true positive; ClinVar annotations can change or conflict; absence of an rs ID is not proof of novelty; structural-variant results are exploratory; mitochondrial output is not a dedicated heteroplasmy analysis; and CNV calling requires appropriate model preparation and validation. For ML use, avoid treating `FILTER=PASS` or ClinVar-derived annotations as independent ground-truth labels for predicting those same properties.

## 9. Script help and version notes

```bash
./genomics_batch_runner_v03.sh --help
./samtools_create_bam_v04.sh --help
./comprehensive_variant_pipeline_v13.sh --help
./selective_variant_pipeline_v06.sh --help
./prioritize_variants_v02.sh --help
```

### Release versions

| Script | Internal version | Changed in this release |
|---|---|---|
| `genomics_batch_runner_v03.sh` | 3.4 | Yes |
| `comprehensive_variant_pipeline_v13.sh` | 13.7 | Yes |
| `selective_variant_pipeline_v06.sh` | 6.6 | Yes |
| `samtools_create_bam_v04.sh` | 4.0 | Yes |
| `prioritize_variants_v02.sh` | 2.3 | No |

The variant pipelines stamp their version into the PLGQ header line and `provenance.tsv`; the batch runner records its version and the script paths in `batch_config.json`.

### Changes in this release

**comprehensive v13 and selective v06**

- Fixed: small-variant calls depended slightly on `-p`. bcftools mpileup carries state between contigs processed by the same process, which was reproduced in bcftools 1.19 and 1.25. A contig's genotype likelihoods at a few difficult sites therefore depended on which contigs shared its worker. On HG004, `-p 16` and `-p 24` runs differed in about 870 of 4.9 million records (PL/QUAL at high-depth repeat sites; about 50 sites called in only one run).
- Each contig is now called by its own fresh `mpileup | call` process, so output is independent of `-p`. Contigs are never split.
- 13.1 / 6.1: contigs run from a job queue instead of fixed worker groups. Up to `-p` single-contig processes run at once, the largest contigs start first, and each freed slot takes the next contig. No slot sits idle, and the many small alt/fix contigs are spread across all slots. Per-contig outputs are concatenated in reference order. `--sequential-calling` runs one contig at a time and is normally not needed.
- 13.7 / 6.6: the PLGQ filter (`LowPLGQ`) now applies to SNVs only by default. A new option, `--min-plgq-indel` (default 0, meaning off), sets an indel threshold. On the GIAB trio WGS, PLGQ < 20 removed about 4.9 true indels per false one, and every indel threshold from 5 to 20 lowered F1 in all three genomes and all three exomes. Indels are still filtered by LowQual, LowDP, StrandBias and HighMQ0F.
- 13.6 / 6.5 / runner 3.4: the hg38 bundle now uses `hg38.analysisSet.fa` (the GRCh38 no-alt analysis set) when present, falling back to `hg38.p14.fa` with a warning. With alt and fix contigs and a non-ALT-aware BWA, reads in duplicated regions get MAPQ 0 and are not called. On the GIAB trio exomes, mean SNV recall was 0.868 with `hg38.p14.fa` and 0.963 with the analysis set. The runner now passes its FASTA to the variant pipeline with `-r`, so alignment and calling always use the same reference.
- 13.5 / 6.4: bundle files may be symlinks (the lookup now follows links), so a bundle can be assembled from links to shared files.
- 13.4 (comprehensive only): fixed failure of every run with `-t/--targets`. Target-coverage QC called `samtools coverage -b BED`, but `-b` there means a list of BAM files; it now uses `samtools bedcov`, as the selective pipeline already did. Relative `-t` paths are also resolved to absolute paths.
- 13.3 / 6.3: fixed false "required INFO/DP is absent" failures. Header checks piped `bcftools view -h` into `grep -q`; under `pipefail`, when the header exceeded the 64 KB pipe buffer, `grep -q` exited at its match and bcftools died of SIGPIPE, which was reported as "not found". Headers grew past that size with long output paths and the extra 13.2 command lines. The same pattern could silently skip the mitochondrial subset. Headers are now read in full before searching.
- 13.2 / 6.2: bcftools 1.23 and later stop `csq` when the VCF has records on a contig with no GFF features (alt, random, fix, and chrM). `csq` now annotates only records on contigs that have GFF features; the others pass through unannotated, as with earlier bcftools. Record counts are checked across the split. This works on bcftools 1.19 and 1.25 without `--force`.
- Built from comprehensive 12.0 and selective 5.0: DELLY runs as a single job (the 12.1/5.1 parallel DELLY was not adopted).

**comprehensive v12 and selective v05**

- Fixed: with a target BED and more than one thread, comprehensive v11 gave every parallel worker the full BED, which could produce repeated variant records. Workers now receive only the intervals on their own contigs (selective already did this).
- Target BEDs in comprehensive mode are validated, sorted and merged before calling.
- Both pipelines check the merged gVCF for duplicate variant records before annotation. The check streams the file, so it is memory-safe for WGS.
- Removed the sex-inference BED and threshold options, which had no effect. The help text now describes the actual inference method.
- Internal versions, usage banners and the PLGQ header now match the filenames.

**samtools_create_bam v04**

- BWA-MEM now runs with a fixed input batch size (`-K 100000000`). Without it, BWA sizes each batch by thread count and estimates insert-size statistics per batch, so the same FASTQs gave slightly different BAMs at different `-p` (46 records and 158 duplicates differed between `-p 16` and `-p 24` on HG002). With `-K`, alignments are identical at any `-p`; only the `@PG` command lines differ.

**batch runner v03**

- Calls comprehensive v13 and selective v06 (3.3; v12 and v05 in 3.0–3.2).
- SV default changed from a nominal "on" to `auto`. v02 ran DELLY only for comprehensive WGS but ran it genome-wide for every selective run.
- The wizard asks for the BED after the pipeline is chosen and labels it correctly. Selective BEDs are unioned, so the review screen warns when a BED is combined with genes or regions.
- BED types the chosen pipeline cannot read are rejected before alignment starts.
- Fixed: comma-separated gene-list paths entered in the wizard kept a leading space and failed the file check.
- Child scripts now run with stdin detached from the sample list. A child that read stdin could otherwise silently consume the remaining samples.
- `batch_config.json` records the runner version, script paths and resolved SV behavior.
- 3.2: calls `samtools_create_bam_v04.sh`.
- 3.1: FASTQ prefixes now also match dot-separated read tags (`SAMPLE.R1.fastq.gz`), as used by the precisionFDA / Google Brain GIAB datasets. "No FASTQs" errors now distinguish a missing directory from a prefix mismatch.

**Documentation scope:** This guide describes the code behavior of the five release scripts. Example paths and sample IDs are placeholders. It is not a fresh end-to-end validation of every optional path or external tool installation.
