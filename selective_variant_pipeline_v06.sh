#!/usr/bin/env bash
set -euo pipefail

pipeline_version="6.6"
original_command=$(printf '%q ' "$0" "$@")

# ============================================================
# Selective BAM -> VCF pipeline
# Calls variants only within a union of requested genes, gene-list files,
# literal genomic regions, and/or an optional BED file.
#
# Calls --
# Small variants: bcftools
# Annotation: dbSNP + ClinVar + Ensembl/bcftools csq
# SVs: DELLY (optional)
# CNV: GATK gCNV preparation / CASE mode (optional)
# ============================================================

usage() {
cat <<'USAGE'
Usage:
  selective_variant_pipeline_v06.sh -s SAMPLE -b SAMPLE.bam --bundle BUNDLE_DIR -a {wgs|wes|targeted} (-g GENE [GENE ...] | --list genes.csv | --region chr:start-end [REGION ...] | -t targets.bed) [-o outdir] [-p threads] [options]

Required:
  -s, --sample        Sample name
  -b, --bam           Coordinate-sorted, duplicate-marked BAM
  -a, --assay         Sequencing assay: wgs, wes, or targeted

Reference/annotation input (recommended):
      --bundle DIR    A single-build reference-bundle directory. The script auto-detects:

                     hg38 / GRCh38 bundle:
                       hg38.analysisSet.fa   (recommended: GRCh38 no-alt analysis set)
                         or hg38.p14.fa      (alt/fix contigs; lower recall where they duplicate)
                       dbsnp.GRCh38.p14.UCSC.vcf.gz
                       clinvar.GRCh38.p14.UCSC.vcf.gz
                       Homo_sapiens.GRCh38.116.UCSC.sorted.gff3.gz
                       gnomad.genomes.GRCh38.UCSC.vcf.gz          (optional)
                       gnomad.exomes.GRCh38.UCSC.vcf.gz           (optional)

                     hg19 / GRCh37 bundle:
                       hg19.fa
                       dbsnp.GRCh37.UCSC.vcf.gz
                       clinvar.GRCh37.hg19_compatible.UCSC.vcf.gz
                       Homo_sapiens.GRCh37.87.UCSC.sorted.gff3.gz
                       gnomad.genomes.GRCh37.UCSC.vcf.gz          (optional)
                       gnomad.exomes.GRCh37.UCSC.vcf.gz           (optional)

Alternative explicit reference input:
  -r, --reference     Reference FASTA used to build BAM
      --dbsnp FILE    UCSC-compatible dbSNP VCF.gz
      --clinvar FILE  UCSC-compatible ClinVar VCF.gz
      --gff3 FILE     UCSC-compatible Ensembl GFF3.gz for bcftools csq
      --gnomad-genomes FILE
                       Normalized, build/contig-compatible gnomAD genomes sites VCF.gz
      --gnomad-exomes FILE
                       Normalized, build/contig-compatible gnomAD exomes sites VCF.gz

Optional:
  -g, --genes            One or more gene symbols/patterns. Shell wildcards must be quoted, e.g. 'LDLR*'.
      --list FILE         Gene list file. First CSV/TSV column is read; may be repeated.
      --region, --regions One or more 1-based inclusive regions, e.g. chr1:110000-140000.
  -t, --targets          BED file to union with the other selectors.
      --gene-padding N   Expand gene loci by N bp on each side [0].
  -o, --outdir           Output directory [SAMPLE_selective_variants]
  -p, --threads          Threads [4]
      --gcnv-model       Existing GATK gCNV model directory for CASE mode
      --ploidy-model     Existing GATK contig-ploidy model directory
      --skip-sv          Skip DELLY SV calling [default in selective pipeline]
      --enable-sv        Enable exploratory DELLY discovery (not region-limited internally)
      --skip-cnv         Skip GATK CNV stage [default in selective pipeline]
      --enable-cnv       Enable GATK CNV preparation/CASE stage on selected intervals
      --skip-annotation  Skip dbSNP/ClinVar/Ensembl annotation
      --allow-sample-mismatch
                         Permit BAM SM to differ from --sample (recorded as a warning)
      --fast-qc          Skip full-BAM flagstat, stats, and coverage QC
      --sequential-calling  Call one contig at a time (same output; normally not needed)
      --min-qual N       Soft-filter QUAL threshold [20]
      --min-dp N         Soft-filter site DP threshold [5]
      --max-mq0f N       Soft-filter MQ0 fraction threshold [0.10]
      --max-sp N         Soft-filter sample strand-bias threshold [60]
      --min-plgq N       Soft-filter PL-derived genotype confidence of SNVs [20]
      --min-plgq-indel N  Same for indels; 0 disables it [0] (on GIAB, PLGQ removed
                         about 5 true indels per false one; other filters still apply)

Behavior:
  * The BAM must have been aligned against the same FASTA supplied here.
  * With --bundle, hg38/GRCh38.p14 or hg19/GRCh37 is auto-detected from the bundle contents.
  * Keep hg38 and hg19 in separate bundle directories; mixed-build bundles are rejected.
  * hg19 mitochondrial dbSNP/ClinVar annotation is intentionally absent because UCSC hg19 chrM uses a different mitochondrial reference sequence.
  * At least one selector (-g/--genes, --list, --region/--regions, or -t/--targets) is required.
  * Selectors are additive: their union is normalized into one merged BED used by the small-variant caller.
  * Gene selectors resolve against Ensembl gene records in the bundle GFF3 and use full gene loci by default.
  * Wildcard gene patterns use shell-style matching; quote patterns containing * or ?.
  * SV and CNV stages remain available, but are skipped by default in this selective pipeline.
  * PAR boundaries are selected explicitly for hg19 versus hg38.
  * Sex/ploidy inference (WGS/WES) is independent of the user-selected variant loci.
  * Sex inference uses built-in exonic probes for 30 X-linked and 8 Y-linked genes, plus 10
    autosomal control genes selected automatically from the bundle GFF3; no BED input is used.
  * WGS: Y-gene coverage, X/autosome depth ratio (mean and median must agree) and X heterozygosity.
    WES: Y-gene coverage only (XX-like / XY-like). Targeted: not inferred (UNKNOWN calling mode).
  * User-selected chrX/chrY loci remain eligible for variant calling even when the inference probe is not informative.
  * Unresolved or conflicting ploidy continues in UNKNOWN mode (X=2, Y=1 for calling) and is flagged in QC rather than terminating the run.
  * The mitochondrial VCF is a haploid bcftools subset, not a specialized heteroplasmy callset.
  * The canonical SAMPLE.vcf.gz is enriched and soft-filtered; failed calls are retained.
  * SAMPLE.pass.vcf.gz contains PASS variants only.
  * Native bcftools GQ is retained but not used for filtering; FORMAT/PLGQ is used instead.
  * HWE, ExcHet, and MAF are omitted because this is a single-sample workflow.
  * chrM is excluded from BCSQ; ClinVar/dbSNP annotations are retained for mitochondrial calls.
  * gnomAD AF/AC/AN/nhomalt and available group-maximum fields are imported under explicit GNOMAD_GENOMES_* and GNOMAD_EXOMES_* names.
  * Original dbSNP FREQ strings are retained alongside the allele-resolved gnomAD fields.
USAGE
}

sample=""
bam=""
assay=""
bundle=""
genome_build=""
ref=""
dbsnp=""
clinvar=""
gff3=""
gnomad_genomes=""
gnomad_exomes=""
targets=""
input_targets=""
genes=()
gene_lists=()
regions=()
gene_padding=0
outdir=""
threads=4
gcnv_model=""
ploidy_model=""
skip_sv=1
skip_cnv=1
skip_annotation=0
allow_sample_mismatch=0
enable_sv=0
fast_qc=0
sequential_calling=0
min_qual=20
min_dp=5
max_mq0f=0.10
max_sp=60
min_plgq=20
min_plgq_indel=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        -s|--sample) sample="$2"; shift 2 ;;
        -b|--bam) bam="$2"; shift 2 ;;
        -a|--assay) assay="${2,,}"; shift 2 ;;
        --bundle) bundle="$2"; shift 2 ;;
        -r|--reference) ref="$2"; shift 2 ;;
        --dbsnp) dbsnp="$2"; shift 2 ;;
        --clinvar) clinvar="$2"; shift 2 ;;
        --gff3) gff3="$2"; shift 2 ;;
        --gnomad-genomes) gnomad_genomes="$2"; shift 2 ;;
        --gnomad-exomes) gnomad_exomes="$2"; shift 2 ;;
        -g|--genes)
            shift
            [[ $# -gt 0 && "$1" != -* ]] || { echo "ERROR: -g/--genes requires at least one gene or pattern." >&2; exit 1; }
            while [[ $# -gt 0 && "$1" != -* ]]; do genes+=("$1"); shift; done
            ;;
        --list) gene_lists+=("$2"); shift 2 ;;
        --region|--regions)
            shift
            [[ $# -gt 0 && "$1" != -* ]] || { echo "ERROR: --region/--regions requires at least one region." >&2; exit 1; }
            while [[ $# -gt 0 && "$1" != -* ]]; do regions+=("$1"); shift; done
            ;;
        -t|--targets) input_targets="$2"; shift 2 ;;
        --gene-padding) gene_padding="$2"; shift 2 ;;
        -o|--outdir) outdir="$2"; shift 2 ;;
        -p|--threads) threads="$2"; shift 2 ;;
        --gcnv-model) gcnv_model="$2"; shift 2 ;;
        --ploidy-model) ploidy_model="$2"; shift 2 ;;
        --skip-sv) skip_sv=1; shift ;;
        --enable-sv) enable_sv=1; skip_sv=0; shift ;;
        --skip-cnv) skip_cnv=1; shift ;;
        --enable-cnv) skip_cnv=0; shift ;;
        --skip-annotation) skip_annotation=1; shift ;;
        --allow-sample-mismatch) allow_sample_mismatch=1; shift ;;
        --fast-qc) fast_qc=1; shift ;;
        --sequential-calling) sequential_calling=1; shift ;;
        --min-qual) min_qual="$2"; shift 2 ;;
        --min-dp) min_dp="$2"; shift 2 ;;
        --max-mq0f) max_mq0f="$2"; shift 2 ;;
        --max-sp) max_sp="$2"; shift 2 ;;
        --min-plgq) min_plgq="$2"; shift 2 ;;
        --min-plgq-indel) min_plgq_indel="$2"; shift 2 ;;
        --y-unique-bed|--x-ploidy-bed|--min-y-bases|--min-y-regions|--min-x-hets|--min-x-bases|--min-x-probe-hets|--x-depth-haploid-max|--x-depth-diploid-min)
            echo "ERROR: $1 was removed in v5. Sex-chromosome inference uses the built-in exonic" >&2
            echo "       gene-probe module; this option had no effect in earlier versions either." >&2
            exit 1 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "ERROR: Unknown argument: $1" >&2; usage; exit 1 ;;
    esac
done

[[ -n "$sample" && -n "$bam" && -n "$assay" ]] || { echo "ERROR: --sample, --bam, and --assay are required." >&2; usage; exit 1; }
case "$assay" in wgs|wes|targeted) ;; *) echo "ERROR: --assay must be wgs, wes, or targeted." >&2; exit 1 ;; esac
for numeric_value in "$threads" "$min_qual" "$min_dp" "$max_sp" "$min_plgq" "$min_plgq_indel" "$gene_padding"; do [[ "$numeric_value" =~ ^[0-9]+$ ]] || { echo "ERROR: integer options must contain non-negative integers." >&2; exit 1; }; done
[[ -f "$bam" ]] || { echo "ERROR: BAM not found: $bam" >&2; exit 1; }
[[ -z "$input_targets" || -f "$input_targets" ]] || { echo "ERROR: targets file not found: $input_targets" >&2; exit 1; }
for f in "${gene_lists[@]}"; do [[ -f "$f" ]] || { echo "ERROR: gene list file not found: $f" >&2; exit 1; }; done
(( ${#genes[@]} + ${#gene_lists[@]} + ${#regions[@]} > 0 )) || [[ -n "$input_targets" ]] || { echo "ERROR: selective pipeline requires at least one selector: -g/--genes, --list, --region/--regions, or -t/--targets." >&2; exit 1; }
[[ -z "$gnomad_genomes" || -f "$gnomad_genomes" ]] || { echo "ERROR: gnomAD genomes VCF not found: $gnomad_genomes" >&2; exit 1; }
[[ -z "$gnomad_exomes" || -f "$gnomad_exomes" ]] || { echo "ERROR: gnomAD exomes VCF not found: $gnomad_exomes" >&2; exit 1; }

find_bundle_file() {
    local root="$1" name="$2" found
    # -L follows symlinks, so bundles assembled from links to shared files work.
    found=$(find -L "$root" -maxdepth 3 -type f -name "$name" -print -quit 2>/dev/null || true)
    if [[ -n "$found" ]]; then
        printf '%s\n' "$found"
    fi
    return 0
}

if [[ -n "$bundle" ]]; then
    [[ -d "$bundle" ]] || { echo "ERROR: bundle directory not found: $bundle" >&2; exit 1; }

    # hg38: prefer the GRCh38 no-alt analysis set. hg38.p14.fa (with alt and fix contigs)
    # is still accepted, but without an ALT-aware aligner, reads in regions duplicated
    # by those contigs get MAPQ 0 and are not called (SNV recall 0.87 vs 0.96 on GIAB exomes).
    hg38_marker=$(find_bundle_file "$bundle" "hg38.analysisSet.fa")
    [[ -n "$hg38_marker" ]] || hg38_marker=$(find_bundle_file "$bundle" "hg38.p14.fa")
    hg19_marker=$(find_bundle_file "$bundle" "hg19.fa")

    if [[ -n "$hg38_marker" && -n "$hg19_marker" ]]; then
        echo "ERROR: bundle contains both an hg38 FASTA and hg19.fa. Keep genome builds in separate bundle directories." >&2
        exit 1
    elif [[ -n "$hg38_marker" ]]; then
        genome_build="hg38"
        if [[ "$(basename -- "$hg38_marker")" == hg38.p14.fa ]]; then
            echo "WARNING: using hg38.p14.fa, which includes alt and fix contigs; variants in regions they duplicate are largely missed. hg38.analysisSet.fa is recommended." >&2
        fi
        [[ -n "$ref" ]] || ref="$hg38_marker"
        [[ -n "$dbsnp" ]] || dbsnp=$(find_bundle_file "$bundle" "dbsnp.GRCh38.p14.UCSC.vcf.gz")
        [[ -n "$clinvar" ]] || clinvar=$(find_bundle_file "$bundle" "clinvar.GRCh38.p14.UCSC.vcf.gz")
        [[ -n "$gff3" ]] || gff3=$(find_bundle_file "$bundle" "Homo_sapiens.GRCh38.116.UCSC.sorted.gff3.gz")
        [[ -n "$gnomad_genomes" ]] || gnomad_genomes=$(find_bundle_file "$bundle" "gnomad.genomes.GRCh38.UCSC.vcf.gz")
        [[ -n "$gnomad_exomes" ]] || gnomad_exomes=$(find_bundle_file "$bundle" "gnomad.exomes.GRCh38.UCSC.vcf.gz")
    elif [[ -n "$hg19_marker" ]]; then
        genome_build="hg19"
        [[ -n "$ref" ]] || ref="$hg19_marker"
        [[ -n "$dbsnp" ]] || dbsnp=$(find_bundle_file "$bundle" "dbsnp.GRCh37.UCSC.vcf.gz")
        [[ -n "$clinvar" ]] || clinvar=$(find_bundle_file "$bundle" "clinvar.GRCh37.hg19_compatible.UCSC.vcf.gz")
        [[ -n "$gff3" ]] || gff3=$(find_bundle_file "$bundle" "Homo_sapiens.GRCh37.87.UCSC.sorted.gff3.gz")
        [[ -n "$gnomad_genomes" ]] || gnomad_genomes=$(find_bundle_file "$bundle" "gnomad.genomes.GRCh37.UCSC.vcf.gz")
        [[ -n "$gnomad_exomes" ]] || gnomad_exomes=$(find_bundle_file "$bundle" "gnomad.exomes.GRCh37.UCSC.vcf.gz")
    else
        echo "ERROR: could not identify bundle build. Expected hg38.p14.fa or hg19.fa somewhere under: $bundle" >&2
        exit 1
    fi
fi

[[ -n "$ref" && -f "$ref" ]] || { echo "ERROR: reference FASTA not found. Supply --bundle or -r/--reference." >&2; exit 1; }

# If explicit resources were supplied without --bundle, infer hg19 vs hg38 from chr1 length.
if [[ -z "$genome_build" ]]; then
    [[ -f "${ref}.fai" ]] || samtools faidx "$ref"
    chr1_len=$(awk '$1=="chr1"{print $2; exit}' "${ref}.fai")
    case "$chr1_len" in
        248956422) genome_build="hg38" ;;
        249250621) genome_build="hg19" ;;
        *) genome_build="custom" ;;
    esac
fi

if [[ "$skip_annotation" -eq 0 ]]; then
    [[ -n "$dbsnp" && -f "$dbsnp" ]] || { echo "ERROR: dbSNP resource not found for detected build '$genome_build'. Supply a complete --bundle or --dbsnp." >&2; exit 1; }
    [[ -n "$clinvar" && -f "$clinvar" ]] || { echo "ERROR: ClinVar resource not found for detected build '$genome_build'. Supply a complete --bundle or --clinvar." >&2; exit 1; }
    [[ -n "$gff3" && -f "$gff3" ]] || { echo "ERROR: Ensembl GFF3 resource not found for detected build '$genome_build'. Supply a complete --bundle or --gff3." >&2; exit 1; }
fi

outdir="${outdir:-${sample}_selective_variants}"
mkdir -p "$outdir" "$outdir/QC" "$outdir/logs" "$outdir/CNV" "$outdir/SV" "$outdir/intermediate"
log="$outdir/logs/${sample}.pipeline.log"
exec > >(tee -a "$log") 2>&1

stamp() { date '+%Y-%m-%d %H:%M:%S'; }
msg() { echo "[$(stamp)] $*"; }
need() { command -v "$1" >/dev/null 2>&1 || { echo "ERROR: required command not found: $1" >&2; exit 1; }; }

need samtools
need bcftools
need python3
[[ -f "${ref}.fai" ]] || samtools faidx "$ref"

# ------------------------------------------------------------
# Resolve gene/list/region/BED selectors into one merged BED
# ------------------------------------------------------------
requested_genes="$outdir/intermediate/${sample}.requested_gene_patterns.txt"
requested_regions="$outdir/intermediate/${sample}.requested_regions.txt"
resolved_genes="$outdir/QC/${sample}.resolved_genes.tsv"
unmatched_genes="$outdir/QC/${sample}.unmatched_gene_patterns.txt"
selection_bed="$outdir/intermediate/${sample}.selected_regions.bed"
: > "$requested_genes"
: > "$requested_regions"
for g in "${genes[@]}"; do printf '%s\n' "$g" >> "$requested_genes"; done
for f in "${gene_lists[@]}"; do
    awk -F'[,\t]' 'BEGIN{IGNORECASE=1} /^[[:space:]]*#/ || NF==0 {next} {x=$1; gsub(/^"|"$/, "", x); gsub(/^[[:space:]]+|[[:space:]]+$/, "", x); if(x!="" && tolower(x)!="gene" && tolower(x)!="symbol" && tolower(x)!="gene_symbol") print x}' "$f" >> "$requested_genes"
done
for r in "${regions[@]}"; do printf '%s\n' "$r" >> "$requested_regions"; done

# Gene selectors need the Ensembl GFF3 even when annotation itself is skipped.
if [[ -s "$requested_genes" ]]; then
    [[ -n "$gff3" && -f "$gff3" ]] || { echo "ERROR: gene selection requires a bundle/--gff3 annotation file." >&2; exit 1; }
fi

python3 - "$ref" "$gff3" "$requested_genes" "$requested_regions" "$input_targets" "$selection_bed" "$resolved_genes" "$unmatched_genes" "$gene_padding" <<'PYSEL'
import fnmatch, gzip, os, re, sys
ref, gff3, gene_req, region_req, bed_in, bed_out, genes_out, unmatched_out, padding = sys.argv[1:]
padding = int(padding)
fai = ref + '.fai'
contigs = {}
order = {}
with open(fai) as f:
    for i,line in enumerate(f):
        p=line.rstrip().split('\t')
        if len(p)>=2:
            contigs[p[0]]=int(p[1]); order[p[0]]=i
intervals=[]
resolved=[]
patterns=[]
if os.path.exists(gene_req):
    with open(gene_req) as f:
        patterns=[x.strip() for x in f if x.strip() and not x.lstrip().startswith('#')]
seen_patterns={p:False for p in patterns}
if patterns:
    opener=gzip.open if gff3.endswith('.gz') else open
    with opener(gff3,'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            cols=line.rstrip().split('\t')
            if len(cols)!=9 or cols[2] != 'gene': continue
            attrs={}
            for x in cols[8].split(';'):
                if '=' in x:
                    k,v=x.split('=',1); attrs[k]=v
            symbol=attrs.get('Name','')
            gid=attrs.get('ID','').removeprefix('gene:')
            if not symbol: continue
            matched=[]
            for pat in patterns:
                if fnmatch.fnmatchcase(symbol.upper(), pat.upper()):
                    matched.append(pat); seen_patterns[pat]=True
            if not matched: continue
            chrom=cols[0]
            if chrom not in contigs: continue
            start=max(0,int(cols[3])-1-padding)
            end=min(contigs[chrom],int(cols[4])+padding)
            intervals.append((chrom,start,end,'gene:'+symbol))
            resolved.append((symbol,gid,chrom,start,end,','.join(matched)))
with open(unmatched_out,'w') as o:
    for pat,hit in seen_patterns.items():
        if not hit: o.write(pat+'\n')
# Direct 1-based inclusive regions.
reg_re=re.compile(r'^([^:]+):(\d+)-(\d+)$')
if os.path.exists(region_req):
    with open(region_req) as f:
        for raw in f:
            r=raw.strip()
            if not r: continue
            m=reg_re.match(r)
            if not m: raise SystemExit(f'ERROR: invalid region syntax: {r} (expected chr:start-end)')
            chrom,a,b=m.group(1),int(m.group(2)),int(m.group(3))
            if chrom not in contigs: raise SystemExit(f'ERROR: region contig not in reference: {chrom}')
            if a < 1 or b < a or b > contigs[chrom]: raise SystemExit(f'ERROR: region outside reference bounds: {r}')
            intervals.append((chrom,a-1,b,'region:'+r))
# Optional BED selector.
if bed_in:
    with open(bed_in) as f:
        for ln,line in enumerate(f,1):
            if not line.strip() or line.startswith('#'): continue
            p=line.rstrip().split('\t')
            if len(p)<3: raise SystemExit(f'ERROR: BED line {ln} has fewer than 3 columns: {bed_in}')
            chrom=p[0]
            try: start,end=int(p[1]),int(p[2])
            except ValueError: raise SystemExit(f'ERROR: BED line {ln} has non-integer coordinates: {bed_in}')
            if chrom not in contigs: raise SystemExit(f'ERROR: BED contig not in reference: {chrom}')
            if start < 0 or end <= start or end > contigs[chrom]: raise SystemExit(f'ERROR: invalid BED interval at line {ln}: {bed_in}')
            intervals.append((chrom,start,end,'bed'))
if not intervals: raise SystemExit('ERROR: selectors resolved to zero intervals.')
# Sort in reference order and merge overlapping/adjacent intervals.
intervals.sort(key=lambda x:(order[x[0]],x[1],x[2]))
merged=[]
for chrom,start,end,_ in intervals:
    if merged and merged[-1][0]==chrom and start <= merged[-1][2]:
        if end > merged[-1][2]: merged[-1][2]=end
    else:
        merged.append([chrom,start,end])
with open(bed_out,'w') as o:
    for chrom,start,end in merged: o.write(f'{chrom}\t{start}\t{end}\n')
with open(genes_out,'w') as o:
    o.write('GENE\tENSG_ID\tCHROM\tSTART0\tEND\tMATCHED_PATTERN\n')
    for row in sorted(set(resolved), key=lambda x:(x[0],x[1],x[2],x[3])):
        o.write('\t'.join(map(str,row))+'\n')
PYSEL

if [[ -s "$unmatched_genes" ]]; then
    msg "WARNING: unmatched gene patterns: $(paste -sd, "$unmatched_genes")"
fi
[[ -s "$selection_bed" ]] || { echo "ERROR: resolved selection BED is empty." >&2; exit 1; }
targets="$selection_bed"

msg "Sample:     $sample"
msg "Assay:      $assay"
msg "Build:      $genome_build"
msg "BAM:        $bam"
msg "Reference:  $ref"
[[ -n "$bundle" ]] && msg "Bundle:     $bundle"
msg "Selection:  $targets"
[[ -s "$resolved_genes" ]] && msg "Resolved genes: $resolved_genes"
msg "Selected intervals: $(wc -l < "$targets")"
if [[ "$skip_annotation" -eq 0 ]]; then
    msg "dbSNP:      $dbsnp"
    msg "ClinVar:    $clinvar"
    msg "Ensembl:    $gff3"
    [[ -n "$gnomad_genomes" ]] && msg "gnomAD genomes: $gnomad_genomes"
    [[ -n "$gnomad_exomes" ]] && msg "gnomAD exomes:  $gnomad_exomes"
fi
msg "Outdir:     $outdir"
msg "Threads:    $threads"

# ------------------------------------------------------------
# 1. Reference + BAM validation
# ------------------------------------------------------------
msg "Validating reference and BAM"
[[ -f "${ref}.fai" ]] || samtools faidx "$ref"
[[ -f "${bam}.bai" || -f "${bam%.bam}.bai" ]] || samtools index -@ "$threads" "$bam"

if ! samtools quickcheck -v "$bam"; then
    echo "ERROR: samtools quickcheck failed for $bam" >&2
    exit 1
fi

if [[ "$fast_qc" -eq 0 ]]; then
    msg "QC: running flagstat, stats, and whole-BAM coverage"
    samtools flagstat -@ "$threads" "$bam" > "$outdir/QC/${sample}.flagstat.txt"
    samtools stats -@ "$threads" "$bam" > "$outdir/QC/${sample}.samtools_stats.txt"
    samtools coverage "$bam" > "$outdir/QC/${sample}.coverage.txt"
else
    msg "QC: --fast-qc enabled; skipping flagstat, stats, and whole-BAM coverage"
fi
msg "QC: reading indexed per-contig counts"
samtools idxstats "$bam" > "$outdir/QC/${sample}.idxstats.txt"

# bcftools obtains the sample name from @RG SM, not from --sample.
mapfile -t bam_samples < <(samtools view -H "$bam" | awk -F'\t' '/^@RG/ {for(i=1;i<=NF;i++) if($i~/^SM:/){sub(/^SM:/,"",$i); print $i}}' | sort -u)
if [[ "${#bam_samples[@]}" -ne 1 || -z "${bam_samples[0]:-}" ]]; then
    echo "ERROR: BAM must contain exactly one non-empty @RG SM sample; found ${#bam_samples[@]}." >&2
    exit 1
fi
bam_sample="${bam_samples[0]}"
if [[ "$bam_sample" != "$sample" ]]; then
    if [[ "$allow_sample_mismatch" -eq 0 ]]; then
        echo "ERROR: --sample '$sample' does not match BAM @RG SM '$bam_sample'. Use the matching name or explicitly pass --allow-sample-mismatch." >&2
        exit 1
    fi
    msg "WARNING: --sample '$sample' differs from BAM @RG SM '$bam_sample'; VCF sample column will be '$bam_sample'"
fi

samtools view -H "$bam" | awk -F'\t' '/^@SQ/ {sn="";ln="";for(i=1;i<=NF;i++){if($i~/^SN:/){sn=$i;sub(/^SN:/,"",sn)} if($i~/^LN:/){ln=$i;sub(/^LN:/,"",ln)}} print sn"\t"ln}' | sort > "$outdir/QC/${sample}.bam_contigs.tsv"
cut -f1,2 "${ref}.fai" | sort > "$outdir/QC/${sample}.ref_contigs.tsv"
awk 'NR==FNR {ref[$1]=$2; next} {if (!($1 in ref)) print "MISSING_FROM_REFERENCE\t"$1"\tBAM_LEN="$2; else if (ref[$1] != $2) print "LENGTH_MISMATCH\t"$1"\tBAM_LEN="$2"\tREF_LEN="ref[$1]}' "$outdir/QC/${sample}.ref_contigs.tsv" "$outdir/QC/${sample}.bam_contigs.tsv" > "$outdir/QC/${sample}.reference_incompatibilities.txt"
awk 'NR==FNR {bam[$1]=1; next} !($1 in bam) {print}' "$outdir/QC/${sample}.bam_contigs.tsv" "$outdir/QC/${sample}.ref_contigs.tsv" > "$outdir/QC/${sample}.reference_extra_contigs.tsv"
if [[ -s "$outdir/QC/${sample}.reference_incompatibilities.txt" ]]; then
    echo "ERROR: One or more BAM contigs are absent from the reference or have a different length. See $outdir/QC/${sample}.reference_incompatibilities.txt" >&2
    exit 1
fi
bam_n=$(wc -l < "$outdir/QC/${sample}.bam_contigs.tsv")
ref_n=$(wc -l < "$outdir/QC/${sample}.ref_contigs.tsv")
extra_n=$(wc -l < "$outdir/QC/${sample}.reference_extra_contigs.tsv")
msg "BAM/reference compatible: all ${bam_n} BAM contigs match by name and length (${ref_n} reference contigs total; ${extra_n} reference-only contigs allowed)"

# Compare sequence MD5 values where the BAM header supplies M5 tags.
samtools view -H "$bam" | awk -F'\t' '/^@SQ/ {sn="";m5="";for(i=1;i<=NF;i++){if($i~/^SN:/){sn=$i;sub(/^SN:/,"",sn)} if($i~/^M5:/){m5=$i;sub(/^M5:/,"",m5)}} if(m5!="") print sn"\t"tolower(m5)}' | sort > "$outdir/QC/${sample}.bam_contig_md5.tsv"
samtools dict "$ref" | awk -F'\t' '/^@SQ/ {sn="";m5="";for(i=1;i<=NF;i++){if($i~/^SN:/){sn=$i;sub(/^SN:/,"",sn)} if($i~/^M5:/){m5=$i;sub(/^M5:/,"",m5)}} if(m5!="") print sn"\t"tolower(m5)}' | sort > "$outdir/QC/${sample}.reference_contig_md5.tsv"
if [[ -s "$outdir/QC/${sample}.bam_contig_md5.tsv" ]]; then
    awk 'NR==FNR {ref[$1]=$2; next} !($1 in ref) {print "NO_REFERENCE_MD5\t"$1} ($1 in ref && ref[$1]!=$2) {print "MD5_MISMATCH\t"$1"\tBAM_M5="$2"\tREF_M5="ref[$1]}' "$outdir/QC/${sample}.reference_contig_md5.tsv" "$outdir/QC/${sample}.bam_contig_md5.tsv" > "$outdir/QC/${sample}.reference_md5_incompatibilities.txt"
    if [[ -s "$outdir/QC/${sample}.reference_md5_incompatibilities.txt" ]]; then
        echo "ERROR: BAM/reference sequence MD5 mismatch. See $outdir/QC/${sample}.reference_md5_incompatibilities.txt" >&2
        exit 1
    fi
    msg "BAM/reference sequence MD5 values match for all BAM contigs carrying M5"
else
    : > "$outdir/QC/${sample}.reference_md5_incompatibilities.txt"
    msg "WARNING: BAM @SQ lines contain no M5 tags; reference identity cannot be proven beyond contig names and lengths"
fi

if [[ -n "$targets" ]]; then
    msg "Calculating target-region coverage metrics"
    samtools bedcov "$targets" "$bam" > "$outdir/QC/${sample}.target_coverage.txt"
    samtools depth -a -b "$targets" "$bam" | awk 'BEGIN{n=0;sum=0;n10=0;n20=0;n30=0;n100=0} {d=$3;n++;sum+=d;if(d>=10)n10++;if(d>=20)n20++;if(d>=30)n30++;if(d>=100)n100++} END{print "METRIC\tVALUE"; if(n==0){print "target_bases\t0";exit} print "target_bases\t"n;print "mean_depth\t"sum/n;print "pct_ge_10x\t"100*n10/n;print "pct_ge_20x\t"100*n20/n;print "pct_ge_30x\t"100*n30/n;print "pct_ge_100x\t"100*n100/n}' > "$outdir/QC/${sample}.target_depth_summary.tsv"
fi

# Validate annotation indexes / queryability.
if [[ "$skip_annotation" -eq 0 ]]; then
    bcftools index -n "$dbsnp" >/dev/null
    bcftools index -n "$clinvar" >/dev/null
    [[ -z "$gnomad_genomes" ]] || bcftools index -n "$gnomad_genomes" >/dev/null
    [[ -z "$gnomad_exomes" ]] || bcftools index -n "$gnomad_exomes" >/dev/null
    if [[ ! -f "${gff3}.tbi" && ! -f "${gff3}.csi" ]]; then
        echo "ERROR: Ensembl GFF3 is not indexed: expected ${gff3}.tbi or .csi" >&2
        exit 1
    fi
fi

# ------------------------------------------------------------
# 2. Small variants + gVCF
# ------------------------------------------------------------
msg "Calling small variants with bcftools"
region_args=()
[[ -n "$targets" ]] && region_args=( -R "$targets" )

# Infer sex-chromosome ploidy using the embedded v07 probe module.
# The independent probe never modifies the user-selected variant loci.
ploidy_file="$outdir/intermediate/${sample}.ploidy.txt"
sample_ploidy_file="$outdir/intermediate/${sample}.sample_ploidy.txt"
x_contig=""; y_contig=""; mt_ploidy_contig=""
for c in chrX X; do grep -q -F -w "$c" "${ref}.fai" && { x_contig="$c"; break; }; done
for c in chrY Y; do grep -q -F -w "$c" "${ref}.fai" && { y_contig="$c"; break; }; done
for c in chrM MT NC_012920.1 NC_001807.4; do grep -q -F -w "$c" "${ref}.fai" && { mt_ploidy_contig="$c"; break; }; done
x_left_nonpar_end=0
x_right_nonpar_start=0
x_nonpar_end=0
case "$genome_build" in
    hg38)
        x_left_nonpar_end=10000; x_right_nonpar_start=2781480; x_nonpar_end=155701382
        ;;
    hg19)
        x_left_nonpar_end=60000; x_right_nonpar_start=2699521; x_nonpar_end=154931043
        ;;
    custom)
        if [[ -n "$x_contig" || -n "$y_contig" ]]; then
            echo "ERROR: sex-chromosome ploidy inference is not defined for a custom reference." >&2
            exit 1
        fi
        ;;
esac

# Embed the v07 probe module so the pipeline stays a single file.
sex_probe_script="$outdir/intermediate/sex_ploidy_probe_v07.py"
cat > "$sex_probe_script" <<'PY_SEX_PLOIDY_V07'
#!/usr/bin/env python3
"""Standalone BAM-based sex chromosome coverage probe (research QC; not clinical karyotyping).
Requires samtools, a coordinate-sorted indexed BAM, and a matching Ensembl-style GFF3.
X allele-balance assessment plus coverage; dynamic autosomal gene selection.
"""
import argparse
import collections
import gzip
import re
import subprocess
import sys
import statistics
import math
from pathlib import Path

X_GENES = 'DMD F8 F9 G6PD OTC IDS MECP2 ABCD1 ATRX KDM5C HPRT1 TAZ IL2RG BTK WAS CYBB GLA LAMP2 DKC1 EMD PLP1 ATP7A AR FMR1 NDP PHEX RPS6KA3 SLC6A8 STAG2'.split()
Y_GENES = 'SRY DDX3Y UTY KDM5D USP9Y ZFY EIF1AY RPS4Y1'.split()
AUTOSOME = re.compile(r'(?:chr)?(?:[1-9]|1[0-9]|2[0-2])$')

def attrs(raw):
    return dict(p.split('=', 1) for p in raw.split(';') if '=' in p)

def read_gff(path, xchrom, ychrom, contigs):
    """Two passes avoid retaining genome-wide exon records."""
    op = gzip.open if str(path).endswith('.gz') else open
    genes = {}  # gene ID -> (name,chrom)
    auto_order = []
    auto_coords = {}
    with op(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#'): continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9 or parts[2] != 'gene': continue
            chrom = parts[0]
            if chrom not in contigs: continue
            a = attrs(parts[8]); name = a.get('Name', '')
            gid = a.get('ID')
            if not gid or not name: continue
            panel = 'X' if chrom == xchrom and name in X_GENES else ('Y' if chrom == ychrom and name in Y_GENES else ('AUTO' if AUTOSOME.fullmatch(chrom) else None))
            if panel is None: continue
            genes[gid] = (name, chrom, panel)
            if panel == 'AUTO':
                auto_order.append(gid)
                auto_coords[gid] = (chrom, int(parts[3])-1, int(parts[4]))
    transcript_to_gene = {}
    segments = collections.defaultdict(list)
    with op(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#'): continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9: continue
            chrom, typ = parts[0], parts[2]
            if chrom not in contigs: continue
            a = attrs(parts[8]); parents = a.get('Parent', '').split(',')
            if typ in ('mRNA', 'transcript', 'lnc_RNA', 'protein_coding_transcript'):
                tid = a.get('ID')
                for parent in parents:
                    if parent in genes and tid: transcript_to_gene[tid] = parent
            elif typ in ('CDS', 'exon'):
                for parent in parents:
                    gid = parent if parent in genes else transcript_to_gene.get(parent)
                    if gid in genes and genes[gid][1] == chrom:
                        segments[gid].append((int(parts[3])-1, int(parts[4]), typ))
    return genes, auto_order, segments, auto_coords

def probes(gid, genes, segments, tiles=8, width=180):
    segs = segments.get(gid, [])
    cds = sorted(set((s,e) for s,e,t in segs if t == 'CDS' and e-s >= 75))
    exons = sorted(set((s,e) for s,e,t in segs if t == 'exon' and e-s >= 75))
    candidates = cds or exons
    if not candidates: return []
    n = min(tiles, len(candidates)); chrom = genes[gid][1]; name = genes[gid][0]
    rows = []
    for i in range(n):
        j = round(i*(len(candidates)-1)/max(1,n-1))
        s,e = candidates[j]; mid=(s+e)//2
        lo=max(s,mid-width//2); hi=min(e,lo+width)
        if hi-lo>=75: rows.append((chrom,lo,hi,name))
    return sorted(set(rows))

def target_intervals(path):
    if not path: return None
    out = collections.defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(('#','track','browser')): continue
            p=line.split()
            if len(p)>=3: out[p[0]].append((int(p[1]),int(p[2])))
    for chrom in out: out[chrom].sort()
    return out

def clip(rows, targets):
    if targets is None: return rows
    out=[]
    for chrom,s,e,name in rows:
        for a,b in targets.get(chrom, []):
            if a>=e: break
            if b<=s: continue
            lo,hi=max(a,s),min(b,e)
            if hi>lo: out.append((chrom,lo,hi,name))
    return sorted(set(out))

def depth_stats(bam, rows, mapq, baseq, threshold):
    """Each gene's probe windows are measured independently; zeros count in denominator."""
    results = collections.defaultdict(lambda:[0,0,0,0])
    for chrom,s,e,name in rows:
        cmd=['samtools','depth','-aa','-r',f'{chrom}:{s+1}-{e}','-q',str(baseq),'-Q',str(mapq),bam]
        proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        total=0; seen=0; cov=0; depth_sum=0
        for line in proc.stdout:
            fields=line.split()
            if len(fields)<3: continue
            d=int(fields[2]);seen+=1;depth_sum+=d
            cov+=(d>=threshold);total+=(d>0)
        proc.stdout.close();err=proc.stderr.read();code=proc.wait()
        if code: raise RuntimeError('samtools depth failed: '+err)
        # Some samtools builds behave differently with -aa/-r; count unreported bases as zero.
        n=e-s
        if seen>n: raise RuntimeError('Unexpected samtools depth output length')
        rec=results[name];rec[0]+=n;rec[1]+=depth_sum;rec[2]+=cov;rec[3]+=total
    return results

def variants_by_gene(bam, ref, rows, bed, mq, bq, min_dp, min_alt, min_qual):
    stats=collections.defaultdict(lambda:[0,0,0,0,0])
    details=[]
    if not rows:return stats,details
    cmd1=['bcftools','mpileup','-Ou','-f',ref,'-R',str(bed),'-q',str(mq),'-Q',str(bq),'-a','FORMAT/AD,FORMAT/DP',bam]
    cmd2=['bcftools','call','-mv','-Ou']
    cmd3=['bcftools','query','-f','%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%DP\t%AD]\n']
    p1=subprocess.Popen(cmd1,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    p2=subprocess.Popen(cmd2,stdin=p1.stdout,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    p1.stdout.close()
    p3=subprocess.Popen(cmd3,stdin=p2.stdout,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    p2.stdout.close()
    for line in p3.stdout:
        t=line.strip().split('\t')
        if len(t)<7:continue
        c,pos,refallele,alt,qual,dp,ad=t[:7]
        if len(refallele)!=1 or len(alt)!=1 or ',' in alt:continue
        try:
            q=float(qual);dp=int(dp);counts=[int(x) for x in ad.split(',')]
        except ValueError:continue
        if len(counts)!=2 or q<min_qual or dp<min_dp or sum(counts)<min_dp:continue
        vaf=counts[1]/sum(counts)
        if counts[1]<min_alt:continue
        pos0=int(pos)-1
        matched={g for chrom,s,e,g in rows if chrom==c and s<=pos0<e}
        for g in matched:
            rec=stats[g];rec[0]+=1
            if 0.30<=vaf<=0.70 and counts[0]>=min_alt:rec[1]+=1;label='mid_VAF'
            elif vaf>=0.90:rec[2]+=1;label='near_fixed_alt'
            else:rec[3]+=1;label='other'
            rec[4]+=dp
            details.append((g,c,pos,refallele,alt,dp,counts[0],counts[1],round(vaf,4),round(q,2),label))
    p3.stdout.close()
    e3=p3.stderr.read();r3=p3.wait()
    e2=p2.stderr.read().decode();r2=p2.wait()
    e1=p1.stderr.read().decode();r1=p1.wait()
    if r1 or r2 or r3:raise RuntimeError('bcftools pipeline failed:\n'+e1+'\n'+e2+'\n'+e3)
    return stats,details



def merged_cds_bed(gff, contigs, destination):
    """Write union of annotated CDS positions, 0-based half-open, per contig."""
    op = gzip.open if str(gff).endswith('.gz') else open
    spans = collections.defaultdict(list)
    with op(gff, 'rt') as handle:
        for line in handle:
            if line.startswith('#'): continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9 or p[2] != 'CDS' or p[0] not in contigs: continue
            if not (AUTOSOME.fullmatch(p[0]) or p[0] in ('chrX','X','chrY','Y')): continue
            start, end = int(p[3])-1, int(p[4])
            if 0 <= start < end: spans[p[0]].append((start,end))
    n = 0
    with open(destination, 'w') as out:
        for chrom in sorted(spans, key=lambda c:(0,int(c.removeprefix('chr'))) if AUTOSOME.fullmatch(c) else (1,c)):
            intervals = sorted(spans[chrom])
            if not intervals: continue
            a,b = intervals[0]
            for x,y in intervals[1:]:
                if x <= b: b = max(b,y)
                else:
                    out.write(f'{chrom}\t{a}\t{b}\n'); n+=1; a,b=x,y
            out.write(f'{chrom}\t{a}\t{b}\n'); n+=1
    if not n: raise RuntimeError('No matching CDS features in GFF3/BAM contigs')
    return destination


def bed_intervals(path):
    spans=collections.defaultdict(list)
    with open(path) as f:
        for line in f:
            p=line.split()
            if len(p)>=3 and not line.startswith('#'):
                spans[p[0]].append((int(p[1]),int(p[2])))
    return spans


def coverage_by_bed(bam, bed, outpath, mapq, baseq, min_depth, mode, xchrom, ychrom,
                    infer_depth=5, infer_gap=20):
    """Stream samtools depth once; zeros included in WES and supplied BED metrics.
    For inferred targeted regions, report only contiguous observed coverage islands.
    """
    spans=bed_intervals(bed)
    totals={k:[0,0,0,0,0,0] for k in ('AUTO','X','Y')}
    # [bases, sum_depth, bases_any, bases_10, bases_20, sum_sq] ; histogram for exact median
    hist={k:collections.Counter() for k in totals}
    inferred=[]
    cmd=['samtools','depth','-aa','-b',str(bed),'-q',str(baseq),'-Q',str(mapq),str(bam)]
    proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    last_key=None; island_start=None; island_end=None; island_sum=0; island_n=0
    def emit_island():
        nonlocal island_start,island_end,island_sum,island_n
        if island_start is not None and island_n >= min_depth:
            inferred.append((last_key[0],island_start,island_end))
        island_start=island_end=None; island_sum=island_n=0
    try:
        for line in proc.stdout:
            p=line.split()
            if len(p)<3:continue
            chrom,pos,dep=p[0],int(p[1]),int(p[2]); pos0=pos-1
            panel='X' if chrom==xchrom else ('Y' if chrom==ychrom else 'AUTO')
            if mode=='targeted_inferred':
                key=(chrom,)
                if last_key != key or (island_end is not None and pos0-island_end>infer_gap):
                    emit_island()
                last_key=key
                if dep>=infer_depth:
                    if island_start is None:island_start=pos0
                    island_end=pos0+1;island_n+=1
                continue
            rec=totals[panel];rec[0]+=1;rec[1]+=dep;rec[2]+=(dep>0)
            rec[3]+=(dep>=10);rec[4]+=(dep>=20);hist[panel][dep]+=1
        if mode=='targeted_inferred': emit_island()
    finally:
        proc.stdout.close()
        err=proc.stderr.read();ret=proc.wait()
    if ret:raise RuntimeError('samtools depth failed: '+err)
    if mode=='targeted_inferred':
        # Convert observed high-depth islands into a BED, then remeasure with zeros
        # inside each island. No claim of target recovery or target breadth is made.
        targetbed=outpath.parent/'inferred_targets.bed'
        with open(targetbed,'w') as f:
            for chrom,start,end in inferred:f.write(f'{chrom}\t{start}\t{end}\n')
        if not inferred: raise RuntimeError('No inferred target islands met the coverage threshold')
        return coverage_by_bed(bam,targetbed,outpath,mapq,baseq,min_depth,'targeted_observed',xchrom,ychrom)
    with open(outpath,'w') as f:
        f.write('panel\tbases\tmean_depth\tmedian_depth\tbases_covered\tfraction_covered\tbases_ge_10x\tfraction_ge_10x\tbases_ge_20x\tfraction_ge_20x\tdenominator\n')
        for panel in ('AUTO','X','Y'):
            n,sm,anycov,c10,c20,_=totals[panel]
            if n:
                mid1=(n-1)//2;mid2=n//2;running=0;values=[]
                for depth,count in sorted(hist[panel].items()):
                    running+=count
                    if running>mid1 and not values:values.append(depth)
                    if running>mid2:
                        values.append(depth);break
                med=sum(values)/2
                f.write(f'{panel}\t{n}\t{sm/n:.3f}\t{med:.3f}\t{anycov}\t{anycov/n:.4f}\t{c10}\t{c10/n:.4f}\t{c20}\t{c20/n:.4f}\t{mode}\n')
            else:f.write(f'{panel}\t0\tNA\tNA\t0\tNA\t0\tNA\t0\tNA\t{mode}\n')
    return outpath

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('-b','--bam',required=True);p.add_argument('-g','--gff3',required=True)
    p.add_argument('-a','--assay',required=True,choices=['wgs','wes','targeted'])
    p.add_argument('-t','--targets',help='Optional capture BED; clips probe intervals')
    p.add_argument('-r','--reference',required=True,help='Reference FASTA matching the BAM (for X allele assessment)')
    p.add_argument('-o','--outdir',default='sex_ploidy_probe_v06')
    p.add_argument('--mapq',type=int,default=30);p.add_argument('--baseq',type=int,default=25)
    p.add_argument('--min-variant-depth',type=int,default=12);p.add_argument('--min-alt-reads',type=int,default=4)
    p.add_argument('--min-variant-qual',type=float,default=30)
    p.add_argument('--min-gene-bases',type=int,default=100)
    p.add_argument('--min-covered-fraction',type=float,default=0.50)
    p.add_argument('--auto-gene-count',type=int,default=10,help='Maximum number of autosomal control genes (default 10)')
    p.add_argument('--auto-min-separation',type=int,default=1000000,help='Minimum separation in bp between autosomal control genes on the same chromosome')
    p.add_argument('--qc-cds-bed',help='Precomputed merged coding-exome BED, matching BAM reference')
    p.add_argument('--infer-target-depth',type=int,default=5,help='Depth for discovering observed targeted islands')
    p.add_argument('--infer-target-gap',type=int,default=20,help='Maximum gap within observed target island')
    p.add_argument('--depth-ratio-tolerance',type=float,default=0.20,help='Maximum relative difference between mean and median depth ratios')
    args=p.parse_args()
    out=Path(args.outdir);out.mkdir(parents=True,exist_ok=True)
    subprocess.run(['samtools','quickcheck',args.bam],check=True)
    if not Path(args.reference+'.fai').exists(): subprocess.run(['samtools','faidx',args.reference],check=True)
    header=subprocess.run(['samtools','view','-H',args.bam],check=True,text=True,capture_output=True).stdout
    contigs=set(re.findall(r'SN:([^\t\n]+)',header))
    xchrom=next((c for c in ('chrX','X') if c in contigs),None)
    ychrom=next((c for c in ('chrY','Y') if c in contigs),None)
    if not xchrom: sys.exit('ERROR: BAM header lacks X chromosome')
    genes, auto_order, segments, auto_coords=read_gff(args.gff3,xchrom,ychrom,contigs)
    targets=target_intervals(args.targets)
    # Supplemental coverage QC does not modify probe selection; WGS inference is unchanged.
    if args.assay in ('wes','targeted'):
        if args.assay=='wes':
            qcbed=Path(args.qc_cds_bed) if args.qc_cds_bed else merged_cds_bed(args.gff3,contigs,out/'coding_exome.bed')
            qc_mode='annotated_CDS'
        elif args.targets:
            qcbed=Path(args.targets);qc_mode='supplied_targets'
        else:
            qcbed=Path(args.qc_cds_bed) if args.qc_cds_bed else merged_cds_bed(args.gff3,contigs,out/'coding_exome.bed')
            qc_mode='targeted_inferred'
        coverage_by_bed(args.bam,qcbed,out/'coverage_summary.tsv',args.mapq,args.baseq,
                        args.infer_target_depth,qc_mode,xchrom,ychrom,
                        args.infer_target_depth,args.infer_target_gap)

    rows_by_panel={};stats={}; chosen_auto=[]
    for panel, names, threshold in [('Y',Y_GENES,5),('X',X_GENES,10)]:
        gids=[gid for gid,(name,chrom,group) in genes.items() if group==panel]
        rows=clip(sorted(set(row for gid in gids for row in probes(gid,genes,segments))),targets)
        rows_by_panel[panel]=rows
        stats[panel]=depth_stats(args.bam,rows,args.mapq,args.baseq,threshold)
    # Spread candidates across every available autosome without requiring any particular
    # chromosome or gene.  Round-robin across chromosomes; within each chromosome
    # traverse genomic coordinates at widely spaced quantiles, not GFF file order.
    by_chrom=collections.defaultdict(list)
    for gid in auto_order:
        chrom,lo,hi=auto_coords[gid]
        by_chrom[chrom].append(gid)
    def spread(items):
        items=sorted(items,key=lambda gid:auto_coords[gid][1])
        # Recursive bisection yields chromosome-wide sampling, deterministic.
        def rec(lo,hi):
            if lo>=hi:return
            mid=(lo+hi)//2
            yield items[mid]
            yield from rec(lo,mid)
            yield from rec(mid+1,hi)
        return list(rec(0,len(items)))
    # Chromosome ordering comes from annotation appearance, but rotates through
    # all represented chromosomes before returning to any one chromosome.
    chroms=sorted(by_chrom,key=lambda c: (-len(by_chrom[c]), c))
    queues={c:iter(spread(by_chrom[c])) for c in chroms}
    auto_rows=[];auto_stats={};auto_scanned=0;chosen_auto=[]
    selected_loci=collections.defaultdict(list)
    # No full-genome depth scan: check candidates until the requested 10 qualify.
    while len(chosen_auto)<args.auto_gene_count and queues:
        progress=False
        for chrom in list(chroms):
            if chrom not in queues:continue
            try:gid=next(queues[chrom])
            except StopIteration:
                del queues[chrom]
                continue
            progress=True
            auto_scanned+=1
            _,lo,hi=auto_coords[gid]
            midpoint=(lo+hi)//2
            if any(abs(midpoint-other)<args.auto_min_separation for other in selected_loci[chrom]):continue
            rows=clip(probes(gid,genes,segments),targets)
            if not rows:continue
            result=depth_stats(args.bam,rows,args.mapq,args.baseq,10)
            name=genes[gid][0]
            rec=result.get(name)
            if not rec or rec[0]<args.min_gene_bases:continue
            if rec[2]/rec[0]<args.min_covered_fraction:continue
            if name in auto_stats:continue
            auto_stats[name]=rec;auto_rows.extend(rows);chosen_auto.append(name)
            selected_loci[chrom].append(midpoint)
            if len(chosen_auto)==args.auto_gene_count:break
        if not progress:break
    stats['AUTO']=auto_stats;rows_by_panel['AUTO']=auto_rows
    for panel,rows in rows_by_panel.items():
        with open(out/f'{panel}.exonic_probe.bed','w') as f:
            for c,s,e,g in rows:f.write(f'{c}\t{s}\t{e}\t{g}\n')
    xvar, sites = variants_by_gene(args.bam,args.reference,rows_by_panel['X'],out/'X.exonic_probe.bed',args.mapq,args.baseq,args.min_variant_depth,args.min_alt_reads,args.min_variant_qual)
    with open(out/'X_variant_sites.tsv','w') as f:
        f.write('gene\tchrom\tpos\tref\talt\tdepth\tref_reads\talt_reads\talt_fraction\tQUAL\tclass\n')
        for row in sites: f.write('\t'.join(map(str,row))+'\n')
    def aggregate(panel):
        recs=list(stats[panel].values())
        n=sum(r[0] for r in recs)
        return sum(r[1] for r in recs)/n if n else None
    xd=aggregate('X');ad=aggregate('AUTO');ratio=xd/ad if xd is not None and ad and ad>0 else None
    def median_gene_depth(panel, names):
        values=[stats[panel][n][1]/stats[panel][n][0] for n in names
                if n in stats[panel] and stats[panel][n][0]>0]
        return statistics.median(values) if values else None
    def adequate(panel,name):
        r=stats[panel].get(name)
        return bool(r and r[0]>=args.min_gene_bases and r[2]/r[0]>=args.min_covered_fraction)
    xhits=[name for name in X_GENES if adequate('X',name)]
    yhits=[name for name in Y_GENES if adequate('Y',name)]
    y_probed=[name for name in Y_GENES if name in stats['Y'] and stats['Y'][name][0]>=args.min_gene_bases]
    xmed=median_gene_depth('X',xhits)
    amed=median_gene_depth('AUTO',chosen_auto)
    median_ratio=xmed/amed if xmed is not None and amed and amed>0 else None
    ratio_agrees=(ratio is not None and median_ratio is not None and
                  abs(ratio-median_ratio)/max(ratio,median_ratio)<=args.depth_ratio_tolerance)
    het_genes=[g for g in xhits if xvar[g][1]>0]
    mid=sum(xvar[g][1] for g in xhits)
    fixed=sum(xvar[g][2] for g in xhits)
    x_het_strong=len(het_genes)>=3 and mid>=5
    y_present=len(yhits)>=3
    x_one=ratio is not None and 0.35<=ratio<=0.70 and len(xhits)>=8 and len(chosen_auto)==args.auto_gene_count and ratio_agrees
    x_two=ratio is not None and 0.80<=ratio<=1.20 and len(xhits)>=8 and len(chosen_auto)==args.auto_gene_count and ratio_agrees
    if args.assay == 'wgs':
        if y_present and x_one: call='XY-like';confidence='concordant Y coverage and single-X-like depth'
        elif y_present and x_two: call='Y-present; two-X-like (discordant/atypical)';confidence='needs review'
        elif y_present:call='Y-present; X ploidy undetermined';confidence='Y detected; X depth inconclusive'
        elif x_two and (x_het_strong or args.assay=='wgs'):call='two-X-like; Y not detected';confidence='X depth evidence with distributed X heterozygosity' if x_het_strong else 'X depth evidence; X heterozygosity inconclusive'
        elif args.assay=='wgs' and x_one:call='single-X-like; Y not detected';confidence='Y absence requires further assessment'
        else:call='undetermined';confidence='insufficient or ambiguous X/Y coverage'
        if x_one and x_het_strong:
            call='discordant';confidence='distributed X heterozygosity conflicts with single-X-like depth'
        if ratio is not None and median_ratio is not None and not ratio_agrees:
            call='undetermined' if not y_present else 'Y-present; X ploidy undetermined'
            confidence='mean and median depth ratios disagree'
        if x_two and x_het_strong and not y_present: confidence+='; distributed X heterozygosity supports two X alleles'
    elif args.assay == 'wes':
        # WES reports conventional XX-like / XY-like patterns only.
        # Presence means adequate coverage of X gene probes, not inferred X copy number.
        # Keep the existing >=3 adequately covered Y genes as the strong-Y threshold.
        # Partial Y evidence is ambiguous and must not be interpreted as Y absence.
        x_present = len(xhits) >= 8
        y_weak = 0 < len(yhits) < 3
        if x_present and y_present:
            call='XY-like';confidence='adequate X coverage and strong Y-marker detection; aneuploidy not assessed'
        elif x_present and not y_present and not y_weak and len(y_probed) >= 3:
            call='XX-like';confidence='adequate X coverage and no adequately covered Y markers; aneuploidy not assessed'
        else:
            call='undetermined';confidence='insufficient X evidence or weak/inconsistent Y evidence for WES classification'
    else:
        call='undetermined by sequence/experiment'
        confidence='targeted assay; sex-chromosome complement not inferred from panel sequencing'
    with open(out/'gene_probe_summary.tsv','w') as f:
        f.write('panel\tgene\tprobe_bases\tmean_depth\tbases_at_threshold\tfrac_at_threshold\tbases_with_any_coverage\tvariant_sites\tmidVAF_sites\tnear_fixed_alt_sites\tother_sites\n')
        for panel,names in [('Y',Y_GENES),('X',X_GENES),('AUTO',chosen_auto)]:
            for name in names:
                r=stats[panel].get(name,[0,0,0,0]);n=r[0];v=xvar.get(name,[0,0,0,0,0])
                f.write(f'{panel}\t{name}\t{n}\t{r[1]/n:.3f}\t{r[2]}\t{r[2]/n:.4f}\t{r[3]}\t{v[0]}\t{v[1]}\t{v[2]}\t{v[3]}\n' if n else f'{panel}\t{name}\t0\tNA\t0\tNA\t0\t0\t0\t0\t0\n')
    metrics={
        'assay':args.assay,'X_genes_adequately_covered':len(xhits),
        'Y_genes_with_probes':len(y_probed),'Y_genes_covered':len(yhits),
        'Y_covered_names':','.join(yhits) or 'none',
        'autosomal_genes_selected':len(chosen_auto),'autosomal_genes_scanned':auto_scanned,
        'autosomal_gene_names':','.join(chosen_auto) or 'none',
        'autosomal_gene_chromosomes':','.join(auto_coords[next(gid for gid in auto_order if genes[gid][0]==name)][0] for name in chosen_auto) or 'none',
        'X_mean_depth':f'{xd:.3f}' if xd is not None else 'NA',
        'autosomal_mean_depth':f'{ad:.3f}' if ad is not None else 'NA',
        'X_autosome_ratio':f'{ratio:.4f}' if ratio is not None else 'NA',
        'X_median_gene_depth':f'{xmed:.3f}' if xmed is not None else 'NA',
        'autosomal_median_gene_depth':f'{amed:.3f}' if amed is not None else 'NA',
        'X_autosome_median_ratio':f'{median_ratio:.4f}' if median_ratio is not None else 'NA',
        'mean_median_ratio_agree':ratio_agrees,
        'X_candidate_variant_sites_evaluated':sum(xvar[g][0] for g in xhits),
        'X_adequately_covered_probe_bases':sum(stats['X'][g][2] for g in xhits),
        'X_midVAF_sites':mid,'X_near_fixed_alt_sites':fixed,
        'X_genes_with_midVAF':len(het_genes),'X_midVAF_gene_names':','.join(het_genes) or 'none',
        'inference':call,'confidence':confidence,
        'limitations':'Experimental coverage and X allele-balance QC; preliminary diploid X variant calling; Y probes filtered at MAPQ threshold but not independently validated for unique mappability; no karyotype diagnosis.'}
    with open(out/'sex_ploidy_summary.tsv','w') as f:
        f.write('metric\tvalue\n')
        for k,v in metrics.items():f.write(f'{k}\t{v}\n')
    for k,v in metrics.items():print(f'{k}: {v}')
    print('Reports:',out/'sex_ploidy_summary.tsv',out/'gene_probe_summary.tsv',out/'X_variant_sites.tsv')

if __name__=='__main__':main()
PY_SEX_PLOIDY_V07
sex_probe_outdir="$outdir/QC/${sample}.sex_ploidy_v07"
[[ -n "$gff3" && -f "$gff3" ]] || { echo "ERROR: sex-ploidy probe v07 requires matching --gff3 (also with --skip-annotation)." >&2; exit 1; }
msg "Running sex-ploidy probe v07 ($assay)"
sex_probe_args=( -b "$bam" -g "$gff3" -r "$ref" -a "$assay" -o "$sex_probe_outdir" )
# Selected regions must not restrict WGS/WES sex inference; targeted QC uses them.
if [[ "$assay" == "targeted" && -n "$targets" ]]; then sex_probe_args+=( -t "$targets" ); fi
python3 "$sex_probe_script" "${sex_probe_args[@]}"
sex_probe_summary="$sex_probe_outdir/sex_ploidy_summary.tsv"
[[ -s "$sex_probe_summary" ]] || { echo "ERROR: v07 sex-ploidy summary missing: $sex_probe_summary" >&2; exit 1; }
sex_probe_call=$(awk -F '\t' '$1=="inference" {print $2;exit}' "$sex_probe_summary")
sex_probe_confidence=$(awk -F '\t' '$1=="confidence" {print $2;exit}' "$sex_probe_summary")
[[ -n "$sex_probe_call" ]] || { echo "ERROR: v07 sex-ploidy inference missing" >&2; exit 1; }
sex_code="U"
case "$assay:$sex_probe_call" in
    wgs:XY-like|wes:XY-like) sex_code="M" ;;
    'wgs:two-X-like; Y not detected'|wes:XX-like) sex_code="F" ;;
esac
inferred_sex="$sex_probe_call"
sex_inference_reason="$sex_probe_confidence"
{
    printf 'metric\tvalue\n'
    printf 'inferred_sex_pattern\t%s\n' "$inferred_sex"
    printf 'confidence\t%s\n' "$sex_probe_confidence"
    printf 'reason\t%s\n' "$sex_inference_reason"
    printf 'calling_mode\t%s\n' "$sex_code"
    printf 'v07_summary\t%s\n' "$sex_probe_summary"
} > "$outdir/QC/${sample}.sex_ploidy_inference.tsv"
msg "Sex/ploidy v07: pattern=$inferred_sex; calling_mode=$sex_code; confidence=$sex_probe_confidence"
if [[ "$sex_code" == "U" ]]; then
    msg "WARNING: sex-chromosome ploidy unresolved or not inferred; continuing in UNKNOWN calling mode (X=2, Y=1)."
fi

# bcftools ploidy map. UNKNOWN intentionally keeps X diploid and Y haploid so
# requested loci remain callable; the QC report records that genotype ploidy is uncertain.
{
    if [[ -n "$x_contig" ]]; then
        printf '%s\t1\t%s\tM\t1\n' "$x_contig" "$x_left_nonpar_end"
        printf '%s\t1\t%s\tU\t2\n' "$x_contig" "$x_left_nonpar_end"
        if (( x_right_nonpar_start <= x_nonpar_end )); then
            printf '%s\t%s\t%s\tM\t1\n' "$x_contig" "$x_right_nonpar_start" "$x_nonpar_end"
            printf '%s\t%s\t%s\tU\t2\n' "$x_contig" "$x_right_nonpar_start" "$x_nonpar_end"
        fi
    fi
    if [[ -n "$y_contig" ]]; then
        y_len=$(awk -v c="$y_contig" '$1==c{print $2;exit}' "${ref}.fai")
        printf '%s\t1\t%s\tM\t1\n' "$y_contig" "$y_len"
        printf '%s\t1\t%s\tF\t0\n' "$y_contig" "$y_len"
        printf '%s\t1\t%s\tU\t1\n' "$y_contig" "$y_len"
    fi
    if [[ -n "$mt_ploidy_contig" ]]; then
        mt_len=$(awk -v c="$mt_ploidy_contig" '$1==c{print $2;exit}' "${ref}.fai")
        printf '%s\t1\t%s\tM\t1\n' "$mt_ploidy_contig" "$mt_len"
        printf '%s\t1\t%s\tF\t1\n' "$mt_ploidy_contig" "$mt_len"
        printf '%s\t1\t%s\tU\t1\n' "$mt_ploidy_contig" "$mt_len"
    fi
    printf '*\t*\t*\tM\t2\n*\t*\t*\tF\t2\n*\t*\t*\tU\t2\n'
} > "$ploidy_file"
printf '%s\t%s\n' "$bam_sample" "$sex_code" > "$sample_ploidy_file"

gvcf="$outdir/${sample}.g.vcf.gz"
rawvcf="$outdir/intermediate/${sample}.raw_variants.vcf.gz"
normvcf="$outdir/intermediate/${sample}.normalized.vcf.gz"
plgqvcf="$outdir/intermediate/${sample}.plgq.vcf.gz"
filledvcf="$outdir/intermediate/${sample}.filled.vcf.gz"
featureheadervcf="$outdir/intermediate/${sample}.feature_headers.vcf.gz"
dbsnpvcf="$outdir/intermediate/${sample}.dbsnp.vcf.gz"
gnomadgenomesvcf="$outdir/intermediate/${sample}.gnomad_genomes.vcf.gz"
gnomadexomesvcf="$outdir/intermediate/${sample}.gnomad_exomes.vcf.gz"
clinvcf="$outdir/intermediate/${sample}.clinvar.vcf.gz"
csqvcf="$outdir/intermediate/${sample}.csq.vcf.gz"
finalvcf="$outdir/${sample}.vcf.gz"

# Parallelize pileup computation across non-overlapping, whole-contig groups.
# -p is a TOTAL worker budget here; each worker uses one bcftools compression thread.
# Each worker owns disjoint contigs and gets its own nonoverlapping selection BED.
# Never combine a multi-contig -r list with the full -R BED in a worker.
# Small variants: one bcftools mpileup|call process per contig, run from a job queue
# with up to -p concurrent processes. Largest contigs start first; each freed slot
# takes the next contig. bcftools mpileup carries state between contigs handled by
# one process (reproduced in 1.19 and 1.25), so every contig gets its own process;
# per-contig outputs are concatenated in reference order, so output is independent
# of -p. Contigs are never split.
if (( threads > 1 && sequential_calling == 0 )); then n_slots=$threads; else n_slots=1; fi
partition_dir="$outdir/intermediate/${sample}.parallel_calling"
mkdir -p "$partition_dir"
# Contig selection: present in the BAM index, the reference and (if supplied) the
# target intervals; weighted by idxstats read counts. A very large group count makes
# the partition emit exactly one contig per line, in reference order.
python3 - "$outdir/QC/${sample}.idxstats.txt" "${ref}.fai" "$targets" 1000000000 "$partition_dir" <<'PY_PARTITION'
import sys, pathlib, collections
idx, fai, targets, nworkers, out = sys.argv[1:]
nworkers = int(nworkers)
out = pathlib.Path(out)
weights = {}
for line in open(idx):
    fields = line.rstrip('\n').split('\t')
    if len(fields) >= 4 and fields[0] != '*':
        weights[fields[0]] = max(1, int(fields[2]) + int(fields[3]))
allowed = None
if targets:
    allowed = set()
    with open(targets) as handle:
        for line in handle:
            if line.strip() and not line.startswith(('#', 'track', 'browser')):
                allowed.add(line.split()[0])
contigs = []
for line in open(fai):
    chrom = line.split('\t', 1)[0]
    if chrom in weights and (allowed is None or chrom in allowed):
        contigs.append((chrom, weights[chrom]))
if not contigs:
    sys.exit('ERROR: no BAM/reference contigs selected for variant calling')
n = min(nworkers, len(contigs))
# Minimize the largest contiguous-group weight using a binary-searched threshold.
lo = max(w for _, w in contigs)
hi = sum(w for _, w in contigs)
def needed(limit):
    count, total = 1, 0
    for _, w in contigs:
        if total + w > limit:
            count += 1
            total = 0
        total += w
    return count
while lo < hi:
    mid = (lo + hi) // 2
    if needed(mid) <= n:
        hi = mid
    else:
        lo = mid + 1
# Build groups from right to left to guarantee exactly n nonempty groups.
groups = []
end, total = len(contigs), 0
for i in range(len(contigs)-1, -1, -1):
    w = contigs[i][1]
    if total + w > lo or i + 1 < n - len(groups):
        groups.append(contigs[i+1:end])
        end, total = i+1, 0
    total += w
groups.append(contigs[:end])
groups.reverse()
assert len(groups) == n and all(groups)
with open(out/'groups.tsv', 'w') as f:
    for i, group in enumerate(groups):
        names = ','.join(c for c, _ in group)
        f.write(f'{i:03d}\t{names}\t{sum(w for _, w in group)}\n')
PY_PARTITION
awk -F'\t' -v OFS='\t' '{print NR-1, $2, $3}' "$partition_dir/groups.tsv" > "$partition_dir/contigs.tsv"
sort -t$'\t' -k3,3nr -k1,1n "$partition_dir/contigs.tsv" > "$partition_dir/queue.tsv"
n_contigs=$(wc -l < "$partition_dir/contigs.tsv")
msg "Small-variant calling: $n_contigs contigs; up to $n_slots concurrent single-contig bcftools processes (largest first)"
call_contig() {   # reference-order index, contig name
    local part="$partition_dir/$(printf '%05d' "$1").bcf" contig=$2
    local -a reg
    if [[ -n "$targets" ]]; then
        awk -v c="$contig" '$1==c' "$targets" > "$part.bed"
        reg=( -R "$part.bed" )
    else
        reg=( -r "$contig" )
    fi
    bcftools mpileup --threads 1 -f "$ref" "${reg[@]}" -Ou -q 20 -Q 20 -d 10000 -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP "$bam" | bcftools call --threads 1 -m -a GQ --gvcf 5,15 --ploidy-file "$ploidy_file" --samples-file "$sample_ploidy_file" -Ob -o "$part"
}
# Job pool with explicit PIDs. Bash >= 5.1: wait -n -p blocks until one of the
# listed jobs ends and names it, with no polling (the logging process substitution
# is never listed). Older bash: poll with a short sleep.
declare -a pool_pid=() pool_idx=()
calling_failed=0
pool_wait_p=0
(( BASH_VERSINFO[0] > 5 || (BASH_VERSINFO[0] == 5 && BASH_VERSINFO[1] >= 1) )) && pool_wait_p=1
pool_done() {   # array slot, exit status
    if (( $2 != 0 )); then
        msg "ERROR: calling failed for contig index ${pool_idx[$1]}; see $partition_dir/$(printf '%05d' "${pool_idx[$1]}").log"
        calling_failed=1
    fi
    unset 'pool_pid[$1]' 'pool_idx[$1]'
}
reap_one() {
    local i fin="" st=0
    if (( pool_wait_p )); then
        wait -n -p fin "${pool_pid[@]}" || st=$?
        for i in "${!pool_pid[@]}"; do
            if [[ "${pool_pid[$i]}" == "$fin" ]]; then pool_done "$i" "$st"; return 0; fi
        done
        msg "ERROR: job pool lost track of PID ${fin:-?}"; exit 1
    fi
    while :; do
        for i in "${!pool_pid[@]}"; do
            if ! kill -0 "${pool_pid[$i]}" 2>/dev/null; then
                wait "${pool_pid[$i]}" || st=$?
                pool_done "$i" "$st"; return 0
            fi
        done
        sleep 0.02
    done
}
calling_start=$SECONDS
while IFS=$'\t' read -r c_idx c_name c_weight; do
    while (( ${#pool_pid[@]} >= n_slots )); do reap_one; done
    (( calling_failed == 0 )) || break
    ( set -euo pipefail; call_contig "$c_idx" "$c_name" ) < /dev/null > "$partition_dir/$(printf '%05d' "$c_idx").log" 2>&1 &
    pool_pid+=( "$!" ); pool_idx+=( "$c_idx" )
done < "$partition_dir/queue.tsv"
while (( ${#pool_pid[@]} > 0 )); do reap_one; done
(( calling_failed == 0 )) || exit 1
msg "Small-variant calling finished in $(( SECONDS - calling_start )) s"
# Concatenate in reference order. Order is guaranteed by construction; the index
# step below fails on any out-of-order record, so no separate sort is needed.
declare -a contig_parts=()
while IFS=$'\t' read -r c_idx c_name c_weight; do
    contig_parts+=( "$partition_dir/$(printf '%05d' "$c_idx").bcf" )
done < "$partition_dir/contigs.tsv"
msg "Concatenating ${#contig_parts[@]} per-contig gVCFs in reference order"
bcftools concat --threads "$threads" -Oz -o "$gvcf" "${contig_parts[@]}"
rm -f -- "${contig_parts[@]}" "$partition_dir"/*.bcf.bed
bcftools index -f --threads "$threads" "$gvcf"

# Reject repeated variant records before downstream annotation. The gVCF is
# coordinate-sorted, so duplicates share a position; only keys at the current
# position are held in memory. Reference blocks are excluded (-v snps,indels).
msg "Checking gVCF for duplicate small-variant records"
if bcftools view -H -v snps,indels "$gvcf" | awk -F '\t' '
    { pos=$1 SUBSEP $2
      if (pos != last) { split("", seen); last=pos }
      key=$4 SUBSEP $5
      if (key in seen) { print "ERROR: duplicate variant record: "$1":"$2" "$4">"$5 > "/dev/stderr"; exit 1 }
      seen[key]=1 }'; then
    msg "Duplicate small-variant check: PASS"
else
    echo "ERROR: duplicate variant records detected in gVCF; stopping before annotation" >&2
    exit 1
fi

bcftools view --threads "$threads" -v snps,indels -Oz -o "$rawvcf" "$gvcf"
bcftools index -f --threads "$threads" "$rawvcf"

msg "Normalizing and decomposing multiallelic small variants"
bcftools norm --threads "$threads" -f "$ref" -m -any -Oz -o "$normvcf" "$rawvcf"
bcftools index -f --threads "$threads" "$normvcf"

msg "Calculating PL-derived genotype confidence (FORMAT/PLGQ)"
need bgzip
bcftools view -Ov "$normvcf" | awk -v pver="$pipeline_version" 'BEGIN{FS=OFS="\t"} /^##/{print;next} /^#CHROM/{print "##FORMAT=<ID=PLGQ,Number=1,Type=Integer,Description=\"Difference between the called genotype PL and the next-lowest PL; calculated by selective_variant_pipeline v" pver " and used for genotype-confidence filtering\">";print;next} {gt_i=0;pl_i=0;nk=split($9,k,":");for(i=1;i<=nk;i++){if(k[i]=="GT")gt_i=i;if(k[i]=="PL")pl_i=i} if(gt_i==0||pl_i==0){$9=$9":PLGQ";$10=$10":"".";print;next} nv=split($10,v,":");gt=v[gt_i];pl=v[pl_i];pgq=".";if(gt!="."&&gt!="./."&&gt!=".|."&&pl!="."){g=gt;gsub(/[|]/,"/",g);na=split(g,a,"/");idx=0;if(na==1&&a[1]~/^[0-9]+$/){idx=a[1]+1}else if(na==2&&a[1]~/^[0-9]+$/&&a[2]~/^[0-9]+$/){lo=a[1]+0;hi=a[2]+0;if(lo>hi){tmp=lo;lo=hi;hi=tmp}idx=hi*(hi+1)/2+lo+1}np=split(pl,p,",");if(idx>=1&&idx<=np&&p[idx]!="."){best_other=-1;for(j=1;j<=np;j++)if(j!=idx&&p[j]!="."&&(best_other<0||p[j]+0<best_other))best_other=p[j]+0;if(best_other>=0){pgq=best_other-(p[idx]+0);if(pgq<0)pgq=0}}}$9=$9":PLGQ";$10=$10":"pgq;print}' | bgzip -c > "$plgqvcf"
bcftools index -f --threads "$threads" "$plgqvcf"

msg "Adding genotype/site summary tags"
bcftools +fill-tags "$plgqvcf" -Oz -o "$filledvcf" -- -t 'AC,AC_Het,AC_Hom,AC_Hemi,AF,AN,NS,TYPE,FORMAT/VAF,DP:1=int(sum(FORMAT/DP))'
bcftools index -f --threads "$threads" "$filledvcf"

gnomad_header="$outdir/intermediate/${sample}.gnomad_headers.txt"
{
    for source in GENOMES EXOMES; do
        printf '##INFO=<ID=GNOMAD_%s_AF,Number=A,Type=Float,Description="gnomAD %s alternate-allele frequency; allele-resolved exact REF/ALT match">\n' "$source" "${source,,}"
        printf '##INFO=<ID=GNOMAD_%s_AC,Number=A,Type=Integer,Description="gnomAD %s alternate-allele count; allele-resolved exact REF/ALT match">\n' "$source" "${source,,}"
        printf '##INFO=<ID=GNOMAD_%s_AN,Number=1,Type=Integer,Description="gnomAD %s total allele number">\n' "$source" "${source,,}"
        printf '##INFO=<ID=GNOMAD_%s_NHOMALT,Number=A,Type=Integer,Description="gnomAD %s homozygous-alternate individual count; allele-resolved exact REF/ALT match">\n' "$source" "${source,,}"
        printf '##INFO=<ID=GNOMAD_%s_AF_GROUPMAX,Number=A,Type=Float,Description="Highest available gnomAD genetic-ancestry-group alternate-allele frequency">\n' "$source"
        printf '##INFO=<ID=GNOMAD_%s_GROUPMAX,Number=A,Type=String,Description="gnomAD genetic-ancestry group associated with AF_GROUPMAX">\n' "$source"
        printf '##INFO=<ID=GNOMAD_%s_FAF95_GROUPMAX,Number=A,Type=Float,Description="Highest available gnomAD genetic-ancestry-group 95 percent filtering allele frequency">\n' "$source"
    done
} > "$gnomad_header"
bcftools annotate --threads "$threads" -h "$gnomad_header" -Oz -o "$featureheadervcf" "$filledvcf"
bcftools index -f --threads "$threads" "$featureheadervcf"
working="$featureheadervcf"

# ------------------------------------------------------------
# 3. dbSNP + ClinVar + Ensembl consequence annotation
# ------------------------------------------------------------
if [[ "$skip_annotation" -eq 0 ]]; then
    msg "Annotating with dbSNP"
    dbsnp_cols='ID,INFO/DBSNP_RS:=INFO/RS,INFO/DBSNP_PSEUDOGENEINFO:=INFO/PSEUDOGENEINFO,INFO/DBSNP_BUILD:=INFO/dbSNPBuildID,INFO/DBSNP_SAO:=INFO/SAO,INFO/DBSNP_SSR:=INFO/SSR,INFO/DBSNP_VC:=INFO/VC,INFO/DBSNP_PM:=INFO/PM,INFO/DBSNP_NSF:=INFO/NSF,INFO/DBSNP_NSM:=INFO/NSM,INFO/DBSNP_NSN:=INFO/NSN,INFO/DBSNP_SYN:=INFO/SYN,INFO/DBSNP_U3:=INFO/U3,INFO/DBSNP_U5:=INFO/U5,INFO/DBSNP_ASS:=INFO/ASS,INFO/DBSNP_DSS:=INFO/DSS,INFO/DBSNP_INT:=INFO/INT,INFO/DBSNP_R3:=INFO/R3,INFO/DBSNP_R5:=INFO/R5,INFO/DBSNP_GNO:=INFO/GNO,INFO/DBSNP_PUB:=INFO/PUB,INFO/DBSNP_FREQ:=INFO/FREQ,INFO/DBSNP_COMMON:=INFO/COMMON'
    bcftools annotate --threads "$threads" -a "$dbsnp" -c "$dbsnp_cols" -Oz -o "$dbsnpvcf" "$working"
    bcftools index -f --threads "$threads" "$dbsnpvcf"
    working="$dbsnpvcf"

    annotate_gnomad() {
        local source_file="$1" source_label="$2" output_file="$3"
        local header tag number candidate
        local -a columns
        header=$(bcftools view -h "$source_file")
        if ! grep -q '^##INFO=<ID=AF,' <<< "$header"; then
            echo "ERROR: gnomAD resource lacks required INFO/AF: $source_file" >&2
            exit 1
        fi
        number=$(awk -F'Number=' '/^##INFO=<ID=AF,/{split($2,a,",");print a[1];exit}' <<< "$header")
        [[ "$number" == "A" ]] || { echo "ERROR: gnomAD INFO/AF must be Number=A for allele-resolved annotation: $source_file" >&2; exit 1; }
        columns=( "INFO/GNOMAD_${source_label}_AF:=INFO/AF" )

        for tag in AC AN nhomalt; do
            grep -q "^##INFO=<ID=${tag}," <<< "$header" || continue
            number=$(awk -F'Number=' -v t="$tag" '$0 ~ "^##INFO=<ID="t"," {split($2,a,",");print a[1];exit}' <<< "$header")
            if [[ "$tag" == "AN" && "$number" == "1" ]]; then
                columns+=( "INFO/GNOMAD_${source_label}_AN:=INFO/AN" )
            elif [[ "$tag" == "AC" && "$number" == "A" ]]; then
                columns+=( "INFO/GNOMAD_${source_label}_AC:=INFO/AC" )
            elif [[ "$tag" == "nhomalt" && "$number" == "A" ]]; then
                columns+=( "INFO/GNOMAD_${source_label}_NHOMALT:=INFO/nhomalt" )
            else
                msg "WARNING: ignoring gnomAD INFO/${tag} with incompatible Number=${number:-unknown} in $source_file"
            fi
        done

        for candidate in AF_grpmax AF_popmax; do
            if grep -q "^##INFO=<ID=${candidate}," <<< "$header"; then
                number=$(awk -F'Number=' -v t="$candidate" '$0 ~ "^##INFO=<ID="t"," {split($2,a,",");print a[1];exit}' <<< "$header")
                [[ "$number" == "A" ]] && columns+=( "INFO/GNOMAD_${source_label}_AF_GROUPMAX:=INFO/${candidate}" )
                break
            fi
        done
        for candidate in grpmax popmax; do
            if grep -q "^##INFO=<ID=${candidate}," <<< "$header"; then
                number=$(awk -F'Number=' -v t="$candidate" '$0 ~ "^##INFO=<ID="t"," {split($2,a,",");print a[1];exit}' <<< "$header")
                [[ "$number" == "A" ]] && columns+=( "INFO/GNOMAD_${source_label}_GROUPMAX:=INFO/${candidate}" )
                break
            fi
        done
        for candidate in faf95_grpmax faf95_popmax; do
            if grep -q "^##INFO=<ID=${candidate}," <<< "$header"; then
                number=$(awk -F'Number=' -v t="$candidate" '$0 ~ "^##INFO=<ID="t"," {split($2,a,",");print a[1];exit}' <<< "$header")
                [[ "$number" == "A" ]] && columns+=( "INFO/GNOMAD_${source_label}_FAF95_GROUPMAX:=INFO/${candidate}" )
                break
            fi
        done

        local column_list
        column_list=$(IFS=,; printf '%s' "${columns[*]}")
        local annotate_help
        local -a exact_pair_args
        annotate_help=$(bcftools annotate --help 2>&1 || true)
        if grep -q -- '--pair-logic' <<< "$annotate_help"; then
            exact_pair_args=( --pair-logic exact )
        else
            exact_pair_args=( --collapse none )
        fi
        msg "Annotating allele-resolved gnomAD ${source_label,,} fields using exact REF/ALT matches"
        bcftools annotate --threads "$threads" "${exact_pair_args[@]}" -a "$source_file" -c "$column_list" -Oz -o "$output_file" "$working"
        bcftools index -f --threads "$threads" "$output_file"
        working="$output_file"
    }

    if [[ -n "$gnomad_genomes" ]]; then
        annotate_gnomad "$gnomad_genomes" GENOMES "$gnomadgenomesvcf"
    else
        msg "WARNING: no gnomAD genomes VCF supplied; GNOMAD_GENOMES_* fields will remain missing"
    fi
    if [[ -n "$gnomad_exomes" ]]; then
        annotate_gnomad "$gnomad_exomes" EXOMES "$gnomadexomesvcf"
    else
        msg "WARNING: no gnomAD exomes VCF supplied; GNOMAD_EXOMES_* fields will remain missing"
    fi

    if [[ -z "$gnomad_genomes" && -z "$gnomad_exomes" ]]; then msg "gnomAD annotation: SKIPPED (no source provided)"; fi
    msg "Annotating with ClinVar (retaining ClinVar INFO fields)"
    bcftools annotate --threads "$threads" -a "$clinvar" -c INFO -Oz -o "$clinvcf" "$working"
    bcftools index -f --threads "$threads" "$clinvcf"
    working="$clinvcf"

    msg "Adding record-local nuclear Ensembl consequences with bcftools csq"
    need bgzip
    csq_gff="$outdir/intermediate/$(basename "${gff3%.gz}").nuclear.gff3.gz"
    msg "Preparing nuclear-only Ensembl GFF3; mitochondrial BCSQ is intentionally disabled"
    zcat "$gff3" | awk -v mt="$mt_ploidy_contig" 'BEGIN{FS=OFS="\t"} /^##sequence-region[[:space:]]+/ {if(mt!="" && $0 ~ ("^##sequence-region[[:space:]]+" mt "[[:space:]]"))next;print;next} /^#/{print;next} mt=="" || $1!=mt {print}' | bgzip -c > "$csq_gff"
    # bcftools >= 1.23 stops when the VCF has records on a contig with no GFF features
    # (alt/random/fix contigs, and chrM, which is removed above). Annotate only records
    # on contigs that have GFF features and pass the rest through unannotated, as
    # earlier bcftools did. --force would also work but disables other sanity checks.
    csq_bed="$outdir/intermediate/${sample}.csq_contigs.bed"
    zcat "$csq_gff" | awk -F'\t' '!/^#/ && NF>=9 {print $1}' | sort -u > "$csq_bed.names"
    awk -F'\t' -v OFS='\t' 'NR==FNR {keep[$1]=1; next} ($1 in keep) {print $1, 0, $2}' "$csq_bed.names" "${ref}.fai" > "$csq_bed"
    [[ -s "$csq_bed" ]] || { echo "ERROR: no GFF3 contig names match the reference FASTA" >&2; exit 1; }
    csq_part="$outdir/intermediate/${sample}.csq.annotated.bcf"
    pass_part="$outdir/intermediate/${sample}.csq.passthrough.bcf"
    bcftools view -T "$csq_bed" -Ou "$working" | bcftools csq --local-csq --ncsq 64 -f "$ref" -g "$csq_gff" -Ob -o "$csq_part" -
    bcftools view -T "^$csq_bed" -Ob -o "$pass_part" "$working"
    bcftools index -f "$csq_part"
    bcftools index -f "$pass_part"
    n_in=$(bcftools index -n "$working" 2>/dev/null); n_csq=$(bcftools index -n "$csq_part" 2>/dev/null); n_pass=$(bcftools index -n "$pass_part" 2>/dev/null)
    (( n_csq + n_pass == n_in )) || { echo "ERROR: csq split lost records ($n_in in, $n_csq annotated + $n_pass passed through)" >&2; exit 1; }
    msg "Consequences: $n_csq records on GFF contigs annotated; $n_pass records on other contigs passed through unannotated"
    bcftools concat -a --threads "$threads" -Oz -o "$csqvcf" "$csq_part" "$pass_part"
    rm -f -- "$csq_part" "$csq_part.csi" "$pass_part" "$pass_part.csi" "$csq_bed" "$csq_bed.names"
    bcftools index -f --threads "$threads" "$csqvcf"
    working="$csqvcf"
else
    msg "Annotation skipped by request"
fi

# ------------------------------------------------------------
# 4. Soft filtering: retain failed variants, label FILTER column
# ------------------------------------------------------------
msg "Applying soft filters"
# Read the whole header first, then search it. Piping into grep -q under
# pipefail is unsafe: grep exits at the first match, and if bcftools is still
# writing a large header (>64 KB pipe buffer) it dies of SIGPIPE (status 141),
# which pipefail reports as "not found".
vcf_header_has() {   # file, extended regex
    local hdr
    hdr=$(bcftools view -h "$1") || { echo "ERROR: cannot read VCF header: $1" >&2; exit 1; }
    grep -Eq -- "$2" <<< "$hdr"
}
require_header_tag() {
    local class="$1" tag="$2" file="$3"
    if ! vcf_header_has "$file" "^##${class}=<ID=${tag},"; then
        echo "ERROR: required ${class}/${tag} is absent from $file; refusing to apply a filter to an undefined field." >&2
        exit 1
    fi
}
require_header_tag INFO DP "$working"
require_header_tag INFO MQ0F "$working"
require_header_tag FORMAT SP "$working"
require_header_tag FORMAT PLGQ "$working"

f1="$outdir/intermediate/${sample}.filter1.vcf.gz"
f2="$outdir/intermediate/${sample}.filter2.vcf.gz"
f3="$outdir/intermediate/${sample}.filter3.vcf.gz"
f4="$outdir/intermediate/${sample}.filter4.vcf.gz"
f5="$outdir/intermediate/${sample}.filter5.vcf.gz"

bcftools filter --threads "$threads" -s LowQual -e "QUAL<${min_qual}" -Oz -o "$f1" "$working"
bcftools filter --threads "$threads" -m + -s LowDP -e "INFO/DP<${min_dp}" -Oz -o "$f2" "$f1"
bcftools filter --threads "$threads" -m + -s HighMQ0F -e "INFO/MQ0F>${max_mq0f}" -Oz -o "$f3" "$f2"
bcftools filter --threads "$threads" -m + -s StrandBias -e "FORMAT/SP>${max_sp}" -Oz -o "$f4" "$f3"
# PLGQ filters SNVs (and other non-indel records). For indels it is off by default:
# on GIAB benchmarks, bcftools indel PLGQ removed ~5 true indels per false one.
if (( min_plgq_indel > 0 )); then
    plgq_expr="FORMAT/PLGQ='.' || (TYPE!=\"indel\" && FORMAT/PLGQ<${min_plgq}) || (TYPE=\"indel\" && FORMAT/PLGQ<${min_plgq_indel})"
else
    plgq_expr="TYPE!=\"indel\" && (FORMAT/PLGQ='.' || FORMAT/PLGQ<${min_plgq})"
fi
bcftools filter --threads "$threads" -m + -s LowPLGQ -e "$plgq_expr" -Oz -o "$f5" "$f4"
bcftools view --threads "$threads" -Oz -o "$finalvcf" "$f5"
bcftools index -f --threads "$threads" "$finalvcf"

# ------------------------------------------------------------
# 5. Derived small-variant products
# ------------------------------------------------------------
msg "Creating PASS/SNP/indel/mitochondrial derivatives"
bcftools view --threads "$threads" -f PASS -Oz -o "$outdir/${sample}.pass.vcf.gz" "$finalvcf"
bcftools index -f --threads "$threads" "$outdir/${sample}.pass.vcf.gz"

bcftools view --threads "$threads" -v snps -Oz -o "$outdir/${sample}.snps.vcf.gz" "$finalvcf"
bcftools index -f --threads "$threads" "$outdir/${sample}.snps.vcf.gz"

bcftools view --threads "$threads" -v indels -Oz -o "$outdir/${sample}.indels.vcf.gz" "$finalvcf"
bcftools index -f --threads "$threads" "$outdir/${sample}.indels.vcf.gz"

mt_contig=""
for c in chrM MT NC_012920.1 NC_012920 NC_001807.4; do
    if vcf_header_has "$finalvcf" "^##contig=<ID=${c}[,>]"; then mt_contig="$c"; break; fi
done
if [[ -n "$mt_contig" ]]; then
    bcftools view --threads "$threads" -r "$mt_contig" -Oz -o "$outdir/${sample}.mt.vcf.gz" "$finalvcf"
    bcftools index -f --threads "$threads" "$outdir/${sample}.mt.vcf.gz"
else
    msg "No mitochondrial contig detected; mt VCF skipped"
fi

bcftools stats "$finalvcf" > "$outdir/QC/${sample}.vcf_stats.txt"

# Flattened analysis/training table. Full VCF remains authoritative.
msg "Creating variant table"
bcftools_version=$(bcftools --version | awk 'NR==1{print $2}')
reference_id="${genome_build}:$(basename "$ref")"
table_body="$outdir/intermediate/${sample}.variant_table.body.tsv"
if [[ "$skip_annotation" -eq 0 ]]; then
    printf 'SAMPLE\tASSAY\tGENOME_BUILD\tREFERENCE_ID\tCALLER\tCALLER_VERSION\tCHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tSAMPLE_AC\tSAMPLE_CALLED_AF\tSAMPLE_AN\tSITE_DP\tMQ0F\tVDB\tRPBZ\tMQBZ\tBQBZ\tMQSBZ\tSGB\tDBSNP_RS\tDBSNP_VC\tDBSNP_COMMON\tDBSNP_FREQ_RAW\tGNOMAD_GENOMES_AF\tGNOMAD_GENOMES_AC\tGNOMAD_GENOMES_AN\tGNOMAD_GENOMES_NHOMALT\tGNOMAD_GENOMES_AF_GROUPMAX\tGNOMAD_GENOMES_GROUPMAX\tGNOMAD_GENOMES_FAF95_GROUPMAX\tGNOMAD_EXOMES_AF\tGNOMAD_EXOMES_AC\tGNOMAD_EXOMES_AN\tGNOMAD_EXOMES_NHOMALT\tGNOMAD_EXOMES_AF_GROUPMAX\tGNOMAD_EXOMES_GROUPMAX\tGNOMAD_EXOMES_FAF95_GROUPMAX\tCLINVAR_ALLELEID\tCLINVAR_GENEINFO\tCLNHGVS\tCLNSIG\tCLNREVSTAT\tCLNDN\tCLNDISDB\tCLNSIGCONF\tONC\tONCREVSTAT\tONCDN\tSCI\tSCIREVSTAT\tSCIDN\tORIGIN\tGT\tAD\tADF\tADR\tSAMPLE_DP\tREAD_VAF\tSP\tNATIVE_GQ_UNFILTERED\tPLGQ\tPL\n' > "$outdir/${sample}.variant_table.tsv"
    bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/AC\t%INFO/AF\t%INFO/AN\t%INFO/DP\t%INFO/MQ0F\t%INFO/VDB\t%INFO/RPBZ\t%INFO/MQBZ\t%INFO/BQBZ\t%INFO/MQSBZ\t%INFO/SGB\t%INFO/DBSNP_RS\t%INFO/DBSNP_VC\t%INFO/DBSNP_COMMON\t%INFO/DBSNP_FREQ\t%INFO/GNOMAD_GENOMES_AF\t%INFO/GNOMAD_GENOMES_AC\t%INFO/GNOMAD_GENOMES_AN\t%INFO/GNOMAD_GENOMES_NHOMALT\t%INFO/GNOMAD_GENOMES_AF_GROUPMAX\t%INFO/GNOMAD_GENOMES_GROUPMAX\t%INFO/GNOMAD_GENOMES_FAF95_GROUPMAX\t%INFO/GNOMAD_EXOMES_AF\t%INFO/GNOMAD_EXOMES_AC\t%INFO/GNOMAD_EXOMES_AN\t%INFO/GNOMAD_EXOMES_NHOMALT\t%INFO/GNOMAD_EXOMES_AF_GROUPMAX\t%INFO/GNOMAD_EXOMES_GROUPMAX\t%INFO/GNOMAD_EXOMES_FAF95_GROUPMAX\t%INFO/ALLELEID\t%INFO/GENEINFO\t%INFO/CLNHGVS\t%INFO/CLNSIG\t%INFO/CLNREVSTAT\t%INFO/CLNDN\t%INFO/CLNDISDB\t%INFO/CLNSIGCONF\t%INFO/ONC\t%INFO/ONCREVSTAT\t%INFO/ONCDN\t%INFO/SCI\t%INFO/SCIREVSTAT\t%INFO/SCIDN\t%INFO/ORIGIN[\t%GT\t%AD\t%ADF\t%ADR\t%DP\t%VAF\t%SP\t%GQ\t%PLGQ\t%PL]\n' "$finalvcf" > "$table_body"
else
    printf 'SAMPLE\tASSAY\tGENOME_BUILD\tREFERENCE_ID\tCALLER\tCALLER_VERSION\tCHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tSAMPLE_AC\tSAMPLE_CALLED_AF\tSAMPLE_AN\tSITE_DP\tMQ0F\tVDB\tRPBZ\tMQBZ\tBQBZ\tMQSBZ\tSGB\tGT\tAD\tADF\tADR\tSAMPLE_DP\tREAD_VAF\tSP\tNATIVE_GQ_UNFILTERED\tPLGQ\tPL\n' > "$outdir/${sample}.variant_table.tsv"
    bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/AC\t%INFO/AF\t%INFO/AN\t%INFO/DP\t%INFO/MQ0F\t%INFO/VDB\t%INFO/RPBZ\t%INFO/MQBZ\t%INFO/BQBZ\t%INFO/MQSBZ\t%INFO/SGB[\t%GT\t%AD\t%ADF\t%ADR\t%DP\t%VAF\t%SP\t%GQ\t%PLGQ\t%PL]\n' "$finalvcf" > "$table_body"
fi
awk -v sample="$sample" -v assay="$assay" -v build="$genome_build" -v refid="$reference_id" -v version="$bcftools_version" 'BEGIN{OFS="\t"} {print sample,assay,build,refid,"bcftools",version,$0}' "$table_body" >> "$outdir/${sample}.variant_table.tsv"

if [[ "$skip_annotation" -eq 0 ]]; then
    msg "Creating normalized one-row-per-transcript consequence table"
    consequence_body="$outdir/intermediate/${sample}.consequence_table.body.tsv"
    printf 'SAMPLE\tASSAY\tGENOME_BUILD\tCHROM\tPOS\tREF\tALT\tFILTER\tCONSEQUENCE_INDEX\tCONSEQUENCE\tGENE\tTRANSCRIPT\tBIOTYPE\tSTRAND\tAMINO_ACID_CHANGE\tDNA_CHANGE\n' > "$outdir/${sample}.consequence_table.tsv"
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/BCSQ\n' "$finalvcf" > "$consequence_body"
    awk -F'\t' -v OFS='\t' -v sample="$sample" -v assay="$assay" -v build="$genome_build" '$6!="." && $6!="" {n=split($6,c,",");for(i=1;i<=n;i++){for(j=1;j<=7;j++)f[j]=".";split(c[i],f,"[|]");print sample,assay,build,$1,$2,$3,$4,$5,i,f[1],f[2],f[3],f[4],f[5],f[6],f[7]}}' "$consequence_body" >> "$outdir/${sample}.consequence_table.tsv"
fi

# ------------------------------------------------------------
# 6. Structural variants (DELLY)
# ------------------------------------------------------------
if [[ "$assay" != "wgs" && "$enable_sv" -eq 0 ]]; then
    skip_sv=1
    msg "SV discovery disabled by default for $assay; use --enable-sv for exploratory DELLY output"
fi
if [[ "$skip_sv" -eq 0 ]]; then
    if command -v delly >/dev/null 2>&1; then
        msg "Calling exploratory raw structural variants with DELLY"
        delly call -g "$ref" -o "$outdir/SV/${sample}.sv.raw.bcf" "$bam"
        bcftools +fill-tags "$outdir/SV/${sample}.sv.raw.bcf" -Oz -o "$outdir/${sample}.sv.raw.vcf.gz" -- -t AC,AF,AN,NS,TYPE
        bcftools index -f --threads "$threads" "$outdir/${sample}.sv.raw.vcf.gz"
        printf '%s\n' "This is a raw single-sample DELLY discovery callset, not a cohort-genotyped or germline-filtered production SV callset." > "$outdir/SV/README_SV.txt"
    else
        msg "WARNING: delly not installed; skipping SV calling"
    fi
else
    msg "SV calling skipped by request"
fi

# ------------------------------------------------------------
# 7. Copy number (GATK gCNV)
# ------------------------------------------------------------
if [[ "$skip_cnv" -eq 0 ]]; then
    if ! command -v gatk >/dev/null 2>&1; then
        msg "WARNING: gatk not installed; skipping CNV stage"
    else
        dict="${ref%.*}.dict"
        [[ -f "$dict" ]] || gatk --java-options "--enable-native-access=ALL-UNNAMED" CreateSequenceDictionary -R "$ref" -O "$dict"
        cnv_intervals="$outdir/CNV/${sample}.preprocessed.interval_list"
        # Limit GATK CNV intervals to BAM @SQ contigs. A reference may contain
        # extra contigs absent from a client's BAM, which CollectReadCounts rejects.
        # BED uses 0-based half-open coordinates; @SQ LN is the exclusive end.
        cnv_bam_contigs="$outdir/CNV/${sample}.bam_contigs.bed"
        samtools view -H "$bam" | awk -F '\t' '
            /^@SQ/ {
                sn=""; ln=""
                for (i=1;i<=NF;i++) {
                    if ($i ~ /^SN:/) sn=substr($i,4)
                    if ($i ~ /^LN:/) ln=substr($i,4)
                }
                if (sn != "" && ln ~ /^[0-9]+$/ && ln > 0) print sn "\t0\t" ln
            }
        ' > "$cnv_bam_contigs"
        [[ -s "$cnv_bam_contigs" ]] || { echo "ERROR: no valid @SQ contigs found in BAM header for CNV intervals" >&2; exit 1; }
        msg "Restricting CNV intervals to $(wc -l < "$cnv_bam_contigs") BAM contigs"

        if [[ -n "$targets" ]]; then
            msg "Preparing target-based gCNV intervals intersected with BAM contigs"
            gatk --java-options "--enable-native-access=ALL-UNNAMED" PreprocessIntervals -R "$ref" -L "$targets" -L "$cnv_bam_contigs" --interval-set-rule INTERSECTION --bin-length 0 --interval-merging-rule OVERLAPPING_ONLY -O "$cnv_intervals"
        elif [[ "$assay" == "wgs" ]]; then
            msg "No BED supplied for WGS; generating 1-kb gCNV bins on BAM contigs"
            gatk --java-options "--enable-native-access=ALL-UNNAMED" PreprocessIntervals -R "$ref" -L "$cnv_bam_contigs" --bin-length 1000 --interval-merging-rule OVERLAPPING_ONLY -O "$cnv_intervals"
        else
            msg "WARNING: $assay CNV analysis requires target intervals; skipping CNV stage"
            cnv_intervals=""
        fi

        if [[ -n "$cnv_intervals" ]]; then
            gatk --java-options "--enable-native-access=ALL-UNNAMED" CollectReadCounts -I "$bam" -L "$cnv_intervals" --interval-merging-rule OVERLAPPING_ONLY -O "$outdir/CNV/${sample}.counts.hdf5"
            msg "gCNV read counts created"

            if [[ -n "$gcnv_model" && -n "$ploidy_model" ]]; then
                msg "Running gCNV CASE mode using supplied models"
                mkdir -p "$outdir/CNV/ploidy_calls" "$outdir/CNV/gcnv_calls"
                gatk --java-options "--enable-native-access=ALL-UNNAMED" DetermineGermlineContigPloidy --input "$outdir/CNV/${sample}.counts.hdf5" --model "$ploidy_model" --output "$outdir/CNV/ploidy_calls" --output-prefix "$sample"
                gatk --java-options "--enable-native-access=ALL-UNNAMED" GermlineCNVCaller --run-mode CASE --input "$outdir/CNV/${sample}.counts.hdf5" --contig-ploidy-calls "$outdir/CNV/ploidy_calls/${sample}-calls" --model "$gcnv_model" --output "$outdir/CNV/gcnv_calls" --output-prefix "$sample"
                gatk --java-options "--enable-native-access=ALL-UNNAMED" PostprocessGermlineCNVCalls --model-shard-path "$gcnv_model" --calls-shard-path "$outdir/CNV/gcnv_calls/${sample}-calls" --contig-ploidy-calls "$outdir/CNV/ploidy_calls/${sample}-calls" --sample-index 0 --output-genotyped-intervals "$outdir/${sample}.cnv.intervals.vcf.gz" --output-genotyped-segments "$outdir/${sample}.cnv.vcf.gz"
                gatk --java-options "--enable-native-access=ALL-UNNAMED" IndexFeatureFile -I "$outdir/${sample}.cnv.vcf.gz" || true
            else
                cat > "$outdir/CNV/README_CNVS.txt" <<TXT
CNV read counts were generated successfully:
  ${sample}.counts.hdf5

A final CNV VCF was not generated because no matching pre-trained gCNV and contig-ploidy models were supplied.
For WES/targeted sequencing, a cohort/model should match the capture design and library workflow.
For WGS, a suitable cohort/model is likewise strongly preferred for production CNV calls.
TXT
                msg "No gCNV models supplied; counts retained for cohort/model analysis"
            fi
        fi
    fi
else
    msg "CNV calling skipped by request"
fi

# ------------------------------------------------------------
# 8. Provenance, versions, hashes, summary
# ------------------------------------------------------------
{
    echo -e "sample\t$sample"
    echo -e "bam_sample\t$bam_sample"
    echo -e "assay\t$assay"
    echo -e "inferred_sex\t$inferred_sex"
    echo -e "sex_inference_reason\t$sex_inference_reason"
    echo -e "x_nonPAR_coordinates\t1-${x_left_nonpar_end},${x_right_nonpar_start}-${x_nonpar_end}"
    echo -e "sex_ploidy_v07_summary\t$sex_probe_summary"
    echo -e "sex_ploidy_calling_mode\t$sex_code"
    awk -F '\t' 'NR>1 && ($1=="X_adequately_covered_probe_bases" || $1=="X_midVAF_sites" || $1=="X_genes_with_midVAF" || $1=="Y_genes_covered" || $1=="Y_genes_with_probes" || $1=="X_autosome_ratio") {printf "sex_ploidy_v07_%s\t%s\n",$1,$2}' "$sex_probe_summary"
    echo -e "pipeline_version\t$pipeline_version"
    echo -e "small_variant_calling\tjob queue: ${n_slots} concurrent single-contig bcftools processes"
    echo -e "pipeline_script\t$(basename "$0")"
    echo -e "command\t$original_command"
    echo -e "bam\t$bam"
    echo -e "reference\t$ref"
    [[ -n "$bundle" ]] && echo -e "bundle\t$bundle"
    [[ -n "$targets" ]] && echo -e "targets\t$targets"
    if [[ "$skip_annotation" -eq 0 ]]; then
        echo -e "dbsnp\t$dbsnp"
        echo -e "clinvar\t$clinvar"
        echo -e "ensembl_gff3\t$gff3"
        echo -e "gnomad_genomes\t${gnomad_genomes:-not_supplied}"
        echo -e "gnomad_exomes\t${gnomad_exomes:-not_supplied}"
    fi
    echo -e "min_qual\t$min_qual"
    echo -e "min_dp\t$min_dp"
    echo -e "max_mq0f\t$max_mq0f"
    echo -e "max_sp\t$max_sp"
    echo -e "native_gq_usage\tretained_but_not_filtered"
    echo -e "min_plgq\t$min_plgq"
    echo -e "min_plgq_indel\t$min_plgq_indel"
    echo -e "consequence_mode\trecord-local_not_haplotype-aware"
    echo -e "sv_scope\traw_single-sample_discovery"
} > "$outdir/QC/${sample}.provenance.tsv"

{
    echo "samtools:"; samtools --version | sed -n '1,2p'
    echo; echo "bcftools:"; bcftools --version | sed -n '1,2p'
    if command -v gatk >/dev/null 2>&1; then echo; echo "gatk:"; gatk --java-options "--enable-native-access=ALL-UNNAMED" --version; fi
    if command -v delly >/dev/null 2>&1; then echo; echo "delly:"; delly --version 2>&1 | sed -n '1,3p'; fi
} > "$outdir/QC/${sample}.versions.txt"

# Immutable input/resource checksums. If a bundle-level SHA256SUMS exists, record
# its hash rather than re-hashing all large annotation resources on every sample.
{
    printf 'SHA256\tBYTES\tFILE\n'
    for f in "$0" "$bam" "$ref" ${input_targets:+"$input_targets"} "${gene_lists[@]}"; do
        [[ -f "$f" ]] || continue
        printf '%s\t%s\t%s\n' "$(sha256sum "$f" | awk '{print $1}')" "$(stat -c '%s' "$f")" "$f"
    done
    bundle_manifest=""
    if [[ -n "$bundle" ]]; then
        for candidate in "$bundle/SHA256SUMS" "$bundle/sha256sums.txt" "$bundle/manifest.sha256"; do
            [[ -f "$candidate" ]] && { bundle_manifest="$candidate"; break; }
        done
    fi
    if [[ -n "$bundle_manifest" ]]; then
        printf '%s\t%s\t%s\n' "$(sha256sum "$bundle_manifest" | awk '{print $1}')" "$(stat -c '%s' "$bundle_manifest")" "$bundle_manifest"
    else
        msg "WARNING: no bundle checksum manifest found; hashing annotation resources during this run" >&2
        for f in ${dbsnp:+"$dbsnp"} ${clinvar:+"$clinvar"} ${gff3:+"$gff3"} ${gnomad_genomes:+"$gnomad_genomes"} ${gnomad_exomes:+"$gnomad_exomes"}; do
            [[ -f "$f" ]] || continue
            printf '%s\t%s\t%s\n' "$(sha256sum "$f" | awk '{print $1}')" "$(stat -c '%s' "$f")" "$f"
        done
    fi
} > "$outdir/QC/${sample}.resource_manifest.tsv"

msg "Selective pipeline complete"
msg "Primary outputs:"
msg "  $gvcf"
msg "  $finalvcf"
msg "  $outdir/${sample}.pass.vcf.gz"
msg "  $outdir/${sample}.snps.vcf.gz"
msg "  $outdir/${sample}.indels.vcf.gz"
msg "  $outdir/${sample}.variant_table.tsv"
[[ -f "$outdir/${sample}.consequence_table.tsv" ]] && msg "  $outdir/${sample}.consequence_table.tsv"
[[ -f "$outdir/${sample}.mt.vcf.gz" ]] && msg "  $outdir/${sample}.mt.vcf.gz"
[[ -f "$outdir/${sample}.sv.raw.vcf.gz" ]] && msg "  $outdir/${sample}.sv.raw.vcf.gz"
[[ -f "$outdir/${sample}.cnv.vcf.gz" ]] && msg "  $outdir/${sample}.cnv.vcf.gz"
if [[ -f "$outdir/CNV/${sample}.counts.hdf5" && ! -f "$outdir/${sample}.cnv.vcf.gz" && -z "$gcnv_model" ]]; then
    msg "CNV analysis:"
    msg "  Read counts: COMPLETE"
    msg "  CNV calling: NOT PERFORMED (no trained model supplied)"
    msg "  Output: CNV/${sample}.counts.hdf5"
fi
