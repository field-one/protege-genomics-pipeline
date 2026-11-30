#!/usr/bin/env bash
set -euo pipefail
VERSION=4.0
# Fixed BWA-MEM input batch size (bases). Without -K, BWA sizes each batch as
# 10 Mbp x threads and estimates insert-size statistics per batch, so alignments
# change with -t. A fixed -K makes the BAM independent of the thread count.
BWA_BATCH_BASES=100000000

usage() {
    cat <<'USAGE'
Usage:
  ./samtools_create_bam_v04.sh -s SAMPLE -r REF.FA -r1 R1_L001.fastq.gz [R1_L002.fastq.gz ...] -r2 R2_L001.fastq.gz [R2_L002.fastq.gz ...] -o OUTPUT_DIR [-p THREADS] [--library LIBRARY_ID]

Required:
  -s,  --sample       Sample name (SM) and output BAM basename
  -r,  --reference    Indexed reference FASTA for BWA-MEM
  -r1, --read1        One or more R1 FASTQs, in lane order
  -r2, --read2        Matching R2 FASTQs, in the same lane order
  -o,  --outdir       Output directory

Optional:
  -p,  --threads      Threads for BWA/samtools [8]
       --library      Library ID (LB), shared by all lanes [SAMPLE.lib1]
  -h,  --help         Show this help

Notes:
  * Each R1/R2 pair is aligned separately with its own read group.
  * All pairs must come from the same prepared library. For separate libraries,
    use distinct LB values; this version accepts only one shared library.
  * Lane IDs are assigned by input order: SAMPLE.L001, SAMPLE.L002, ...
  * Read groups: ID=SAMPLE.Lnnn, SM=SAMPLE, LB=LIBRARY, PL=ILLUMINA,
    PU=SAMPLE.Lnnn.
  * The BAMs are merged BEFORE fixmate and duplicate marking.
  * Duplicates are marked (0x400), not removed.
  * Both one-lane and multi-lane inputs are supported.
  * BWA-MEM runs with a fixed batch size (-K 100000000), so the BAM is identical
    for any -p value. Only the @PG command lines differ.

Example (one lane):
  ./samtools_create_bam_v04.sh -s HG002 -r /path/to/hg38.fa -r1 HG002_L001_R1.fastq.gz -r2 HG002_L001_R2.fastq.gz -o ./HG002_output -p 8

Example (two lanes):
  ./samtools_create_bam_v04.sh -s HG002 -r /path/to/hg38.fa -r1 HG002_L001_R1.fastq.gz HG002_L002_R1.fastq.gz -r2 HG002_L001_R2.fastq.gz HG002_L002_R2.fastq.gz -o ./HG002_output -p 8
USAGE
}

die() { echo "ERROR: $*" >&2; exit 1; }
log() { printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

sample=""
ref=""
threads=8
outdir=""
library=""
declare -a R1=()
declare -a R2=()

# Accept lists after -r1/-r2, or repeated -r1/-r2 options.
while (($#)); do
    case "$1" in
        -s|--sample) (($# >= 2)) || die "Missing value for $1"; sample=$2; shift 2 ;;
        -r|--reference) (($# >= 2)) || die "Missing value for $1"; ref=$2; shift 2 ;;
        -p|--threads) (($# >= 2)) || die "Missing value for $1"; threads=$2; shift 2 ;;
        -o|--outdir) (($# >= 2)) || die "Missing value for $1"; outdir=$2; shift 2 ;;
        --library) (($# >= 2)) || die "Missing value for $1"; library=$2; shift 2 ;;
        -r1|--read1)
            shift
            n=0
            while (($#)) && [[ "$1" != -* ]]; do R1+=("$1"); shift; ((n+=1)); done
            ((n > 0)) || die "Missing FASTQ after -r1/--read1"
            ;;
        -r2|--read2)
            shift
            n=0
            while (($#)) && [[ "$1" != -* ]]; do R2+=("$1"); shift; ((n+=1)); done
            ((n > 0)) || die "Missing FASTQ after -r2/--read2"
            ;;
        -h|--help) usage; exit 0 ;;
        *) die "Unknown argument: $1" ;;
    esac
done

[[ -n "$sample" ]] || die "Missing -s/--sample"
[[ -n "$ref" ]] || die "Missing -r/--reference"
[[ -n "$outdir" ]] || die "Missing -o/--outdir"
((${#R1[@]} > 0)) || die "Missing -r1/--read1"
((${#R1[@]} == ${#R2[@]})) || die "R1/R2 counts differ: ${#R1[@]} vs ${#R2[@]}"
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || die "Threads must be a positive integer"
[[ -f "$ref" ]] || die "Reference FASTA not found: $ref"
[[ -f "${ref}.fai" ]] || die "Reference FASTA index missing: ${ref}.fai (run samtools faidx)"
[[ -f "${ref}.bwt" || -f "${ref}.bwt.2bit.64" ]] || die "BWA index missing for $ref (run bwa index)"
[[ "$sample" =~ ^[A-Za-z0-9_.-]+$ ]] || die "Sample may contain only letters, digits, underscores, dots and hyphens"
library=${library:-${sample}.lib1}
[[ "$library" =~ ^[A-Za-z0-9_.-]+$ ]] || die "Library may contain only letters, digits, underscores, dots and hyphens"

for cmd in bwa samtools; do
    command -v "$cmd" >/dev/null 2>&1 || die "Required command not found: $cmd"
done
for i in "${!R1[@]}"; do
    [[ -f "${R1[$i]}" ]] || die "R1 file not found: ${R1[$i]}"
    [[ -f "${R2[$i]}" ]] || die "R2 file not found: ${R2[$i]}"
done

mkdir -p "$outdir"
finalbam="${outdir%/}/${sample}.bam"
[[ ! -e "$finalbam" && ! -e "${finalbam}.bai" ]] || die "Final BAM or index already exists; use a new output directory or remove old outputs"

# Work in a unique temporary directory under the output directory.
# On error, preserve intermediates for troubleshooting.
workdir=$(mktemp -d "${outdir%/}/.${sample}.work.XXXXXXXX")
success=0
cleanup() {
    if ((success)); then
        rm -rf -- "$workdir"
    else
        echo "ERROR: Processing stopped. Intermediate files retained at: $workdir" >&2
        rm -f -- "$finalbam" "${finalbam}.bai"
    fi
}
trap cleanup EXIT

log "samtools_create_bam v$VERSION; bwa mem -K $BWA_BATCH_BASES (thread-independent alignment)"
log "Sample: $sample | Library: $library | Lanes: ${#R1[@]} | Threads: $threads"
log "Reference: $ref"
declare -a lane_bams=()
for i in "${!R1[@]}"; do
    printf -v lane 'L%03d' "$((i+1))"
    rgid="${sample}.${lane}"
    namesort="${workdir}/${rgid}.namesort.bam"
    log "Aligning $lane: ${R1[$i]} + ${R2[$i]}"
    bwa mem -t "$threads" -K "$BWA_BATCH_BASES" -R "@RG\tID:${rgid}\tSM:${sample}\tLB:${library}\tPL:ILLUMINA\tPU:${rgid}" "$ref" "${R1[$i]}" "${R2[$i]}" | samtools sort -n -@ "$threads" -m 1G -T "${workdir}/${rgid}.sorttmp" -o "$namesort" -
    samtools quickcheck -v "$namesort"
    lane_bams+=("$namesort")
done

merged="${workdir}/${sample}.namesort.bam"
if ((${#lane_bams[@]} == 1)); then
    merged=${lane_bams[0]}
else
    log "Merging name-sorted alignments across all lanes"
    samtools merge -n -@ "$threads" -o "$merged" "${lane_bams[@]}"
fi

log "Fixing mate information across combined lanes"
fixmate="${workdir}/${sample}.fixmate.bam"
samtools fixmate -m -@ "$threads" "$merged" "$fixmate"

log "Coordinate sorting"
positionsort="${workdir}/${sample}.positionsort.bam"
samtools sort -@ "$threads" -m 1G -T "${workdir}/${sample}.positionsorttmp" -o "$positionsort" "$fixmate"

log "Marking duplicates once across all lanes"
samtools markdup -@ "$threads" -s "$positionsort" "$finalbam"

log "Indexing and validating final BAM"
samtools index -@ "$threads" "$finalbam"
samtools quickcheck -v "$finalbam"
success=1
log "DONE: $finalbam"
log "Index: ${finalbam}.bai"
