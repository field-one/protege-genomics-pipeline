#!/usr/bin/env bash
set -Eeuo pipefail
VERSION=2.3
usage() {
cat <<'HELP'
Usage: prioritize_variants_v02.sh -i FILE.vcf.gz|VCF_DIR [-o OUTPUT_DIR] [options]

Required:
  -i, --input PATH      Annotated VCF (.vcf.gz/.vcf/.bcf) or directory containing a *.pass.vcf.gz

Options:
  --mode MODE           combined|pathogenic|clinvar_pl|novel|novel_and_clinvar
                        Default: combined (no dbSNP rs ID OR ClinVar P/LP)
  --include-nonpass     Include records with non-PASS FILTER values (default PASS only)
  -o, --outdir DIR      Output directory (default: sibling SAMPLE_vcf_prioritized for batch folders,
                        otherwise ./SAMPLE_vcf_prioritized beside the input)
  -p, --threads N      bcftools compression threads (default: 8)
  -h, --help            Show help

Modes:
  combined              No dbSNP rs ID OR ClinVar Pathogenic/Likely_pathogenic
  pathogenic            ClinVar Pathogenic only
  clinvar_pl            ClinVar Pathogenic or Likely_pathogenic
  novel                 No dbSNP rs ID
  novel_and_clinvar     No dbSNP rs ID AND ClinVar P/LP

Notes:
  - File input: process exactly the specified eligible small-variant VCF.
  - Directory input: select only the single *.pass.vcf.gz file.
  - Never auto-select other VCFs (including SV/CNV/gVCF/mt/SNP/indel files).
  - Uses the selected VCF's DBSNP_RS, ID, and CLNSIG annotations.
  - 'Novel' means no dbSNP rs ID in the available annotations, NOT proven novel.
  - Conflicting ClinVar classifications are excluded from P/LP selection.
  - Multiallelic records are selected at the RECORD level; alleles are not split.
  - Existing output directories are never overwritten.
HELP
}
die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
input='' outdir='' mode=combined include_nonpass=0 threads=8
while (($#)); do
  case "$1" in
    -i|--input|-o|--outdir|--mode|-p|--threads)
      (($# >= 2)) || die "Missing value for $1"
      case "$1" in
        -i|--input) input=$2;;
        -o|--outdir) outdir=$2;;
        --mode) mode=$2;;
        -p|--threads) threads=$2;;
      esac
      shift 2;;
    --include-nonpass) include_nonpass=1; shift;;
    -h|--help) usage; exit 0;;
    *) die "Unknown argument: $1";;
  esac
done
[[ -n "$input" && -e "$input" ]] || die 'Input VCF or directory does not exist'
[[ "$mode" =~ ^(combined|pathogenic|clinvar_pl|novel|novel_and_clinvar)$ ]] || die "Invalid mode: $mode"
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || die 'Threads must be a positive integer'
for cmd in bcftools python3; do command -v "$cmd" >/dev/null 2>&1 || die "Missing dependency: $cmd"; done
vcfs=()
if [[ -f "$input" ]]; then
  vcf=$(realpath -- "$input")
  case "$vcf" in *.vcf.gz|*.vcf|*.bcf) ;; *) die 'Input file must be .vcf.gz, .vcf, or .bcf';; esac
  base=$(basename -- "$vcf")
  case "$base" in
    *.sv.vcf*|*.cnv.vcf*|*.g.vcf*|*.mt.vcf*|*.prioritized.vcf*) die "Not an eligible small-variant VCF: $base";;
  esac
  vcfs+=("$vcf")
  sample=$base; sample=${sample%.vcf.gz}; sample=${sample%.vcf}; sample=${sample%.bcf}
  parent=$(dirname -- "$vcf")
else
  [[ -d "$input" ]] || die "Input is neither a file nor a directory: $input"
  input=$(cd -- "$input" && pwd -P)
  indir=$(basename -- "$input")
  sample=${indir%_vcf_comp}; sample=${sample%_vcf_sel}
  shopt -s nullglob
  pass_vcfs=("$input"/*.pass.vcf.gz)
  shopt -u nullglob
  ((${#pass_vcfs[@]} > 0)) || die "No *.pass.vcf.gz file found in directory: $input"
  ((${#pass_vcfs[@]} == 1)) || die "Multiple *.pass.vcf.gz files found; specify -i FILE to choose one: $input"
  vcfs=("${pass_vcfs[0]}")
  sample=$(basename -- "${vcfs[0]}")
  sample=${sample%.pass.vcf.gz}
  parent=$(dirname -- "$input")
fi
if [[ -z "$outdir" ]]; then outdir="$parent/${sample}_vcf_prioritized"; fi
[[ -n "$sample" ]] || die 'Could not infer sample name'
for vcf in "${vcfs[@]}"; do [[ -r "$vcf" ]] || die "Input VCF is not readable: $vcf"; done
[[ ! -e "$outdir" ]] || die "Output path already exists; refusing to overwrite: $outdir"
# Reserve the output directory atomically; no other run may use it.
mkdir -- "$outdir" || die "Cannot create output directory: $outdir"
outdir=$(cd -- "$outdir" && pwd -P)
logfile="$outdir/prioritization.log"
exec > >(tee -a "$logfile") 2>&1
log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
trap 'rc=$?; if ((rc)); then log "FAILED (exit $rc); partial output may exist: $outdir"; fi' EXIT
log "prioritize_variants_v02.sh version $VERSION"
log "Sample=$sample Inputs=${#vcfs[@]} Mode=$mode Include_nonpass=$include_nonpass Threads=$threads"
for vcf in "${vcfs[@]}"; do
log "Processing: $vcf"
# Header validation prevents a missing annotation from masquerading as absence.
header=$(bcftools view -h "$vcf") || die 'Unable to read VCF header'
grep -q '^##INFO=<ID=CLNSIG,' <<< "$header" || die 'Required INFO/CLNSIG header missing'
grep -q '^##INFO=<ID=DBSNP_RS,' <<< "$header" || die 'Required INFO/DBSNP_RS header missing'
# Validate the VCF before writing the product.
bcftools view -h "$vcf" >/dev/null || die 'Invalid input VCF'
stem=$(basename -- "$vcf"); stem=${stem%.vcf.gz}; stem=${stem%.vcf}; stem=${stem%.bcf}
outvcf="$outdir/$stem.prioritized.vcf.gz"
tmpvcf="$outdir/.$stem.prioritized.tmp.vcf.gz"
audit="$outdir/$stem.prioritization_audit.tsv"
summary="$outdir/$stem.prioritization_summary.tsv"
# Python reads VCF text emitted by bcftools, selects complete records, and
# streams VCF text to bcftools for BGZF compression. The audit is independent.
# No Python VCF re-serialization or rewriting of INFO/FORMAT/genotypes occurs.
log 'Filtering selected small-variant VCF ...'
bcftools view -Ov "$vcf" | python3 -c '
import sys,re,csv
mode,include_nonpass,audit_path,summary_path,sample=sys.argv[1:]
include_nonpass=(include_nonpass=="1")
counts={"total":0,"pass":0,"nonpass":0,"retained":0,"retained_novel":0,"retained_clinvar_pl":0,"retained_both":0,"multiallelic_retained":0}
def info_parse(value):
    d={}
    if value not in ("", "."):
        for part in value.split(";"):
            if "=" in part:
                k,v=part.split("=",1);d[k]=v
            else:d[part]=True
    return d
def sigs(value):
    # ClinVar categories separated by comma, slash or pipe; no substring matching.
    # Treat conflicting records conservatively, even when P/LP also appears.
    parts=[re.sub(r"[ -]+","_",x.strip()).lower() for x in re.split(r"[,|/]",str(value))]
    conflict=any("conflict" in x for x in parts)
    return ("pathogenic" in parts and not conflict,
            "likely_pathogenic" in parts and not conflict)
with open(audit_path,"w",newline="") as af:
    w=csv.writer(af,delimiter="\t")
    w.writerow(["CHROM","POS","REF","ALT","ID","FILTER","DBSNP_RS","CLNSIG","NO_DBSNP_RS","CLINVAR_PATHOGENIC","CLINVAR_LIKELY_PATHOGENIC","RETAINED","REASON"])
    for line in sys.stdin:
        if line.startswith("#"):
            sys.stdout.write(line)
            continue
        f=line.rstrip("\n").split("\t")
        if len(f)<8:raise ValueError("Malformed VCF data row")
        chrom,pos,vid,ref,alt,qual,flt,inf=f[:8]
        d=info_parse(inf)
        counts["total"]+=1
        passed=(flt=="PASS")
        counts["pass" if passed else "nonpass"]+=1
        # DBSNP_RS can contain the numeric RS tag or a full rs-prefixed ID.
        # VCF ID can also carry dbSNP identifiers. Other identifiers do not count.
        dbval=str(d.get("DBSNP_RS","."))
        rs_in_info=any(re.fullmatch(r"(?:rs)?[0-9]+",token.strip(),re.I) for token in re.split(r"[,|]",dbval) if token.strip() not in ("","."))
        rs_in_id=any(re.fullmatch(r"rs[0-9]+",token.strip(),re.I) for token in re.split(r"[;,]",vid))
        novel=not (rs_in_info or rs_in_id)
        cl=str(d.get("CLNSIG","."))
        pathogenic,likely=sigs(cl)
        pl=pathogenic or likely
        selected={"combined":novel or pl,"pathogenic":pathogenic,"clinvar_pl":pl,"novel":novel,"novel_and_clinvar":novel and pl}[mode]
        retained=selected and (passed or include_nonpass)
        reason=("novel+clinvar_pl" if novel and pl else "novel" if novel else "clinvar_pl" if pl else "") if retained else ""
        w.writerow([chrom,pos,ref,alt,vid,flt,dbval,cl,int(novel),int(pathogenic),int(likely),int(retained),reason])
        if retained:
            counts["retained"]+=1
            counts["retained_novel"]+=int(novel)
            counts["retained_clinvar_pl"]+=int(pl)
            counts["retained_both"]+=int(novel and pl)
            counts["multiallelic_retained"]+=int("," in alt)
            sys.stdout.write(line)
with open(summary_path,"w",newline="") as sf:
    w=csv.writer(sf,delimiter="\t")
    w.writerow(["sample","mode","include_nonpass","total_records","pass_records","nonpass_records","retained_records","retained_novel","retained_clinvar_pl","retained_both","retained_multiallelic_records"])
    w.writerow([sample,mode,int(include_nonpass),counts["total"],counts["pass"],counts["nonpass"],counts["retained"],counts["retained_novel"],counts["retained_clinvar_pl"],counts["retained_both"],counts["multiallelic_retained"]])
' "$mode" "$include_nonpass" "$audit" "$summary" "$stem" | bcftools view -Oz --threads "$threads" -o "$tmpvcf" -
[[ -s "$tmpvcf" ]] || die 'Filtered VCF was not generated'
bcftools index --threads "$threads" "$tmpvcf" || die 'Failed to index prioritized VCF'
# Index name follows the temporary VCF; move both into final names.
if [[ -f "$tmpvcf.csi" ]]; then
  mv -- "$tmpvcf.csi" "$outvcf.csi"
elif [[ -f "$tmpvcf.tbi" ]]; then
  mv -- "$tmpvcf.tbi" "$outvcf.tbi"
else
  die 'Missing VCF index'
fi
mv -- "$tmpvcf" "$outvcf"
log "Complete: $outvcf"
log "Summary: $summary"
log "Audit: $audit"

done
log "All ${#vcfs[@]} eligible VCF(s) processed successfully"
