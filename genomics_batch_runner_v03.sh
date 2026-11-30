#!/usr/bin/env bash
set -Eeuo pipefail
VERSION=3.4
scriptdir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
bam_script="$scriptdir/samtools_create_bam_v04.sh"
comp_script="$scriptdir/comprehensive_variant_pipeline_v13.sh"
sel_script="$scriptdir/selective_variant_pipeline_v06.sh"
prior_script="$scriptdir/prioritize_variants_v02.sh"
threads=8 sv=auto cnv=no prioritize=no mode=combined include_nonpass=no
bundle='' build='' assay='' pipeline='' targets='' outdir='./results' manifest='' input_type='' gene_padding=''
declare -a samples=() sample_specs=() genes=() lists=() regions=()
usage(){ cat <<'HELP'
Usage: genomics_batch_runner_v03.sh [options]
  Without options, starts the interactive wizard.

Noninteractive options:
  --manifest FILE       CSV: sample,bam OR sample,r1_l1,r2_l1,r1_l2,r2_l2,...
  --sample PATH         Sample prefix, e.g. ./12345 or ../WGS2/12345 (repeatable)
  --bundle DIR          Reference bundle (hg19 or hg38; never mixed)
  --build hg19|hg38     Expected reference build
  --assay wgs|wes|targeted
  --pipeline comprehensive|selective
  -o, --outdir DIR      Root output directory [./results]
  -t, --targets BED     Comprehensive: assay target BED (.bed/.bed.gz) restricting calling.
                        Selective: an extra BED selector (.bed), UNIONED with genes/regions.
  -g, --gene SYMBOL    Selective gene (repeatable)
  --list FILE           Selective gene list CSV/TSV (repeatable)
  --region REGION       Selective region (repeatable)
  --gene-padding N      Selective gene padding
  -p, --threads N       Threads per sample [8]
  --enable-sv|--skip-sv  Force DELLY SV discovery on/off. Default (auto) follows each
                        pipeline: comprehensive WGS on; WES/targeted and selective off.
  --enable-cnv|--skip-cnv  CNV [disabled]; requires configured model
  --prioritize          Run prioritize_variants_v02.sh after VCF success
  --priority-mode MODE  combined|pathogenic|clinvar_pl|novel|novel_and_clinvar
  --include-nonpass     Use canonical VCF to include non-PASS records in prioritization
  --bam-script FILE | --comprehensive-script FILE | --selective-script FILE
  --prioritization-script FILE
  --yes                 Confirm resolved FASTQs and final review noninteractively
  -h, --help

Directory FASTQ matching is NONRECURSIVE and all R1/R2 pairs are displayed
before execution. Existing outputs are never overwritten. A failed sample
is logged and does not stop subsequent samples.
HELP
}
die(){ printf 'ERROR: %s\n' "$*" >&2; exit 1; }
# Strip leading/trailing whitespace from every element of the named array.
trim_array(){
 local -n arr=$1; local i
 for i in "${!arr[@]}";do
  arr[$i]="${arr[$i]#"${arr[$i]%%[![:space:]]*}"}"
  arr[$i]="${arr[$i]%"${arr[$i]##*[![:space:]]}"}"
 done
}
# SV policy -> flags passed to the variant pipeline.
#   auto: pass nothing; the pipeline's own default applies.
#   yes : --enable-sv;  no: --skip-sv
sv_flags_for_run(){
 case "$sv" in yes) sv_flags=(--enable-sv);; no) sv_flags=(--skip-sv);; *) sv_flags=();; esac
}
# Human-readable statement of what the SV setting will actually do.
sv_effective(){
 case "$sv" in
  no) printf 'off';;
  yes) if [[ "$pipeline" == selective ]];then printf 'on (DELLY runs genome-wide; NOT restricted to selected loci)'
       elif [[ "$assay" == wgs ]];then printf 'on (DELLY)'
       else printf 'on (DELLY; exploratory for %s)' "$assay";fi;;
  auto) if [[ "$pipeline" == comprehensive && "$assay" == wgs ]];then printf 'auto -> on (comprehensive WGS default)'
        else printf 'auto -> off (%s/%s default)' "${pipeline:-?}" "${assay:-?}";fi;;
 esac
}
# Read the biological sample identifier from the BAM header, not its filename.
# Return failure unless exactly one non-empty @RG SM exists.
bam_sample_id(){
 local bam=$1
 samtools view -H -- "$bam" | awk -F '\t' '
  /^@RG([\t]|$)/ {
   for (i=2;i<=NF;i++) if (substr($i,1,3)=="SM:") {
    sm=substr($i,4); if (sm!="") seen[sm]=1
   }
  }
  END {for (sm in seen) {n++; name=sm} if (n==1) print name; else exit 1}
 ' 
}

prompt(){ local question=$1 default=${2:-} answer; read -r -p "$question" answer || die 'Input ended'; printf '%s' "${answer:-$default}"; }
yesno(){ local a; read -r -p "$1 [y/N]: " a || return 1; [[ "$a" =~ ^[Yy]$ ]]; }
abs_path(){ python3 - "$1" <<'PY'
import os,sys
print(os.path.abspath(os.path.expanduser(sys.argv[1])))
PY
}
parse_csv(){ python3 - "$1" "$2" <<'PY'
import csv,os,sys
path,out=sys.argv[1:]; base=os.path.dirname(os.path.abspath(path))
with open(path,newline='') as f:
 r=csv.reader(f); header=next(r,None)
 if not header: raise SystemExit('Empty CSV')
 h=[x.strip().lower() for x in header]
 if h[:2]==['sample','bam']: kind='bam'
 elif len(h)>=3 and h[0]=='sample' and h[1]=='r1_l1' and h[2]=='r2_l1' and all(h[i]==f'{"r1" if i%2 else "r2"}_l{(i+1)//2}' for i in range(1,len(h))): kind='fastq'
 else: raise SystemExit('CSV header must be sample,bam or sample,r1_l1,r2_l1,...')
 if kind=='fastq' and len(h)%2!=1: raise SystemExit('FASTQ header needs complete R1/R2 column pairs')
 with open(out,'w') as w:
  for n,row in enumerate(r,2):
   if not any(x.strip() for x in row):continue
   row=[x.strip() for x in row]; sample=row[0] if row else ''
   if not sample or not all(c.isalnum() or c in '._-' for c in sample): raise SystemExit(f'Row {n}: invalid sample ID')
   if len(row)>len(h) and any(row[len(h):]): raise SystemExit(f'Row {n}: unexpected columns')
   row=(row+['']*len(h))[:len(h)]
   vals=row[1:]
   if kind=='bam':
    if not vals[0]:raise SystemExit(f'Row {n}: BAM missing')
    vals=vals[:1]
   else:
    pairs=list(zip(vals[::2],vals[1::2]))
    if not pairs or not any(a or b for a,b in pairs) or any(bool(a)!=bool(b) for a,b in pairs):raise SystemExit(f'Row {n}: unmatched R1/R2')
    vals=[x for a,b in pairs if a and b for x in (a,b)]
   vals=[os.path.abspath(os.path.join(base,x)) for x in vals]
   w.write('\t'.join([sample,kind]+vals)+'\n')
PY
}
resolve_specs(){ python3 - "$1" "$2" <<'PY'
import os,sys,re,glob
src,out=sys.argv[1:]
# Recognize common Illumina pair names, matching the entire stem, not substring prefixes.
# Read separators may be '_', '-' or '.', e.g. S_R1.fastq.gz, S-1.fq.gz, S.R1.fastq.gz.
rx=re.compile(r'^(?P<prefix>.+?)(?:[._]L(?P<lane>\d{3}))?[._-](?P<read>R[12]|[12])(?:_001)?\.(?:fastq|fq)(?:\.gz)?$',re.I)
with open(out,'w') as w:
 for line in open(src):
  spec=line.rstrip('\n'); path=os.path.abspath(os.path.expanduser(spec)); directory=os.path.dirname(path); sample=os.path.basename(path)
  if sample.lower().endswith('.bam'):
   sample=sample[:-4]; w.write('\t'.join([sample,'bam',path])+'\n');continue
  bam=path+'.bam'
  if os.path.isfile(bam):
   w.write('\t'.join([sample,'bam',bam])+'\n');continue
  # A trailing '-' in direct input is a FASTQ read separator, not part of the sample ID.
  sample=sample.rstrip('-')
  if not os.path.isdir(directory):
   w.write('\t'.join([sample,'error','Directory not found: '+directory])+'\n');continue
  found={}; invalid=[]; fastq_like=[]
  for file in sorted(glob.glob(os.path.join(directory,'*'))):
   if not os.path.isfile(file):continue
   if re.search(r'\.(?:fastq|fq)(?:\.gz)?$',file,re.I):fastq_like.append(os.path.basename(file))
   m=rx.match(os.path.basename(file))
   if not m:continue
   prefix=m.group('prefix')
   # Accept exact sample and explicit run suffixes; never match arbitrary sample IDs.
   if prefix!=sample and not prefix.startswith(sample+'_'):continue
   suffix=prefix[len(sample):]
   if suffix and not re.fullmatch(r'(?:_[A-Za-z0-9.-]+)+',suffix):continue
   key=(prefix,m.group('lane') or '')
   read=m.group('read')[-1]
   if read in found.setdefault(key,{}):invalid.append(f'duplicate read {read} for {key}')
   found[key][read]=file
  if not found:
   hint=(f'; {len(fastq_like)} FASTQ file(s) present but none match prefix {sample!r} (e.g. {fastq_like[0]})' if fastq_like else '')
   w.write('\t'.join([sample,'error','No BAM or matching FASTQs in '+directory+hint])+'\n');continue
  if invalid or any(set(pair)!={'1','2'} for pair in found.values()):
   w.write('\t'.join([sample,'error','Ambiguous, duplicate or missing FASTQ mate: '+', '.join(invalid or [str(k) for k,v in found.items() if set(v)!={'1','2'}])])+'\n');continue
  vals=[p[r] for key,p in sorted(found.items()) for r in ('1','2')]
  w.write('\t'.join([sample,'fastq']+vals)+'\n')
PY
}
interactive(){
 local choice specs input listval i
 echo "GENOMICS BATCH RUNNER v${VERSION%%.*}"; echo '-----------------------------------------'
 echo 'Select samples:'; echo '  1) Single Sample (Direct Input)'; echo '  2) Multiple Samples (Direct Input)'; echo '  3) CSV Sample List'
 choice=$(prompt 'Selection [1/2/3]: '); [[ "$choice" =~ ^[123]$ ]] || die 'Invalid selection'
 if [[ "$choice" == 3 ]]; then manifest=$(prompt 'CSV file path: '); input_type=manifest
 else
  input=$(prompt 'Sample ID[s] - Input Path & Name, separate with commas: ')
  IFS=',' read -r -a sample_specs <<< "$input"
  trim_array sample_specs
  [[ "$choice" != 1 || ${#sample_specs[@]} == 1 ]] || die 'Single-sample selection accepts one prefix'
  input_type=direct
 fi
 echo; echo 'Reference build:'; echo '  1) hg38'; echo '  2) hg19'
 choice=$(prompt 'Selection [1/2]: '); case "$choice" in 1) build=hg38;;2)build=hg19;;*)die 'Invalid build';;esac
 bundle=$(prompt 'Reference bundle directory: ')
 echo; echo 'Assay: 1) WGS  2) WES  3) Targeted'
 choice=$(prompt 'Selection [1/2/3]: ');case "$choice" in 1)assay=wgs;;2)assay=wes;;3)assay=targeted;;*)die 'Invalid assay';;esac
 echo; echo 'Pipeline: 1) Comprehensive  2) Selective'
 choice=$(prompt 'Selection [1/2]: ');case "$choice" in 1)pipeline=comprehensive;;2)pipeline=selective;;*)die 'Invalid pipeline';;esac
 if [[ "$pipeline" == comprehensive ]];then
  targets=$(prompt 'Optional assay target BED, restricts calling (.bed/.bed.gz; blank for none): ')
 else
  echo 'Selective criteria (multiple allowed; their UNION is called):'
  input=$(prompt 'Genes (comma-separated; blank for none): '); if [[ -n "$input" ]];then IFS=',' read -r -a genes <<< "$input";fi
  input=$(prompt 'Gene list CSV/TSV paths (comma-separated; blank for none): ');if [[ -n "$input" ]];then IFS=',' read -r -a lists <<< "$input";fi
  input=$(prompt 'Regions (comma-separated; blank for none): ');if [[ -n "$input" ]];then IFS=',' read -r -a regions <<< "$input";fi
  echo 'A selective BED is ADDED to the loci above (union). Do not enter a whole-exome capture BED here.'
  targets=$(prompt 'Selective BED selector (.bed; blank for none): ')
  gene_padding=$(prompt 'Gene padding bp [0]: ' 0)
 fi
 echo;echo '6. OPTIONAL PARAMETERS';echo '-----------------------------------------'
 while :;do
  printf '  Threads (-p):              %s\n  Structural variants (SV):  %s\n  Copy number variants:      %s\n  Prioritize variants:       %s\n' "$threads" "$(sv_effective)" "$cnv" "$prioritize"
  echo '  1) Change an option';echo '  2) Accept defaults/current settings'
  choice=$(prompt 'Selection [1/2]: ')
  [[ "$choice" == 2 ]] && break
  [[ "$choice" == 1 ]] || die 'Invalid selection'
  echo 'Change: 1) Threads  2) SV  3) CNV  4) Prioritization'
  choice=$(prompt 'Selection [1-4]: ')
  case "$choice" in
   1)threads=$(prompt 'Threads: ');;
   2)input=$(prompt 'SV discovery [auto/yes/no] (auto = pipeline default): ' auto);input=${input,,}
     case "$input" in a|auto)sv=auto;;y|yes)sv=yes;;n|no)sv=no;;*)die 'SV must be auto, yes or no';;esac;;
   3)input=$(prompt 'Enable CNV? Requires an existing GATK gCNV model [y/N]: ');[[ "$input" =~ ^[Yy]$ ]] && cnv=yes || cnv=no;;
   4)input=$(prompt 'Enable prioritization? [y/N]: ');[[ "$input" =~ ^[Yy]$ ]] && prioritize=yes || prioritize=no;;
   *)die 'Invalid selection';;
  esac
 done
 if [[ "$prioritize" == yes ]];then
  echo 'VARIANT PRIORITIZATION:'
  echo '  1) Novel OR ClinVar Pathogenic/Likely Pathogenic [default]'
  echo '  2) ClinVar Pathogenic only';echo '  3) ClinVar Pathogenic/Likely Pathogenic'
  echo '  4) Novel only';echo '  5) Novel AND ClinVar Pathogenic/Likely Pathogenic'
  choice=$(prompt 'Selection [1-5, default 1]: ' 1)
  case "$choice" in 1)mode=combined;;2)mode=pathogenic;;3)mode=clinvar_pl;;4)mode=novel;;5)mode=novel_and_clinvar;;*)die 'Invalid priority mode';;esac
  input=$(prompt 'Include non-PASS variants? [y/N]: ');[[ "$input" =~ ^[Yy]$ ]] && include_nonpass=yes || include_nonpass=no
 fi
 outdir=$(prompt 'Output root [./results]: ' './results')
}
confirm=0
if (($# == 0));then interactive;else
 while (($#));do
  case "$1" in
   -h|--help)usage;exit 0;;
   --manifest|--sample|--bundle|--build|--assay|--pipeline|-o|--outdir|-t|--targets|-g|--gene|--list|--region|--gene-padding|-p|--threads|--priority-mode|--bam-script|--comprehensive-script|--selective-script|--prioritization-script)
    (($#>=2))||die "Missing value for $1"
    case "$1" in
     --manifest)manifest=$2;;--sample)sample_specs+=("$2");;--bundle)bundle=$2;;--build)build=$2;;--assay)assay=$2;;--pipeline)pipeline=$2;;
     -o|--outdir)outdir=$2;;-t|--targets)targets=$2;;-g|--gene)genes+=("$2");;--list)lists+=("$2");;--region)regions+=("$2");;
     --gene-padding)gene_padding=$2;;-p|--threads)threads=$2;;--priority-mode)mode=$2;prioritize=yes;;
     --bam-script)bam_script=$2;;--comprehensive-script)comp_script=$2;;--selective-script)sel_script=$2;;--prioritization-script)prior_script=$2;;
    esac;shift 2;;
   --skip-sv)sv=no;shift;;--enable-sv)sv=yes;shift;;--enable-cnv)cnv=yes;shift;;--skip-cnv)cnv=no;shift;;
   --prioritize)prioritize=yes;shift;;--include-nonpass)include_nonpass=yes;prioritize=yes;shift;;--yes)confirm=1;shift;;
   *)die "Unknown argument: $1";;
  esac
 done
fi
[[ -n "$manifest" && ${#sample_specs[@]} -gt 0 ]] && die 'Use either --manifest or --sample, not both'
[[ -n "$manifest" || ${#sample_specs[@]} -gt 0 ]] || die 'No samples specified'
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || die 'Threads must be positive'
[[ "$assay" =~ ^(wgs|wes|targeted)$ ]] || die 'Assay must be wgs, wes, targeted'
[[ "$pipeline" =~ ^(comprehensive|selective)$ ]] || die 'Pipeline must be comprehensive or selective'
[[ "$build" =~ ^(hg19|hg38)$ ]] || die 'Build must be hg19 or hg38'
[[ "$mode" =~ ^(combined|pathogenic|clinvar_pl|novel|novel_and_clinvar)$ ]] || die 'Invalid prioritization mode'
[[ "$sv" =~ ^(auto|yes|no)$ && "$cnv" =~ ^(yes|no)$ ]] || die 'Invalid SV/CNV selection'
[[ "$pipeline" != selective || ${#genes[@]} -gt 0 || ${#lists[@]} -gt 0 || ${#regions[@]} -gt 0 || -n "$targets" ]] || die 'Selective pipeline requires at least one selector'
[[ -z "$gene_padding" || "$gene_padding" =~ ^[0-9]+$ ]] || die 'Gene padding must be nonnegative'
[[ "$cnv" == no ]] || die 'CNV is unavailable in the batch runner until a validated gCNV model is integrated; use the variant scripts directly with --gcnv-model/--ploidy-model.'
for x in python3 samtools bcftools;do command -v "$x" >/dev/null || die "Missing executable: $x";done
bundle=$(abs_path "$bundle");outdir=$(abs_path "$outdir")
[[ -d "$bundle" ]] || die "Bundle not found: $bundle"
# hg38: prefer the GRCh38 no-alt analysis set (same rule as the variant pipelines).
if [[ "$build" == hg38 ]];then
 if [[ -f "$bundle/hg38.analysisSet.fa" ]];then ref="$bundle/hg38.analysisSet.fa";else ref="$bundle/hg38.p14.fa"
  echo "WARNING: using hg38.p14.fa (alt and fix contigs); variants in regions they duplicate are largely missed. hg38.analysisSet.fa is recommended." >&2
 fi
else ref="$bundle/hg19.fa";fi
[[ -f "$ref" && -f "$ref.fai" ]] || die "Reference FASTA/index missing: $ref"
[[ ! -f "$bundle/hg19.fa" || "$build" == hg19 ]] || die 'Mixed/mismatched bundle: hg19 FASTA also present'
[[ ( ! -f "$bundle/hg38.p14.fa" && ! -f "$bundle/hg38.analysisSet.fa" ) || "$build" == hg38 ]] || die 'Mixed/mismatched bundle: hg38 FASTA also present'
for pattern in '*dbsnp*.vcf.gz' '*clinvar*.vcf.gz' '*Homo_sapiens*.gff3.gz';do
 compgen -G "$bundle/$pattern" >/dev/null || die "Missing mandatory annotation resource ($pattern) in $bundle"
done
trim_array genes; trim_array lists; trim_array regions
[[ -z "$targets" || -f "$targets" ]] || die "BED missing: $targets"
# Fail before any alignment work if the BED type is one the chosen pipeline cannot read.
if [[ -n "$targets" ]];then
 if [[ "$pipeline" == comprehensive ]];then
  [[ "$targets" == *.bed || "$targets" == *.bed.gz ]] || die "Comprehensive target BED must be .bed or .bed.gz: $targets"
 else
  [[ "$targets" == *.bed ]] || die "Selective BED selector must be an uncompressed .bed: $targets"
 fi
fi
for x in "${lists[@]}";do [[ -f "$x" ]] || die "Gene list missing: $x";done
variant_script=$comp_script;[[ "$pipeline" == selective ]] && variant_script=$sel_script
[[ -f "$variant_script" ]] || die "Variant pipeline script not found: $variant_script"
[[ -f "$bam_script" ]] || die "BAM script not found: $bam_script"
[[ "$prioritize" != yes || -f "$prior_script" ]] || die "Prioritization script not found: $prior_script"
work=$(mktemp -d);trap 'rm -rf -- "$work"' EXIT
if [[ -n "$manifest" ]];then [[ -f "$manifest" ]] || die "CSV missing: $manifest";parse_csv "$manifest" "$work/samples.tsv"
else printf '%s\n' "${sample_specs[@]}" > "$work/specs.txt";resolve_specs "$work/specs.txt" "$work/samples.tsv";fi
[[ -s "$work/samples.tsv" ]] || die 'No samples resolved'
# Reject duplicate sample IDs rather than risk output collisions.
awk -F '\t' '{if(seen[$1]++) {print "Duplicate sample ID: "$1 > "/dev/stderr"; exit 1}}' "$work/samples.tsv" || die 'Duplicate sample IDs'
echo;echo 'RESOLVED INPUTS (nonrecursive)';echo '-----------------------------------------'
while IFS=$'\t' read -r -a fields;do
 sample=${fields[0]};kind=${fields[1]};printf 'Sample: %s [%s]\n' "$sample" "$kind"
 if [[ "$kind" == fastq ]];then
  for ((i=2;i<${#fields[@]};i+=2));do printf '  Pair %d:\n    R1: %s\n    R2: %s\n' "$(((i-2)/2+1))" "${fields[i]}" "${fields[i+1]}";done
 elif [[ "$kind" == bam ]];then
  printf '  BAM: %s\n' "${fields[2]}"
  if [[ -f "${fields[2]}" ]] && sm=$(bam_sample_id "${fields[2]}");then printf '  BAM sample (@RG SM): %s\n' "$sm";else echo '  WARNING: Could not resolve a unique BAM @RG SM';fi
 else printf '  ERROR: %s\n' "${fields[*]:2}";fi
done < "$work/samples.tsv"
if (( ! confirm ));then yesno 'Confirm these inputs?' || die 'Input confirmation declined';fi
# Existing outputs are never removed or overwritten; failures are per-sample.
echo;echo 'FINAL REVIEW';echo '-----------------------------------------'
printf 'Build: %s\nBundle: %s\nAssay: %s\nPipeline: %s\nThreads: %s\nSV: %s\nCNV: %s\nPrioritization: %s (%s, non-PASS=%s)\nOutput root: %s\n' "$build" "$bundle" "$assay" "$pipeline" "$threads" "$(sv_effective)" "$cnv" "$prioritize" "$mode" "$include_nonpass" "$outdir"
if [[ "$pipeline" == comprehensive ]];then printf 'Assay target BED (restricts calling): %s\n' "${targets:-none}"
else printf 'Selective BED selector (unioned): %s\nGenes: %s\nGene lists: %s\nRegions: %s\nGene padding: %s\n' "${targets:-none}" "${genes[*]:-none}" "${lists[*]:-none}" "${regions[*]:-none}" "${gene_padding:-0}"
 if [[ -n "$targets" ]] && (( ${#genes[@]} + ${#lists[@]} + ${#regions[@]} > 0 ));then
  echo 'NOTE: the BED is ADDED to the genes/regions (union), not intersected with them.'
 fi
fi
printf 'Variant script: %s\n' "$variant_script"
echo 'Expected per-sample output directories (files depend on assay and pipeline):'
while IFS=$'\t' read -r -a fields;do
 sample=${fields[0]};suffix=comp;[[ "$pipeline" == selective ]] && suffix=sel
 [[ "${fields[1]}" != fastq ]] || printf '  %s/%s_bam/       (aligned BAM and index)\n' "$outdir" "$sample"
 printf '  %s/%s_vcf_%s/  (annotated VCF, PASS VCF, SNP/indel subsets, QC and optional SV)\n' "$outdir" "$sample" "$suffix"
 [[ "$prioritize" != yes ]] || printf '  %s/%s_vcf_prioritized/  (filtered VCF, index, audit and log)\n' "$outdir" "$sample"
done < "$work/samples.tsv"
printf '  %s/batch_logs/  (batch and per-sample logs)\n' "$outdir"
if (( ! confirm ));then yesno 'Proceed with batch?' || die 'Execution cancelled';fi
mkdir -p -- "$outdir/batch_logs"
batch_id="batch_$(date '+%Y%m%d_%H%M%S')_$$";logdir="$outdir/batch_logs/$batch_id"
mkdir -- "$logdir" || die 'Cannot create batch log directory'
logfile="$logdir/batch_runner.log";summary="$logdir/batch_summary.tsv"
printf 'sample\tinput_type\tbam_status\tvcf_status\tpriority_status\tresult\tmessage\n' > "$summary"
python3 - "$logdir/batch_config.json" "$build" "$bundle" "$assay" "$pipeline" "$threads" "$sv" "$cnv" "$prioritize" "$mode" "$include_nonpass" "$outdir" "$targets" "${genes[*]}" "${lists[*]}" "${regions[*]}" "$VERSION" "$variant_script" "$bam_script" "$prior_script" "$(sv_effective)" "${gene_padding:-0}" <<'PY'
import json,sys,datetime
keys=['build','bundle','assay','pipeline','threads','sv','cnv','prioritize','priority_mode','include_nonpass','outdir','targets','genes','lists','regions',
      'runner_version','variant_script','bam_script','prioritization_script','sv_effective','gene_padding']
d=dict(zip(keys,sys.argv[2:]));d['created_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
with open(sys.argv[1],'w') as f:json.dump(d,f,indent=2)
PY
exec > >(tee -a "$logfile") 2>&1
log(){ printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
log "genomics_batch_runner v$VERSION; variant script: $(basename "$variant_script")"
log "Batch $batch_id started; $(wc -l < "$work/samples.tsv") samples"
failures=0;successes=0;skips=0
while IFS=$'\t' read -r -a fields;do
 sample=${fields[0]};kind=${fields[1]};bam_status=SKIPPED;vcf_status=SKIPPED;priority_status=SKIPPED;result=FAILED;message=''
 log "========== SAMPLE $sample =========="
 if [[ "$kind" == error ]];then message="${fields[*]:2}";result=SKIPPED;((skips+=1));
 else
  bamdir="$outdir/${sample}_bam";suffix=comp;[[ "$pipeline" == selective ]] && suffix=sel
  vcfdir="$outdir/${sample}_vcf_${suffix}";prioritydir="$outdir/${sample}_vcf_prioritized"
  if [[ "$kind" == bam ]];then bam=${fields[2]};
   if [[ ! -f "$bam" ]] || ! samtools quickcheck -q "$bam";then message='Input BAM missing/invalid';result=SKIPPED;((skips+=1));
   else bam_status=INPUT_OK;fi
  else
   bam="$bamdir/${sample}.bam"
   if [[ -f "$bam" && -f "$bam.bai" ]] && samtools quickcheck -q "$bam";then bam_status=REUSED;log "Reusing existing BAM: $bam"
   elif [[ -e "$bamdir" ]];then message='Existing incomplete/conflicting BAM directory';result=SKIPPED;((skips+=1));
   else
    good=1
    for ((i=2;i<${#fields[@]};i++));do [[ -f "${fields[i]}" ]] || good=0;done
    if (( ! good ));then message='FASTQ missing';result=SKIPPED;((skips+=1));
    else
     r1=();r2=();for ((i=2;i<${#fields[@]};i+=2));do r1+=("${fields[i]}");r2+=("${fields[i+1]}");done
     cmd=(bash "$bam_script" -s "$sample" -r "$ref" -o "$bamdir" -p "$threads" -r1 "${r1[@]}" -r2 "${r2[@]}")
     log "Running BAM creator for $sample"
     if "${cmd[@]}" < /dev/null > >(tee "$logdir/${sample}.bam.log") 2>&1 && [[ -f "$bam" ]] && samtools quickcheck -q "$bam";then bam_status=CREATED
     else bam_status=FAILED;message='BAM creation failed';result=FAILED;((failures+=1));fi
    fi
   fi
  fi
  if [[ "$bam_status" == INPUT_OK || "$bam_status" == REUSED || "$bam_status" == CREATED ]];then
   # The input prefix can include an assay suffix (.genome, .exome, etc.).
   # Variant pipelines require -s to equal the BAM @RG SM identifier.
   if ! vcf_sample=$(bam_sample_id "$bam");then
    message='BAM lacks exactly one non-empty @RG SM sample';result=SKIPPED;((skips+=1));vcf_status=SKIPPED
    log "Cannot determine unique BAM sample ID: $bam"
   elif [[ ! "$vcf_sample" =~ ^[a-zA-Z0-9._-]+$ ]];then
    message='BAM @RG SM contains unsafe filename characters';result=SKIPPED;((skips+=1));vcf_status=SKIPPED
   else
    [[ "$vcf_sample" == "$sample" ]] || log "Input prefix '$sample' differs from BAM @RG SM '$vcf_sample'; using '$vcf_sample' for variant filenames and -s"
   if [[ -e "$vcfdir" ]];then
    if [[ -f "$vcfdir/${vcf_sample}.pass.vcf.gz" && -f "$vcfdir/${vcf_sample}.vcf.gz" ]] && bcftools view -h "$vcfdir/${vcf_sample}.pass.vcf.gz" >/dev/null 2>&1;then
     vcf_status=REUSED;log "Reusing existing finalized VCF directory: $vcfdir"
    else vcf_status=CONFLICT;message='Existing incomplete/conflicting VCF directory';result=SKIPPED;((skips+=1));fi
   else
    # Pass the FASTA explicitly so alignment and calling always use the same reference.
    cmd=(bash "$variant_script" -s "$vcf_sample" -b "$bam" --bundle "$bundle" -r "$ref" -a "$assay" -o "$vcfdir" -p "$threads" --fast-qc)
    [[ -z "$targets" ]] || cmd+=(-t "$targets")
    if [[ "$pipeline" == selective ]];then
     for x in "${genes[@]}";do cmd+=(-g "$x");done
     for x in "${lists[@]}";do cmd+=(--list "$x");done
     for x in "${regions[@]}";do cmd+=(--region "$x");done
     [[ -z "$gene_padding" ]] || cmd+=(--gene-padding "$gene_padding")
    fi
    sv_flags_for_run
    cmd+=(${sv_flags[@]+"${sv_flags[@]}"})
    cmd+=(--skip-cnv)
    log "Running $pipeline variant pipeline for $sample"
    if "${cmd[@]}" < /dev/null > >(tee "$logdir/${sample}.vcf.log") 2>&1 && [[ -f "$vcfdir/${vcf_sample}.pass.vcf.gz" ]];then vcf_status=CREATED
    else vcf_status=FAILED;message='Variant pipeline failed';result=FAILED;((failures+=1));fi
   fi
   if [[ "$vcf_status" == CREATED || "$vcf_status" == REUSED ]];then
    if [[ "$prioritize" == yes ]];then
     if [[ -e "$prioritydir" ]];then priority_status=CONFLICT;message='Prioritization output directory already exists';result=SKIPPED;((skips+=1))
     else
      priority_input="$vcfdir"
      if [[ "$include_nonpass" == yes ]];then priority_input="$vcfdir/${vcf_sample}.vcf.gz";fi
      cmd=(bash "$prior_script" -i "$priority_input" -o "$prioritydir" --mode "$mode" -p "$threads")
      [[ "$include_nonpass" != yes ]] || cmd+=(--include-nonpass)
      log "Prioritizing $sample"
      if "${cmd[@]}" < /dev/null > >(tee "$logdir/${sample}.prioritization.log") 2>&1;then priority_status=CREATED;result=SUCCESS;((successes+=1))
      else priority_status=FAILED;message='Prioritization failed (original VCF retained)';result=FAILED;((failures+=1));fi
     fi
    else result=SUCCESS;((successes+=1));fi
   fi
   fi # unique BAM @RG SM validated
  fi
 fi
 log "Sample $sample: $result ${message:+- $message}"
 message=${message//$'\t'/ };message=${message//$'\n'/ }
 printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sample" "$kind" "$bam_status" "$vcf_status" "$priority_status" "$result" "$message" >> "$summary"
done < "$work/samples.tsv"
log "Finished. Success=$successes Failed=$failures Skipped=$skips"
log "Logs: $logdir"
((failures==0 && skips==0))
