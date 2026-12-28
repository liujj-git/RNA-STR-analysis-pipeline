#!/usr/bin/env bash
#
# duplicates.sh
# v1.1.1: downstream-only fixes; BAM marking/counting code is unchanged.
# - Require GT/DP/AB conditions in the same sample (bcftools &).
# - Normalize the two PDP support depths to a minor-allele fraction.
# - Validate extracted calls/keys and log join/effect-size QC.
# Resume with the SAME inputs, outdir and prefix and WITHOUT --force.
# Quantify position-based duplicate burden in RNA-seq BAMs and, when a
# relaxed-allele-bias HipSTR VCF is supplied, assess its association with
# HipSTR depth and allele-bias significance.
#
# This script does NOT remove duplicates and does NOT rerun HipSTR.
# It marks duplicate alignments only when needed, keeps the original BAMs
# unchanged, and treats duplicate-marked BAMs as temporary QC products.
#
set -Eeuo pipefail

VERSION="1.1.1"
ORIGINAL_ARGS=("$@")

usage() {
  cat <<'USAGE'
Usage:
  duplicates.sh \
    --bam-list BAM_LIST.txt \
    [--sample-list SAMPLE_NAMES.txt] \
    --outdir OUTDIR \
    --prefix PREFIX \
    [--vcf merged.relaxed_AB.hipstr.vcf.gz] \
    [--bed target_pSTRs.bed] \
    [--threads 8] [--jobs 1] \
    [--mark-mode auto|existing|mark] \
    [--tmpdir /scratch/project] \
    [--sort-mem 2G] [--padding 0] [--min-mapq 0] \
    [--high-dp 30] [--keep-marked-bam] [--force]

Required arguments:
  --bam-list FILE
      Plain-text BAM list. A one-column path-only list is supported and is
      the recommended mode when used together with --sample-list. A legacy
      two-column sample_id<TAB>bam_path list is also accepted.

  --sample-list FILE
      Optional plain-text file containing one sample ID per non-empty line,
      in exactly the same order as the one-column BAM list. This mirrors the
      HipSTR --bam-files/--bam-samps workflow. You can edit this name file and
      rerun without changing the BAM-path list. If omitted, sample IDs are
      inferred from BAM paths and, when available, matched to VCF sample IDs.

  --outdir DIR
      Output directory.

  --prefix STR
      Prefix for all combined outputs.

Optional analysis inputs:
  --vcf FILE
      Final merged HipSTR VCF/BCF generated with the relaxed allele-bias
      filtering strategy used for the allelic-imbalance analysis.
      When supplied, the script extracts heterozygous GT, DP, AB, DAB, PDP,
      and GB fields, applies BH-FDR to AB P-values, and evaluates duplicate
      burden versus depth and allele-bias significance.

  --bed FILE
      Optional target-locus BED. When --vcf is also provided, this file is
      used only to restrict the VCF; the final counting intervals are then
      regenerated from VCF POS0/END so that BAM and VCF coordinates match.
      Without --vcf, BED must contain at least CHROM, START0, END.

Duplicate handling:
  --mark-mode auto      Default. Use existing duplicate flags when present;
                        otherwise mark duplicates with samtools
                        sort -n -> fixmate -m -> sort -> markdup.
  --mark-mode existing  Never generate new flags. Use the BAM as supplied.
  --mark-mode mark      Re-mark all BAMs from scratch in temporary files.

Performance:
  --threads INT         Threads per BAM job [4].
  --jobs INT            Number of BAMs processed concurrently [1].
  --sort-mem STR        samtools sort memory per thread [2G].
  --tmpdir DIR          Temporary working root [OUTDIR/tmp_PREFIX].
  --keep-marked-bam     Retain newly marked BAMs under OUTDIR/marked_bams.

Counting and summaries:
  --padding INT         Expand each VCF/BED locus by this many bp for the
                        local duplicate count [0].
  --min-mapq INT        Minimum MAPQ for library/local counting [0].
  --high-dp INT         High-depth threshold used in summaries [30].
  --force               Recompute per-sample outputs instead of resuming.
  --version             Print version and exit.
  -h, --help            Show this help.

Modes:
  BAM list only                -> library-level duplicate metrics.
  BAM list + BED               -> library + STR-local duplicate metrics.
  BAM list + VCF [and BED]     -> full duplicate-impact analysis.

Main outputs:
  PREFIX.sample_bam_map.tsv
  PREFIX.library_duplicate_metrics.tsv
  PREFIX.str_local_duplicate_metrics.tsv.gz        (when loci available)
  PREFIX.heterozygous_hipstr_calls.tsv.gz           (when VCF supplied)
  PREFIX.call_level_duplicate_impact.tsv.gz         (when VCF supplied)
  PREFIX.dp_bin_summary.tsv
  PREFIX.duplicate_bin_summary.tsv
  PREFIX.high_depth_summary.tsv
  PREFIX.statistical_tests.tsv
  PREFIX.duplicate_impact_report.md
  PREFIX.*.pdf                                       (summary plots)

Important interpretation:
  The output quantifies position-based duplicate flags. Without UMIs, an
  RNA-seq positional duplicate can be either a PCR-derived copy or an
  independently sampled fragment from an abundant transcript. STR-local
  duplicate fractions count primary QC-passing alignments overlapping the
  STR interval; they are not an exact reconstruction of the subset of reads
  accepted by HipSTR for genotype/AB calculation.
USAGE
}

log() {
  printf '[%s] %s\n' "$(date '+%F %T')" "$*" >&2
}

die() {
  log "ERROR: $*"
  exit 1
}

need_cmd() {
  command -v "$1" >/dev/null 2>&1 || die "Required command not found: $1"
}

BAM_LIST=""
SAMPLE_LIST=""
OUTDIR=""
PREFIX=""
VCF=""
USER_BED=""
THREADS=4
JOBS=1
MARK_MODE="auto"
TMPROOT=""
SORT_MEM="2G"
PADDING=0
MIN_MAPQ=0
HIGH_DP=30
KEEP_MARKED=0
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bam-list) BAM_LIST=${2:?}; shift 2 ;;
    --sample-list) SAMPLE_LIST=${2:?}; shift 2 ;;
    --outdir) OUTDIR=${2:?}; shift 2 ;;
    --prefix) PREFIX=${2:?}; shift 2 ;;
    --vcf) VCF=${2:?}; shift 2 ;;
    --bed) USER_BED=${2:?}; shift 2 ;;
    --threads) THREADS=${2:?}; shift 2 ;;
    --jobs) JOBS=${2:?}; shift 2 ;;
    --mark-mode) MARK_MODE=${2:?}; shift 2 ;;
    --tmpdir) TMPROOT=${2:?}; shift 2 ;;
    --sort-mem) SORT_MEM=${2:?}; shift 2 ;;
    --padding) PADDING=${2:?}; shift 2 ;;
    --min-mapq) MIN_MAPQ=${2:?}; shift 2 ;;
    --high-dp) HIGH_DP=${2:?}; shift 2 ;;
    --keep-marked-bam) KEEP_MARKED=1; shift ;;
    --force) FORCE=1; shift ;;
    --version) echo "$VERSION"; exit 0 ;;
    -h|--help) usage; exit 0 ;;
    *) die "Unknown argument: $1 (use --help)" ;;
  esac
done

[[ -n "$BAM_LIST" ]] || die "--bam-list is required"
[[ -n "$OUTDIR" ]] || die "--outdir is required"
[[ -n "$PREFIX" ]] || die "--prefix is required"
[[ -r "$BAM_LIST" ]] || die "Cannot read BAM list: $BAM_LIST"
if [[ -n "$SAMPLE_LIST" ]]; then
  [[ -r "$SAMPLE_LIST" ]] || die "Cannot read sample list: $SAMPLE_LIST"
fi
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads must be a positive integer"
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || die "--jobs must be a positive integer"
[[ "$PADDING" =~ ^[0-9]+$ ]] || die "--padding must be a non-negative integer"
[[ "$MIN_MAPQ" =~ ^[0-9]+$ ]] || die "--min-mapq must be a non-negative integer"
[[ "$HIGH_DP" =~ ^[1-9][0-9]*$ ]] || die "--high-dp must be a positive integer"
[[ "$MARK_MODE" =~ ^(auto|existing|mark)$ ]] || die "--mark-mode must be auto, existing, or mark"

need_cmd samtools
need_cmd bedtools
need_cmd python3
if [[ -n "$VCF" ]]; then
  need_cmd bcftools
  need_cmd Rscript
  [[ -r "$VCF" ]] || die "Cannot read VCF/BCF: $VCF"
fi
if [[ -n "$USER_BED" ]]; then
  [[ -r "$USER_BED" ]] || die "Cannot read BED: $USER_BED"
fi

mkdir -p "$OUTDIR" "$OUTDIR/per_sample" "$OUTDIR/logs"
if [[ "$KEEP_MARKED" -eq 1 ]]; then
  mkdir -p "$OUTDIR/marked_bams"
fi
if [[ -z "$TMPROOT" ]]; then
  TMPROOT="$OUTDIR/tmp_${PREFIX}"
fi
mkdir -p "$TMPROOT"

RUN_LOG="$OUTDIR/${PREFIX}.run.log"
exec > >(tee -a "$RUN_LOG") 2> >(tee -a "$RUN_LOG" >&2)

log "duplicates.sh version $VERSION"
log "Command: $0 ${ORIGINAL_ARGS[*]}"
log "samtools: $(samtools --version 2>/dev/null | head -n1 || true)"
log "bedtools: $(bedtools --version 2>/dev/null | head -n1 || true)"
if [[ -n "$VCF" ]]; then
  log "bcftools: $(bcftools --version 2>/dev/null | head -n1 || true)"
  log "R: $(Rscript --version 2>&1 | head -n1 || true)"
fi

VCF_SAMPLES="$OUTDIR/${PREFIX}.vcf_samples.txt"
SAMPLE_MAP="$OUTDIR/${PREFIX}.sample_bam_map.tsv"
SAMPLE_NAMES="$OUTDIR/${PREFIX}.analysis_samples.txt"

if [[ -n "$VCF" ]]; then
  bcftools query -l "$VCF" > "$VCF_SAMPLES"
else
  : > "$VCF_SAMPLES"
fi

# Normalize the BAM list. When --sample-list is supplied, names are taken in
# order from that file. Otherwise, two-column mappings take priority; one-column
# path-only entries are inferred and matched to VCF sample IDs when possible.
python3 - "$BAM_LIST" "$SAMPLE_LIST" "$VCF_SAMPLES" "$SAMPLE_MAP" <<'PY'
import os
import re
import sys

bam_list, sample_list_file, vcf_samples_file, out_file = sys.argv[1:5]
vcf_samples = []
if os.path.exists(vcf_samples_file):
    with open(vcf_samples_file, encoding="utf-8") as fh:
        vcf_samples = [x.strip() for x in fh if x.strip()]
vcf_set = set(vcf_samples)

common_suffixes = [
    ".Aligned.sortedByCoord.out", ".aligned.sortedByCoord.out",
    ".splitted", ".split", ".sorted", ".coordSorted",
    ".deduped", ".dedup", ".markdup", ".marked"
]

def derive_basename(path):
    name = os.path.basename(path)
    for ext in (".bam", ".cram", ".sam"):
        if name.endswith(ext):
            name = name[:-len(ext)]
            break
    changed = True
    while changed:
        changed = False
        for suffix in common_suffixes:
            if name.endswith(suffix):
                name = name[:-len(suffix)]
                changed = True
    return name

def map_path_to_vcf(path):
    norm = os.path.normpath(path)
    components = [x for x in norm.split(os.sep) if x]
    stem = derive_basename(path)
    exact = [s for s in vcf_samples if s == stem or s in components]
    if len(exact) == 1:
        return exact[0]
    if len(exact) > 1:
        exact.sort(key=len, reverse=True)
        if len(exact) == 1 or len(exact[0]) > len(exact[1]):
            return exact[0]
        raise ValueError(f"ambiguous exact sample matches for {path}: {exact}")
    candidates = []
    for s in vcf_samples:
        pat = rf"(?<![A-Za-z0-9]){re.escape(s)}(?![A-Za-z0-9])"
        if re.search(pat, norm):
            candidates.append(s)
    if candidates:
        candidates.sort(key=len, reverse=True)
        if len(candidates) == 1 or len(candidates[0]) > len(candidates[1]):
            return candidates[0]
        raise ValueError(f"ambiguous sample matches for {path}: {candidates}")
    if stem in vcf_set:
        return stem
    raise ValueError(
        f"could not map BAM path to a VCF sample: {path}. "
        "Use a two-column sample_id<TAB>bam_path BAM list."
    )

bam_entries = []
with open(bam_list, encoding="utf-8") as fh:
    for lineno, raw in enumerate(fh, 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = re.split(r"\s+", line)
        if len(parts) > 2:
            raise ValueError(
                f"line {lineno}: expected one BAM path, or sample_id and BAM path; got {len(parts)} fields"
            )
        bam_entries.append((lineno, parts))

provided_names = []
if sample_list_file:
    with open(sample_list_file, encoding="utf-8") as fh:
        provided_names = [
            line.strip() for line in fh
            if line.strip() and not line.lstrip().startswith("#")
        ]
    if any(len(parts) != 1 for _, parts in bam_entries):
        raise ValueError(
            "--sample-list can only be used with a one-column BAM-path list"
        )
    if len(provided_names) != len(bam_entries):
        raise ValueError(
            f"BAM list has {len(bam_entries)} entries but sample list has {len(provided_names)} names"
        )

rows = []
for idx, (lineno, parts) in enumerate(bam_entries):
    if provided_names:
        sample = provided_names[idx]
        path = parts[0]
    elif len(parts) == 2:
        sample, path = parts
    else:
        path = parts[0]
        sample = map_path_to_vcf(path) if vcf_samples else derive_basename(path)
    path = os.path.abspath(os.path.expanduser(path))
    if not os.path.isfile(path):
        raise FileNotFoundError(f"line {lineno}: BAM does not exist: {path}")
    if vcf_samples and sample not in vcf_set:
        raise ValueError(
            f"line {lineno}: sample {sample!r} is not present in the VCF. "
            "Edit the --sample-list file or use a two-column mapping."
        )
    rows.append((sample, path))

if not rows:
    raise ValueError("No BAM entries were found")
seen = set()
for sample, path in rows:
    if sample in seen:
        raise ValueError(f"duplicate sample ID in BAM list: {sample}")
    seen.add(sample)

with open(out_file, "w", encoding="utf-8") as out:
    out.write("sample\tbam\n")
    for sample, path in rows:
        out.write(f"{sample}\t{path}\n")
PY

tail -n +2 "$SAMPLE_MAP" | cut -f1 > "$SAMPLE_NAMES"
N_SAMPLES=$(wc -l < "$SAMPLE_NAMES" | tr -d ' ')
log "Resolved $N_SAMPLES BAM/sample pairs"

TARGET_BED=""
if [[ -n "$USER_BED" ]]; then
  TARGET_BED="$TMPROOT/${PREFIX}.target_regions.bed"
  python3 - "$USER_BED" "$TARGET_BED" <<'PYBED'
import sys
src, dst = sys.argv[1:3]
with open(src, encoding="utf-8") as inp, open(dst, "w", encoding="utf-8") as out:
    for line in inp:
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 3:
            f = line.split()
        if len(f) < 3:
            raise ValueError(f"BED line has fewer than 3 fields: {line.rstrip()}")
        chrom, start0, end = f[0], int(f[1]), int(f[2])
        if start0 < 0 or end <= start0:
            raise ValueError(f"Invalid BED interval: {line.rstrip()}")
        name = f[3] if len(f) >= 4 and f[3] not in ("", ".") else f"{chrom}:{start0}-{end}"
        out.write(f"{chrom}\t{start0}\t{end}\t{name}\n")
PYBED
fi

# Build exact analysis loci. When a target BED is supplied together with the
# VCF, it only restricts the VCF. POS0/END from the resulting VCF records are
# then used for BAM counting, ensuring the local-count and call tables match.
LOCUS_META="$OUTDIR/${PREFIX}.analysis_loci.tsv"
COUNT_BED="$OUTDIR/${PREFIX}.analysis_loci.counting.bed"
HAS_LOCI=0

if [[ -n "$VCF" ]]; then
  log "Building analysis loci from VCF coordinates"
  if [[ -n "$TARGET_BED" ]]; then
    bcftools index -n "$VCF" >/dev/null 2>&1 || die "--bed with --vcf requires an indexed VCF/BCF"
    bcftools view -S "$SAMPLE_NAMES" -R "$TARGET_BED" -Ou "$VCF" \
      | bcftools query -f '%CHROM\t%POS0\t%END\t%ID\n' \
      > "$TMPROOT/${PREFIX}.vcf_loci.raw.tsv"
  else
    bcftools view -S "$SAMPLE_NAMES" -Ou "$VCF" \
      | bcftools query -f '%CHROM\t%POS0\t%END\t%ID\n' \
      > "$TMPROOT/${PREFIX}.vcf_loci.raw.tsv"
  fi
  python3 - "$TMPROOT/${PREFIX}.vcf_loci.raw.tsv" "$LOCUS_META" "$COUNT_BED" "$PADDING" <<'PY'
import sys
raw, meta, bed, padding = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
seen = set()
with open(raw, encoding="utf-8") as inp, \
     open(meta, "w", encoding="utf-8") as mout, \
     open(bed, "w", encoding="utf-8") as bout:
    mout.write("chrom\tstart0\tend\tvcf_id\tlocus_key\n")
    for line in inp:
        if not line.strip():
            continue
        chrom, start0, end, vid = line.rstrip("\n").split("\t")[:4]
        start0, end = int(start0), int(end)
        key = f"{chrom}:{start0}-{end}"
        if key in seen:
            continue
        seen.add(key)
        if vid in ("", "."):
            vid = key
        mout.write(f"{chrom}\t{start0}\t{end}\t{vid}\t{key}\n")
        pstart = max(0, start0 - padding)
        pend = end + padding
        bout.write(f"{chrom}\t{pstart}\t{pend}\t{key}\n")
PY
  HAS_LOCI=1
elif [[ -n "$TARGET_BED" ]]; then
  log "Normalizing user BED for local duplicate counting"
  python3 - "$TARGET_BED" "$LOCUS_META" "$COUNT_BED" "$PADDING" <<'PY'
import sys
raw, meta, bed, padding = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
seen = set()
with open(raw, encoding="utf-8") as inp, \
     open(meta, "w", encoding="utf-8") as mout, \
     open(bed, "w", encoding="utf-8") as bout:
    mout.write("chrom\tstart0\tend\tvcf_id\tlocus_key\n")
    for line in inp:
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 3:
            fields = line.split()
        if len(fields) < 3:
            raise ValueError(f"BED line has fewer than 3 fields: {line.rstrip()}")
        chrom, start0, end = fields[0], int(fields[1]), int(fields[2])
        vid = fields[3] if len(fields) >= 4 and fields[3] not in ("", ".") else f"{chrom}:{start0}-{end}"
        key = f"{chrom}:{start0}-{end}"
        if key in seen:
            continue
        seen.add(key)
        mout.write(f"{chrom}\t{start0}\t{end}\t{vid}\t{key}\n")
        bout.write(f"{chrom}\t{max(0,start0-padding)}\t{end+padding}\t{key}\n")
PY
  HAS_LOCI=1
fi

if [[ "$HAS_LOCI" -eq 1 ]]; then
  N_LOCI=$(wc -l < "$COUNT_BED" | tr -d ' ')
  log "Prepared $N_LOCI counting intervals"
  [[ "$N_LOCI" -gt 0 ]] || die "No target loci remained after VCF/BED restriction"
fi

process_sample() {
  local sample=$1
  local bam=$2
  local sample_dir
  local per_dir="$OUTDIR/per_sample"
  local lib_out="$per_dir/${PREFIX}.${sample}.library.tsv"
  local local_out="$per_dir/${PREFIX}.${sample}.str_local.tsv.gz"
  local flagstat_out="$per_dir/${PREFIX}.${sample}.flagstat.txt"
  local markdup_stats="$per_dir/${PREFIX}.${sample}.markdup.stats.txt"

  if [[ "$FORCE" -eq 0 && -s "$lib_out" ]]; then
    if [[ "$HAS_LOCI" -eq 0 || -s "$local_out" ]]; then
      log "[$sample] Existing per-sample outputs found; skipping"
      return 0
    fi
  fi

  sample_dir=$(mktemp -d "$TMPROOT/str.XXXXXXXX") || return 1

  samtools quickcheck -v "$bam" >/dev/null 2>&1 || die "[$sample] samtools quickcheck failed: $bam"

  # A temporary symlink lets us create an index in TMPROOT when the source BAM
  # directory is read-only or lacks a BAI.
  local input_bam="$sample_dir/input.bam"
  ln -sf "$bam" "$input_bam"
  if [[ ! -e "${bam}.bai" && ! -e "${bam%.bam}.bai" ]]; then
    log "[$sample] Source BAM index not found; creating temporary index"
    samtools index -@ "$THREADS" "$input_bam"
  else
    if [[ -e "${bam}.bai" ]]; then
      ln -sf "${bam}.bai" "${input_bam}.bai"
    else
      ln -sf "${bam%.bam}.bai" "${input_bam}.bai"
    fi
  fi

  local pre_dup
  pre_dup=$(samtools view -@ "$THREADS" -c -q "$MIN_MAPQ" -f 0x400 -F 0xB04 "$input_bam")
  local header_marked=0
  if samtools view -H "$input_bam" | grep -Eiq 'MarkDuplicates|samtools markdup|sambamba[^[:space:]]*[[:space:]]+markdup|samblaster'; then
    header_marked=1
  fi

  local work_bam="$input_bam"
  local dup_source="existing_flags"
  local generated=0

  case "$MARK_MODE" in
    existing)
      if [[ "$pre_dup" -eq 0 ]]; then
        dup_source="forced_existing_zero"
        log "[$sample] WARNING: no duplicate flags detected; --mark-mode existing keeps the BAM unchanged"
      fi
      ;;
    auto)
      if [[ "$pre_dup" -gt 0 ]]; then
        dup_source="existing_flags"
      elif [[ "$header_marked" -eq 1 ]]; then
        dup_source="existing_header_zero"
        log "[$sample] Duplicate-marking program found in header but no flagged duplicates were counted"
      else
        generated=1
      fi
      ;;
    mark)
      generated=1
      ;;
  esac

  if [[ "$generated" -eq 1 ]]; then
    dup_source="newly_marked"
    local pos_bam="$sample_dir/fixmate.positionsort.bam"
    local marked_bam="$sample_dir/marked.bam"
    log "[$sample] Generating position-based duplicate flags"

    samtools sort -n -@ "$THREADS" -m "$SORT_MEM" \
      -T "$sample_dir/namesort" -O BAM "$input_bam" \
      | samtools fixmate -@ "$THREADS" -m -u - - \
      | samtools sort -@ "$THREADS" -m "$SORT_MEM" \
          -T "$sample_dir/positionsort" -o "$pos_bam" -

    samtools markdup -@ "$THREADS" -c -s -f "$markdup_stats" \
      "$pos_bam" "$marked_bam"
    samtools index -@ "$THREADS" "$marked_bam"
    rm -f "$pos_bam"
    work_bam="$marked_bam"

    if [[ "$KEEP_MARKED" -eq 1 ]]; then
      cp -f "$marked_bam" "$OUTDIR/marked_bams/${PREFIX}.${sample}.marked.bam"
      cp -f "${marked_bam}.bai" "$OUTDIR/marked_bams/${PREFIX}.${sample}.marked.bam.bai"
    fi
  else
    : > "$markdup_stats"
  fi

  samtools flagstat -@ "$THREADS" "$work_bam" > "$flagstat_out"

  local total_primary dup_primary dup_rate
  total_primary=$(samtools view -@ "$THREADS" -c -q "$MIN_MAPQ" -F 0xB04 "$work_bam")
  dup_primary=$(samtools view -@ "$THREADS" -c -q "$MIN_MAPQ" -f 0x400 -F 0xB04 "$work_bam")
  dup_rate=$(python3 - "$dup_primary" "$total_primary" <<'PY'
import sys
n, d = int(sys.argv[1]), int(sys.argv[2])
print("NA" if d == 0 else f"{n/d:.10g}")
PY
)

  {
    printf 'sample\tbam\tduplicate_source\ttotal_primary_qcpass_mapped\tduplicate_primary\tduplicate_rate\tmin_mapq\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
      "$sample" "$bam" "$dup_source" "$total_primary" "$dup_primary" "$dup_rate" "$MIN_MAPQ"
  } > "$lib_out"

  if [[ "$HAS_LOCI" -eq 1 ]]; then
    local all_counts="$sample_dir/all.counts.tsv"
    local dup_counts="$sample_dir/dup.counts.tsv"

    samtools view -@ "$THREADS" -u -q "$MIN_MAPQ" -F 0xB04 \
      -L "$COUNT_BED" "$work_bam" \
      | bedtools coverage -split -counts -a "$COUNT_BED" -b stdin \
      > "$all_counts"

    samtools view -@ "$THREADS" -u -q "$MIN_MAPQ" -f 0x400 -F 0xB04 \
      -L "$COUNT_BED" "$work_bam" \
      | bedtools coverage -split -counts -a "$COUNT_BED" -b stdin \
      > "$dup_counts"

    python3 - "$sample" "$all_counts" "$dup_counts" "$local_out" <<'PY'
import gzip
import sys
sample, all_file, dup_file, out_file = sys.argv[1:5]
with open(all_file, encoding="utf-8") as a, open(dup_file, encoding="utf-8") as d, gzip.open(out_file, "wt", encoding="utf-8") as out:
    out.write("sample\tchrom\tcount_start0\tcount_end\tlocus_key\ttotal_overlapping_alignments\tduplicate_overlapping_alignments\tlocal_duplicate_fraction\n")
    for la, ld in zip(a, d):
        fa = la.rstrip("\n").split("\t")
        fd = ld.rstrip("\n").split("\t")
        if fa[:4] != fd[:4]:
            raise RuntimeError("all-read and duplicate-read BED coverage rows do not match")
        total, dup = int(fa[4]), int(fd[4])
        frac = "NA" if total == 0 else f"{dup/total:.10g}"
        out.write(f"{sample}\t{fa[0]}\t{fa[1]}\t{fa[2]}\t{fa[3]}\t{total}\t{dup}\t{frac}\n")
PY
  fi

  if [[ -n "${sample_dir:-}" && "$sample_dir" == "$TMPROOT"/str.* ]]; then rm -rf -- "$sample_dir"; fi
  log "[$sample] Completed"
}

export -f process_sample log die
export TMPROOT OUTDIR PREFIX THREADS SORT_MEM MIN_MAPQ MARK_MODE KEEP_MARKED FORCE HAS_LOCI COUNT_BED

log "Starting BAM processing: jobs=$JOBS, threads/job=$THREADS, mark-mode=$MARK_MODE"
pids=()
while IFS=$'\t' read -r sample bam; do
  [[ "$sample" == "sample" ]] && continue
  process_sample "$sample" "$bam" &
  pids+=("$!")
  if [[ ${#pids[@]} -ge "$JOBS" ]]; then
    for pid in "${pids[@]}"; do
      wait "$pid"
    done
    pids=()
  fi
done < "$SAMPLE_MAP"
for pid in "${pids[@]}"; do
  wait "$pid"
done
log "All BAMs completed"

LIB_COMBINED="$OUTDIR/${PREFIX}.library_duplicate_metrics.tsv"
{
  head -n1 "$OUTDIR/per_sample/${PREFIX}.$(head -n1 "$SAMPLE_NAMES").library.tsv"
  while read -r sample; do
    tail -n +2 "$OUTDIR/per_sample/${PREFIX}.${sample}.library.tsv"
  done < "$SAMPLE_NAMES"
} > "$LIB_COMBINED"

if [[ "$HAS_LOCI" -eq 1 ]]; then
  LOCAL_COMBINED="$OUTDIR/${PREFIX}.str_local_duplicate_metrics.tsv.gz"
  python3 - "$SAMPLE_NAMES" "$OUTDIR/per_sample" "$PREFIX" "$LOCAL_COMBINED" <<'PY'
import gzip
import os
import sys
sample_file, per_dir, prefix, out_file = sys.argv[1:5]
with open(sample_file, encoding="utf-8") as s:
    samples = [x.strip() for x in s if x.strip()]
with gzip.open(out_file, "wt", encoding="utf-8") as out:
    wrote_header = False
    for sample in samples:
        path = os.path.join(per_dir, f"{prefix}.{sample}.str_local.tsv.gz")
        with gzip.open(path, "rt", encoding="utf-8") as inp:
            header = inp.readline()
            if not wrote_header:
                out.write(header)
                wrote_header = True
            for line in inp:
                out.write(line)
PY
  log "Combined STR-local metrics: $LOCAL_COMBINED"
fi

if [[ -z "$VCF" ]]; then
  log "No --vcf supplied. Duplicate quantification is complete; impact analysis was skipped."
  exit 0
fi

# Verify the HipSTR FORMAT annotations needed for the full analysis.
for tag in GT DP AB DAB PDP GB; do
  if ! bcftools view -h "$VCF" | grep -q "^##FORMAT=<ID=${tag},"; then
    die "Required HipSTR FORMAT field is absent from VCF header: $tag"
  fi
done

CALL_RAW="$TMPROOT/${PREFIX}.heterozygous_calls.raw.tsv"
CALL_GZ="$OUTDIR/${PREFIX}.heterozygous_hipstr_calls.tsv.gz"
log "Extracting heterozygous HipSTR calls from the relaxed-AB VCF"
if [[ -n "$TARGET_BED" ]]; then
  bcftools view -S "$SAMPLE_NAMES" -R "$TARGET_BED" -Ou "$VCF" \
    | bcftools query -i 'GT="het" & FMT/DP!="." & FMT/AB!="."' \
        -f '[%CHROM\t%POS0\t%END\t%ID\t%SAMPLE\t%GT\t%DP\t%AB\t%DAB\t%PDP\t%GB\n]' \
    > "$CALL_RAW"
else
  bcftools view -S "$SAMPLE_NAMES" -Ou "$VCF" \
    | bcftools query -i 'GT="het" & FMT/DP!="." & FMT/AB!="."' \
        -f '[%CHROM\t%POS0\t%END\t%ID\t%SAMPLE\t%GT\t%DP\t%AB\t%DAB\t%PDP\t%GB\n]' \
    > "$CALL_RAW"
fi

python3 - "$CALL_RAW" "$CALL_GZ" <<'PY'
import gzip
import math
import re
import sys

raw, out_file = sys.argv[1:3]
header = ["chrom","start0","end","vcf_id","sample","GT","DP","AB","DAB","PDP","GB","locus_key"]
seen = set()
samples_with_calls = set()
examined = kept = excluded_gt = excluded_values = missing_dab = 0
with open(raw, encoding="utf-8") as inp, gzip.open(out_file, "wt", encoding="utf-8") as out:
    out.write("\t".join(header) + "\n")
    for line in inp:
        if not line.strip():
            continue
        examined += 1
        f = line.rstrip("\n").split("\t")
        if len(f) != 11:
            raise RuntimeError(f"Unexpected bcftools query column count ({len(f)}): {line[:200]}")

        # Defensive per-call check, independent of bcftools sample-filter semantics.
        gt = re.fullmatch(r"([0-9]+)[|/]([0-9]+)", f[5])
        if gt is None or int(gt.group(1)) == int(gt.group(2)):
            excluded_gt += 1
            continue
        try:
            dp, ab = float(f[6]), float(f[7])
        except ValueError:
            excluded_values += 1
            continue
        # -Inf AB is allowed: log10(P)=-Inf corresponds to P=0.
        if not math.isfinite(dp) or dp < 0 or math.isnan(ab) or ab > 0:
            excluded_values += 1
            continue

        key = f"{f[0]}:{f[1]}-{f[2]}"
        sample_key = (f[4], key)
        if sample_key in seen:
            raise RuntimeError(
                f"Duplicate sample/locus key in VCF extraction: {sample_key}. "
                "Stopped rather than silently overwriting a call."
            )
        seen.add(sample_key)
        samples_with_calls.add(f[4])
        missing_dab += f[8] in ("", ".", "NA")
        out.write("\t".join(f + [key]) + "\n")
        kept += 1

print(
    f"Call QC: examined={examined}; kept_diploid_heterozygous={kept}; "
    f"samples_with_calls={len(samples_with_calls)}; "
    f"excluded_non_diploid_heterozygous={excluded_gt}; "
    f"excluded_invalid_DP_AB={excluded_values}; missing_DAB={missing_dab}",
    file=sys.stderr,
)
if kept == 0:
    raise RuntimeError("No eligible diploid heterozygous calls remained after per-call validation")
PY

MERGED_GZ="$OUTDIR/${PREFIX}.call_level_duplicate_impact.tsv.gz"
JOIN_QC="$OUTDIR/${PREFIX}.call_local_join_qc.tsv"
log "Joining HipSTR calls to sample/locus duplicate fractions"
python3 - "$CALL_GZ" "$OUTDIR/per_sample" "$SAMPLE_NAMES" "$PREFIX" "$MERGED_GZ" "$JOIN_QC" <<'PY'
import gzip
import os
import sys
calls_file, per_dir, sample_file, prefix, out_file, qc_file = sys.argv[1:7]

calls = {}
header = None
with gzip.open(calls_file, "rt", encoding="utf-8") as inp:
    header = inp.readline().rstrip("\n").split("\t")
    si = header.index("sample")
    ki = header.index("locus_key")
    for line in inp:
        f = line.rstrip("\n").split("\t")
        key = (f[si], f[ki])
        if key in calls:
            raise RuntimeError(f"Duplicate sample/locus key before join: {key}")
        calls[key] = f

with open(sample_file, encoding="utf-8") as s:
    samples = [x.strip() for x in s if x.strip()]

matched = 0
with gzip.open(out_file, "wt", encoding="utf-8") as out:
    out_header = header + [
        "total_overlapping_alignments",
        "duplicate_overlapping_alignments",
        "local_duplicate_fraction"
    ]
    out.write("\t".join(out_header) + "\n")
    for sample in samples:
        path = os.path.join(per_dir, f"{prefix}.{sample}.str_local.tsv.gz")
        with gzip.open(path, "rt", encoding="utf-8") as inp:
            h = inp.readline().rstrip("\n").split("\t")
            lki = h.index("locus_key")
            for line in inp:
                f = line.rstrip("\n").split("\t")
                key = (sample, f[lki])
                if key in calls:
                    out.write("\t".join(calls.pop(key) + [f[5], f[6], f[7]]) + "\n")
                    matched += 1

with open(qc_file, "w", encoding="utf-8") as q:
    q.write("metric\tvalue\n")
    q.write(f"matched_calls\t{matched}\n")
    q.write(f"unmatched_calls\t{len(calls)}\n")
    if calls:
        for i, (key, row) in enumerate(calls.items()):
            if i >= 20:
                break
            q.write(f"unmatched_example\t{key[0]}|{key[1]}\n")
print(f"Join QC: matched_calls={matched}; unmatched_calls={len(calls)}", file=sys.stderr)
if calls:
    raise RuntimeError("Unmatched calls remain; stopped before statistical summaries")
PY

R_SCRIPT="$TMPROOT/${PREFIX}.duplicate_impact_analysis.R"
cat > "$R_SCRIPT" <<'RSCRIPT'
args <- commandArgs(trailingOnly=TRUE)
call_file <- args[1]
lib_file <- args[2]
outdir <- args[3]
prefix <- args[4]
high_dp <- as.numeric(args[5])

safe_num <- function(x) suppressWarnings(as.numeric(x))
safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(c(estimate=NA, p=NA, n=sum(ok)))
  z <- suppressWarnings(cor.test(x[ok], y[ok], method="spearman", exact=FALSE))
  c(estimate=unname(z$estimate), p=z$p.value, n=sum(ok))
}
safe_wilcox <- function(x, g) {
  ok <- is.finite(x) & !is.na(g)
  if (length(unique(g[ok])) < 2 || sum(ok) < 3) return(c(p=NA, n=sum(ok)))
  z <- suppressWarnings(wilcox.test(x[ok] ~ g[ok], exact=FALSE))
  c(p=z$p.value, n=sum(ok))
}
qfun <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, p, na.rm=TRUE, names=FALSE, type=7))
}
fmt <- function(x, digits=4) {
  ifelse(is.na(x), "NA", formatC(x, digits=digits, format="fg", flag="#"))
}

con <- gzfile(call_file, "rt")
d <- read.delim(con, stringsAsFactors=FALSE, check.names=FALSE, na.strings=c("NA", ".", ""))
close(con)
lib <- read.delim(lib_file, stringsAsFactors=FALSE, check.names=FALSE, na.strings=c("NA", ".", ""))

for (nm in c("DP","AB","DAB","total_overlapping_alignments","duplicate_overlapping_alignments","local_duplicate_fraction")) {
  d[[nm]] <- safe_num(d[[nm]])
}
lib$duplicate_rate <- safe_num(lib$duplicate_rate)

# HipSTR AB is log10(P). Convert to P and apply BH correction across all
# eligible heterozygous sample-locus calls in this analysis set.
d$AB_pvalue <- pmin(1, pmax(0, 10^d$AB))
d$AB_FDR <- p.adjust(d$AB_pvalue, method="BH")
d$nominal_sig <- d$AB_pvalue < 0.05
d$fdr_sig <- d$AB_FDR < 0.05

parse_minor_pdp <- function(x) {
  if (is.na(x) || trimws(x) %in% c("", ".", "NA")) return(NA_real_)
  # HipSTR PDP contains two fractional support depths, not two proportions.
  # Missing/invalid components must not be dropped and replaced by other values.
  tokens <- strsplit(trimws(x), "[|,]", perl=TRUE)[[1]]
  v <- suppressWarnings(as.numeric(tokens))
  if (length(v) != 2L || any(!is.finite(v)) || any(v < 0)) return(NA_real_)
  total <- sum(v)
  if (!is.finite(total) || total <= 0) return(NA_real_)
  min(v) / total
}
# Small deterministic parser checks before processing real records.
stopifnot(
  isTRUE(all.equal(parse_minor_pdp("20|30"), 0.4)),
  isTRUE(all.equal(parse_minor_pdp("5|5"), 0.5)),
  isTRUE(all.equal(parse_minor_pdp("0|10"), 0)),
  is.na(parse_minor_pdp("0|0")),
  is.na(parse_minor_pdp("20|.")),
  is.na(parse_minor_pdp("-1|20"))
)
d$minor_allele_fraction <- vapply(d$PDP, parse_minor_pdp, numeric(1))
d$abs_deviation_from_half <- 0.5 - d$minor_allele_fraction
valid_pdp <- is.finite(d$minor_allele_fraction)
if (!any(valid_pdp)) stop("No valid PDP support-depth pairs; effect-size summaries cannot be produced")
if (any(d$minor_allele_fraction[valid_pdp] < 0 |
        d$minor_allele_fraction[valid_pdp] > 0.5) ||
    any(d$abs_deviation_from_half[valid_pdp] < 0 |
        d$abs_deviation_from_half[valid_pdp] > 0.5)) {
  stop("Effect-size range check failed")
}
message("Effect-size QC: n_calls=", nrow(d),
        "; valid_PDP_pairs=", sum(valid_pdp),
        "; missing_or_invalid_PDP=", sum(!valid_pdp),
        "; minor_fraction_range=",
        paste(format(range(d$minor_allele_fraction[valid_pdp]), digits=6), collapse=".."),
        "; deviation_range=",
        paste(format(range(d$abs_deviation_from_half[valid_pdp]), digits=6), collapse=".."))
if (any(!valid_pdp)) {
  warning("Some PDP values are missing/invalid; retained for AB/FDR but excluded from effect-size summaries")
}

d$dp_bin <- cut(d$DP, breaks=c(-Inf,9,19,29,Inf),
                labels=c("<10","10-19","20-29",">=30"), right=TRUE)
d$approx_nonduplicate_DP <- d$DP * (1 - d$local_duplicate_fraction)

d$dup_bin <- cut(d$local_duplicate_fraction,
                 breaks=c(-Inf,0,0.10,0.20,0.30,Inf),
                 labels=c("0","(0,0.10]","(0.10,0.20]","(0.20,0.30]",">0.30"),
                 right=TRUE)

# Write the enriched call-level table.
out_call <- file.path(outdir, paste0(prefix, ".call_level_duplicate_impact.with_stats.tsv.gz"))
con <- gzfile(out_call, "wt")
write.table(d, con, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
close(con)

# Library summary.
lib_summary <- data.frame(
  n_libraries=nrow(lib),
  median_duplicate_rate=median(lib$duplicate_rate, na.rm=TRUE),
  q1_duplicate_rate=qfun(lib$duplicate_rate, 0.25),
  q3_duplicate_rate=qfun(lib$duplicate_rate, 0.75),
  min_duplicate_rate=min(lib$duplicate_rate, na.rm=TRUE),
  max_duplicate_rate=max(lib$duplicate_rate, na.rm=TRUE),
  n_newly_marked=sum(lib$duplicate_source == "newly_marked", na.rm=TRUE),
  n_existing_flags=sum(lib$duplicate_source == "existing_flags", na.rm=TRUE),
  stringsAsFactors=FALSE
)
write.table(lib_summary, file.path(outdir, paste0(prefix, ".library_duplicate_summary.tsv")),
            sep="\t", quote=FALSE, row.names=FALSE, na="NA")

# DP-bin summary.
dp_levels <- levels(d$dp_bin)
dp_rows <- lapply(dp_levels, function(g) {
  x <- d[d$dp_bin == g & !is.na(d$dp_bin), , drop=FALSE]
  data.frame(
    dp_bin=g,
    n_calls=nrow(x),
    median_DP=median(x$DP, na.rm=TRUE),
    median_local_duplicate_fraction=median(x$local_duplicate_fraction, na.rm=TRUE),
    q1_local_duplicate_fraction=qfun(x$local_duplicate_fraction, 0.25),
    q3_local_duplicate_fraction=qfun(x$local_duplicate_fraction, 0.75),
    median_minor_allele_fraction=median(x$minor_allele_fraction, na.rm=TRUE),
    median_abs_deviation_from_half=median(x$abs_deviation_from_half, na.rm=TRUE),
    nominal_sig_fraction=mean(x$nominal_sig, na.rm=TRUE),
    fdr_sig_fraction=mean(x$fdr_sig, na.rm=TRUE),
    stringsAsFactors=FALSE
  )
})
dp_summary <- do.call(rbind, dp_rows)
write.table(dp_summary, file.path(outdir, paste0(prefix, ".dp_bin_summary.tsv")),
            sep="\t", quote=FALSE, row.names=FALSE, na="NA")

# Duplicate-bin summary.
dup_levels <- levels(d$dup_bin)
dup_rows <- lapply(dup_levels, function(g) {
  x <- d[d$dup_bin == g & !is.na(d$dup_bin), , drop=FALSE]
  data.frame(
    duplicate_bin=g,
    n_calls=nrow(x),
    median_local_duplicate_fraction=median(x$local_duplicate_fraction, na.rm=TRUE),
    median_DP=median(x$DP, na.rm=TRUE),
    median_abs_deviation_from_half=median(x$abs_deviation_from_half, na.rm=TRUE),
    nominal_sig_fraction=mean(x$nominal_sig, na.rm=TRUE),
    fdr_sig_fraction=mean(x$fdr_sig, na.rm=TRUE),
    stringsAsFactors=FALSE
  )
})
dup_summary <- do.call(rbind, dup_rows)
write.table(dup_summary, file.path(outdir, paste0(prefix, ".duplicate_bin_summary.tsv")),
            sep="\t", quote=FALSE, row.names=FALSE, na="NA")

# High-depth summary by significance state.
hd <- d[is.finite(d$DP) & d$DP >= high_dp, , drop=FALSE]
high_rows <- list()
for (metric in c("nominal_sig", "fdr_sig")) {
  for (state in c(FALSE, TRUE)) {
    x <- hd[!is.na(hd[[metric]]) & hd[[metric]] == state, , drop=FALSE]
    high_rows[[length(high_rows)+1]] <- data.frame(
      significance_metric=metric,
      significant=state,
      n_calls=nrow(x),
      median_local_duplicate_fraction=median(x$local_duplicate_fraction, na.rm=TRUE),
      q1_local_duplicate_fraction=qfun(x$local_duplicate_fraction, 0.25),
      q3_local_duplicate_fraction=qfun(x$local_duplicate_fraction, 0.75),
      median_DP=median(x$DP, na.rm=TRUE),
      median_abs_deviation_from_half=median(x$abs_deviation_from_half, na.rm=TRUE),
      fraction_approx_nonduplicate_DP_ge_high=mean(x$approx_nonduplicate_DP >= high_dp, na.rm=TRUE),
      stringsAsFactors=FALSE
    )
  }
}
high_summary <- do.call(rbind, high_rows)
write.table(high_summary, file.path(outdir, paste0(prefix, ".high_depth_summary.tsv")),
            sep="\t", quote=FALSE, row.names=FALSE, na="NA")

# Statistical tests. These are exploratory associations, not a deduplicated
# reconstruction of HipSTR AB/DP.
tests <- list()
sp <- safe_cor(d$local_duplicate_fraction, d$DP)
tests[[length(tests)+1]] <- data.frame(
  analysis="Spearman: local duplicate fraction vs DP",
  estimate_name="rho", estimate=sp["estimate"], p_value=sp["p"], n=sp["n"], stringsAsFactors=FALSE)

w1 <- safe_wilcox(d$local_duplicate_fraction, d$nominal_sig)
tests[[length(tests)+1]] <- data.frame(
  analysis="Wilcoxon: local duplicate fraction by nominal AB significance (all DP)",
  estimate_name="NA", estimate=NA, p_value=w1["p"], n=w1["n"], stringsAsFactors=FALSE)

w2 <- safe_wilcox(hd$local_duplicate_fraction, hd$nominal_sig)
tests[[length(tests)+1]] <- data.frame(
  analysis=paste0("Wilcoxon: local duplicate fraction by nominal AB significance (DP>=", high_dp, ")"),
  estimate_name="NA", estimate=NA, p_value=w2["p"], n=w2["n"], stringsAsFactors=FALSE)

fit_glm <- function(outcome, label) {
  x <- d[is.finite(d$local_duplicate_fraction) & is.finite(d$DP) & !is.na(d[[outcome]]), , drop=FALSE]
  if (nrow(x) < 20 || length(unique(x[[outcome]])) < 2) return(NULL)
  fit <- suppressWarnings(glm(x[[outcome]] ~ x$local_duplicate_fraction + log1p(x$DP), family=binomial()))
  co <- summary(fit)$coefficients
  data.frame(
    analysis=paste0("Logistic regression: ", label, " ~ local duplicate fraction + log1p(DP)"),
    estimate_name="log-odds per unit local duplicate fraction",
    estimate=co["x$local_duplicate_fraction", "Estimate"],
    p_value=co["x$local_duplicate_fraction", "Pr(>|z|)"],
    n=nrow(x), stringsAsFactors=FALSE
  )
}
g1 <- fit_glm("nominal_sig", "nominal AB significance")
if (!is.null(g1)) tests[[length(tests)+1]] <- g1
g2 <- fit_glm("fdr_sig", "FDR AB significance")
if (!is.null(g2)) tests[[length(tests)+1]] <- g2

test_table <- do.call(rbind, tests)
write.table(test_table, file.path(outdir, paste0(prefix, ".statistical_tests.tsv")),
            sep="\t", quote=FALSE, row.names=FALSE, na="NA")

# Separate base-R plots.
pdf(file.path(outdir, paste0(prefix, ".library_duplicate_rate.pdf")), width=7, height=5)
hist(lib$duplicate_rate, breaks=30, main="Library-level position-based duplicate fraction",
     xlab="Duplicate fraction")
dev.off()

pdf(file.path(outdir, paste0(prefix, ".local_duplicate_fraction_by_DP_bin.pdf")), width=7, height=5)
boxplot(local_duplicate_fraction ~ dp_bin, data=d, outline=FALSE,
        xlab="HipSTR DP bin", ylab="STR-local duplicate fraction",
        main="Local duplicate burden across HipSTR DP bins")
dev.off()

pdf(file.path(outdir, paste0(prefix, ".AB_significance_by_duplicate_bin.pdf")), width=8, height=5)
mat <- rbind(dup_summary$nominal_sig_fraction, dup_summary$fdr_sig_fraction)
colnames(mat) <- dup_summary$duplicate_bin
barplot(mat, beside=TRUE, names.arg=dup_summary$duplicate_bin,
        ylab="Significant-call fraction", xlab="STR-local duplicate fraction bin",
        main="Allele-bias significance versus local duplicate burden")
legend("topleft", legend=c("Nominal P<0.05", "BH-FDR<0.05"), fill=c("gray30", "gray75"), bty="n")
dev.off()

pdf(file.path(outdir, paste0(prefix, ".high_DP_duplicate_fraction_by_AB_status.pdf")), width=7, height=5)
if (nrow(hd) > 0 && length(unique(hd$nominal_sig)) > 1) {
  boxplot(local_duplicate_fraction ~ nominal_sig, data=hd, outline=FALSE,
          names=c("Not significant", "Nominal P<0.05"),
          ylab="STR-local duplicate fraction",
          main=paste0("High-depth calls (DP >= ", high_dp, ")"))
} else {
  plot.new(); text(0.5, 0.5, "Insufficient high-depth groups for boxplot")
}
dev.off()

# Neutral, number-filled report suitable for reviewer-response planning.
report <- file.path(outdir, paste0(prefix, ".duplicate_impact_report.md"))
con <- file(report, "wt")
n <- nrow(d)
hd_n <- nrow(hd)
hd_nom <- if (hd_n) mean(hd$nominal_sig, na.rm=TRUE) else NA
hd_fdr <- if (hd_n) mean(hd$fdr_sig, na.rm=TRUE) else NA
hd_eff <- if (hd_n) mean(hd$approx_nonduplicate_DP >= high_dp, na.rm=TRUE) else NA
hd_sig_med <- if (hd_n && any(hd$nominal_sig, na.rm=TRUE)) median(hd$local_duplicate_fraction[hd$nominal_sig], na.rm=TRUE) else NA
hd_non_med <- if (hd_n && any(!hd$nominal_sig, na.rm=TRUE)) median(hd$local_duplicate_fraction[!hd$nominal_sig], na.rm=TRUE) else NA
cat("# Duplicate-rate quantification and impact summary\n\n", file=con)
cat("## Analysis set\n\n", file=con)
cat("- Libraries: ", nrow(lib), "\n", sep="", file=con)
cat("- Eligible heterozygous HipSTR sample-locus calls: ", n, "\n", sep="", file=con)
cat("- High-depth calls (DP >= ", high_dp, "): ", hd_n, "\n\n", sep="", file=con)
cat("## Duplicate burden\n\n", file=con)
cat("- Median library-level position-based duplicate fraction: ", fmt(lib_summary$median_duplicate_rate),
    " (IQR ", fmt(lib_summary$q1_duplicate_rate), "-", fmt(lib_summary$q3_duplicate_rate), ").\n", sep="", file=con)
cat("- Median STR-local duplicate fraction across eligible calls: ",
    fmt(median(d$local_duplicate_fraction, na.rm=TRUE)), ".\n", sep="", file=con)
cat("- Spearman correlation between local duplicate fraction and HipSTR DP: rho=",
    fmt(sp["estimate"]), ", P=", fmt(sp["p"]), ", n=", sp["n"], ".\n\n", sep="", file=con)
cat("## Allele-bias significance\n\n", file=con)
cat("- Nominal P<0.05 across eligible calls: ", fmt(mean(d$nominal_sig, na.rm=TRUE)), ".\n", sep="", file=con)
cat("- BH-FDR<0.05 across eligible calls: ", fmt(mean(d$fdr_sig, na.rm=TRUE)), ".\n", sep="", file=con)
cat("- Among DP>=", high_dp, " calls, nominal P<0.05: ", fmt(hd_nom),
    "; BH-FDR<0.05: ", fmt(hd_fdr), ".\n", sep="", file=con)
cat("- Among DP>=", high_dp, " calls, median local duplicate fraction was ",
    fmt(hd_sig_med), " for nominally significant calls and ", fmt(hd_non_med),
    " for non-significant calls.\n", sep="", file=con)
cat("- The approximate fraction of DP>=", high_dp,
    " calls remaining at or above that threshold after DP*(1-local duplicate fraction) was ",
    fmt(hd_eff), ". This is descriptive only and is not a deduplicated HipSTR DP.\n\n", sep="", file=con)
cat("## Interpretation boundaries\n\n", file=con)
cat("1. These are position-based duplicate flags, not UMI-confirmed PCR copies. In RNA-seq, identical alignment coordinates can also arise from independently sampled fragments of abundant transcripts.\n", file=con)
cat("2. The STR-local metric counts primary, QC-passing alignments overlapping the counting interval. It is not guaranteed to equal the duplicate fraction among the exact reads accepted by HipSTR for genotype or AB calculation.\n", file=con)
cat("3. This analysis quantifies association between duplicate burden, DP, and AB significance. It does not reconstruct allele counts after duplicate removal and therefore does not replace a duplicate-aware HipSTR sensitivity analysis.\n", file=con)
cat("4. The logistic-regression and rank-based tests are exploratory because multiple calls arise from the same samples and loci. Emphasis should be placed on effect sizes and descriptive contrasts, not P-values alone.\n\n", file=con)
cat("## Suggested factual reporting template\n\n", file=con)
cat("Position-based duplicate burden was quantified in all RNA-seq libraries and locally at the STR intervals. The median library-level duplicate fraction was ",
    fmt(lib_summary$median_duplicate_rate), ", and the median STR-local fraction among eligible heterozygous calls was ",
    fmt(median(d$local_duplicate_fraction, na.rm=TRUE)), ". At DP>=", high_dp,
    ", local duplicate fractions were summarized separately for calls with and without nominal/FDR-significant HipSTR allele bias. These analyses assess whether duplicate burden is enriched among significant calls but do not reconstruct deduplicated HipSTR allele counts.\n",
    sep="", file=con)
close(con)
RSCRIPT

log "Running statistical summaries and report generation"
Rscript "$R_SCRIPT" "$MERGED_GZ" "$LIB_COMBINED" "$OUTDIR" "$PREFIX" "$HIGH_DP"

log "Completed full duplicate-impact analysis"
log "Primary report: $OUTDIR/${PREFIX}.duplicate_impact_report.md"
