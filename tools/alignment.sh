#!/usr/bin/env bash
#
# alignment.sh
#
# Lightweight upstream extraction for A04 RNA-specific HipSTR validation.
#
# Purpose:
#   Quantify RNA-seq alignment features around target STR loci without rerunning
#   HipSTR, changing any genotype, removing duplicates, or invoking a second STR
#   caller. The output is intended for a later WGS-anchored concordance analysis.
#
# Key design choices:
#   - Input BAM list may be one-column path-only. Sample IDs are inferred from a
#     unique @RG SM tag when possible, otherwise from BAM/path naming.
#   - A legacy two-column sample_id<TAB>bam_path list is also accepted.
#   - Reads are queried in an STR +/- flank window (default 25 bp), while exact
#     STR overlap and non-splice full spanning are recorded separately.
#   - Primary QC-passing mapped alignments are used (exclude unmapped, secondary,
#     QC-fail, supplementary; duplicate-flagged primary reads remain included to
#     match the retained-duplicate RNA analysis, but are counted separately).
#   - Spliced alignments, soft clipping, boundary soft clipping, splice junctions
#     near STR boundaries, MAPQ, NH multimapping and NM mismatch burden are
#     summarized per sample-locus pair.
#   - No BAM is modified. If an index is absent, a temporary index is created for
#     a symlink under the temporary directory.
#
set -Eeuo pipefail

VERSION="1.0"
ORIGINAL_ARGS=("$@")

usage() {
  cat <<'USAGE'
Usage:
  alignment.sh \
    --bam-list RNA_BAM_LIST.txt \
    --bed pSTR_0based.bed \
    --outdir A04_alignment_features \
    --prefix a04 \
    [--threads 4] [--jobs 1] \
    [--flank 25] [--boundary-window 5] \
    [--min-mapq 0] [--low-mapq-threshold 20] \
    [--expected-samples 65] [--expected-loci 24013] \
    [--sample-vcf merged.hipstr.vcf.gz] \
    [--tmpdir /scratch/A04_tmp] [--force]

Required arguments:
  --bam-list FILE
      Recommended: one BAM path per non-empty line.
      Also accepted: sample_id<TAB>bam_path.
      For a one-column list, sample IDs are inferred in this order:
        1) unique @RG SM value in the BAM header;
        2) optional matching to --sample-vcf sample IDs;
        3) BAM basename / parent-directory heuristic.
      Therefore a separate RNA sample-name file is normally unnecessary.

  --bed FILE
      0-based half-open BED with at least CHROM START0 END.
      Column 4, if present, is retained as locus_id. Exact duplicate coordinate
      rows are collapsed to the first occurrence.

  --outdir DIR
      Output directory.

  --prefix STR
      Prefix for combined outputs.

Optional sample-name validation:
  --sample-vcf FILE
      Optional HipSTR VCF/BCF used ONLY to help validate/reconcile inferred RNA
      sample IDs. It is not queried for genotypes and does not alter the target
      locus set. Requires bcftools.

Alignment windows:
  --flank INT
      Query reads in STR +/- this many bp [25]. This captures reads that terminate
      or soft-clip immediately adjacent to the STR even if they do not align into
      the STR itself.

  --boundary-window INT
      A soft-clipped alignment end or splice-junction boundary is considered
      "near the STR boundary" when within this many bp of either STR edge [5].

MAPQ:
  --min-mapq INT
      Minimum MAPQ applied before feature extraction [0]. Keep at 0 for the A04
      benchmark so low-MAPQ burden can be measured instead of pre-filtered away.

  --low-mapq-threshold INT
      Count alignments with MAPQ < this threshold as low MAPQ [20].

Performance / safeguards:
  --threads INT
      samtools threads per BAM job [4].

  --jobs INT
      BAMs processed concurrently [1].

  --expected-samples INT
      Optional exact sample-count safeguard. Example for the matched RNA-WGS A04
      set: 65. Omit to disable the check.

  --expected-loci INT
      Optional exact locus-count safeguard. Example for the pSTR catalog: 24013.
      Omit to disable the check.

  --tmpdir DIR
      Temporary root [OUTDIR/tmp_PREFIX].

  --force
      Recompute per-sample outputs instead of resuming from existing files.

  --version
      Print version and exit.

  -h, --help
      Show this help.

Primary outputs:
  PREFIX.run.log
  PREFIX.RUN_STATUS.txt
  PREFIX.RUN_QC.tsv
  PREFIX.sample_bam_map.tsv
  PREFIX.analysis_loci.tsv
  PREFIX.sample_alignment_summary.tsv
  PREFIX.feature_prevalence_summary.tsv
  PREFIX.locus_alignment_features.tsv.gz

Per-sample resume outputs:
  per_sample/PREFIX.SAMPLE.alignment_features.tsv.gz
  per_sample/PREFIX.SAMPLE.alignment_summary.tsv

Main per-locus features:
  window_primary_alignments
  core_overlapping_alignments
  full_span_alignments
  spliced_window_alignments
  spliced_core_alignments
  softclipped_window_alignments
  softclipped_core_alignments
  boundary_softclipped_alignments
  splice_near_boundary_alignments
  mapq0_window_alignments
  low_mapq_window_alignments
  nh_tagged_window_alignments
  multimapped_window_alignments
  nm_tagged_window_alignments
  duplicate_window_alignments
  plus derived fractions/means.

Interpretation boundaries:
  * These are alignment-QC features, not new STR genotypes.
  * "full_span" means one non-splice alignment segment spans the entire BED STR
    interval; it is not a reconstruction of HipSTR's internal usable-read set.
  * NH-based multimapping is only available when the BAM retains the NH tag.
  * Duplicate counts are carried only as a QC covariate; A01 remains the frozen
    duplicate-impact analysis.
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
BED=""
OUTDIR=""
PREFIX=""
SAMPLE_VCF=""
THREADS=4
JOBS=1
FLANK=25
BOUNDARY_WINDOW=5
MIN_MAPQ=0
LOW_MAPQ_THRESHOLD=20
EXPECTED_SAMPLES=""
EXPECTED_LOCI=""
TMPROOT=""
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bam-list) BAM_LIST=${2:?}; shift 2 ;;
    --bed) BED=${2:?}; shift 2 ;;
    --outdir) OUTDIR=${2:?}; shift 2 ;;
    --prefix) PREFIX=${2:?}; shift 2 ;;
    --sample-vcf) SAMPLE_VCF=${2:?}; shift 2 ;;
    --threads) THREADS=${2:?}; shift 2 ;;
    --jobs) JOBS=${2:?}; shift 2 ;;
    --flank) FLANK=${2:?}; shift 2 ;;
    --boundary-window) BOUNDARY_WINDOW=${2:?}; shift 2 ;;
    --min-mapq) MIN_MAPQ=${2:?}; shift 2 ;;
    --low-mapq-threshold) LOW_MAPQ_THRESHOLD=${2:?}; shift 2 ;;
    --expected-samples) EXPECTED_SAMPLES=${2:?}; shift 2 ;;
    --expected-loci) EXPECTED_LOCI=${2:?}; shift 2 ;;
    --tmpdir) TMPROOT=${2:?}; shift 2 ;;
    --force) FORCE=1; shift ;;
    --version) echo "$VERSION"; exit 0 ;;
    -h|--help) usage; exit 0 ;;
    *) die "Unknown argument: $1 (use --help)" ;;
  esac
done

[[ -n "$BAM_LIST" ]] || die "--bam-list is required"
[[ -n "$BED" ]] || die "--bed is required"
[[ -n "$OUTDIR" ]] || die "--outdir is required"
[[ -n "$PREFIX" ]] || die "--prefix is required"
[[ -r "$BAM_LIST" ]] || die "Cannot read BAM list: $BAM_LIST"
[[ -r "$BED" ]] || die "Cannot read BED: $BED"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads must be a positive integer"
[[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || die "--jobs must be a positive integer"
[[ "$FLANK" =~ ^[0-9]+$ ]] || die "--flank must be a non-negative integer"
[[ "$BOUNDARY_WINDOW" =~ ^[0-9]+$ ]] || die "--boundary-window must be a non-negative integer"
[[ "$MIN_MAPQ" =~ ^[0-9]+$ ]] || die "--min-mapq must be a non-negative integer"
[[ "$LOW_MAPQ_THRESHOLD" =~ ^[0-9]+$ ]] || die "--low-mapq-threshold must be a non-negative integer"
if [[ -n "$EXPECTED_SAMPLES" ]]; then
  [[ "$EXPECTED_SAMPLES" =~ ^[1-9][0-9]*$ ]] || die "--expected-samples must be a positive integer"
fi
if [[ -n "$EXPECTED_LOCI" ]]; then
  [[ "$EXPECTED_LOCI" =~ ^[1-9][0-9]*$ ]] || die "--expected-loci must be a positive integer"
fi
if [[ -n "$SAMPLE_VCF" ]]; then
  [[ -r "$SAMPLE_VCF" ]] || die "Cannot read --sample-vcf: $SAMPLE_VCF"
fi

need_cmd samtools
need_cmd python3
if [[ -n "$SAMPLE_VCF" ]]; then
  need_cmd bcftools
fi

mkdir -p "$OUTDIR" "$OUTDIR/per_sample" "$OUTDIR/logs"
if [[ -z "$TMPROOT" ]]; then
  TMPROOT="$OUTDIR/tmp_${PREFIX}"
fi
mkdir -p "$TMPROOT"

RUN_LOG="$OUTDIR/${PREFIX}.run.log"
STATUS_FILE="$OUTDIR/${PREFIX}.RUN_STATUS.txt"
QC_FILE="$OUTDIR/${PREFIX}.RUN_QC.tsv"
SAMPLE_MAP="$OUTDIR/${PREFIX}.sample_bam_map.tsv"
LOCUS_META="$OUTDIR/${PREFIX}.analysis_loci.tsv"
QUERY_BED="$OUTDIR/${PREFIX}.query_regions.bed"
COMBINED_SUMMARY="$OUTDIR/${PREFIX}.sample_alignment_summary.tsv"
COMBINED_FEATURES="$OUTDIR/${PREFIX}.locus_alignment_features.tsv.gz"
PREVALENCE_SUMMARY="$OUTDIR/${PREFIX}.feature_prevalence_summary.tsv"
PARSER="$TMPROOT/${PREFIX}.parse_alignment_features.py"
VCF_SAMPLES="$TMPROOT/${PREFIX}.sample_vcf_samples.txt"

: > "$RUN_LOG"
exec > >(tee -a "$RUN_LOG") 2> >(tee -a "$RUN_LOG" >&2)

cat > "$STATUS_FILE" <<EOF
A04 RNA alignment-feature extraction v${VERSION} started
Started: $(date '+%F %T')
EOF

log "A04_extract_RNA_alignment_features version $VERSION"
log "Command: $0 ${ORIGINAL_ARGS[*]}"
log "samtools: $(samtools --version 2>/dev/null | head -n1 || true)"
log "python: $(python3 --version 2>&1 | head -n1 || true)"
log "Feature definition: STR +/- ${FLANK} bp query window; boundary window=${BOUNDARY_WINDOW} bp; min MAPQ=${MIN_MAPQ}; low MAPQ < ${LOW_MAPQ_THRESHOLD}"

# -----------------------------------------------------------------------------
# Normalize target BED and build the expanded query BED.
# -----------------------------------------------------------------------------
python3 - "$BED" "$LOCUS_META" "$QUERY_BED" "$FLANK" <<'PYBED'
import sys
from collections import OrderedDict

src, meta_path, query_path, flank = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
rows = OrderedDict()
with open(src, encoding="utf-8") as fh:
    for lineno, raw in enumerate(fh, 1):
        line = raw.strip()
        if not line or line.startswith(("#", "track", "browser")):
            continue
        f = raw.rstrip("\n").split("\t")
        if len(f) < 3:
            f = line.split()
        if len(f) < 3:
            raise ValueError(f"BED line {lineno} has fewer than 3 fields: {raw.rstrip()}")
        chrom = f[0]
        try:
            start0, end = int(f[1]), int(f[2])
        except ValueError:
            raise ValueError(f"BED line {lineno} has non-integer coordinates: {raw.rstrip()}")
        if start0 < 0 or end <= start0:
            raise ValueError(f"BED line {lineno} has invalid interval: {raw.rstrip()}")
        locus_id = f[3] if len(f) >= 4 and f[3] not in ("", ".") else f"{chrom}:{start0}-{end}"
        key = (chrom, start0, end)
        if key not in rows:
            rows[key] = locus_id

ordered = sorted(rows.items(), key=lambda x: (x[0][0], x[0][1], x[0][2]))
with open(meta_path, "w", encoding="utf-8") as meta, open(query_path, "w", encoding="utf-8") as q:
    meta.write("locus_index\tchrom\tstart0\tend\tlocus_id\tlocus_key\tquery_start0\tquery_end\n")
    for idx, ((chrom, start0, end), locus_id) in enumerate(ordered):
        qs = max(0, start0 - flank)
        qe = end + flank
        locus_key = f"{chrom}:{start0}-{end}"
        meta.write(f"{idx}\t{chrom}\t{start0}\t{end}\t{locus_id}\t{locus_key}\t{qs}\t{qe}\n")
        q.write(f"{chrom}\t{qs}\t{qe}\t{locus_key}\n")

if not ordered:
    raise ValueError("No valid loci found in BED")
print(len(ordered))
PYBED

N_LOCI=$(($(wc -l < "$LOCUS_META") - 1))
[[ "$N_LOCI" -gt 0 ]] || die "No loci remained after BED normalization"
log "Normalized $N_LOCI unique STR loci"
if [[ -n "$EXPECTED_LOCI" && "$N_LOCI" -ne "$EXPECTED_LOCI" ]]; then
  die "Locus-count safeguard failed: observed=$N_LOCI expected=$EXPECTED_LOCI"
fi

# -----------------------------------------------------------------------------
# Resolve sample IDs. No separate sample-name list is required.
# -----------------------------------------------------------------------------
if [[ -n "$SAMPLE_VCF" ]]; then
  bcftools query -l "$SAMPLE_VCF" > "$VCF_SAMPLES"
else
  : > "$VCF_SAMPLES"
fi

python3 - "$BAM_LIST" "$VCF_SAMPLES" "$SAMPLE_MAP" <<'PYSAMPLES'
import os
import re
import subprocess
import sys

bam_list, vcf_samples_file, out_file = sys.argv[1:4]
vcf_samples = []
if os.path.exists(vcf_samples_file):
    with open(vcf_samples_file, encoding="utf-8") as fh:
        vcf_samples = [x.strip() for x in fh if x.strip()]
vcf_set = set(vcf_samples)

generic_stems = {
    "splitted", "split", "sorted", "dedup", "deduped", "marked", "markdup",
    "rna", "input", "output", "aligned", "alignment", "accepted_hits"
}
common_suffixes = [
    ".Aligned.sortedByCoord.out", ".aligned.sortedByCoord.out",
    ".splitted", ".split", ".sorted", ".coordSorted",
    ".deduped", ".dedup", ".markdup", ".marked"
]

def strip_bam_ext(path):
    name = os.path.basename(path)
    for ext in (".bam", ".cram", ".sam"):
        if name.lower().endswith(ext):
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

def header_sm(path):
    p = subprocess.run(["samtools", "view", "-H", path], text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE)
    if p.returncode != 0:
        raise RuntimeError(f"samtools view -H failed for {path}: {p.stderr.strip()}")
    sms = []
    for line in p.stdout.splitlines():
        if not line.startswith("@RG\t"):
            continue
        for field in line.split("\t")[1:]:
            if field.startswith("SM:"):
                sm = field[3:].strip()
                if sm:
                    sms.append(sm)
    uniq = sorted(set(sms))
    return uniq

def vcf_match(path, rg_sms, derived):
    if not vcf_samples:
        return None
    direct = [x for x in rg_sms + [derived] if x in vcf_set]
    if len(set(direct)) == 1:
        return direct[0]
    norm = os.path.normpath(path)
    components = [x for x in norm.split(os.sep) if x]
    exact = [s for s in vcf_samples if s in components or s == derived]
    exact = sorted(set(exact), key=len, reverse=True)
    if len(exact) == 1:
        return exact[0]
    boundary = []
    for s in vcf_samples:
        if re.search(rf"(?<![A-Za-z0-9]){re.escape(s)}(?![A-Za-z0-9])", norm):
            boundary.append(s)
    boundary = sorted(set(boundary), key=len, reverse=True)
    if len(boundary) == 1:
        return boundary[0]
    if len(boundary) > 1 and len(boundary[0]) > len(boundary[1]):
        return boundary[0]
    return None

entries = []
with open(bam_list, encoding="utf-8") as fh:
    for lineno, raw in enumerate(fh, 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = re.split(r"\s+", line)
        if len(parts) == 1:
            entries.append((lineno, None, parts[0]))
        elif len(parts) == 2:
            entries.append((lineno, parts[0], parts[1]))
        else:
            raise ValueError(f"line {lineno}: expected BAM path only, or sample_id and BAM path")

if not entries:
    raise ValueError("No BAM entries found")

rows = []
for lineno, explicit, raw_path in entries:
    path = os.path.abspath(os.path.expanduser(raw_path))
    if not os.path.isfile(path):
        raise FileNotFoundError(f"line {lineno}: BAM does not exist: {path}")
    if explicit:
        sample = explicit
        source = "bam_list_two_column"
        rg_sms = []
    else:
        rg_sms = header_sm(path)
        stem = strip_bam_ext(path)
        parent = os.path.basename(os.path.dirname(path))
        derived = parent if (not stem or stem.lower() in generic_stems) else stem
        matched = vcf_match(path, rg_sms, derived)
        if matched:
            sample = matched
            source = "sample_vcf_match"
        elif len(rg_sms) == 1:
            sample = rg_sms[0]
            source = "RG_SM"
        elif len(rg_sms) > 1:
            raise ValueError(
                f"line {lineno}: BAM contains multiple @RG SM values {rg_sms}; "
                "use a two-column sample_id<TAB>bam_path mapping or --sample-vcf"
            )
        else:
            sample = derived
            source = "path_heuristic"
    if not sample:
        raise ValueError(f"line {lineno}: could not infer a non-empty sample ID for {path}")
    if vcf_samples and sample not in vcf_set:
        raise ValueError(
            f"line {lineno}: inferred sample {sample!r} is not present in --sample-vcf; "
            "use a two-column mapping if the BAM name is non-standard"
        )
    rows.append((sample, path, source, ",".join(rg_sms) if rg_sms else ""))

samples = [x[0] for x in rows]
if len(samples) != len(set(samples)):
    dup = sorted({s for s in samples if samples.count(s) > 1})
    raise ValueError(f"duplicate inferred sample IDs: {dup}")

with open(out_file, "w", encoding="utf-8") as out:
    out.write("sample\tbam\tsample_id_source\tRG_SM_values\n")
    for row in rows:
        out.write("\t".join(row) + "\n")
PYSAMPLES

N_SAMPLES=$(($(wc -l < "$SAMPLE_MAP") - 1))
[[ "$N_SAMPLES" -gt 0 ]] || die "No BAM/sample pairs resolved"
log "Resolved $N_SAMPLES BAM/sample pairs without a separate sample-name file"
if [[ -n "$EXPECTED_SAMPLES" && "$N_SAMPLES" -ne "$EXPECTED_SAMPLES" ]]; then
  die "Sample-count safeguard failed: observed=$N_SAMPLES expected=$EXPECTED_SAMPLES"
fi

# -----------------------------------------------------------------------------
# Self-contained Python parser written to the temporary directory.
# -----------------------------------------------------------------------------
cat > "$PARSER" <<'PYPARSER'
#!/usr/bin/env python3
import argparse
import bisect
import csv
import gzip
import math
import re
import sys
from collections import defaultdict

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--loci", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--boundary-window", required=True, type=int)
    p.add_argument("--low-mapq-threshold", required=True, type=int)
    p.add_argument("--out", required=True)
    p.add_argument("--summary", required=True)
    return p.parse_args()


def safe_frac(num, den):
    return None if den == 0 else num / den


def fmt(x):
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "NA"
    if isinstance(x, float):
        return f"{x:.10g}"
    return str(x)


def load_loci(path):
    loci = []
    by_chr = defaultdict(list)
    with open(path, encoding="utf-8") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            x = {
                "idx": int(row["locus_index"]),
                "chrom": row["chrom"],
                "start": int(row["start0"]),
                "end": int(row["end"]),
                "id": row["locus_id"],
                "key": row["locus_key"],
                "qs": int(row["query_start0"]),
                "qe": int(row["query_end"]),
            }
            loci.append(x)
            by_chr[x["chrom"]].append(x)
    for chrom in by_chr:
        by_chr[chrom].sort(key=lambda z: (z["qs"], z["qe"], z["idx"]))
    index = {}
    for chrom, arr in by_chr.items():
        starts = [z["qs"] for z in arr]
        pref = []
        m = -1
        for z in arr:
            m = max(m, z["qe"])
            pref.append(m)
        index[chrom] = (arr, starts, pref)
    return loci, index


def query_intervals(index, chrom, bs, be):
    if chrom not in index or be <= bs:
        return []
    arr, starts, pref = index[chrom]
    hi = bisect.bisect_left(starts, be)
    out = []
    i = hi - 1
    while i >= 0 and pref[i] > bs:
        z = arr[i]
        if z["qe"] > bs and z["qs"] < be:
            out.append(z)
        i -= 1
    return out


def parse_cigar(pos0, cigar):
    ops = [(int(n), op) for n, op in CIGAR_RE.findall(cigar)]
    if not ops or sum(len(str(n)) + 1 for n, _ in ops) != len(cigar):
        # The length check above is not reliable for multi-digit operator text,
        # so fall back to exact reconstruction.
        if "".join(f"{n}{op}" for n, op in ops) != cigar:
            raise ValueError(f"unparseable CIGAR: {cigar}")

    # Leading/trailing soft clipping, allowing terminal H/P around S.
    leading_soft = 0
    for n, op in ops:
        if op in ("H", "P"):
            continue
        if op == "S":
            leading_soft = n
        break
    trailing_soft = 0
    for n, op in reversed(ops):
        if op in ("H", "P"):
            continue
        if op == "S":
            trailing_soft = n
        break

    ref = pos0
    aligned_blocks = []          # actual read bases aligned to reference: M/= /X
    nonsplice_segments = []      # reference span between N operators; I/D allowed
    splice_skips = []            # (start,end) of N
    seg_start = pos0
    seg_has_aligned = False

    for n, op in ops:
        if op in ("M", "=", "X"):
            aligned_blocks.append((ref, ref + n))
            ref += n
            seg_has_aligned = True
        elif op == "D":
            ref += n
        elif op == "N":
            if seg_has_aligned and ref > seg_start:
                nonsplice_segments.append((seg_start, ref))
            splice_skips.append((ref, ref + n))
            ref += n
            seg_start = ref
            seg_has_aligned = False
        elif op in ("I", "S", "H", "P"):
            pass
        else:
            raise ValueError(f"unsupported CIGAR op: {op}")
    if seg_has_aligned and ref > seg_start:
        nonsplice_segments.append((seg_start, ref))

    return {
        "ops": ops,
        "aligned_blocks": aligned_blocks,
        "segments": nonsplice_segments,
        "splices": splice_skips,
        "ref_end": ref,
        "leading_soft": leading_soft,
        "trailing_soft": trailing_soft,
    }


def tag_int(fields, key):
    prefix = key + ":"
    for f in fields:
        if not f.startswith(prefix):
            continue
        parts = f.split(":", 2)
        if len(parts) == 3:
            try:
                return int(parts[2])
            except ValueError:
                return None
    return None


def overlaps(blocks, s, e):
    return any(b < e and a < e and b > s for a, b in blocks)


def core_overlap(blocks, s, e):
    return any(a < e and b > s for a, b in blocks)


def full_span(segments, s, e):
    return any(a <= s and b >= e for a, b in segments)


def near_boundary(coord, s, e, w):
    return min(abs(coord - s), abs(coord - e)) <= w


def splice_near(splices, s, e, w):
    for a, b in splices:
        # A skipped intron directly intersects the STR, or either splice edge is
        # within the requested distance of an STR boundary.
        if a < e and b > s:
            return True
        if near_boundary(a, s, e, w) or near_boundary(b, s, e, w):
            return True
    return False


def main():
    args = parse_args()
    loci, index = load_loci(args.loci)
    n = len(loci)

    fields = [
        "window", "core", "full", "spliced_window", "spliced_core",
        "soft_window", "soft_core", "boundary_soft", "splice_near",
        "mapq0", "low_mapq", "nh_tagged", "multimap", "nm_tagged",
        "duplicate", "sum_mapq", "sum_nm"
    ]
    c = {name: [0] * n for name in fields}

    streamed = 0
    assigned_any = 0
    unassigned_after_block_filter = 0
    malformed = 0
    unique_spliced = unique_soft = unique_dup = 0
    unique_nh = unique_multimap = 0

    for line in sys.stdin:
        if not line or line.startswith("@"):
            continue
        streamed += 1
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            malformed += 1
            continue
        try:
            flag = int(f[1])
            chrom = f[2]
            pos0 = int(f[3]) - 1
            mapq = int(f[4])
        except ValueError:
            malformed += 1
            continue
        cigar = f[5]
        if chrom == "*" or cigar in ("*", ""):
            continue
        try:
            cg = parse_cigar(pos0, cigar)
        except Exception:
            malformed += 1
            continue

        candidate = {}
        for bs, be in cg["aligned_blocks"]:
            for z in query_intervals(index, chrom, bs, be):
                candidate[z["idx"]] = z
        if not candidate:
            unassigned_after_block_filter += 1
            continue

        assigned_any += 1
        is_spliced = bool(cg["splices"])
        is_soft = (cg["leading_soft"] > 0 or cg["trailing_soft"] > 0)
        is_dup = bool(flag & 0x400)
        nh = tag_int(f[11:], "NH")
        nm = tag_int(f[11:], "NM")
        is_multimap = (nh is not None and nh > 1)
        unique_spliced += int(is_spliced)
        unique_soft += int(is_soft)
        unique_dup += int(is_dup)
        unique_nh += int(nh is not None)
        unique_multimap += int(is_multimap)

        for idx, z in candidate.items():
            s, e = z["start"], z["end"]
            core = core_overlap(cg["aligned_blocks"], s, e)
            c["window"][idx] += 1
            c["sum_mapq"][idx] += mapq
            c["mapq0"][idx] += int(mapq == 0)
            c["low_mapq"][idx] += int(mapq < args.low_mapq_threshold)
            c["duplicate"][idx] += int(is_dup)
            c["spliced_window"][idx] += int(is_spliced)
            c["soft_window"][idx] += int(is_soft)
            if nh is not None:
                c["nh_tagged"][idx] += 1
                c["multimap"][idx] += int(is_multimap)
            if nm is not None:
                c["nm_tagged"][idx] += 1
                c["sum_nm"][idx] += nm

            if core:
                c["core"][idx] += 1
                c["spliced_core"][idx] += int(is_spliced)
                c["soft_core"][idx] += int(is_soft)
                c["full"][idx] += int(full_span(cg["segments"], s, e))

            boundary_soft = False
            if cg["leading_soft"] > 0 and near_boundary(pos0, s, e, args.boundary_window):
                boundary_soft = True
            if cg["trailing_soft"] > 0 and near_boundary(cg["ref_end"], s, e, args.boundary_window):
                boundary_soft = True
            c["boundary_soft"][idx] += int(boundary_soft)
            c["splice_near"][idx] += int(splice_near(cg["splices"], s, e, args.boundary_window))

    header = [
        "sample", "chrom", "start0", "end", "locus_id", "locus_key",
        "query_start0", "query_end",
        "window_primary_alignments", "core_overlapping_alignments", "full_span_alignments",
        "spliced_window_alignments", "spliced_core_alignments",
        "softclipped_window_alignments", "softclipped_core_alignments",
        "boundary_softclipped_alignments", "splice_near_boundary_alignments",
        "mapq0_window_alignments", "low_mapq_window_alignments",
        "nh_tagged_window_alignments", "multimapped_window_alignments",
        "nm_tagged_window_alignments", "duplicate_window_alignments",
        "mean_mapq_window", "mean_nm_tagged",
        "core_overlap_fraction_window", "full_span_fraction_core",
        "spliced_fraction_window", "spliced_fraction_core",
        "softclipped_fraction_window", "softclipped_fraction_core",
        "boundary_softclip_fraction_window", "splice_near_boundary_fraction_window",
        "mapq0_fraction_window", "low_mapq_fraction_window",
        "nh_tagged_fraction_window", "multimapped_fraction_NH_tagged",
        "duplicate_fraction_window"
    ]

    with gzip.open(args.out, "wt", encoding="utf-8") as out:
        out.write("\t".join(header) + "\n")
        for z in sorted(loci, key=lambda x: x["idx"]):
            i = z["idx"]
            w = c["window"][i]
            core = c["core"][i]
            nhtag = c["nh_tagged"][i]
            nmtag = c["nm_tagged"][i]
            row = [
                args.sample, z["chrom"], z["start"], z["end"], z["id"], z["key"], z["qs"], z["qe"],
                w, core, c["full"][i], c["spliced_window"][i], c["spliced_core"][i],
                c["soft_window"][i], c["soft_core"][i], c["boundary_soft"][i], c["splice_near"][i],
                c["mapq0"][i], c["low_mapq"][i], nhtag, c["multimap"][i], nmtag, c["duplicate"][i],
                safe_frac(c["sum_mapq"][i], w), safe_frac(c["sum_nm"][i], nmtag),
                safe_frac(core, w), safe_frac(c["full"][i], core),
                safe_frac(c["spliced_window"][i], w), safe_frac(c["spliced_core"][i], core),
                safe_frac(c["soft_window"][i], w), safe_frac(c["soft_core"][i], core),
                safe_frac(c["boundary_soft"][i], w), safe_frac(c["splice_near"][i], w),
                safe_frac(c["mapq0"][i], w), safe_frac(c["low_mapq"][i], w),
                safe_frac(nhtag, w), safe_frac(c["multimap"][i], nhtag),
                safe_frac(c["duplicate"][i], w),
            ]
            out.write("\t".join(fmt(x) for x in row) + "\n")

    loci_window = sum(1 for i in range(n) if c["window"][i] > 0)
    loci_core = sum(1 for i in range(n) if c["core"][i] > 0)
    total_locus_assignments = sum(c["window"])
    total_core_assignments = sum(c["core"])
    with open(args.summary, "w", encoding="utf-8") as out:
        out.write(
            "sample\tn_loci\tloci_with_window_reads\tloci_with_core_reads\tstreamed_sam_alignments\t"
            "assigned_unique_alignments\tunassigned_after_aligned_block_filter\tmalformed_sam_records\t"
            "total_locus_window_assignments\ttotal_locus_core_assignments\t"
            "unique_spliced_alignments\tunique_softclipped_alignments\tunique_duplicate_alignments\t"
            "unique_NH_tagged_alignments\tunique_NH_multimapped_alignments\tNH_tag_presence_fraction\n"
        )
        vals = [
            args.sample, n, loci_window, loci_core, streamed, assigned_any,
            unassigned_after_block_filter, malformed, total_locus_assignments,
            total_core_assignments, unique_spliced, unique_soft, unique_dup,
            unique_nh, unique_multimap, safe_frac(unique_nh, assigned_any)
        ]
        out.write("\t".join(fmt(x) for x in vals) + "\n")

    if malformed:
        print(f"WARNING: {args.sample}: {malformed} malformed/unparseable SAM records", file=sys.stderr)


if __name__ == "__main__":
    main()
PYPARSER
chmod +x "$PARSER"

process_sample() {
  local sample=$1
  local bam=$2
  local sample_dir
  local feature_out="$OUTDIR/per_sample/${PREFIX}.${sample}.alignment_features.tsv.gz"
  local summary_out="$OUTDIR/per_sample/${PREFIX}.${sample}.alignment_summary.tsv"

  if [[ "$FORCE" -eq 0 && -s "$feature_out" && -s "$summary_out" ]]; then
    local rows
    rows=$(gzip -cd "$feature_out" | awk 'END{print NR-1}')
    if [[ "$rows" -eq "$N_LOCI" ]]; then
      log "[$sample] Existing complete output found; skipping"
      return 0
    fi
    log "[$sample] Existing output row count $rows != expected $N_LOCI; recomputing"
  fi

  sample_dir=$(mktemp -d "$TMPROOT/str.XXXXXXXX") || return 1

  samtools quickcheck -v "$bam" >/dev/null 2>&1 || die "[$sample] samtools quickcheck failed: $bam"

  local input_bam="$sample_dir/input.bam"
  ln -sf "$bam" "$input_bam"
  if [[ -e "${bam}.bai" ]]; then
    ln -sf "${bam}.bai" "${input_bam}.bai"
  elif [[ "${bam}" == *.bam && -e "${bam%.bam}.bai" ]]; then
    ln -sf "${bam%.bam}.bai" "${input_bam}.bai"
  else
    log "[$sample] Source BAM index not found; creating temporary index"
    samtools index -@ "$THREADS" "$input_bam"
  fi

  # Compare BED chromosome names with BAM @SQ names before the real extraction.
  local bed_chr_match
  local header_file="$sample_dir/header.sam"
  samtools view -H "$input_bam" > "$header_file"
  bed_chr_match=$(python3 - "$LOCUS_META" "$header_file" <<'PYCHR'
import csv, sys
meta, hdr = sys.argv[1], sys.argv[2]
bed = set()
with open(meta, encoding='utf-8') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        bed.add(r['chrom'])
bam = set()
with open(hdr, encoding='utf-8') as f:
    for line in f:
        if line.startswith('@SQ\t'):
            for x in line.rstrip().split('\t')[1:]:
                if x.startswith('SN:'):
                    bam.add(x[3:])
                    break
print(len(bed & bam))
PYCHR
)
  [[ "$bed_chr_match" -gt 0 ]] || die "[$sample] BED chromosome names do not match BAM @SQ names"

  log "[$sample] Extracting local RNA alignment features"
  samtools view -@ "$THREADS" -M -L "$QUERY_BED" -q "$MIN_MAPQ" -F 0xB04 "$input_bam" \
    | python3 "$PARSER" \
        --loci "$LOCUS_META" \
        --sample "$sample" \
        --boundary-window "$BOUNDARY_WINDOW" \
        --low-mapq-threshold "$LOW_MAPQ_THRESHOLD" \
        --out "$feature_out" \
        --summary "$summary_out"

  local rows
  rows=$(gzip -cd "$feature_out" | awk 'END{print NR-1}')
  [[ "$rows" -eq "$N_LOCI" ]] || die "[$sample] output has $rows locus rows; expected $N_LOCI"

  if [[ -n "${sample_dir:-}" && "$sample_dir" == "$TMPROOT"/str.* ]]; then rm -rf -- "$sample_dir"; fi
  log "[$sample] Completed"
}

log "Starting BAM feature extraction: jobs=$JOBS, threads/job=$THREADS"
pids=()
while IFS=$'\t' read -r sample bam source rg_sms; do
  [[ "$sample" == "sample" ]] && continue
  process_sample "$sample" "$bam" &
  pids+=("$!")
  if [[ "${#pids[@]}" -ge "$JOBS" ]]; then
    for pid in "${pids[@]}"; do
      wait "$pid"
    done
    pids=()
  fi
done < "$SAMPLE_MAP"
for pid in "${pids[@]}"; do
  wait "$pid"
done

log "Combining per-sample summaries"
first_summary=1
: > "$COMBINED_SUMMARY"
while IFS=$'\t' read -r sample bam source rg_sms; do
  [[ "$sample" == "sample" ]] && continue
  f="$OUTDIR/per_sample/${PREFIX}.${sample}.alignment_summary.tsv"
  [[ -s "$f" ]] || die "Missing per-sample summary: $f"
  if [[ "$first_summary" -eq 1 ]]; then
    cat "$f" > "$COMBINED_SUMMARY"
    first_summary=0
  else
    tail -n +2 "$f" >> "$COMBINED_SUMMARY"
  fi
done < "$SAMPLE_MAP"

log "Combining per-sample locus tables"
{
  first=1
  while IFS=$'\t' read -r sample bam source rg_sms; do
    [[ "$sample" == "sample" ]] && continue
    f="$OUTDIR/per_sample/${PREFIX}.${sample}.alignment_features.tsv.gz"
    [[ -s "$f" ]] || die "Missing per-sample feature table: $f"
    if [[ "$first" -eq 1 ]]; then
      gzip -cd "$f"
      first=0
    else
      gzip -cd "$f" | tail -n +2
    fi
  done < "$SAMPLE_MAP"
} | gzip -c > "$COMBINED_FEATURES"

EXPECTED_ROWS=$((N_SAMPLES * N_LOCI))
COMBINED_ROWS=$(gzip -cd "$COMBINED_FEATURES" | awk 'END{print NR-1}')
[[ "$COMBINED_ROWS" -eq "$EXPECTED_ROWS" ]] || die "Combined feature rows=$COMBINED_ROWS expected=$EXPECTED_ROWS"

SUMMARY_ROWS=$(($(wc -l < "$COMBINED_SUMMARY") - 1))
[[ "$SUMMARY_ROWS" -eq "$N_SAMPLES" ]] || die "Combined summary rows=$SUMMARY_ROWS expected=$N_SAMPLES"

log "Building compact feature-prevalence summary"
python3 - "$COMBINED_FEATURES" "$PREVALENCE_SUMMARY" <<'PYPREV'
import csv, gzip, sys

src, outp = sys.argv[1:3]
row_metrics = {
    "rows_with_window_reads": "window_primary_alignments",
    "rows_with_core_overlap": "core_overlapping_alignments",
    "rows_with_full_span_reads": "full_span_alignments",
    "rows_with_spliced_window_reads": "spliced_window_alignments",
    "rows_with_spliced_core_reads": "spliced_core_alignments",
    "rows_with_softclipped_window_reads": "softclipped_window_alignments",
    "rows_with_softclipped_core_reads": "softclipped_core_alignments",
    "rows_with_boundary_softclip": "boundary_softclipped_alignments",
    "rows_with_splice_near_boundary": "splice_near_boundary_alignments",
    "rows_with_MAPQ0_reads": "mapq0_window_alignments",
    "rows_with_low_MAPQ_reads": "low_mapq_window_alignments",
    "rows_with_NH_tags": "nh_tagged_window_alignments",
    "rows_with_NH_multimapping": "multimapped_window_alignments",
    "rows_with_duplicate_reads": "duplicate_window_alignments",
}
weighted = {
    "weighted_core_overlap_fraction": ("core_overlapping_alignments", "window_primary_alignments"),
    "weighted_full_span_fraction_of_core": ("full_span_alignments", "core_overlapping_alignments"),
    "weighted_spliced_fraction_window": ("spliced_window_alignments", "window_primary_alignments"),
    "weighted_softclip_fraction_window": ("softclipped_window_alignments", "window_primary_alignments"),
    "weighted_boundary_softclip_fraction_window": ("boundary_softclipped_alignments", "window_primary_alignments"),
    "weighted_splice_near_boundary_fraction_window": ("splice_near_boundary_alignments", "window_primary_alignments"),
    "weighted_low_MAPQ_fraction_window": ("low_mapq_window_alignments", "window_primary_alignments"),
    "weighted_NH_tag_presence_fraction_window": ("nh_tagged_window_alignments", "window_primary_alignments"),
    "weighted_multimap_fraction_among_NH_tagged": ("multimapped_window_alignments", "nh_tagged_window_alignments"),
    "weighted_duplicate_fraction_window": ("duplicate_window_alignments", "window_primary_alignments"),
}
rows = 0
row_counts = {k: 0 for k in row_metrics}
nums = {k: 0 for k in weighted}
dens = {k: 0 for k in weighted}
with gzip.open(src, 'rt', encoding='utf-8') as fh:
    r = csv.DictReader(fh, delimiter='\t')
    for rec in r:
        rows += 1
        vals = {}
        for col in set(row_metrics.values()) | {x for pair in weighted.values() for x in pair}:
            try:
                vals[col] = int(float(rec[col]))
            except Exception:
                vals[col] = 0
        for name, col in row_metrics.items():
            if vals[col] > 0:
                row_counts[name] += 1
        for name, (num, den) in weighted.items():
            nums[name] += vals[num]
            dens[name] += vals[den]

with open(outp, 'w', encoding='utf-8') as out:
    out.write('metric\tnumerator\tdenominator\tfraction\tnote\n')
    out.write(f'total_sample_locus_rows\t{rows}\t{rows}\t1\tAll rows, including zero-coverage loci\n')
    for name, n in row_counts.items():
        frac = 'NA' if rows == 0 else f'{n/rows:.10g}'
        out.write(f'{name}\t{n}\t{rows}\t{frac}\tFraction of all sample-locus rows with at least one such alignment\n')
    for name in weighted:
        den = dens[name]
        frac = 'NA' if den == 0 else f'{nums[name]/den:.10g}'
        out.write(f'{name}\t{nums[name]}\t{den}\t{frac}\tRead-weighted fraction across the full extraction set\n')
PYPREV

# -----------------------------------------------------------------------------
# Compact QC file. Additional biological interpretation is intentionally left
# for the later R analysis after reviewing the extraction output.
# -----------------------------------------------------------------------------
NH_ZERO_SAMPLES=$(awk -F'\t' 'NR>1 {if ($16=="NA" || $16+0==0) n++} END{print n+0}' "$COMBINED_SUMMARY")
MALFORMED_TOTAL=$(awk -F'\t' 'NR>1 {s+=$8} END{print s+0}' "$COMBINED_SUMMARY")

cat > "$QC_FILE" <<EOF
check\tobserved\texpected\tstatus\tnote
sample_count\t${N_SAMPLES}\t${EXPECTED_SAMPLES:-not_set}\tPASS\tResolved BAM/sample pairs
locus_count\t${N_LOCI}\t${EXPECTED_LOCI:-not_set}\tPASS\tUnique BED coordinates after normalization
combined_locus_rows\t${COMBINED_ROWS}\t${EXPECTED_ROWS}\tPASS\tAll sample x locus rows retained, including zero-coverage loci
sample_summary_rows\t${SUMMARY_ROWS}\t${N_SAMPLES}\tPASS\tOne extraction summary per sample
malformed_sam_records\t${MALFORMED_TOTAL}\t0\t$( [[ "$MALFORMED_TOTAL" -eq 0 ]] && echo PASS || echo WARN )\tNon-zero does not automatically invalidate output; inspect run log
samples_with_zero_NH_tag_presence\t${NH_ZERO_SAMPLES}\t0 preferred\t$( [[ "$NH_ZERO_SAMPLES" -eq 0 ]] && echo PASS || echo WARN )\tNH-dependent multimapping analysis is unavailable for samples lacking NH tags
EOF

cat >> "$STATUS_FILE" <<EOF
SUCCESS
Completed: $(date '+%F %T')
Samples: ${N_SAMPLES}
Loci: ${N_LOCI}
Combined sample-locus rows: ${COMBINED_ROWS}
Primary outputs:
  ${QC_FILE}
  ${SAMPLE_MAP}
  ${LOCUS_META}
  ${COMBINED_SUMMARY}
  ${PREVALENCE_SUMMARY}
  ${COMBINED_FEATURES}
EOF

log "Completed A04 RNA alignment-feature extraction"
log "Samples=$N_SAMPLES loci=$N_LOCI combined rows=$COMBINED_ROWS"
log "Primary validation files: $STATUS_FILE ; $QC_FILE ; $SAMPLE_MAP ; $COMBINED_SUMMARY ; $PREVALENCE_SUMMARY"
log "Large downstream input: $COMBINED_FEATURES"
