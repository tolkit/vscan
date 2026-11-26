#!/usr/bin/env bash

# Build the vscan decoy library.
#
# This matters as much as the profile library. Plant genomes are full of
# sequences that hit viral hallmark profiles without being viruses:
#
#   Ty1/copia and Ty3/gypsy LTR retrotransposon RTs - homologous to the
#       caulimovirid RT, and matched by the SAME Pfam model (PF00078)
#   Metaviridae RT - the caulimovirids' likely sister group, so the hardest
#       decoy of all, and the one with no Pfam model of its own
#   Helitrons - carry HUH endonucleases, colliding with the class II Rep marker
#   Polintons - carry a double jelly-roll capsid and an A32-like packaging
#       ATPase, colliding with the class I markers
#
# Without this library a plant genome screen reports thousands of "novel
# viruses" that are all host mobile elements.
#
# The rule the pipeline applies:
#
#   a candidate must beat its best hit in the decoy library by a bit-score
#   margin of at least DECOY_MARGIN_BITS
#
# The margin is set to 10 bits on the published recommendation in "A tale of
# caution: how endogenous viral elements affect virus discovery in
# transcriptomic data" (Virus Evolution). It is a starting value, not a
# constant of nature: the benchmark sweeps it and reports the ROC rather than
# trusting 10. See README.md.
#
# Markers are declared in spec/decoys.tsv. The first arg is OUTDIR, as in
# src/database and build_profiles.bash.
#
#   bash build_decoys.bash ../../data

set -euo pipefail

OUTDIR=${1:-}

# -----------------------------------------------------------------------------
# the margin
# -----------------------------------------------------------------------------

# Single source of truth for the margin, written out as a config file so the
# scan step and the benchmark read the same number instead of each hard-coding
# their own. Override for a sweep:  DECOY_MARGIN_BITS=25 bash build_decoys.bash ...
DECOY_MARGIN_BITS=${DECOY_MARGIN_BITS:-10}

# -----------------------------------------------------------------------------
# fail loudly, early
# -----------------------------------------------------------------------------

if [ -z "$OUTDIR" ]; then
  echo "ERROR: usage: bash build_decoys.bash OUTDIR" >&2
  exit 2
fi

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
SPEC_DIR="$SCRIPT_DIR/spec"
SPEC="$SPEC_DIR/decoys.tsv"

if [ ! -f "$SPEC" ]; then
  echo "ERROR: missing spec file $SPEC" >&2
  exit 2
fi

# same tools as build_profiles.bash; from hmmer/3.4--hdbdd923_1 and
# mafft/7.525--h031d066_1
#
#   source /etc/profile.d/modules.sh
#   module load hmmer/3.4--hdbdd923_1 mafft/7.525--h031d066_1
for TOOL in curl gunzip awk sort hmmfetch hmmbuild hmmpress hmmstat; do
  if ! command -v "$TOOL" >/dev/null 2>&1; then
    echo "ERROR: $TOOL not on PATH." >&2
    echo "       module load hmmer/3.4--hdbdd923_1 mafft/7.525--h031d066_1" >&2
    exit 127
  fi
done

# -----------------------------------------------------------------------------
# layout - shared with build_profiles.bash so Pfam is downloaded only once
# -----------------------------------------------------------------------------

LIBDIR="$OUTDIR/libraries"
SRCDIR="$LIBDIR/sources"
PFAMDIR="$SRCDIR/pfam"
HMMDIR="$LIBDIR/decoys"
LOGDIR="$LIBDIR/logs"

mkdir -p "$PFAMDIR" "$HMMDIR" "$LOGDIR"

BUILD_LOG="$LOGDIR/build_decoys.log"
: > "$BUILD_LOG"

say() {
  echo "$@" | tee -a "$BUILD_LOG"
}

say "# vscan decoy library build"
say "# date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
say "# outdir: $OUTDIR"
say "# decoy margin: $DECOY_MARGIN_BITS bits"

# -----------------------------------------------------------------------------
# Pfam-A, reusing whatever build_profiles.bash already fetched
# -----------------------------------------------------------------------------

PFAM_BASE="https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release"

fetch_once() {
  URL=$1
  DEST=$2
  if [ -s "$DEST" ]; then
    say "skip download (exists): $DEST"
    return 0
  fi
  say "download: $URL -> $DEST"
  # -f fail on HTTP error, -L follow redirects, .part so a half download is
  # never mistaken for a finished one
  curl -fL --retry 3 --retry-delay 5 -o "$DEST.part" "$URL"
  mv "$DEST.part" "$DEST"
}

fetch_once "$PFAM_BASE/Pfam-A.hmm.gz"     "$PFAMDIR/Pfam-A.hmm.gz"
fetch_once "$PFAM_BASE/Pfam-A.hmm.dat.gz" "$PFAMDIR/Pfam-A.hmm.dat.gz"
fetch_once "$PFAM_BASE/Pfam.version.gz"   "$PFAMDIR/Pfam.version.gz"

if [ ! -s "$PFAMDIR/Pfam-A.hmm" ]; then
  gunzip -c "$PFAMDIR/Pfam-A.hmm.gz" > "$PFAMDIR/Pfam-A.hmm"
fi
if [ ! -s "$PFAMDIR/Pfam-A.hmm.dat" ]; then
  gunzip -c "$PFAMDIR/Pfam-A.hmm.dat.gz" > "$PFAMDIR/Pfam-A.hmm.dat"
fi

say "# pfam release:"
gunzip -c "$PFAMDIR/Pfam.version.gz" | sed 's/^/#   /' | tee -a "$BUILD_LOG"

if [ ! -s "$PFAMDIR/Pfam-A.hmm.ssi" ]; then
  say "hmmfetch --index Pfam-A.hmm"
  hmmfetch --index "$PFAMDIR/Pfam-A.hmm"
fi

# unversioned accession -> Pfam short ID (hmmfetch keys on the versioned one)
ACC2ID="$PFAMDIR/pfam_acc2id.tsv"
if [ ! -s "$ACC2ID" ]; then
  say "build accession -> ID map: $ACC2ID"
  awk '
    $2 == "ID" { id = $3 }
    $2 == "AC" { acc = $3; sub(/\..*$/, "", acc); print acc "\t" id }
  ' "$PFAMDIR/Pfam-A.hmm.dat" > "$ACC2ID"
fi

# -----------------------------------------------------------------------------
# decoys that no profile database covers
# -----------------------------------------------------------------------------

# Two of the four decoy families in the brief have NO Pfam model to fetch:
#
#   Metaviridae RT       - Pfam has no Metaviridae-specific model; PF00078
#                          covers metaviruses, caulimovirids and gypsy alike
#   Polinton capsid and  - Pfam has no Polinton or Maverick entry at all
#   packaging ATPase
#
# They have to be built from sequence. Drop curated protein sets in:
#
#   spec/seqs/<marker_id>.fasta   unaligned -> mafft --auto -> hmmbuild
#   spec/aln/<marker_id>.afa      aligned   -> hmmbuild
#
# named for the marker_id in spec/decoys.tsv, i.e.
#
#   spec/seqs/decoy_metaviridae_rt.fasta
#   spec/seqs/decoy_polinton_capsid.fasta
#   spec/seqs/decoy_polinton_atpase.fasta
#
# Until decoy_metaviridae_rt exists, the class VII RT margin has NOT been
# validated against the caulimovirids' closest relative, and the script says so
# at the end rather than letting that slide quietly.
SEQ_DIR="$SPEC_DIR/seqs"
ALN_DIR="$SPEC_DIR/aln"
NATIVE_DIR="$LIBDIR/native"
mkdir -p "$NATIVE_DIR"

build_native_models() {
  if [ -d "$SEQ_DIR" ] && ls "$SEQ_DIR"/*.fasta >/dev/null 2>&1; then
    if ! command -v mafft >/dev/null 2>&1; then
      echo "ERROR: $SEQ_DIR has unaligned FASTAs but mafft is not on PATH." >&2
      echo "       module load mafft/7.525--h031d066_1" >&2
      exit 127
    fi
    mkdir -p "$ALN_DIR"
    for FA in "$SEQ_DIR"/*.fasta; do
      MARKER=$(basename "$FA" .fasta)
      AFA="$ALN_DIR/$MARKER.afa"
      if [ -s "$AFA" ]; then
        say "skip align (exists): $AFA"
        continue
      fi
      say "mafft: $FA -> $AFA"
      # --auto pick the strategy from input size, --anysymbol tolerate X,
      # --thread -1 all cores. TMPDIR node-local: mafft on Lustre is ~30x slower
      TMPDIR=${TMPDIR:-/tmp} mafft --auto --anysymbol --thread -1 "$FA" > "$AFA.part" 2>>"$BUILD_LOG"
      mv "$AFA.part" "$AFA"
    done
  fi

  if [ -d "$ALN_DIR" ] && ls "$ALN_DIR"/*.afa >/dev/null 2>&1; then
    for AFA in "$ALN_DIR"/*.afa; do
      MARKER=$(basename "$AFA" .afa)
      HMM="$NATIVE_DIR/$MARKER.hmm"
      if [ -s "$HMM" ]; then
        say "skip hmmbuild (exists): $HMM"
        continue
      fi
      say "hmmbuild: $AFA -> $HMM"
      # -n name the model after marker_id so a tblout hit joins to the spec row
      hmmbuild -n "$MARKER" --amino --cpu 4 -o "$LOGDIR/hmmbuild.$MARKER.log" "$HMM" "$AFA"
    done
  fi
}

build_native_models

# -----------------------------------------------------------------------------
# assemble the decoy library
# -----------------------------------------------------------------------------

LIB="$HMMDIR/decoys.hmm"
KEYS="$LOGDIR/decoys.pfam_ids.txt"
MANIFEST="$HMMDIR/decoys.manifest.tsv"

# Column order in spec/decoys.tsv.  NOTE the decoy_family column at 2, which
# the per-class profile specs do not have: decoys.tsv is one field wider than
# spec/class_*.tsv, so the field numbers here do NOT match build_profiles.bash.
#   1 marker_id  2 decoy_family     3 baltimore_class  4 marker_name
#   5 role       6 source           7 source_accession 8 required  9 notes
awk -F'\t' 'NR > 1 && $6 == "pfam" && $7 != "TODO" { print $7 }' "$SPEC" \
  | sort -u > "$LOGDIR/decoys.pfam_acc.txt"

awk -F'\t' '
  NR == FNR { id[$1] = $2; next }
  {
    if ($1 in id) { print id[$1] }
    else          { print "MISSING\t" $1 > "/dev/stderr" }
  }
' "$ACC2ID" "$LOGDIR/decoys.pfam_acc.txt" > "$KEYS" 2> "$LOGDIR/decoys.missing.txt"

if [ -s "$LOGDIR/decoys.missing.txt" ]; then
  say "WARNING: accessions in decoys.tsv that this Pfam release does not have:"
  sed 's/^/  /' "$LOGDIR/decoys.missing.txt" | tee -a "$BUILD_LOG"
fi

# Note that several decoy accessions (PF00078, PF00075, PF00136, PF00665,
# PF13975) are deliberately the SAME models that appear in the profile specs.
# That is the point: they are scored against the candidate from both sides and
# the margin decides. sort -u above keeps one copy per accession within the
# decoy library, which is what hmmpress needs (duplicate model names in one
# pressed file make hmmscan output ambiguous).
: > "$LIB"
if [ -s "$KEYS" ]; then
  say "hmmfetch: $(wc -l < "$KEYS") pfam models -> $LIB"
  hmmfetch -f "$PFAMDIR/Pfam-A.hmm" "$KEYS" >> "$LIB"
else
  say "WARNING: no usable pfam accessions in $SPEC (all TODO?)"
fi

NATIVE_ADDED=0
while IFS=$'\t' read -r MARKER _rest; do
  [ "$MARKER" = "marker_id" ] && continue
  if [ -s "$NATIVE_DIR/$MARKER.hmm" ]; then
    say "add native model: $MARKER"
    cat "$NATIVE_DIR/$MARKER.hmm" >> "$LIB"
    NATIVE_ADDED=$((NATIVE_ADDED + 1))
  fi
done < "$SPEC"
say "native models added: $NATIVE_ADDED"

# hmmpress refuses to overwrite, so clear the binaries first - this is what
# makes the script idempotent
rm -f "$LIB".h3f "$LIB".h3i "$LIB".h3m "$LIB".h3p
if [ -s "$LIB" ]; then
  say "hmmpress: $LIB"
  hmmpress "$LIB" >> "$BUILD_LOG" 2>&1
  say "models in decoy library: $(hmmstat "$LIB" | awk '!/^#/ && NF {n++} END {print n+0}')"
else
  echo "ERROR: $LIB is empty - nothing to press." >&2
  exit 1
fi

{ printf 'marker_id\tdecoy_family\tmarker_name\tsource\tsource_accession\tnotes\n'
  awk -F'\t' 'NR > 1 && $7 != "TODO" { print $1 "\t" $2 "\t" $4 "\t" $6 "\t" $7 "\t" $9 }' "$SPEC"
} > "$MANIFEST"

# -----------------------------------------------------------------------------
# write the margin config
# -----------------------------------------------------------------------------

# One file, read by the scan step and by the benchmark, so the margin exists in
# exactly one place. Shell-sourceable and trivially parseable from python.
MARGIN_CONF="$LIBDIR/decoy_margin.conf"
cat > "$MARGIN_CONF" <<EOF
# vscan decoy margin configuration
# written by src/libraries/build_decoys.bash on $(date -u +%Y-%m-%dT%H:%M:%SZ)
#
# RULE: a candidate hit on a class_{i,ii,vii} marker is kept only if
#
#   best_marker_bitscore - best_decoy_bitscore >= DECOY_MARGIN_BITS
#
# over the same query region. Below the margin the locus is called host
# (retrotransposon, Helitron, Polinton), not virus.
#
# 10 bits is the published recommendation from "A tale of caution: how
# endogenous viral elements affect virus discovery in transcriptomic data"
# (Virus Evolution). It is swept in the benchmark, not trusted.
DECOY_MARGIN_BITS=$DECOY_MARGIN_BITS
DECOY_LIB=$LIB
EOF
say "wrote $MARGIN_CONF"

# -----------------------------------------------------------------------------
# TODO report
# -----------------------------------------------------------------------------

TODO_REPORT="$LIBDIR/decoys_todo.tsv"
{ printf 'marker_id\tdecoy_family\tmarker_name\tsource\tnotes\n'
  awk -F'\t' 'NR > 1 && $7 == "TODO" { print $1 "\t" $2 "\t" $4 "\t" $6 "\t" $9 }' "$SPEC"
} > "$TODO_REPORT"

say ""
say "## decoy markers still TODO: $(( $(wc -l < "$TODO_REPORT") - 1 ))"
say "   see $TODO_REPORT"

# The one gap that changes what the results mean, called out separately.
if [ ! -s "$NATIVE_DIR/decoy_metaviridae_rt.hmm" ]; then
  say ""
  say "WARNING: no Metaviridae RT decoy model was built."
  say "         Metaviridae are the caulimovirids' likely sister group, so"
  say "         without it the class VII RT margin is untested against its"
  say "         nearest non-target neighbour. Any class VII result produced"
  say "         from this library must be reported with that caveat."
fi
if [ ! -s "$NATIVE_DIR/decoy_polinton_capsid.hmm" ]; then
  say ""
  say "WARNING: no Polinton capsid decoy model was built - the class I MCP"
  say "         marker is the one most likely to be a Polinton, and Pfam has"
  say "         no Polinton entry to fetch. See spec/decoys.tsv."
fi

say ""
say "done. pressed decoy library in $HMMDIR"
