#!/usr/bin/env bash

# Build the vscan viral hallmark profile library.
#
# Three sub-libraries are built, one per Baltimore class, because the three
# virus groups we care about share no hallmark gene at all:
#
#   class VII  pararetroviruses (caulimovirids)   RT + RNase H, coat, protease
#   class II   ssDNA / CRESS                      Rep (HUH + SF3 helicase), capsid
#   class I    large dsDNA (NCLDV)                MCP, DNA pol B, A32 ATPase, VLTF3
#
# A single pooled library would be wrong: scoring a contig against all three at
# once makes the class VII RT models compete with the class I polymerase models
# for the same alignment, and the per-class thresholds stop meaning anything.
#
# The markers themselves are declared in spec/class_{i,ii,vii}.tsv. This script
# is only the machinery that turns that declaration into pressed HMM databases;
# the biology lives in the TSVs, so edit those, not this.
#
# The first arg to this script is OUTDIR (same convention as src/database).
#
#   bash build_profiles.bash ../../data

set -euo pipefail

OUTDIR=${1:-}

# -----------------------------------------------------------------------------
# fail loudly, early
# -----------------------------------------------------------------------------

if [ -z "$OUTDIR" ]; then
  echo "ERROR: usage: bash build_profiles.bash OUTDIR" >&2
  exit 2
fi

# where this script (and therefore spec/) lives, so the script can be run from
# anywhere rather than only from src/libraries
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
SPEC_DIR="$SCRIPT_DIR/spec"

# every external tool we need, checked up front. hmmbuild/hmmpress/hmmfetch
# come from the module hmmer/3.4--hdbdd923_1 and mafft from
# mafft/7.525--h031d066_1 - load them before running this:
#
#   source /etc/profile.d/modules.sh
#   module load hmmer/3.4--hdbdd923_1 mafft/7.525--h031d066_1
#
# or, in a job, let bq do it:
#
#   bq -m 8G -n 4 -t 2h -J vscan_profiles \
#      -l 'hmmer/3.4--hdbdd923_1 mafft/7.525--h031d066_1' \
#      -- bash build_profiles.bash /path/to/data
#
# mafft is only required if there are unaligned FASTAs in spec/seqs to build
# vscan-native models from, so it is checked separately further down.
for TOOL in curl gunzip awk sort hmmfetch hmmbuild hmmpress hmmstat; do
  if ! command -v "$TOOL" >/dev/null 2>&1; then
    echo "ERROR: $TOOL not on PATH." >&2
    echo "       module load hmmer/3.4--hdbdd923_1 mafft/7.525--h031d066_1" >&2
    exit 127
  fi
done

for SPEC in class_i class_ii class_vii; do
  if [ ! -f "$SPEC_DIR/$SPEC.tsv" ]; then
    echo "ERROR: missing spec file $SPEC_DIR/$SPEC.tsv" >&2
    exit 2
  fi
done

# -----------------------------------------------------------------------------
# layout
# -----------------------------------------------------------------------------

LIBDIR="$OUTDIR/libraries"
SRCDIR="$LIBDIR/sources"          # raw downloads, never edited by hand
PFAMDIR="$SRCDIR/pfam"
HMMDIR="$LIBDIR/profiles"         # the pressed sub-libraries we hand to the pipeline
LOGDIR="$LIBDIR/logs"

mkdir -p "$PFAMDIR" "$HMMDIR" "$LOGDIR"

BUILD_LOG="$LOGDIR/build_profiles.log"
: > "$BUILD_LOG"

# log to both the terminal and the log file, because which Pfam release went in
# is the single most important thing to be able to look up later
say() {
  echo "$@" | tee -a "$BUILD_LOG"
}

say "# vscan profile library build"
say "# date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
say "# outdir: $OUTDIR"
say "# hmmer: $(hmmbuild -h 2>/dev/null | awk '/^# HMMER/ {print $2, $3; exit}')"

# -----------------------------------------------------------------------------
# source 1: Pfam-A (the only source with URLs we have actually verified)
# -----------------------------------------------------------------------------

# Pfam-A.hmm.gz        all Pfam HMMs, ~660 MB compressed
# Pfam-A.hmm.dat.gz    the flat-file index: maps accession (PF00078.30) to the
#                      short ID (RVT_1). We need it because hmmfetch indexes the
#                      VERSIONED accession, and the spec TSVs deliberately carry
#                      unversioned accessions so they do not rot between releases.
# Pfam.version.gz      which release this is; recorded in the build log
PFAM_BASE="https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release"

# fetch_once URL DEST - download only if DEST is not already there, so the whole
# script is idempotent and a re-run after a failed build costs nothing
fetch_once() {
  URL=$1
  DEST=$2
  if [ -s "$DEST" ]; then
    say "skip download (exists): $DEST"
    return 0
  fi
  say "download: $URL -> $DEST"
  # -f  fail (non-zero exit) on an HTTP error instead of writing the error page
  # -L  follow redirects
  # -o  write to a .part file first, then move, so an interrupted download is
  #     never mistaken for a finished one on the next run
  curl -fL --retry 3 --retry-delay 5 -o "$DEST.part" "$URL"
  mv "$DEST.part" "$DEST"
}

fetch_once "$PFAM_BASE/Pfam-A.hmm.gz"     "$PFAMDIR/Pfam-A.hmm.gz"
fetch_once "$PFAM_BASE/Pfam-A.hmm.dat.gz" "$PFAMDIR/Pfam-A.hmm.dat.gz"
fetch_once "$PFAM_BASE/Pfam.version.gz"   "$PFAMDIR/Pfam.version.gz"

# gunzip -c to keep the .gz around, so a re-run does not re-download
if [ ! -s "$PFAMDIR/Pfam-A.hmm" ]; then
  say "gunzip: Pfam-A.hmm.gz"
  gunzip -c "$PFAMDIR/Pfam-A.hmm.gz" > "$PFAMDIR/Pfam-A.hmm"
fi
if [ ! -s "$PFAMDIR/Pfam-A.hmm.dat" ]; then
  gunzip -c "$PFAMDIR/Pfam-A.hmm.dat.gz" > "$PFAMDIR/Pfam-A.hmm.dat"
fi

say "# pfam release:"
gunzip -c "$PFAMDIR/Pfam.version.gz" | sed 's/^/#   /' | tee -a "$BUILD_LOG"

# hmmfetch needs an SSI index before it can pull single models out by key.
# --index writes Pfam-A.hmm.ssi next to the file; skip if it is already there.
if [ ! -s "$PFAMDIR/Pfam-A.hmm.ssi" ]; then
  say "hmmfetch --index Pfam-A.hmm"
  hmmfetch --index "$PFAMDIR/Pfam-A.hmm"
fi

# Build the accession -> ID map once. Pfam-A.hmm.dat is a Stockholm-ish flat
# file; the two lines we want per record are:
#   #=GF ID   RVT_1
#   #=GF AC   PF00078.30
# Emit "PF00078<TAB>RVT_1" - the unversioned accession is what the spec uses.
ACC2ID="$PFAMDIR/pfam_acc2id.tsv"
if [ ! -s "$ACC2ID" ]; then
  say "build accession -> ID map: $ACC2ID"
  awk '
    $2 == "ID" { id = $3 }
    $2 == "AC" { acc = $3; sub(/\..*$/, "", acc); print acc "\t" id }
  ' "$PFAMDIR/Pfam-A.hmm.dat" > "$ACC2ID"
fi
say "# pfam models indexed: $(wc -l < "$ACC2ID")"

# -----------------------------------------------------------------------------
# sources 2-4: VOGDB, RVDB-prot, ICTV
# -----------------------------------------------------------------------------

# These are named in the spec TSVs as sources but their download URLs and
# release filenames are NOT pinned here, on purpose: we could not verify them,
# and a wrong URL that silently 404s into an empty library is worse than an
# obvious gap. Set these three variables to real URLs and the blocks below will
# start fetching them. Until then the script warns loudly and carries on with
# Pfam only, and the TODO report at the end says what is missing.
VOGDB_URL="TODO"      # VOGDB HMM tarball for a pinned release
RVDB_PROT_URL="TODO"  # RVDB-prot clustered protein FASTA for a pinned release
ICTV_VMR_URL="TODO"   # ICTV Virus Metadata Resource spreadsheet

for PAIR in "VOGDB:$VOGDB_URL" "RVDB-prot:$RVDB_PROT_URL" "ICTV-VMR:$ICTV_VMR_URL"; do
  NAME=${PAIR%%:*}
  URL=${PAIR#*:}
  if [ "$URL" = "TODO" ]; then
    say "WARNING: $NAME URL is still TODO - that source is NOT in this build."
    continue
  fi
  fetch_once "$URL" "$SRCDIR/$(basename "$URL")"
done

# -----------------------------------------------------------------------------
# vscan-native models from sequence
# -----------------------------------------------------------------------------

# Some markers have no profile anywhere (the caulimovirid movement protein, the
# CRESS Rep SF3 helicase as an HMM rather than a PROSITE profile). For those,
# drop curated protein sets into:
#
#   spec/seqs/<marker_id>.fasta      unaligned  -> mafft --auto, then hmmbuild
#   spec/aln/<marker_id>.afa         aligned    -> hmmbuild directly
#
# and name the file after the marker_id in the spec so the two stay joined up.
# Those FASTAs are inputs, not build products, but note the repo .gitignore
# excludes *.fasta - keep them somewhere durable and referenced, not only here.
SEQ_DIR="$SPEC_DIR/seqs"
ALN_DIR="$SPEC_DIR/aln"
NATIVE_DIR="$LIBDIR/native"
mkdir -p "$NATIVE_DIR"

build_native_models() {
  # align anything unaligned first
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
      # --auto      pick FFT-NS-2 / L-INS-i etc. from the size of the input
      # --anysymbol tolerate X and other ambiguity codes in viral protein sets
      # --thread -1 use every core the machine reports
      # TMPDIR must be node-local: mafft on Lustre is roughly 30x slower
      TMPDIR=${TMPDIR:-/tmp} mafft --auto --anysymbol --thread -1 "$FA" > "$AFA.part" 2>>"$BUILD_LOG"
      mv "$AFA.part" "$AFA"
    done
  fi

  # then build one HMM per alignment
  if [ -d "$ALN_DIR" ] && ls "$ALN_DIR"/*.afa >/dev/null 2>&1; then
    for AFA in "$ALN_DIR"/*.afa; do
      MARKER=$(basename "$AFA" .afa)
      HMM="$NATIVE_DIR/$MARKER.hmm"
      if [ -s "$HMM" ]; then
        say "skip hmmbuild (exists): $HMM"
        continue
      fi
      say "hmmbuild: $AFA -> $HMM"
      # -n  name the model after the marker_id, so a hit in the tblout can be
      #     joined straight back to the spec TSV
      # --amino  these are protein alignments; do not let HMMER guess
      # --cpu 4  modest; these alignments are small
      hmmbuild -n "$MARKER" --amino --cpu 4 -o "$LOGDIR/hmmbuild.$MARKER.log" "$HMM" "$AFA"
    done
  fi
}

build_native_models

# -----------------------------------------------------------------------------
# assemble one sub-library per class
# -----------------------------------------------------------------------------

# For each class spec:
#   1. pull the pfam rows with a real accession (not TODO)
#   2. map those accessions to Pfam short IDs
#   3. hmmfetch them out of Pfam-A.hmm in one pass
#   4. add any vscan-native HMM whose marker_id appears in this spec
#   5. hmmpress the result
#
# Column order in the spec TSVs is:
#   1 marker_id  2 baltimore_class  3 marker_name  4 role
#   5 source     6 source_accession 7 required     8 notes
assemble() {
  CLASS=$1                      # class_i | class_ii | class_vii
  SPEC="$SPEC_DIR/$CLASS.tsv"
  LIB="$HMMDIR/$CLASS.hmm"
  KEYS="$LOGDIR/$CLASS.pfam_ids.txt"
  MANIFEST="$HMMDIR/$CLASS.manifest.tsv"

  say ""
  say "## assembling $CLASS"

  # accessions wanted from Pfam, skipping the header and anything still TODO
  awk -F'\t' 'NR > 1 && $5 == "pfam" && $6 != "TODO" { print $6 }' "$SPEC" \
    | sort -u > "$LOGDIR/$CLASS.pfam_acc.txt"

  # translate accession -> short ID using the map built from Pfam-A.hmm.dat.
  # An accession that is in the spec but not in this Pfam release is a real
  # problem (renamed or killed entry), so report it rather than dropping it.
  awk -F'\t' '
    NR == FNR { id[$1] = $2; next }
    {
      if ($1 in id) { print id[$1] }
      else          { print "MISSING\t" $1 > "/dev/stderr" }
    }
  ' "$ACC2ID" "$LOGDIR/$CLASS.pfam_acc.txt" > "$KEYS" 2> "$LOGDIR/$CLASS.missing.txt"

  if [ -s "$LOGDIR/$CLASS.missing.txt" ]; then
    say "WARNING: accessions in $CLASS.tsv that this Pfam release does not have:"
    sed 's/^/  /' "$LOGDIR/$CLASS.missing.txt" | tee -a "$BUILD_LOG"
    say "         check them by hand before trusting this sub-library."
  fi

  # hmmfetch -f KEYFILE HMMFILE pulls every named model in one pass
  # -f  read keys from a file rather than the command line
  : > "$LIB"
  if [ -s "$KEYS" ]; then
    say "hmmfetch: $(wc -l < "$KEYS") pfam models -> $LIB"
    hmmfetch -f "$PFAMDIR/Pfam-A.hmm" "$KEYS" >> "$LIB"
  else
    say "WARNING: no usable pfam accessions in $SPEC (all TODO?)"
  fi

  # add vscan-native models for markers declared in this spec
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

  # hmmpress makes the .h3{f,i,m,p} binary files hmmscan needs. It refuses to
  # overwrite, so clear them first - that is what makes a re-run idempotent.
  rm -f "$LIB".h3f "$LIB".h3i "$LIB".h3m "$LIB".h3p
  if [ -s "$LIB" ]; then
    say "hmmpress: $LIB"
    hmmpress "$LIB" >> "$BUILD_LOG" 2>&1
    say "models in $CLASS: $(hmmstat "$LIB" | awk '!/^#/ && NF {n++} END {print n+0}')"
  else
    say "ERROR: $LIB is empty - nothing to press." >&2
    return 1
  fi

  # a manifest next to the library, so a hit name can be traced to its spec row
  { printf 'marker_id\tmarker_name\tsource\tsource_accession\trequired\n'
    awk -F'\t' 'NR > 1 && $6 != "TODO" { print $1 "\t" $3 "\t" $5 "\t" $6 "\t" $7 }' "$SPEC"
  } > "$MANIFEST"
}

assemble class_vii
assemble class_ii
assemble class_i

# -----------------------------------------------------------------------------
# TODO report
# -----------------------------------------------------------------------------

# Every marker we could not fill, in one place, so nobody has to guess whether
# the library is complete. See README.md for why these are blank rather than
# filled with a plausible-looking accession.
TODO_REPORT="$LIBDIR/profiles_todo.tsv"
{ printf 'spec\tmarker_id\tmarker_name\tsource\tnotes\n'
  for CLASS in class_vii class_ii class_i; do
    awk -F'\t' -v c="$CLASS" 'NR > 1 && $6 == "TODO" { print c "\t" $1 "\t" $3 "\t" $5 "\t" $8 }' \
      "$SPEC_DIR/$CLASS.tsv"
  done
} > "$TODO_REPORT"

say ""
say "## markers still TODO: $(( $(wc -l < "$TODO_REPORT") - 1 ))"
say "   see $TODO_REPORT"
say ""
say "done. pressed libraries in $HMMDIR"
say "next: bash build_decoys.bash $OUTDIR"
