# use MAFFT to align all of the extracted clusters

OUTDIR=$1

# the cd_hit dir could change at any point
CDHIT_DIR="$OUTDIR/cd_hit"

# make the output directory
ALIGNED_DIR="$OUTDIR/aligned"
mkdir -p $ALIGNED_DIR

for CLUSTER in $CDHIT_DIR/uniprot_virus.top500.*.fasta; do
  echo $CLUSTER
done
