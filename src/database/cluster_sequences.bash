# use cd-hit

# g 1 by cd-hit's default algorithm, a sequence is clustered to the first 
#	cluster that meet the threshold (fast cluster). If set to 1, the program
#	will cluster it into the most similar cluster that meet the threshold
#	(accurate but slow mode)

# d 0 keeps the descriptions until the first space
# c 0.65 is the sequence identity threshold

# OUTDIR is the first argument to this script
OUTDIR=$1

# and make a cd_hit directory in the output directory
mkdir -p "$OUTDIR/cd_hit"

/software/team301/cdhit/cd-hit -g 1 -d 0 -o "$OUTDIR/cd_hit/uniprot_virus" -c 0.65 -i "$OUTDIR/uniprot.fna" 
/software/team301/cdhit/cd-hit -T 20 -M 0 -g 1 -d 0 -o "$OUTDIR/cd_hit/uniprot_virus_unreviewed" -c 0.65 -i "$OUTDIR/uniprot_virus.fa.gz" 


# now filter for the top 500 clusters
# will need to `cargo install --path=.` in the `clstr` directory.

clstr topn "$OUTDIR/cd_hit/uniprot_virus.clstr"
clstr topn "$OUTDIR/cd_hit/uniprot_virus_unreviewed.clstr"

# output is $OUTDIR/cd_hit/uniprot_virus.top500.clstr
# now we need to extract the sequences from the top 500 clusters
# make_multi_seq.pl was *almost* what I wanted, but not quite.

clstr tofasta "$OUTDIR/cd_hit/uniprot_virus.top500.clstr" "$OUTDIR/uniprot.fna"
clstr tofasta "$OUTDIR/cd_hit/uniprot_virus_unreviewed.top500.clstr" "$OUTDIR/uniprot_virus.fa.gz"

# spits out a bunch of files in the `OUTDIR/cd_hit` directory.
