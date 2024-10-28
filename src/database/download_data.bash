# get data from uniprot
# this is the UniProtKB with 17,428 proteins
# https://www.uniprot.org/uniprotkb?query=((taxonomy_id:10239))%20AND%20(reviewed:true)
# this is a curated list of reviewed virus proteins which we'll cluster.

# the first arg to this script is OUTDIR
OUTDIR=$1

# fetch using curl
curl -o uniprot.fna.gz "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28%28%28taxonomy_id%3A10239%29%29+AND+%28reviewed%3Atrue%29%29"

# unzip and move to data directory
gunzip uniprot.fna.gz
# and move the file to OUTDIR, but rename it to uniprot.fna
mv uniprot.fna $OUTDIR/uniprot.fna

# This curl fetches all of the unreviewed virus proteins in UniProtKB.
# takes some time, this
curl -v -o uniprot_virus.fa.gz -# "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28%28taxonomy_id%3A10239%29%29+AND+%28reviewed%3Afalse%29"
mv uniprot_virus.fa.gz $OUTDIR/uniprot_virus.fa.gz
