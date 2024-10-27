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

#
# If we wanted to download the whole damn thing, it would be something like below.
# But this takes aaages.
#

# COUNT=$(/software/team301/edirect/esearch -db protein -query "txid10239[Organism:exp] AND (srcdb_refseq[PROP] OR srcdb_genbank[PROP] OR srcdb_assembly[PROP]) NOT txid11118[Organism:exp] NOT phage[All Fields]" | awk -F'[><]' '/<Count>/{print $3}')

# echo "Count is $COUNT"

# STEP=10000

# START=1
# STOP=$STEP

# echo "Downloading $COUNT records in batches of $STEP..."

# # Loop until the entire count is processed
# while [ $START -le $COUNT ]; do
#     echo "Fetching records $START to $STOP..."
    
#     # Call efetch with the current start and stop values
#     # TODO: send the values somewhere
#     /software/team301/edirect/esearch \
#         -db protein \
#         -query "txid10239[Organism:exp] AND (srcdb_refseq[PROP] OR srcdb_genbank[PROP] OR srcdb_assembly[PROP]) NOT txid11118[Organism:exp] NOT phage[All Fields]" \
#         | /software/team301/edirect/efetch \
#         -format fasta \
#         -start $START \
#         -stop $STOP >> "$OUTDIR/refseq_genbank_virus_proteins.faa"

#     # Update start and stop for the next batch
#     START=$((STOP + 1))
#     STOP=$((STOP + STEP))
# done

# echo "Download complete!"
