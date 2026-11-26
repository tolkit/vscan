# download the data

OUTDIR=../../data/

bash ./download_data.bash $OUTDIR

# cluster the sequences

bash ./cluster_sequences.bash $OUTDIR

# align the sequences

bash ./align_sequences.bash $OUTDIR
