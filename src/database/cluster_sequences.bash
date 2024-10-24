# use cd-hit

# g 1 by cd-hit's default algorithm, a sequence is clustered to the first 
#	cluster that meet the threshold (fast cluster). If set to 1, the program
#	will cluster it into the most similar cluster that meet the threshold
#	(accurate but slow mode)

# d 0 keeps the descriptions until the first space
# c 0.65 is the sequence identity threshold

/software/team301/cdhit/cd-hit -g 1 -d 0 -o ../../data/uniprot_virus -c 0.65 -i ../../data/uniprot.fna 

# now filter for the top 500 clusters
# will need to `cargo install --path=.` in the `clstr` directory.

clstr ntop ../../data/uniprot_virus.clstr

# output is ../../data/uniprot_virus.top500.clstr
# now we need to extract the sequences from the top 500 clusters
# make_multi_seq.pl was *almost* what I wanted, but not quite.

clstr tofasta ../../data/uniprot_virus.top500.clstr ../../data/uniprot.fna

# spits out a bunch of files in the `data` directory.
