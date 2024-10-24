# Create the virus protein database

1. Run `download_data.bash`
2. Use `cd-hit` to cluster the protein sequences at 60% identity(?)
3. Use `clstr` to select the top 500 largest clusters and spit out 500 fastas with these sequences in them.
