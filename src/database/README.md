# Create the virus protein database

Eventually, we might want to make this more general, i.e. flags for software locations, and output locations... everything is hardcoded at the moment.

As of now, run `bash main.bash` on the farm and it should replicate everything done so far.

1. Run `download_data.bash`
2. Use `cd-hit` to cluster the protein sequences at 60% identity(?)
3. Use `clstr` to select the top 500 largest clusters and spit out 500 fastas with these sequences in them.

## Software needed

- `cd-hit`
- `clstr`
- `hmmer`
