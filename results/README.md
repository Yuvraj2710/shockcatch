# Results

Output of the scripts in `validation/`, one small text file per run. Every number and figure in the README and in `docs/` is generated from these files, never typed by hand.

Each file records what is needed to repeat the run:

- the content hash that git gives to `src/`, to the script and to `validation/Manifest.toml`, and whether there were uncommitted changes
- the Julia version and the versions of the packages used
- processor, number of cores and threads, and operating system
- the random seed, or a statement that the run uses no random numbers

Hashes of the content are used and not the commit, because rebasing a branch renames its commits. `git rev-parse <commit>:src` prints the hash of `src/` at a commit, to compare with `src_hash`.

A test checks that no published file was produced with uncommitted changes, and that the tables and figures belong to the files that are here.
