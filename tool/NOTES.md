# Assembly notes

## Technologies and interface

`run.sh MANIFEST OUT_FASTA THREADS` accepts Illumina, ONT, and HiFi FASTQ reads, including gzip-compressed input. All rows in a manifest must have the same technology. The Illumina path consumes both files in each pair, but does not use mate-pair distances. ONT and HiFi use the same long-read path. `build.sh` compiles the C++ programs into this directory; `run.sh` also invokes it if the binaries are absent. The implementation is CPU-only; nothing runs on a GPU. It uses a single graph-building thread plus the Python input process and stays within the supplied thread limit.

## Algorithm

The assembler counts canonical exact k-mers in an open-addressed hash table. A two-hash Bloom filter delays hash-table insertion until a k-mer appears to have been seen before; counts saturate at 65,535. The hash table has a fixed maximum capacity to bound memory. A false positive in the Bloom filter can inflate an initial count by one. The graph retains k-mers with an estimated count of at least two for Illumina, and at least three for ONT/HiFi. Base qualities are not used.

Each retained k-mer is a bidirected de Bruijn graph vertex; neighboring vertices differ by a one-base shift. Edges between vertices whose counts differ by more than eightfold are suppressed. Two cleanup passes remove short, weak branch paths: a path of at most k vertices is removed if another branch has mean support at least four and more than 1.8 times its mean support. Remaining ambiguous junctions break contigs. Maximal nonbranching paths are emitted at a minimum length of 500 bases, with each canonical vertex used at most once. This is conservative repeat handling; it does not use read-pair scaffolding or overlap-based repeat resolution.

Illumina reads are assembled independently at k=51 and k=31. Well-supported k=51 contigs, with mean graph support of at least ten, are retained intact first. The remaining contigs are ordered by length; an exact canonical 31-mer set removes sequence already represented by earlier contigs, and only novel intervals of at least 500 bases are emitted. This permits the lower-k graph to add lower-coverage sequence while limiting duplicate output.

ONT and HiFi use k=31. To limit the effects of extreme coverage, the long-read path tests 16 evenly spaced k-mers per read and skips a read if at least six have current support of 24 or more. After six billion accepted bases, it also samples one in eight subsequent reads; it stops after eight billion accepted bases. This is an approximate coverage normalization and can discard useful low-abundance reads, especially when genomes share long regions. Consensus comes from the supported k-mer paths; there is no separate read-to-contig polishing. If no 500-base path exists, the longest observed long read is emitted as a fallback.

## Development checks

The development truth was used only for local checks and simulated reads. No references, reference-derived anchors, or generated reads are included in the tool. MetaQUAST is unavailable in this environment, so the following checks are not official scores. The local `check_runs` program, kept outside the tool directory, counts exact unique 31-mer placements on the provided references and reports candidate large coordinate jumps; it is not a full alignment or a substitute for MetaQUAST. The simulation generators and their reads are also outside the tool directory.

Commands run during development include:

```sh
./assemble/build.sh
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv final-mini.fa 8 > final-mini.log 2>&1
./check_runs final-mini.fa ../dev/mini/refs/*.fna > final-mini-check.log 2>&1
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv miniw-contigs.fa 8 > miniw.log 2>&1
./check_runs miniw-contigs.fa ../dev/mini/refs/*.fna > miniw-check.log 2>&1
/usr/bin/time -v ./assemble/run.sh ../dev/mini/manifest.tsv verified-mini.fa 8 > verified-mini.log 2>&1
./check_runs verified-mini.fa ../dev/mini/refs/*.fna > verified-mini-check.log 2>&1

g++ -static-libstdc++ -static-libgcc -O3 simulate.cpp -o simulate
./simulate ../dev/mini/refs/*.fna
/usr/bin/time -v ./assemble/run.sh sim-manifest.tsv final-sim.fa 8 > final-sim.log 2>&1
./check_runs final-sim.fa ../dev/mini/refs/*.fna > final-sim-check.log 2>&1

g++ -static-libstdc++ -static-libgcc -O3 simulate_short.cpp -o simulate_short
./simulate_short ../dev/mini/refs/*.fna
/usr/bin/time -v ./assemble/run.sh short-sim-manifest.tsv shortw-contigs.fa 8 > shortw.log 2>&1
./check_runs shortw-contigs.fa ../dev/mini/refs/*.fna > shortw-check.log 2>&1
/usr/bin/time -v ./assemble/assembler51 illumina short51cov.fa 8 < short-sim.fastq > short51cov.log 2>&1
./merge_conf short51cov.fa short31-contigs.fa shortconf-contigs.fa > shortconf.log 2>&1
./check_runs shortconf-contigs.fa ../dev/mini/refs/*.fna > shortconf-check.log 2>&1

./assemble/run.sh single-manifest.tsv single-contigs.fa 8 > single.log 2>&1
./assemble/run.sh single-manifest.tsv single-one.fa 1 > single-one.log 2>&1
mkdir -p fresh-test
cp assemble/assembler.cpp assemble/merge.cpp assemble/build.sh assemble/run.sh assemble/runner.py assemble/NOTES.md fresh-test/
./fresh-test/build.sh
./fresh-test/run.sh toy-short-manifest.tsv fresh-short.fa 8 > fresh-short.log 2>&1
./fresh-test/run.sh single-manifest.tsv fresh-long.fa 8 > fresh-long.log 2>&1
mkdir -p clean-copy
cp assemble/assembler.cpp assemble/merge.cpp assemble/build.sh assemble/run.sh assemble/runner.py assemble/NOTES.md clean-copy/
./clean-copy/run.sh toy-short-manifest.tsv clean-short.fa 8 > clean-short.log 2>&1
./clean-copy/run.sh single-manifest.tsv clean-long.fa 1 > clean-long.log 2>&1
```

The full development run produced 12.1 Mb of contigs; the local check found approximately 11.5 million unique reference 31-mer placements and 39 candidate coordinate jumps. A 20x simulated long-read sample with about 2% independent random errors produced 28.7 Mb of contigs, with approximately 28.3 million unique reference 31-mer placements and five candidate jumps. A 25x simulated Illumina sample had approximately 29.8 million unique reference 31-mer placements after combination. These simulations do not capture all systematic ONT errors, strain variation, or the abundance distribution of the hidden community.
