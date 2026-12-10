# ViroSim

ViroSim simulates paired-end viral metagenomic sequencing reads from a list of NCBI Nucleotide accessions. It downloads the reference FASTA, runs InSilicoSeq, and counts the reads from each reference in the generated FASTQ files.

## Install with Conda

With Conda installed, open a terminal in the ViroSim folder and run:

```bash
CONDA_CHANNEL_PRIORITY=strict conda env create -f environment.yml
conda activate virosim
iss --version
```

This creates a dedicated environment with Python 3.11 and InSilicoSeq 2.0.1. The channel priority setting applies only to the create command. When you return to ViroSim, run `conda activate virosim` again. Use `conda deactivate` when you finish.

If you already have an environment named `virosim`, create a separate one with `CONDA_CHANNEL_PRIORITY=strict conda env create -n virosim-project -f environment.yml` and activate `virosim-project`.

## Run the included example

Replace `you@example.org` with your contact email for NCBI. The example uses two bacteriophage accessions and requests a 25% / 75% mixture.

```bash
python virosim.py \
  --accessions examples/accessions.txt \
  --abundance-table examples/abundance.csv \
  --email you@example.org \
  --outdir runs/abundance \
  -- --model novaseq --n_reads 1000 --cpus 1 --seed 42 --compress
```

The example was verified with 250 and 750 reads in `runs/abundance/read_proportions.csv`. Use a new output directory for each run. You can set `NCBI_EMAIL` in your environment to omit `--email`.

## Use your own inputs

1. Make a text file with one NCBI Nucleotide accession per line, such as `NC_001422.1`. Include the version for reproducible reference selection. For segmented viruses, list each segment separately. The report has one row per accession.
2. Choose a table from the options below, or let InSilicoSeq choose the read distribution. A table must have one row per input accession. Use zero for an accession that should contribute no reads. To export from pandas, use `df.to_csv("abundance.csv", index=False)`. CSV and tab-delimited `.tsv` files are supported.
3. Put ViroSim options before `--` and InSilicoSeq options after it.

| ViroSim option | Table columns | Value | Example |
| --- | --- | --- | --- |
| `--abundance-table` | `accession,abundance` | Read fraction. Fractions must sum to 1. | [abundance.csv](examples/abundance.csv) |
| `--coverage-table` | `accession,coverage` | Target fold coverage, such as 20 for 20×. | [coverage.csv](examples/coverage.csv) |
| `--readcount-table` | `accession,readcount` | Target number of individual reads across both mates. | [readcount.csv](examples/readcount.csv) |

Run `python virosim.py --help` for wrapper options and `iss generate --help` for native options. Native options include custom error models, fragment settings, distributions, and compression. ViroSim supplies `--genomes` and `--output` from its own inputs. Choose one table or native profile option per run. For an offline run, use `--local-fasta path/to/references.fasta` with accession IDs as the first token of each FASTA header.

With coverage profiles in InSilicoSeq 2.0.1, give `--n_reads` enough room for the planned output. Estimate it by summing target coverage × reference length ÷ model read length across all references, then allow for rounding. A lower budget can truncate output. The pinned release has a known failure in `--mode perfect`. The examples use the NovaSeq model.

## Read the results

| File | Contents |
| --- | --- |
| `references.fasta` | References supplied to InSilicoSeq. |
| `reads_R1.fastq`, `reads_R2.fastq` | Paired reads. With `--compress`, the files end in `.gz`. |
| `read_proportions.csv` | Resolved accession versions, observed read and pair counts, proportions, and coverage. Wrapper profiles also add requested targets and relevant deltas. |
| `iss_profile.tsv` | Native profile generated when you use a ViroSim table. |

Read fraction is the accession's read count divided by the total across both mates. Observed coverage divides the number of sequenced bases from that accession by its reference length. ViroSim uses the origin encoded in each FASTQ ID. The report includes accessions that generated zero reads. Pair rounding and skipped short references can change the observed proportions.

## Run the offline smoke test

```bash
python -m unittest discover -s tests -v
```

The test uses two synthetic sequences included in [tests/fixtures](tests/fixtures). It checks that InSilicoSeq writes both compressed FASTQ files and that the report contains exactly 10 and 30 reads at fractions 0.25 and 0.75. It runs in a temporary directory and requires no NCBI connection. Set `ISS_EXECUTABLE` if `iss` is outside your PATH.

See the [InSilicoSeq usage guide](https://insilicoseq.readthedocs.io/en/latest/iss/generate.html) and the [NCBI EFetch documentation](https://www.ncbi.nlm.nih.gov/books/NBK25499/).
