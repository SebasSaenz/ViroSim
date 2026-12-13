# ViroSim

ViroSim is a command-line wrapper for InSilicoSeq. Give it a list of NCBI Nucleotide accessions or start with an included example. It retrieves the reference FASTA, runs InSilicoSeq to simulate paired-end sequencing reads, and reports the observed read proportion for each reference. It was designed for viral metagenomics and also works with other nucleotide references, including bacterial chromosomes.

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

## Default datasets

The default datasets use abundance fractions. Set the total number of individual reads with InSilicoSeq's `--n_reads` option. The names after `#` in the accession lists are comments, so you can pass the lists directly to ViroSim.

| Dataset | Accessions | Abundance profile | Expected mix |
| --- | --- | --- | --- |
| `mixed-10` | [10 named accessions](examples/mixed-10/accessions.txt) | [abundance.csv](examples/mixed-10/abundance.csv) | Four bacteriophages, three plant viruses, and three crayfish or crayfish-associated viruses. Each accession has a 10% target. |
| `mixed-100` | [100 named accessions](examples/mixed-100/accessions.txt) | [abundance.csv](examples/mixed-100/abundance.csv) | 50% bacterial reads and 50% viral reads, with phages accounting for 70% of the viral reads. |
| `dna-rna-20` | [20 named accessions](examples/dna-rna-20/accessions.txt) | [abundance.csv](examples/dna-rna-20/abundance.csv) | Ten DNA viruses and ten RNA viruses. Each accession has a 5% target. |

### Mixed-10

This small dataset includes phages such as phiX174, plant viruses such as tobacco mosaic virus, and Chequa iflavirus. Its two signal crayfish-associated records are GenBank contigs described as near-complete genomes in the [signal crayfish virome study](https://doi.org/10.3390/v13112259).

### Mixed-100

| Group | Accessions | Share of all reads | Share per accession |
| --- | ---: | ---: | ---: |
| Bacteria | 25 | 50% | 2% |
| Bacteriophages | 50 | 35% | 0.7% |
| Plant viruses | 10 | 6% | 0.6% |
| Crayfish viruses | 4 | 2.4% | 0.6% |
| Other environmental viruses | 11 | 6.6% | 0.6% |
| **Total** | **100** | **100%** | |

The bacterial entries use one chromosome accession per species. The crayfish group includes Chequa iflavirus and three complete [North American crayfish nudivirus genomes](https://doi.org/10.1016/j.virol.2024.110183). The other environmental viruses are aquatic and algal viruses, including lake phycodnaviruses and viruses of marine microalgae. This is a fixed simulation mixture.

### DNA and RNA viruses

The `dna-rna-20` dataset uses 20 complete viral genome records. The DNA group includes four bacteriophages, one crayfish nudivirus, and five algal viruses. The RNA group includes nine plant viruses and Chequa iflavirus. The profile allocates 50% of reads to each group and 5% to each genome.

DNA and RNA describe the source genomes. InSilicoSeq uses the nucleotide FASTA for both groups and simulates paired-end reads. You can use this example to test read assignment across the two groups. See the [ICTV algal virus family report](https://ictv.global/report_9th/dsDNA/Phycodnaviridae).

### Run a default dataset

Activate the `virosim` Conda environment and replace the example email with your own. The example uses 100,000 reads for `mixed-100`. Use `dataset=mixed-10` with `--n_reads 10000`, or `dataset=dna-rna-20` with `--n_reads 20000`.

```bash
dataset=mixed-100
python virosim.py \
  --accessions "examples/${dataset}/accessions.txt" \
  --abundance-table "examples/${dataset}/abundance.csv" \
  --email you@example.org \
  --outdir "runs/${dataset}" \
  -- --model novaseq --n_reads 100000 --cpus 1 --seed 42 --compress
```

Open `runs/<dataset>/read_proportions.csv` and compare `read_fraction` with `target_read_fraction`. These profiles specify proportions of sequencing reads. References of different lengths can have different coverage even at the same read fraction.

## Use your own inputs

1. Make a text file with one NCBI Nucleotide accession per line, such as `NC_001422.1`. Include the version for reproducible reference selection. You can append a name after `#`, for example `NC_001422.1 # Escherichia phage phiX174`. For segmented viruses, list each segment separately. The report has one row per accession.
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

## Contributions

- **Sebastián Sáenz** defined ViroSim's requirements and directed the project.
- **OpenAI Codex (AI assistance)** helped implement the InSilicoSeq wrapper, prepare the example datasets, write the documentation, and run tests.
