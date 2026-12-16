# ViroSim

ViroSim is a command-line wrapper for InSilicoSeq, allowing you to retrieve FASTA files, run InSilicoSeq to simulate paired-end sequencing reads, and report the observed read proportion for each reference. Give it a list of NCBI Nucleotide accessions or start with an included example.

It was designed to test viral metagenomics tools or pipelines but also works with other nucleotide references, including bacterial chromosomes.

You need a stable internet connection to download the FASTA files.

Please check InSilicoSeq as they provided the tool that allow to simulate the metagenomes. See the [InSilicoSeq usage guide](https://insilicoseq.readthedocs.io/en/latest/iss/generate.html) and the [NCBI EFetch documentation](https://www.ncbi.nlm.nih.gov/books/NBK25499/).

## Clone ViroSim

Open a terminal and run the following commands to download the repository and enter its folder.

```bash
git clone https://github.com/SebasSaenz/ViroSim.git
cd ViroSim
```

## Install with Conda

With Conda installed, create and activate the environment from the ViroSim folder.

```bash
CONDA_CHANNEL_PRIORITY=strict conda env create -f environment.yml
conda activate virosim
iss --version
```

This creates a dedicated environment with Python 3.11 and InSilicoSeq 2.0.1. The channel priority setting applies only to the create command. When you return to ViroSim, run `conda activate virosim` again. Use `conda deactivate` when you finish.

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
| Crayfish and crayfish-associated virus accessions | 12 | 7.2% | 0.6% |
| Other environmental viruses | 3 | 1.8% | 0.6% |
| **Total** | **100** | **100%** | |

The bacterial entries use one chromosome accession per species. The crayfish group includes 12 accessions. Athtab bunya-like virus contributes two segment records, each with its own 0.6% target. NCBI lists `PQ206392.1` as *Spinareoviridae* sp. isolate Chequav6 and marks the Decapod iridescent virus 1 record `OP604534.1` as unverified. Complete coding sequences and genome segments can be used as simulation references alongside complete genome records. The other environmental references include a lake phycodnavirus and two marine algal viruses.

### DNA and RNA viruses

The `dna-rna-20` dataset uses 20 viral reference records. Chequa iflavirus is represented by its complete polyprotein coding sequence. The DNA group includes four bacteriophages, one crayfish nudivirus, and five algal viruses. The RNA group includes nine plant viruses and Chequa iflavirus. The profile allocates 50% of reads to each group and 5% to each genome.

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
  -- --model novaseq --n_reads 100000 --cpus 1 --seed 42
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

Run `python virosim.py --help` for wrapper options and `iss generate --help` for native options. Native options include custom error models, fragment settings and distributions. ViroSim supplies `--genomes` and `--output` from its own inputs. Choose one table or native profile option per run. For an offline run, use `--local-fasta path/to/references.fasta` with accession IDs as the first token of each FASTA header.

With coverage profiles in InSilicoSeq 2.0.1, give `--n_reads` enough room for the planned output. Estimate it by summing target coverage × reference length ÷ model read length across all references, then allow for rounding. A lower budget can truncate output. The pinned release has a known failure in `--mode perfect`. The examples use the NovaSeq model.

## Read the results

| File | Contents |
| --- | --- |
| `references.fasta` | References supplied to InSilicoSeq. |
| `reads_R1.fastq.gz`, `reads_R2.fastq.gz` | Gzip-compressed paired reads. ViroSim counts reads directly from these files. |
| `read_proportions.csv` | Resolved accession versions, observed read and pair counts, proportions, and coverage. Wrapper profiles also add requested targets and relevant deltas. |
| `iss_profile.tsv` | Native profile generated when you use a ViroSim table. |

Read fraction is the accession's read count divided by the total across both mates. Observed coverage divides the number of sequenced bases from that accession by its reference length. ViroSim uses the origin encoded in each FASTQ ID. The report includes accessions that generated zero reads. Pair rounding and skipped short references can change the observed proportions.

## Contributions

- **Sebastián Sáenz** defined ViroSim's requirements, assembled the first wrapper, prepare the example datasets, run tests and directed the project.
- **OpenAI Codex (AI assistance)** helped implement the InSilicoSeq wrapper, write the documentation, and run tests.
