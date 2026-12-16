#!/usr/bin/env python3
"""Run InSilicoSeq from NCBI Nucleotide accessions and report per-reference read proportions."""
import argparse
import csv
import gzip
import math
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen


EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ACCESSION = re.compile(r"[A-Za-z]+(?:_[A-Za-z]*)?[0-9]+(?:\.[0-9]+)?")
READ_ID = re.compile(r"(.+)_[0-9]+_[0-9]+/([12])")
PROFILE_FLAGS = {
    "abundance": "--abundance_file",
    "coverage": "--coverage_file",
    "readcount": "--readcount_file",
}


def accessions_from(path):
    ids = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        value = line.split("#", 1)[0].strip().upper()
        if not value:
            continue
        if not ACCESSION.fullmatch(value) or value.startswith(("GCF_", "GCA_")):
            raise ValueError(f"{value!r} is not a nucleotide accession. Use nuccore sequence accessions.")
        ids.append(value)
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("The accession file must contain at least one accession and no duplicates.")
    return ids


def download(accession, email):
    query = urlencode({
        "db": "nuccore", "id": accession, "rettype": "fasta",
        "retmode": "text", "tool": "viral_metagenome", "email": email,
    })
    for attempt in range(4):
        time.sleep(0.35)
        try:
            with urlopen(f"{EFETCH}?{query}", timeout=60) as response:
                return response.read().decode("utf-8").lstrip()
        except HTTPError as error:
            if error.code not in {429, 500, 502, 503, 504} or attempt == 3:
                raise ValueError(f"NCBI download failed for {accession}: HTTP {error.code}") from error
        except (URLError, TimeoutError) as error:
            if attempt == 3:
                raise ValueError(f"NCBI download failed for {accession}: {error}") from error
        time.sleep(2 ** attempt)


def fasta_records(lines):
    header = None
    sequence = []
    for line in lines:
        line = line.strip()
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(sequence)
            header = line[1:].strip()
            sequence = []
        elif line:
            if header is None:
                raise ValueError("Expected a FASTA header before sequence data.")
            sequence.append(line)
    if header is not None:
        yield header, "".join(sequence)


def write_references(accessions, local_fasta, email, output):
    local = {}
    if local_fasta:
        with local_fasta.open(encoding="utf-8") as handle:
            for header, sequence in fasta_records(handle):
                fields = header.split()
                if not fields or fields[0] in local:
                    raise ValueError(f"Empty or duplicate local FASTA header: {header!r}")
                local[fields[0]] = (header, sequence)

    references = {}
    resolved = set()
    with output.open("w", encoding="utf-8") as handle:
        for accession in accessions:
            if local_fasta:
                candidates = [record for identifier, record in local.items()
                              if identifier == accession or identifier.rsplit(".", 1)[0] == accession]
            else:
                print(f"Downloading {accession}", file=sys.stderr)
                candidates = list(fasta_records(download(accession, email).splitlines()))
            if len(candidates) != 1:
                raise ValueError(f"Expected one FASTA record for {accession}; found {len(candidates)}.")
            header, sequence = candidates[0]
            identifier = header.split(maxsplit=1)[0] if header else ""
            if (identifier != accession and identifier.rsplit(".", 1)[0] != accession
                    or not re.fullmatch(r"[ACGTRYSWKMBDHVNU]+", sequence, re.IGNORECASE)):
                raise ValueError(f"Invalid FASTA record for {accession}: {header!r}")
            if identifier in resolved:
                raise ValueError(f"Multiple requested accessions resolved to {identifier}.")
            resolved.add(identifier)
            references[accession] = (identifier, len(sequence))
            handle.write(f">{accession}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset:offset + 80] + "\n")
    return references


def load_profile(path, kind, accessions):
    values = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
        if not {"accession", kind}.issubset(reader.fieldnames or []):
            raise ValueError(f"Profile requires columns accession and {kind}.")
        for row in reader:
            accession = (row["accession"] or "").strip().upper()
            if accession not in accessions or accession in values:
                raise ValueError(f"Unexpected or duplicate accession on profile line {reader.line_num}: {accession!r}")
            raw = row[kind]
            try:
                value = int(raw) if kind == "readcount" else float(raw)
                if value < 0 or not math.isfinite(value):
                    raise ValueError
            except (TypeError, ValueError, OverflowError) as error:
                raise ValueError(f"Invalid {kind} on profile line {reader.line_num}: {raw!r}") from error
            values[accession] = value
    missing = set(accessions) - values.keys()
    if missing:
        raise ValueError("Profile is missing accessions: " + ", ".join(sorted(missing)))
    if kind == "abundance" and not math.isclose(sum(values.values()), 1, abs_tol=1e-8):
        raise ValueError("Abundance fractions must sum to 1.")
    if not any(values.values()):
        raise ValueError("A profile must contain at least one positive value.")
    return values


def fastq_records(handle, mate):
    for line_number, header in enumerate(handle, 1):
        sequence = handle.readline().rstrip("\r\n")
        separator = handle.readline()
        qualities = handle.readline().rstrip("\r\n")
        fields = header[1:].split()
        match = READ_ID.fullmatch(fields[0]) if header.startswith("@") and fields else None
        if (match is None or match[2] != str(mate) or not separator.startswith("+")
                or not sequence or len(sequence) != len(qualities)):
            raise ValueError(f"Invalid InSilicoSeq FASTQ record {line_number} in {handle.name}.")
        yield fields[0][:-2], match[1], len(sequence)


def count_pairs(prefix):
    counts, bases = Counter(), Counter()
    with ExitStack() as stack:
        mates = []
        for mate in (1, 2):
            path = prefix.parent / f"{prefix.name}_R{mate}.fastq"
            if path.exists():
                handle = stack.enter_context(path.open(encoding="ascii"))
            else:
                handle = stack.enter_context(gzip.open(str(path) + ".gz", "rt", encoding="ascii"))
            mates.append(fastq_records(handle, mate))
        for first, second in zip_longest(*mates):
            if first is None or second is None or first[0] != second[0]:
                raise ValueError("FASTQ mates are missing or out of order.")
            counts[first[1]] += 1
            bases[first[1]] += first[2] + second[2]
    return counts, bases


def write_report(path, references, counts, bases, kind, profile):
    total_reads = 2 * sum(counts.values())
    requested_reads = sum(profile.values()) if kind == "readcount" else None
    fields = [
        "accession", "resolved_accession", "reference_bp", "read_pairs", "reads",
        "read_fraction", "read_percent", "sequenced_bases", "observed_coverage_x",
        "target_type", "target_value", "target_read_fraction", "fraction_delta",
        "coverage_delta_x",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(fields)
        for accession in dict.fromkeys([*references, *counts]):
            resolved, length = references.get(accession, ("", None))
            reads = 2 * counts[accession]
            fraction = reads / total_reads if total_reads else None
            target = profile.get(accession)
            target_fraction = None
            if target is not None and kind == "abundance":
                target_fraction = target
            elif target is not None and kind == "readcount":
                target_fraction = target / requested_reads
            coverage = bases[accession] / length if length else None
            writer.writerow([
                accession, resolved, length, counts[accession], reads, fraction,
                100 * fraction if fraction is not None else None, bases[accession],
                coverage,
                kind if target is not None else None, target, target_fraction,
                fraction - target_fraction if fraction is not None and target_fraction is not None else None,
                coverage - target if coverage is not None and target is not None and kind == "coverage" else None,
            ])
    return total_reads


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Pass native iss generate options after --. Example: -- --model novaseq --n_reads 10000",
    )
    parser.add_argument("--accessions", type=Path, required=True, help="Text file with one nuccore accession per line")
    parser.add_argument("--outdir", type=Path, required=True, help="New directory for all run outputs")
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL"), help="Contact email for NCBI EFetch")
    parser.add_argument("--local-fasta", type=Path, help="Use an existing FASTA with matching accession headers")
    group = parser.add_mutually_exclusive_group()
    for kind in PROFILE_FLAGS:
        group.add_argument(f"--{kind}-table", type=Path, help=f"CSV/TSV with accession and {kind} columns")
    parser.add_argument("--iss", default="iss", help="Path or command name for the InSilicoSeq executable")
    arguments = sys.argv[1:]
    separator = arguments.index("--") if "--" in arguments else len(arguments)
    args = parser.parse_args(arguments[:separator])
    native = arguments[separator + 1:]
    if not args.local_fasta and not args.email:
        parser.error("--email or NCBI_EMAIL is required for downloads")
    executable = shutil.which(args.iss)
    if not executable:
        parser.error(f"InSilicoSeq executable not found: {args.iss}")
    for flag in native:
        name = flag.partition("=")[0]
        if (name.startswith("--") and any(option.startswith(name) for option in ("--output", "--genomes"))
                or name.startswith(("-o", "-g")) and not name.startswith("--")):
            parser.error("Use --outdir and --accessions to set the output and reference input.")
    kind = next((name for name in PROFILE_FLAGS if getattr(args, f"{name}_table")), None)
    owned_directory = False
    outdir = args.outdir.resolve()
    try:
        accessions = accessions_from(args.accessions)
        profile = load_profile(getattr(args, f"{kind}_table"), kind, accessions) if kind else {}
        outdir.mkdir(parents=True, exist_ok=False)
        owned_directory = True
        fasta = outdir / "references.fasta"
        prefix = outdir / "reads"
        references = write_references(accessions, args.local_fasta, args.email, fasta)
        command = [
            executable, "generate", "--genomes", str(fasta), "--output", str(prefix), "--compress",
        ]
        if kind:
            table = outdir / "iss_profile.tsv"
            with table.open("w", encoding="utf-8") as handle:
                for accession in accessions:
                    handle.write(f"{accession}\t{profile[accession]}\n")
            command.extend([PROFILE_FLAGS[kind], str(table)])
        subprocess.run(command + native, check=True)
        counts, bases = count_pairs(prefix)
        report = outdir / "read_proportions.csv"
        total = write_report(report, references, counts, bases, kind, profile)
    except (OSError, EOFError, ValueError, subprocess.CalledProcessError, KeyboardInterrupt) as error:
        print(f"Simulation failed: {error or 'interrupted'}", file=sys.stderr)
        if owned_directory:
            print(f"Partial run files are available in {outdir}. Use a new directory to retry.", file=sys.stderr)
        return 1
    print(f"{total:,} reads ({total // 2:,} pairs). Report: {report}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
