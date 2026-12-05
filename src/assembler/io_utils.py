# Read and write FASTA, FASTQ, CSV and JSON files.
# FASTQ files also have quality scores. FASTA reads get qual = None.

import csv
import json
from dataclasses import dataclass

import numpy as np

from .seq_utils import clean_sequence


@dataclass
class Read:
    id: str
    seq: str
    qual: np.ndarray = None   # quality score of each base (or None)

    def __len__(self):
        return len(self.seq)


def read_fasta(path):
    records, rid, parts = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):            # a new sequence starts
                if rid is not None:
                    records.append(Read(rid, clean_sequence("".join(parts))))
                rid, parts = line[1:].split()[0], []
            else:
                parts.append(line)
    if rid is not None:
        records.append(Read(rid, clean_sequence("".join(parts))))
    return records


def write_fasta(path, records, width=80):
    with open(path, "w") as fh:
        for r in records:
            fh.write(f">{r.id}\n")
            for i in range(0, len(r.seq), width):
                fh.write(r.seq[i:i + width] + "\n")


def read_genome(path):
    # A FASTA file with one sequence, returned as one string.
    return "".join(r.seq for r in read_fasta(path))


def read_fastq(path):
    # FASTQ has 4 lines per read: @id, sequence, +, quality letters.
    records = []
    with open(path) as fh:
        while True:
            header = fh.readline().strip()
            if not header:
                break
            seq = fh.readline().strip()
            fh.readline()
            qs = fh.readline().strip()
            qual = np.frombuffer(qs.encode(), dtype=np.uint8) - 33   # letter -> score
            records.append(Read(header[1:].split()[0], clean_sequence(seq), qual))
    return records


def write_fastq(path, records):
    with open(path, "w") as fh:
        for r in records:
            q = r.qual if r.qual is not None else np.full(len(r.seq), 30, dtype=np.uint8)
            qs = (np.asarray(q, dtype=np.uint8) + 33).tobytes().decode()   # score -> letter
            fh.write(f"@{r.id}\n{r.seq}\n+\n{qs}\n")


def read_reads(path):
    # Works for both formats: FASTQ starts with '@', FASTA with '>'.
    with open(path) as fh:
        first = fh.read(1)
    return read_fastq(path) if first == "@" else read_fasta(path)


def write_csv(path, rows, fieldnames):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def write_json(path, data):
    with open(path, "w") as fh:
        json.dump(data, fh, indent=2)