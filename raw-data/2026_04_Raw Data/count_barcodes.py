#!/usr/bin/env python3

import csv
import gzip
import glob
import os
from collections import Counter

# ----------------------------
# Paths
# ----------------------------
work_dir = "/Users/mjcall/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2026_04_Raw Data"
fastq_dir = "/Users/mjcall/Library/CloudStorage/OneDrive-wehi.edu.au/01-Docs/My Lab Notebook/2023-05-Raw Data/fastq"

key_file = os.path.join(work_dir, "key.txt")
fastq_pattern = os.path.join(fastq_dir, "*.fastq.gz")
output_file = os.path.join(work_dir, "barcode_count_table.csv")

# ----------------------------
# Load key.txt
# ----------------------------
rows = []
barcode_set = set()
barcode_lengths = set()

with open(key_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        ID = row["ID"].strip()
        barcode = row["Barcode"].strip().upper()

        rows.append({
            "ID": ID,
            "Barcode": barcode
        })

        barcode_set.add(barcode)
        barcode_lengths.add(len(barcode))

print(f"Loaded {len(rows)} barcode rows")
print(f"Unique barcodes: {len(barcode_set)}")
print(f"Barcode lengths found: {sorted(barcode_lengths)}")

# ----------------------------
# Find FASTQ files
# ----------------------------
fastq_files = sorted(glob.glob(fastq_pattern))

if not fastq_files:
    raise FileNotFoundError(f"No FASTQ files found using: {fastq_pattern}")

sample_names = []

# ----------------------------
# Count barcodes in each FASTQ
# ----------------------------
for fastq_file in fastq_files:
    sample_name = os.path.basename(fastq_file).replace(".fastq.gz", "")
    sample_names.append(sample_name)

    counts = Counter()

    total_reads = 0
    matched_reads = 0
    wrong_length_reads = 0

    print(f"Processing {sample_name}")

    with gzip.open(fastq_file, "rt") as handle:
        for line_number, line in enumerate(handle):
            # FASTQ sequence line is the 2nd line of every 4-line record
            if line_number % 4 != 1:
                continue

            total_reads += 1
            seq = line.strip().upper()

            if len(seq) not in barcode_lengths:
                wrong_length_reads += 1
                continue

            if seq in barcode_set:
                counts[seq] += 1
                matched_reads += 1

    for row in rows:
        row[sample_name] = counts[row["Barcode"]]

    print(f"  Total reads: {total_reads}")
    print(f"  Matched reads: {matched_reads}")
    print(f"  Wrong-length reads: {wrong_length_reads}")

# ----------------------------
# Write count table
# ----------------------------
fieldnames = ["ID", "Barcode"] + sample_names

with open(output_file, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)

print("Done.")
print(f"Wrote: {output_file}")

