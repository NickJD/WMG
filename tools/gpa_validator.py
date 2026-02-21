#!/usr/bin/env python3
"""
Validate and summarize gene_presence_absence CSV.
Reports:
 - number of families
 - per-genome counts of genes present for a given family or overall
 - families missing in many genomes
Usage:
  python gpa_validator.py --gpa gene_presence_absence.csv --sample-family GROUP_1
"""
import argparse, csv, sys, collections

def validate(gpa_path, sample_family=None, max_examples=10):
    with open(gpa_path, newline='') as fh:
        reader = csv.reader(fh)
        header = next(reader)
        # determine genome columns (heuristic: columns after first metadata columns)
        meta_end = 1
        for i,h in enumerate(header[:6]):
            if any(k in h.lower() for k in ('gene','group','cluster')):
                meta_end = i+1
                break
        genomes = header[meta_end:]
        fam_count = 0
        per_genome_counts = collections.Counter()
        family_missing_counts = []
        sample_row = None
        for row in reader:
            fam_count += 1
            for i,g in enumerate(genomes, start=meta_end):
                cell = row[i] if i < len(row) else ''
                if cell.strip():
                    per_genome_counts[g] += 1
            missing = sum(1 for i in range(meta_end, len(header)) if i >= len(row) or not row[i].strip())
            family_missing_counts.append(missing)
            if sample_family and row[meta_end-1].strip() == sample_family:
                sample_row = row
        print(f"Families: {fam_count}")
        print("Top genomes by number of gene entries:")
        for g,c in per_genome_counts.most_common()[:20]:
            print(f"  {g}\t{c}")
        # families missing in many genomes
        family_missing_counts.sort(reverse=True)
        print(f"Max missing genomes for a family: {family_missing_counts[0] if family_missing_counts else 0}")
        if sample_family:
            if sample_row:
                print(f"Sample family {sample_family} row:")
                print(sample_row)
            else:
                print(f"Sample family {sample_family} not found (exact match).")
    return 0

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--gpa', required=True)
    p.add_argument('--sample-family', help='family id to print full row for (optional)')
    args = p.parse_args()
    sys.exit(validate(args.gpa, sample_family=args.sample_family))

if __name__ == '__main__':
    main()
