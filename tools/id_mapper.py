#!/usr/bin/env python3
"""
Produce mappings between raw gene IDs and normalized tokens.
Usage:
  python id_mapper.py --gpa gene_presence_absence.csv --out map.json
  python id_mapper.py --ids id1,id2,id3 --out map.json
"""
import argparse, csv, json
from collections import defaultdict

def normalise_geneid_str(gid):
    if not gid:
        return gid
    g = gid.strip().strip('"')
    if ':' in g:
        g = g.split(':')[-1]
    if '.' in g:
        g = g.split('.')[0]
    return g

def from_gpa(gpa):
    mapping = defaultdict(set)
    with open(gpa, newline='') as fh:
        r = csv.reader(fh)
        header = next(r)
        for row in r:
            for cell in row[1:]:
                if not cell:
                    continue
                parts = [p.strip() for p in cell.replace(',', ';').split(';') if p.strip()]
                for pid in parts:
                    mapping[pid].add(normalise_geneid_str(pid))
    return mapping

def from_list(ids):
    mapping = {}
    for pid in ids:
        mapping[pid] = normalise_geneid_str(pid)
    return mapping

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--gpa', help='GPA CSV path to extract IDs')
    p.add_argument('--ids', help='comma-separated list of IDs')
    p.add_argument('--out', help='output JSON path', required=True)
    args = p.parse_args()
    if args.gpa:
        mp = from_gpa(args.gpa)
        out = {k: list(v) for k,v in mp.items()}
    else:
        ids = args.ids.split(',') if args.ids else []
        out = {pid: normalise_geneid_str(pid) for pid in ids}
    with open(args.out, 'w') as fh:
        json.dump(out, fh, indent=2)
    print(f"Wrote mapping to {args.out}")

if __name__ == '__main__':
    main()
