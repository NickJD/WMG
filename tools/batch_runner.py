#!/usr/bin/env python3
"""
Run WMG.py across all families in a GPA file (one job per family).
Collect per-family return codes and optionally stop on failure.
Usage:
  python batch_runner.py --wmg /path/to/WMG.py --gpa gene_presence_absence.csv --gff_dir ./gffs --outdir ./outdir_all --workers 4
"""
import argparse, subprocess, csv, os
from concurrent.futures import ThreadPoolExecutor, as_completed

def families_from_gpa(gpa):
    fams = []
    with open(gpa, newline='') as fh:
        r = csv.reader(fh)
        header = next(r)
        for row in r:
            if not row: continue
            fams.append(row[0].strip())
    return fams

def run_family(wmg_py, family, gff_dir, gpa, outdir, extra_args, dry=False):
    fam_out = os.path.join(outdir, family)
    os.makedirs(fam_out, exist_ok=True)
    cmd = ['python', wmg_py, '-gff_dir', gff_dir, '-gpa', gpa, '-family', family, '-outdir', fam_out] + extra_args
    if dry:
        return 0, "DRYRUN", ' '.join(cmd)
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out, err = p.communicate()
    return p.returncode, out, err

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--wmg', required=True, help='Path to WMG.py')
    p.add_argument('--gpa', required=True)
    p.add_argument('--gff_dir', required=True)
    p.add_argument('--outdir', required=True)
    p.add_argument('--workers', type=int, default=2)
    p.add_argument('--extra', default='', help='extra args passed to WMG as single string')
    p.add_argument('--dry', action='store_true')
    args = p.parse_args()
    fams = families_from_gpa(args.gpa)
    print(f"Found {len(fams)} families; running with {args.workers} workers (dry={args.dry})")
    extra_args = args.extra.split() if args.extra else []
    results = {}
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futures = {ex.submit(run_family, args.wmg, fam, args.gff_dir, args.gpa, args.outdir, extra_args, args.dry): fam for fam in fams}
        for fut in as_completed(futures):
            fam = futures[fut]
            try:
                code, out, err = fut.result()
            except Exception as e:
                print(f"{fam}: EXC {e}")
                results[fam] = ('EXC', str(e))
                continue
            results[fam] = (code, out if code==0 else err)
            print(f"{fam}: return_code={code}")
    # summary
    failed = {f:r for f,r in results.items() if r[0] != 0}
    print(f"Completed {len(results)} families; failed: {len(failed)}")
    if failed:
        for f,(c,txt) in failed.items():
            print(f"FAILED {f} code={c}")
    return 0

if __name__ == '__main__':
    main()
