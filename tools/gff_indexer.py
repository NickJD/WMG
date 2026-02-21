#!/usr/bin/env python3
    main()
if __name__ == '__main__':

        query_db(args.db, qid=args.query_id, region=args.region, genome=None)
    else:
        index_gffs(args.index, args.db, feature_types=idx_types)
        idx_types = [s.strip() for s in args.feature_types.split(',') if s.strip()]
    if args.index:
    args = p.parse_args()
    p.add_argument('--region', help='Query region genome:contig:start-end or contig:start-end')
    p.add_argument('--query-id', help='Search attribute values for this token')
    p.add_argument('--feature-types', default='CDS,gene', help='Comma list of feature types to index')
    p.add_argument('--db', required=True, help='SQLite DB path')
    p.add_argument('--index', help='GFF directory to index')
    p = argparse.ArgumentParser()
def main():

    conn.close()
        print("No query provided")
    else:
            print(row[0], row[1], row[2], row[3], row[4], row[5], json.loads(row[6]))
        for row in cur.execute(q, params):
            params = (genome, contig, end, start)
            q = "SELECT genome,contig,start,end,strand,ftype,attrs_json FROM features WHERE genome=? AND contig=? AND start<=? AND end>=?"
        if genome:
        params = (contig, end, start)
        q = "SELECT genome,contig,start,end,strand,ftype,attrs_json FROM features WHERE contig=? AND start<=? AND end>=?"
        start, end = int(start_s), int(end_s)
        start_s, end_s = rn.split('-')
            return
            print("Bad region format")
        else:
            genome = None
            contig, rn = comp
        elif len(comp) == 2:
            genome, contig, rn = comp
        if len(comp) == 3:
        comp = region.split(':')
        # region format genome:contig:start-end or contig:start-end
    elif region:
            print(r[0], r[1], r[2], r[3], r[4], r[5], json.loads(r[6]))
        for r in rows:
                rows.append(row)
            if found:
                    found = True; break
                if v and qid in str(v):
            for v in attrs.values():
            found = False
            # simple substring match in attribute values
            attrs = json.loads(row[6])
        for row in cur.execute(q):
        rows = []
        q = "SELECT genome,contig,start,end,strand,ftype,attrs_json FROM features"
    if qid:
    cur = conn.cursor()
    conn = sqlite3.connect(db_path)
def query_db(db_path, qid=None, region=None, genome=None):

    print(f"Indexed GFFs from {gff_dir} into {db_path}")
    conn.close()
        conn.commit()
                            (base, seqid, start_i, end_i, strand, ftype, json.dumps(attrs)))
                cur.execute("INSERT INTO features(genome,contig,start,end,strand,ftype,attrs_json) VALUES (?,?,?,?,?,?,?)",
                attrs = parse_attrs(attributes)
                    continue
                except Exception:
                    start_i = int(start); end_i = int(end)
                try:
                    continue
                if feature_types and ftype.upper() not in feature_types:
                seqid, source, ftype, start, end, score, strand, phase, attributes = parts[:9]
                    continue
                if len(parts) < 9:
                parts = line.rstrip('\n').split('\t')
                    continue
                if line.startswith('#') or not line.strip():
            for line in fh:
        with open(p) as fh:
        base = os.path.splitext(os.path.basename(p))[0]
    for p in gffs:
    gffs = sorted(glob.glob(os.path.join(gff_dir, '*.*')))
    conn.commit()
    cur.execute("CREATE INDEX IF NOT EXISTS idx_genome_contig_start ON features(genome, contig, start)")
    cur.execute("CREATE TABLE IF NOT EXISTS features(id INTEGER PRIMARY KEY, genome TEXT, contig TEXT, start INTEGER, end INTEGER, strand TEXT, ftype TEXT, attrs_json TEXT)")
    cur.execute("PRAGMA synchronous = OFF")
    cur = conn.cursor()
    conn = sqlite3.connect(db_path)
    os.makedirs(os.path.dirname(db_path) or '.', exist_ok=True)
    feature_types = set([t.upper() for t in feature_types]) if feature_types else None
def index_gffs(gff_dir, db_path, feature_types=None):

    return attrs
        attrs[k.strip()] = v.strip().strip('"')
            k,v = kv,''
        else:
            k,v = kv.split(' ',1)
        elif ' ' in kv:
            k,v = kv.split('=',1)
        if '=' in kv:
            continue
        if not kv:
    for kv in attrstr.split(';'):
    attrs = {}
def parse_attrs(attrstr):

from collections import defaultdict
import argparse, os, sqlite3, json, glob, csv
"""
  range:  python gff_indexer.py --db /tmp/gffs.db --region genome1:1000-2000
  query:  python gff_indexer.py --db /tmp/gffs.db --query-id ENSB_ABC123
  index:  python gff_indexer.py --index /path/to/gff_dir --db /tmp/gffs.db
Usage:
Build or query a simple SQLite index of features from many GFFs.
"""
