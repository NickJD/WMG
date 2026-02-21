#!/usr/bin/env python3
"""
Debug matching of a GPA geneid against a single GFF.
Usage:
  python match_debugger.py --gff some.gff --geneid ENSB_ABC123 --feature-types CDS,gene
"""
import argparse, json

def normalise_geneid_str(gid):
    if not gid:
        return gid
    g = gid.strip().strip('"')
    if ':' in g:
        g = g.split(':')[-1]
    if '.' in g:
        g = g.split('.')[0]
    return g

def parse_attrs(attrstr):
    attrs = {}
    for kv in attrstr.split(';'):
        if not kv:
            continue
        if '=' in kv:
            k,v = kv.split('=',1)
        elif ' ' in kv:
            k,v = kv.split(' ',1)
        else:
            k,v = kv,''
        attrs[k.strip()] = v.strip().strip('"')
    return attrs

def attr_matches_geneid(attrs, geneid):
    if not geneid:
        return False
    candidates = set()
    candidates.add(geneid)
    candidates.add(normalise_geneid_str(geneid))
    candidates.add(geneid.split('|')[-1])
    candidates.add(geneid.split(':')[-1])
    for c in list(candidates):
        if c and '.' in c:
            candidates.add(c.split('.')[0])
    norm_candidates = set()
    for c in candidates:
        if c:
            norm_candidates.add(c.strip())
            nc = normalise_geneid_str(c)
            if nc:
                norm_candidates.add(nc)
    for key in ('ID','locus_tag','Name','gene','gene_id'):
        val = attrs.get(key)
        if val:
            v = str(val).strip()
            vnorm = normalise_geneid_str(v)
            for cand in norm_candidates:
                if not cand:
                    continue
                if v == cand or v.endswith(cand) or cand.endswith(v) or cand in v or v in cand:
                    return True
                if vnorm and (vnorm == cand or vnorm.endswith(cand) or cand.endswith(vnorm) or cand in vnorm or vnorm in cand):
                    return True
    for v in attrs.values():
        if not v:
            continue
        s = str(v).strip()
        sn = normalise_geneid_str(s)
        for cand in norm_candidates:
            if not cand:
                continue
            if s == cand or cand in s or s in cand:
                return True
            if sn and (sn == cand or cand in sn or sn in cand):
                return True
    return False

def debug_match(gff_path, geneid, feature_types):
    feature_types = set([t.upper() for t in feature_types])
    with open(gff_path) as fh:
        for i,line in enumerate(fh):
            if line.startswith('#') or not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attributes = parts[:9]
            if feature_types and ftype.upper() not in feature_types:
                continue
            attrs = parse_attrs(attributes)
            matched = attr_matches_geneid(attrs, geneid)
            print(f"{i:6d} {seqid}:{start}-{end}({strand}) type={ftype} matched={matched}")
            if matched:
                print("  attrs:", json.dumps(attrs, sort_keys=True))
    print("Done.")

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--gff', required=True)
    p.add_argument('--geneid', required=True)
    p.add_argument('--feature-types', default='CDS,gene')
    args = p.parse_args()
    types = [s.strip() for s in args.feature_types.split(',') if s.strip()]
    debug_match(args.gff, args.geneid, types)

if __name__ == '__main__':
    main()
