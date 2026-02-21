#!/usr/bin/env python3
"""
Extract focal family and neighbor sequences from WMG CSV output and genome FASTA files.

Usage:
  python extract_neighbor_sequences.py --neigh_csv /path/to/GROUP_1_neighborhoods.csv \
    --fasta_dir /path/to/genome_fastas --out /path/to/GROUP_1_neighbors.fasta

Outputs one FASTA record per extracted locus (focal + each neighbor occurrence).
Headers include the original gene id (if present) with a position tag appended, e.g.:
  >ENSB_gene:...|pos=-1|genome=GENOME1|coords=123-456(+)

Options:
  --append-pos-only    : produce compact headers that append only "|pos=<offset>" to original geneid
  --feature-types      : comma-separated list passed to GFF parsing when locating focal by index (default: CDS
  --verbose            : more logging
"""
import argparse
import os
import csv
import logging
import sys
from collections import defaultdict

# ...existing code...

def _revcomp(seq):
    comp = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(comp)[::-1]

def _load_fasta_dict(path):
    """
    Return dict contig -> sequence (joined, no newlines).
    Supports:
      - plain FASTA files (records start with '>')
      - GFF files that include an appended FASTA section after a line beginning with '##FASTA'
    Contig id is header token up to first whitespace.
    """
    seqs = {}
    cur_id = None
    buf = []
    in_fasta_section = False
    try:
        with open(path, 'r') as fh:
            # We will scan lines and adapt:
            # - If we encounter a '>' before '##FASTA', treat file as pure FASTA.
            # - Otherwise, wait until we hit '##FASTA' and then parse FASTA records.
            for line in fh:
                if not in_fasta_section:
                    # strip-leading whitespace check
                    l = line.lstrip()
                    if l.startswith('>'):
                        # file is plain FASTA from start
                        in_fasta_section = True
                        # fall through to fasta handling below
                    elif l.startswith('##FASTA'):
                        in_fasta_section = True
                        # start parsing from next line
                        cur_id = None
                        buf = []
                        continue
                    else:
                        # not in fasta part yet; skip (GFF lines)
                        continue
                # now in FASTA parsing mode
                if not line.strip():
                    continue
                if line.startswith('>'):
                    if cur_id:
                        seqs[cur_id] = ''.join(buf)
                    header = line[1:].strip()
                    cur_id = header.split()[0]
                    buf = []
                else:
                    buf.append(line.strip())
            # finalize
            if in_fasta_section and cur_id:
                seqs[cur_id] = ''.join(buf)
            # If we never entered a fasta section but file looks like fasta (single-line with '>'),
            # the above handles it. If still empty, return empty dict.
    except Exception:
        raise
    return seqs

def _find_fasta_for_genome(genome_name, fasta_dir):
    """
    Heuristics to find a fasta-like source for a genome name in fasta_dir.
    Tries exact basename, with common fasta extensions, normalized names, substring matches,
    and also looks for GFF/GFF3 files (which may include FASTA after '##FASTA').
    Returns a path to a file that _load_fasta_dict can parse.
    """
    if not fasta_dir or not os.path.isdir(fasta_dir):
        return None
    exts = ['.fa', '.fasta', '.fna', '.ffn', '.faa']
    gff_exts = ['.gff', '.gff3']
    base = os.path.splitext(os.path.basename(genome_name))[0]
    tries = [genome_name, base, genome_name.lower(), base.lower()]
    # check fasta-like files first
    for t in tries:
        for e in exts:
            p = os.path.join(fasta_dir, t + e)
            if os.path.exists(p):
                return p
    # check for gff files that may contain FASTA
    for t in tries:
        for e in gff_exts:
            p = os.path.join(fasta_dir, t + e)
            if os.path.exists(p):
                return p
    # fallback: any file whose basename contains the genome token, prefer fasta-like, then gff-like
    for fn in os.listdir(fasta_dir):
        lfn = fn.lower()
        if base.lower() in lfn or genome_name.lower() in lfn:
            full = os.path.join(fasta_dir, fn)
            if any(lfn.endswith(e.strip('.')) for e in exts):
                return full
    for fn in os.listdir(fasta_dir):
        lfn = fn.lower()
        if base.lower() in lfn or genome_name.lower() in lfn:
            full = os.path.join(fasta_dir, fn)
            if any(lfn.endswith(e.strip('.')) for e in gff_exts) or lfn.endswith('.txt') or lfn.endswith('.db'):
                return full
    return None

def parse_coord_field(coord_str):
    """
    Parse coords like '123-456(+)' or '123-456' -> (start:int, end:int, strand:'+'/'-'/None)
    Returns (start, end, strand) or (None, None, None) on failure.
    """
    if not coord_str:
        return (None, None, None)
    coord_str = coord_str.strip()
    # sometimes empty or 'NA'
    if coord_str.upper() in ('', 'NA', 'NONE'):
        return (None, None, None)
    strand = None
    if coord_str.endswith(')') and '(' in coord_str:
        try:
            coord_part, strand_part = coord_str.split('(')
            coord_part = coord_part.strip()
            strand = strand_part.rstrip(')').strip()
        except Exception:
            coord_part = coord_str
    else:
        coord_part = coord_str
    if '-' in coord_part:
        try:
            s,e = coord_part.split('-',1)
            return (int(s), int(e), strand)
        except Exception:
            return (None, None, None)
    return (None, None, None)

def parse_csv_header_for_offsets(header):
    """
    Given CSV header list, return a mapping offset -> (geneid_col_index or None, coord_col_index or None)
    """
    offsets = {}
    for i, h in enumerate(header):
        if not h:
            continue
        # expected neighbor coord header like 'nbr_-1_coord' or 'nbr_1_coord'
        if h.startswith('nbr_') and h.endswith('_coord'):
            off = h[len('nbr_'):-len('_coord')]
            try:
                off_int = int(off)
            except Exception:
                continue
            offsets.setdefault(off_int, {})['coord'] = i
        if h.startswith('nbr_') and h.endswith('_geneid'):
            off = h[len('nbr_'):-len('_geneid')]
            try:
                off_int = int(off)
            except Exception:
                continue
            offsets.setdefault(off_int, {})['geneid'] = i
    # normalize values to tuples
    out = {}
    for k, v in offsets.items():
        out[k] = (v.get('geneid'), v.get('coord'))
    return out

def parse_gff_feature_by_index(gff_path, contig, index, feature_types=('CDS','gene')):
    """
    Minimal parser to return (start,end,strand,attrs) for the feature at position 'index' on the given contig.
    If index is None or not found, returns (None,None,None,{}).
    """
    if index is None:
        return (None, None, None, {})
    ftset = set([t.upper() for t in feature_types])
    cur_idx = -1
    try:
        with open(gff_path) as fh:
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 9:
                    continue
                seqid, source, ftype, start, end, score, strand, phase, attributes = parts[:9]
                if seqid != contig:
                    continue
                if ftset and ftype.upper() not in ftset:
                    continue
                try:
                    s_i = int(start); e_i = int(end)
                except Exception:
                    continue
                cur_idx += 1
                if cur_idx == index:
                    # parse attrs into dict (simple)
                    attrs = {}
                    for kv in attributes.split(';'):
                        if not kv:
                            continue
                        if '=' in kv:
                            k,v = kv.split('=',1)
                        elif ' ' in kv:
                            k,v = kv.split(' ',1)
                        else:
                            k,v = kv,''
                        attrs[k.strip()] = v.strip().strip('"')
                    return (s_i, e_i, strand, attrs)
    except Exception:
        pass
    return (None, None, None, {})

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--neigh_csv', required=True, help="WMG CSV produced by write_outputs (family_neighborhoods.csv)")
    p.add_argument('--fasta_dir', required=True, help="Directory containing genome FASTA files (one per genome, contigs inside must match GFF contig names).")
    p.add_argument('--out', required=True, help="Output FASTA path to write extracted sequences.")
    p.add_argument('--append-pos-only', action='store_true', help="Produce compact headers with only original id + '|pos=<offset>'")
    p.add_argument('--feature-types', default='CDS', help="Feature types to consider when extracting focal gene by focal_index (default: CDS,gene)")
    p.add_argument('--verbose', action='store_true')
    args = p.parse_args()

    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO, format='%(levelname)s: %(message)s')
    logging.info("Extracting neighbor sequences from CSV: %s", args.neigh_csv)

    # read CSV and determine offsets
    with open(args.neigh_csv, newline='') as fh:
        reader = csv.reader(fh)
        header = next(reader)
        hdr_map = {h: i for i, h in enumerate(header)}
        offsets_map = parse_csv_header_for_offsets(header)
        # require certain columns
        needed = ['genome', 'gff_file', 'contig', 'focal_index', 'focal_geneid']
        for n in needed:
            if n not in hdr_map:
                logging.debug("Header does not contain expected column '%s' -- focal extraction may be limited.", n)

        # cache of genome fasta dicts
        fasta_cache = {}
        written = 0
        with open(args.out, 'w') as outfh:
            for row in reader:
                if not row:
                    continue
                genome = row[hdr_map.get('genome')] if 'genome' in hdr_map and hdr_map.get('genome') < len(row) else None
                gff_file = row[hdr_map.get('gff_file')] if 'gff_file' in hdr_map and hdr_map.get('gff_file') < len(row) else None
                contig = row[hdr_map.get('contig')] if 'contig' in hdr_map and hdr_map.get('contig') < len(row) else None
                focal_geneid = row[hdr_map.get('focal_geneid')] if 'focal_geneid' in hdr_map and hdr_map.get('focal_geneid') < len(row) else None
                focal_index_val = None
                if 'focal_index' in hdr_map and hdr_map.get('focal_index') < len(row):
                    try:
                        focal_index_val = int(row[hdr_map.get('focal_index')]) if row[hdr_map.get('focal_index')].strip() != '' else None
                    except Exception:
                        focal_index_val = None

                # ensure fasta for genome loaded
                fasta_path = _find_fasta_for_genome(genome, args.fasta_dir)
                if fasta_path is None:
                    logging.warning("No FASTA found for genome '%s' in %s; skipping row.", genome, args.fasta_dir)
                    continue
                if fasta_path not in fasta_cache:
                    try:
                        fasta_cache[fasta_path] = _load_fasta_dict(fasta_path)
                    except Exception:
                        logging.exception("Failed to load FASTA %s for genome %s", fasta_path, genome)
                        continue
                contig_seqs = fasta_cache[fasta_path]

                # first: try to extract focal sequence (use gff_file + contig + focal_index)
                if focal_index_val is not None and gff_file and contig:
                    try:
                        s,e,strand,attrs = parse_gff_feature_by_index(gff_file, contig, focal_index_val, feature_types=tuple([x.strip() for x in args.feature_types.split(',') if x.strip()]))
                        if s and e:
                            seq = contig_seqs.get(contig)
                            if seq is None:
                                logging.warning("Missing contig '%s' in FASTA for genome %s (fasta=%s)", contig, genome, fasta_path)
                            else:
                                subseq = seq[s-1:e]
                                if strand == '-':
                                    subseq = _revcomp(subseq)
                                # header
                                if args.append_pos_only:
                                    hdr = f">{focal_geneid or 'focal'}|pos=focal|genome={genome}|coords={s}-{e}({strand or '.'})"
                                else:
                                    hdr = f">{focal_geneid or attrs.get('ID','focal')}|pos=focal|genome={genome}|coords={s}-{e}({strand or '.'})"
                                outfh.write(hdr + "\n")
                                # wrap at 80
                                for i in range(0, len(subseq), 80):
                                    outfh.write(subseq[i:i+80] + "\n")
                                written += 1
                        else:
                            logging.debug("Could not determine focal coords for genome=%s focal_index=%s contig=%s gff=%s", genome, focal_index_val, contig, gff_file)
                    except Exception:
                        logging.exception("Error extracting focal sequence for genome=%s", genome)

                # then: extract neighbors based on coord columns
                for off, (geneid_col, coord_col) in sorted(offsets_map.items()):
                    # ensure indices present in row
                    coord_val = None
                    geneid_val = None
                    if coord_col is not None and coord_col < len(row):
                        coord_val = row[coord_col].strip()
                    if geneid_col is not None and geneid_col < len(row):
                        geneid_val = row[geneid_col].strip()
                    if not coord_val:
                        # nothing to extract
                        continue
                    s,e,strand = parse_coord_field(coord_val)
                    if s is None:
                        logging.debug("Malformed coord '%s' for genome=%s offset=%s", coord_val, genome, off)
                        continue
                    seq = contig_seqs.get(contig)
                    if seq is None:
                        logging.warning("Missing contig '%s' in FASTA for genome %s (fasta=%s); cannot extract neighbor at offset %s", contig, genome, fasta_path, off)
                        continue
                    subseq = seq[s-1:e]
                    if strand == '-':
                        subseq = _revcomp(subseq)
                    # header composition: base geneid plus appended pos tag for downstream
                    if args.append_pos_only:
                        gid_label = geneid_val or f"{genome}|{contig}:{s}-{e}"
                        hdr = f">{gid_label}|pos={off}|genome={genome}|coords={s}-{e}({strand or '.'})"
                    else:
                        gid_label = geneid_val or f"{genome}|{contig}:{s}-{e}"
                        hdr = f">{gid_label}|pos={off}|genome={genome}|coords={s}-{e}({strand or '.'})"
                    outfh.write(hdr + "\n")
                    for i in range(0, len(subseq), 80):
                        outfh.write(subseq[i:i+80] + "\n")
                    written += 1

        logging.info("Wrote %d sequences to %s", written, args.out)

if __name__ == '__main__':
    main()
