"""
WMG: Workspace for Neighborhood (gene) analysis.

Takes:
 - a directory of GFF files (one per genome, filename used to infer genome name)
 - a gene_presence_absence CSV (Panaroo/Roary/PyamilySeq style)
 - a family identifier (row in the CSV)

Reports for each genome the neighborhood of the family member(s): N previous and N after genes,
annotates neighbors with their family if found in the gene_presence_absence, and reports whether
neighbors at each offset are always the same (conserved) or different (variable) across genomes.

Usage (example):
 python WMG.py -gff_dir /path/to/gffs -gpa gene_presence_absence.csv -family "GROUP_1" -outdir ./out
"""

import argparse
import os
import csv
import glob
from collections import defaultdict, namedtuple, Counter
import json
import hashlib
import pickle
import threading
from concurrent.futures import ThreadPoolExecutor
import logging
import sys
from datetime import datetime
# plotting optional imports - not required for core functionality
try:
    import matplotlib.pyplot as plt
    import numpy as np
    try:
        import seaborn as sns
    except Exception:
        sns = None
except Exception:
    plt = None
    np = None
    sns = None

Feature = namedtuple('Feature', ['contig', 'start', 'end', 'strand', 'attrs'])  # attrs: dict


def normalise_geneid_str(gid):
    """Normalise gene ids: strip whitespace/quotes, drop prefix up to ':' and remove version suffix."""
    if not gid:
        return gid
    g = gid.strip().strip('"')
    # drop any namespace prefix like ENSB_gene:foo -> foo
    if ':' in g:
        g = g.split(':')[-1]
    # drop version suffix like foo.1 -> foo
    if '.' in g:
        g = g.split('.')[0]
    return g

# New helper: pick a consistent display form for neighbor geneids
def display_geneid_from_pair(geneid_norm, geneid_raw):
    """
    Prefer the normalized token for display; if the raw string contained
    an ENSB-like marker but normalization removed it, restore a consistent
    ENSB_<token> form. Otherwise return the normalized token or raw.
    """
    if geneid_norm:
        norm = str(geneid_norm)
        # if raw contained 'ENSB' (or case-insensitive) but norm lacks ENSB_ prefix, add it
        if geneid_raw and ('ENSB' in geneid_raw or 'ensb' in geneid_raw.lower()):
            if not norm.startswith('ENSB_'):
                return f"ENSB_{norm}"
        return norm
    if geneid_raw:
        # fallback: sanitize raw a bit
        return str(geneid_raw).strip().strip('"')
    return None

def parse_gff_file(path, gene_types=('CDS', 'gene')):
    """
    Parse a GFF file and return a dict contig -> ordered list of Feature for the given gene_types.
    Attributes parsed into a dict from the last column (key=value;key2=value2).
    Deduplicate features that have identical (start,end,strand) coordinates by selecting
    a single representative (prefer 'gene' feature type and records with ID/locus_tag/Name).
    """
    contigs = defaultdict(list)
    with open(path, 'r') as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attributes = parts[:9]
            if ftype not in gene_types:
                continue
            try:
                start_i = int(start)
                end_i = int(end)
            except ValueError:
                continue
            attrs = {}
            for kv in attributes.split(';'):
                if not kv:
                    continue
                if '=' in kv:
                    k, v = kv.split('=', 1)
                elif ' ' in kv:
                    k, v = kv.split(' ', 1)
                else:
                    k, v = kv, ''
                attrs[k.strip()] = v.strip().strip('"')
            # preserve feature type to guide deduplication later
            attrs['_type'] = ftype
            contigs[seqid].append(Feature(seqid, start_i, end_i, strand, attrs))
    # sort features on each contig by start coordinate (increasing)
    for ctg in list(contigs.keys()):
        contigs[ctg].sort(key=lambda f: (f.start, f.end))
        # deduplicate identical-coordinate features: choose best representative per (start,end,strand)
        best_map = {}
        for f in contigs[ctg]:
            key = (f.start, f.end, f.strand)
            if key not in best_map:
                best_map[key] = f
                continue
            # decide whether to replace existing representative with this one
            existing = best_map[key]
            def score(feat):
                s = 0
                t = feat.attrs.get('_type', '')
                # prefer 'gene' over 'CDS'
                if t == 'gene':
                    s += 4
                if t == 'CDS':
                    s += 1
                # prefer having locus_tag/ID/Name
                if feat.attrs.get('locus_tag'):
                    s += 2
                if feat.attrs.get('ID'):
                    s += 2
                if feat.attrs.get('Name'):
                    s += 1
                return s
            if score(f) > score(existing):
                best_map[key] = f
        # produce deduped, sorted list (preserve order by start)
        deduped = sorted(best_map.values(), key=lambda f: (f.start, f.end))
        contigs[ctg] = deduped
    return contigs

def parse_gene_presence_absence(gpa_path, family_id):
    """
    Parse a gene_presence_absence CSV-like file and:
     - build family_map: { family_id: { genome_name: [geneids, ...], ... }, ... }
     - build genome_to_geneids: { genome_name: [geneids_for_requested_family] } for the queried family_id
     - build geneid_to_family: { geneid: family_id } for all genes encountered in the GPA (useful for neighbor annotation)
    Heuristics: CSV header contains genome names (columns); the first column is treated as family id.
    Returns: family_map, genome_to_geneids, geneid_to_family
    """
    family_map = defaultdict(lambda: defaultdict(list))  # family -> genome -> [geneids]
    genome_to_geneids = defaultdict(list)  # for the requested family only
    geneid_to_family = {}  # geneid -> family_id (may be overwritten if same gene in multiple families)
    matched = False
    with open(gpa_path, newline='') as csvfile:
        reader = csv.reader(csvfile)
        header = next(reader)
        # Determine family column and genome columns by heuristic
        family_col = 0
        meta_end = 1
        for i, h in enumerate(header[:6]):
            lh = h.lower()
            if 'gene' in lh or 'cluster' in lh or 'group' in lh:
                family_col = i
                meta_end = i + 1
                break
        genome_col_indices = list(range(meta_end, len(header)))
        genome_names = [header[i] for i in genome_col_indices]

        for row in reader:
            if not row or len(row) <= family_col:
                continue
            fid = row[family_col].strip()
            if not fid:
                continue
            # for each genome column get gene ids (split on ';' or ',')
            for gcol_idx, gcol in enumerate(genome_col_indices):
                genome_name = header[gcol]
                if gcol >= len(row):
                    continue
                cell = row[gcol].strip()
                if not cell:
                    continue
                parts = [p.strip() for p in cell.replace(',', ';').split(';') if p.strip()]
                # store mapping for this family->genome (keep raw PIDs)
                for pid in parts:
                    npid = normalise_geneid_str(pid)
                    family_map[fid][genome_name].append(pid)  # keep raw PID in family_map
                    # record both raw and normalized forms pointing to this family (helps robust lookup)
                    if npid:
                        geneid_to_family[npid] = fid
                    geneid_to_family[pid] = fid
            # if this row matches the requested family_id, extract genome_to_geneids
            if fid == family_id:
                matched = True
                for gcol in genome_col_indices:
                    if gcol >= len(row):
                        continue
                    genome_name = header[gcol]
                    cell = row[gcol].strip()
                    if not cell:
                        continue
                    parts = [p.strip() for p in cell.replace(',', ';').split(';') if p.strip()]
                    for pid in parts:
                        # store raw PID for searching GFF attributes
                        genome_to_geneids[genome_name].append(pid)

    # If family_id not exact-match found, try substring matching in family column
    if not matched:
        with open(gpa_path, newline='') as csvfile:
            reader = csv.reader(csvfile)
            header = next(reader)
            for row in reader:
                if not row or len(row) <= family_col:
                    continue
                fid = row[family_col].strip()
                if family_id in fid:
                    matched = True
                    for gcol in genome_col_indices:
                        if gcol >= len(row):
                            continue
                        genome_name = header[gcol]
                        cell = row[gcol].strip()
                        if not cell:
                            continue
                        parts = [p.strip() for p in cell.replace(',', ';').split(';') if p.strip()]
                        for pid in parts:
                            # store raw PID for searching GFF attributes
                            genome_to_geneids[genome_name].append(pid)

    return family_map, genome_to_geneids, geneid_to_family

def attr_matches_geneid(attrs, geneid):
    """Heuristic checks whether a feature's attributes match a geneid from the GPA file."""
    if not geneid:
        return False
    candidates = set()
    # original forms
    candidates.add(geneid)
    # normalized form (help match ENSB:foo vs ENSB_foo etc.)
    try:
        candidates.add(normalise_geneid_str(geneid))
    except Exception:
        pass
    # split variants
    candidates.add(geneid.split('|')[-1])
    candidates.add(geneid.split(':')[-1])
    candidates.update([p for p in geneid.replace(';', ',').split(',') if p])
    # also add versionless forms (drop trailing .1 etc)
    for c in list(candidates):
        if '.' in c:
            candidates.add(c.split('.')[0])
    # prepare normalized candidates set
    norm_candidates = set()
    for c in list(candidates):
        if c:
            norm_candidates.add(c.strip())
            try:
                nc = normalise_geneid_str(c)
                if nc:
                    norm_candidates.add(nc)
            except Exception:
                pass

    # check attributes for direct, substring or normalized matches
    for key in ('ID', 'locus_tag', 'Name', 'gene', 'gene_id'):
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
    # check any attribute value (normalized too)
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

def resolve_family_for_nid(nid, geneid_to_family, family_map=None, genome=None):
    """
    Robustly resolve a neighbor representative id (nid) to a family id:
      - exact match in geneid_to_family
      - try stripping common prefixes/suffixes or version suffixes (e.g., remove .1)
      - substring/end-with heuristics
      - if family_map and genome provided, try to find a family that lists nid in that genome
    Returns family_id or None.
    """
    if not nid:
        return None
    # direct exact match
    if nid in geneid_to_family:
        return geneid_to_family[nid]
    # try versionless
    if '.' in nid:
        base = nid.split('.')[0]
        if base in geneid_to_family:
            return geneid_to_family[base]
    # try parts separated by common separators
    for part in [p for p in nid.replace('|', ',').replace(':', ',').split(',') if p]:
        part = part.strip()
        if part in geneid_to_family:
            return geneid_to_family[part]
        if '.' in part:
            if part.split('.')[0] in geneid_to_family:
                return geneid_to_family[part.split('.')[0]]
    # substring heuristics
    for gid, fam in geneid_to_family.items():
        if gid.endswith(nid) or nid.endswith(gid) or nid in gid or gid in nid:
            return fam
    # if family_map and genome provided, check per-genome lists
    if family_map and genome:
        for fam, gmap in family_map.items():
            ggenes = gmap.get(genome, [])
            for g in ggenes:
                if g == nid or g.endswith(nid) or nid.endswith(g) or nid in g or g in nid:
                    return fam
    return None

def normalize_genome_name(name):
    """
    Normalize genome name inferred from GPA or GFF filename for matching.
    - strip common suffixes/prefixes, file extensions, whitespace
    - lower-case for comparison (but keep original casing elsewhere)
    Useful to improve matching when GFF basenames and GPA genome headers differ by minor tokens.
    """
    if not name:
        return name
    n = name.strip()
    # remove common file extensions
    if n.lower().endswith('.gff') or n.lower().endswith('.gff3') or n.lower().endswith('.gbk') or n.lower().endswith('.gbff'):
        n = os.path.splitext(n)[0]
    # remove common pipeline suffixes
    for suf in ['.sorted', '_final', '-final', '.contigs']:
        if n.endswith(suf):
            n = n[:-len(suf)]
    # collapse spaces and replace problematic chars
    n = n.replace(' ', '_').replace('/', '_').replace('\\', '_')
    return n.lower()

def _cache_key_for_file(path):
    """Stable cache key for a file path+mtime to detect changes."""
    try:
        st = os.stat(path)
        return f"{os.path.basename(path)}::{int(st.st_mtime)}::{st.st_size}"
    except Exception:
        return os.path.basename(path)

def cached_parse_gff(path, cache_dir=None, gene_types=('CDS', 'gene')):
    """
    Parse GFF with optional simple file-based caching (pickle).
    - If cache_dir provided, store/load a pickle keyed by basename+mtime+feature-types.
    - Returns contigs dict similar to parse_gff_file.
    Note: cache is optimistic; invalidation uses file mtime+size and requested feature types.
    """
    if not cache_dir:
        return parse_gff_file(path, gene_types=gene_types)
    try:
        os.makedirs(cache_dir, exist_ok=True)
    except Exception:
        cache_dir = None
        return parse_gff_file(path, gene_types=gene_types)
    # include feature types in cache key so different selections don't collide
    key_src = _cache_key_for_file(path) + "::" + ",".join(sorted([str(x) for x in gene_types]))
    key = hashlib.sha1(key_src.encode()).hexdigest()
    cache_path = os.path.join(cache_dir, f"{key}.pkl")
    if os.path.exists(cache_path):
        try:
            with open(cache_path, 'rb') as cf:
                return pickle.load(cf)
        except Exception:
            # cache corrupted -> fall through to reparsing
            pass
    contigs = parse_gff_file(path, gene_types=gene_types)
    try:
        with open(cache_path, 'wb') as cf:
            pickle.dump(contigs, cf)
    except Exception:
        pass
    return contigs

def find_neighborhoods(gff_dir, genome_to_geneids, geneid_to_family, neigh_size=3, gff_suffixes=('.gff', '.gff3'), family_map=None, cache_dir=None, threads=1, gene_types=('CDS', 'gene')):
    """
    For each genome key present in genome_to_geneids:
      - find the best matching GFF file in gff_dir (exact basename match preferred, then substring matches)
      - parse that GFF (using the provided gene_types)
      - for each gene id reported for that genome, find matching feature(s) and extract neighborhood
    Returns:
      records: list of dicts for each genome occurrence with neighbor info (one record per focal locus)
      offsets_map: dict offset -> list of neighbor family ids observed (for conservation)
      genome_to_gff: dict genome_key -> matched_gff_path or None
    """
    records = []
    offsets_map = defaultdict(list)  # offset -> list of neighbor family ids (including None)
    genome_to_gff = {}  # genome -> matched gff path (or None)

    # collect available GFF paths
    available_gffs = []
    if not gff_dir or not os.path.isdir(gff_dir):
        logging.warning("GFF directory '%s' missing or not a directory; no GFFs will be scanned.", gff_dir)
    else:
        for s in gff_suffixes:
            available_gffs.extend(sorted(glob.glob(os.path.join(gff_dir, f"*{s}"))))
        if not available_gffs:
            for s in ('.GFF', '.GFF3'):
                available_gffs.extend(sorted(glob.glob(os.path.join(gff_dir, f"*{s}"))))
    logging.debug("Found %d GFF candidates in %s", len(available_gffs), gff_dir)

    # index basenames for faster lookup (store normalized keys too)
    gff_basename_map = {}
    for p in available_gffs:
        base = os.path.splitext(os.path.basename(p))[0]
        gff_basename_map[base] = p
        try:
            gff_basename_map[normalize_genome_name(base)] = p  # normalized key for fuzzy matching
        except Exception:
            pass

    # Prepare a small cache of parsed contigs, potentially parallel
    parsed_cache = {}
    def get_parsed(path):
        if path in parsed_cache:
            return parsed_cache[path]
        contigs = cached_parse_gff(path, cache_dir=cache_dir, gene_types=gene_types) if cache_dir else parse_gff_file(path, gene_types=gene_types)
        parsed_cache[path] = contigs
        return contigs

    if threads and threads > 1:
        with ThreadPoolExecutor(max_workers=min(threads, max(1, len(available_gffs)))) as ex:
            futures = {ex.submit(get_parsed, p): p for p in available_gffs}
            for fut in futures:
                try:
                    fut.result()
                except Exception:
                    pass

    for genome_key, geneids in genome_to_geneids.items():
        logging.debug("Processing genome key: %s (has %d geneids)", genome_key, len(geneids) if geneids else 0)
        if not geneids:
            genome_to_gff[genome_key] = None
            continue
        # find best matching GFF file for this genome_key
        matched_gff = None

        # attempts: direct key, normalized key, basename matches, substring matches
        try_keys = [genome_key]
        try:
            try_keys.append(normalize_genome_name(genome_key))
            try_keys.append(os.path.splitext(os.path.basename(genome_key))[0])
            try_keys.append(normalize_genome_name(os.path.splitext(os.path.basename(genome_key))[0]))
        except Exception:
            pass
        for tk in try_keys:
            if not tk:
                continue
            if tk in gff_basename_map:
                matched_gff = gff_basename_map[tk]
                logging.debug("Matched GFF by direct/normalized key: genome=%s key=%s path=%s", genome_key, tk, matched_gff)
                break

        if matched_gff is None:
            # try substring matching (prefer longest match)
            candidates = []
            for base, path in gff_basename_map.items():
                if not base:
                    continue
                if genome_key in base or base in genome_key:
                    candidates.append((len(base), path))
            if candidates:
                candidates.sort(reverse=True)
                matched_gff = candidates[0][1]
                logging.debug("Matched GFF by substring for genome=%s -> %s", genome_key, matched_gff)
            else:
                # fallback: look for genome_key as part of filename
                for path in available_gffs:
                    b = os.path.basename(path)
                    if genome_key in b or b in genome_key:
                        matched_gff = path
                        logging.debug("Matched GFF by filename substring fallback for genome=%s -> %s", genome_key, matched_gff)
                        break

        if matched_gff is None:
            genome_to_gff[genome_key] = None
            logging.info("No GFF matched for genome '%s' (checked %d files)", genome_key, len(available_gffs))
            continue

        genome_to_gff[genome_key] = matched_gff
        contigs = get_parsed(matched_gff)
        if not contigs:
            logging.debug("Parsed GFF %s produced no contigs/features (maybe no requested feature types)", matched_gff)
            continue

        # log per-contig counts (helpful to detect empty feature lists)
        for ctg, feats in contigs.items():
            logging.debug("GFF %s: contig=%s feature_count=%d", matched_gff, ctg, len(feats))

        # For each geneid reported in GPA for this genome, search across contigs for matches
        for geneid in geneids:
            found_any = False
            logging.debug("Searching for geneid '%s' in parsed contigs for genome '%s'", geneid, genome_key)
            for contig, feats in contigs.items():
                if not feats:
                    continue
                # precompute idsets for fallback substring search
                feat_id_sets = []
                for f in feats:
                    ids = set()
                    for k in ('ID', 'locus_tag', 'Name', 'gene', 'gene_id'):
                        if k in f.attrs and f.attrs[k]:
                            ids.add(f.attrs[k])
                    for v in f.attrs.values():
                        if v:
                            ids.add(v)
                    feat_id_sets.append(ids)

                # find matching feature indices in this contig
                found_indexes = []
                for idx, f in enumerate(feats):
                    if attr_matches_geneid(f.attrs, geneid):
                        found_indexes.append(idx)
                # fallback: substring search in id sets
                if not found_indexes:
                    for idx, idset in enumerate(feat_id_sets):
                        for val in idset:
                            if val and geneid in val:
                                found_indexes.append(idx)
                                break

                logging.debug("geneid=%s contig=%s found_indexes=%s", geneid, contig, found_indexes)

                # for every matched index produce a record (handles paralogs/multiple loci)
                for idx in found_indexes:
                    found_any = True
                    focal = feats[idx]
                    focal_len = abs(focal.end - focal.start) + 1 if focal.start is not None and focal.end is not None else None
                    rec = {
                        'genome': genome_key,
                        'gff_file': matched_gff,
                        'contig': contig,
                        'focal_geneid': geneid,
                        'focal_family': geneid_to_family.get(geneid),
                        'focal_index': idx,
                        'focal_length': focal_len,
                        'neighbors': {}
                    }
                    # collect neighbors
                    for offset in range(-neigh_size, neigh_size + 1):
                        if offset == 0:
                            continue
                        nb_idx = idx + offset
                        if 0 <= nb_idx < len(feats):
                            nb = feats[nb_idx]
                            # choose representative id for neighbor (prefer locus_tag/ID/Name)
                            nid_raw = None
                            for key in ('locus_tag', 'ID', 'Name', 'gene'):
                                if nb.attrs.get(key):
                                    nid_raw = nb.attrs.get(key)
                                    break
                            if nid_raw is None:
                                nid_raw = next((v for v in nb.attrs.values() if v), None)
                            nb_len = abs(nb.end - nb.start) + 1 if nb.start is not None and nb.end is not None else None
                            # keep both raw and normalized forms
                            nid_norm = normalise_geneid_str(nid_raw) if nid_raw else None
                            # resolve neighbor family robustly using normalized then raw
                            nb_family = resolve_family_for_nid(nid_norm, geneid_to_family, family_map=family_map, genome=genome_key)
                            if nb_family is None and nid_raw and nid_raw != nid_norm:
                                nb_family = resolve_family_for_nid(nid_raw, geneid_to_family, family_map=family_map, genome=genome_key)
                            # record both forms; offsets_map stores the family observed (may be None)
                            rec['neighbors'][offset] = {'geneid': nid_norm, 'geneid_raw': nid_raw, 'family': nb_family, 'length': nb_len, 'start': nb.start, 'end': nb.end, 'strand': nb.strand}
                            offsets_map[offset].append(nb_family)
                            logging.debug("NEIGHBOR_COLLECTED genome=%s focal=%s focal_idx=%s offset=%s nid_raw=%s nid_norm=%s family=%s coords=%s-%s(%s)", genome_key, geneid, idx, offset, str(nid_raw), str(nid_norm), str(nb_family), str(nb.start), str(nb.end), str(nb.strand))
                        else:
                            rec['neighbors'][offset] = {'geneid': None, 'geneid_raw': None, 'family': None, 'length': None, 'start': None, 'end': None, 'strand': None}
                            offsets_map[offset].append(None)
                    records.append(rec)
            # if geneid not found in any contig, create a missing record to indicate presence in GPA but absent in GFF
            if not found_any:
                logging.debug("No feature match in GFF for geneid=%s genome=%s (will record missing focal)", geneid, genome_key)
                rec = {
                    'genome': genome_key,
                    'gff_file': matched_gff,
                    'contig': None,
                    'focal_geneid': geneid,
                    'focal_family': geneid_to_family.get(geneid),
                    'focal_index': None,
                    'focal_length': None,
                    'neighbors': {}
                }
                for offset in range(-neigh_size, neigh_size + 1):
                    if offset == 0:
                        continue
                    rec['neighbors'][offset] = {'geneid': None, 'family': None, 'length': None, 'start': None, 'end': None, 'strand': None}
                    offsets_map[offset].append(None)
                records.append(rec)

    return records, offsets_map, genome_to_gff

def summarize_conservation(offsets_map, consensus_threshold=0.8):
    """
    Given offsets_map offset->list of neighbor family ids (including None), return a dict offset->(status, example, fraction)
    status: 'conserved' if a single family covers >= consensus_threshold of non-missing observations,
            'variable' if multiple families observed or consensus below threshold,
            'missing' if all None
    example: representative family id or None
    fraction: fraction (0..1) of non-missing observations covered by representative (or 0)
    """
    summary = {}
    for offset, famlist in offsets_map.items():
        counts = Counter(famlist)
        non_none = {k: v for k, v in counts.items() if k is not None}
        total_non_missing = sum(non_none.values())
        if total_non_missing == 0:
            summary[offset] = ('missing', None, 0.0)
            continue
        if len(non_none) == 1:
            fam = next(iter(non_none.keys()))
            frac = non_none[fam] / total_non_missing if total_non_missing else 0.0
            status = 'conserved' if frac >= consensus_threshold else 'variable'
            summary[offset] = (status, fam, frac)
        else:
            top, topcnt = Counter(non_none).most_common(1)[0]
            frac = topcnt / total_non_missing if total_non_missing else 0.0
            status = 'conserved' if frac >= consensus_threshold else 'variable'
            summary[offset] = (status, top, frac)
    return summary

def detailed_offset_stats(offsets_map):
    """
    Build per-offset detailed statistics:
      - counts: Counter of observed family ids (None allowed)
      - total: number of observations
      - missing: number of None
      - non_none_counts: dict of non-None family counts
      - consensus: most common non-None family (or None)
      - consensus_count: count of consensus
      - status: 'conserved'/'variable'/'missing'
    """
    stats = {}
    for off, famlist in offsets_map.items():
        counts = Counter(famlist)
        total = len(famlist)
        missing = counts.get(None, 0)
        non_none = {k: v for k, v in counts.items() if k is not None}
        if len(non_none) == 0:
            status = 'missing'
            consensus = None
            consensus_count = 0
        elif len(non_none) == 1:
            consensus = next(iter(non_none.keys()))
            consensus_count = non_none[consensus]
            status = 'conserved'
        else:
            consensus, consensus_count = Counter(non_none).most_common(1)[0]
            status = 'variable'
        stats[off] = {
            'counts': counts,
            'total': total,
            'missing': missing,
            'non_none_counts': non_none,
            'consensus': consensus,
            'consensus_count': consensus_count,
            'status': status
        }
    return stats

def make_heatmap(records, offsets, outdir, fname_base):
    """
    Create a heatmap where rows = occurrences (genome|index), columns = offsets,
    cell values are family IDs mapped to discrete colors. Saves PNG and PDF.
    """
    if plt is None or np is None:
        return False
    # build matrix of family ids
    fam_set = set()
    rows = []
    row_labels = []
    for r in records:
        row = []
        row_labels.append(f"{r['genome']}|{r.get('focal_index')}")
        for off in offsets:
            fam = r['neighbors'].get(off, {}).get('family')
            row.append(fam)
            if fam is not None:
                fam_set.add(fam)
        rows.append(row)
    # include None as a category
    fam_list = sorted([f for f in fam_set if f is not None])
    fam_list = [None] + fam_list
    fam_to_int = {f: i for i, f in enumerate(fam_list)}
    mat = np.array([[fam_to_int.get(c, 0) for c in row] for row in rows], dtype=int)

    # colors: use tab20 or fallback to viridis mapped discretely
    ncats = len(fam_list)
    cmap = plt.get_cmap('tab20', ncats) if ncats <= 20 else plt.get_cmap('tab20')
    fig, ax = plt.subplots(figsize=(max(6, 0.4 * len(row_labels)), max(3, 0.6 * len(offsets))))
    im = ax.imshow(mat, aspect='auto', cmap=cmap, interpolation='nearest')
    ax.set_yticks(range(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=6)
    ax.set_xticks(range(len(offsets)))
    ax.set_xticklabels([str(o) for o in offsets], rotation=45)
    ax.set_xlabel('offset')
    ax.set_ylabel('occurrence (genome|index)')
    # legend mapping colors to family
    handles = []
    for fam, i in fam_to_int.items():
        color = cmap(i % cmap.N)
        label = 'MISSING' if fam is None else fam
        handles.append(plt.Line2D([0], [0], marker='s', color='w', markerfacecolor=color, markersize=6, label=label))
    ax.legend(handles=handles, bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=6)
    fig.tight_layout()
    png = os.path.join(outdir, f"{fname_base}_heatmap.png")
    pdf = os.path.join(outdir, f"{fname_base}_heatmap.pdf")
    fig.savefig(png, dpi=200)
    fig.savefig(pdf)
    plt.close(fig)
    return True

def make_barplots(stats, outdir, fname_base):
    """
    Create per-offset barplots (PNG) of family counts and a stacked bar overview across offsets.
    """
    if plt is None:
        return False
    # per-offset plots
    for off in sorted(stats.keys()):
        s = stats[off]
        counts = s['counts']
        items = sorted(counts.items(), key=lambda x: -x[1])
        labels = [str(k) if k is not None else 'MISSING' for k, _ in items]
        vals = [v for _, v in items]
        fig, ax = plt.subplots(figsize=(6, 3))
        ax.bar(range(len(vals)), vals, color=plt.cm.tab20.colors[:len(vals)])
        ax.set_xticks(range(len(vals)))
        ax.set_xticklabels(labels, rotation=45, fontsize=8)
        ax.set_ylabel('count')
        ax.set_title(f'Offset {off} family distribution')
        fig.tight_layout()
        png = os.path.join(outdir, f"{fname_base}_offset_{off}_bar.png")
        fig.savefig(png, dpi=150)
        plt.close(fig)
    # stacked bar overview across offsets
    # collect all families (excluding None) to have consistent stacking
    fams = set()
    for s in stats.values():
        fams.update([k for k in s['non_none_counts'].keys()])
    fams = sorted(fams)
    offsets = sorted(stats.keys())
    if fams:
        counts_matrix = []
        for fam in fams:
            counts_matrix.append([stats[off]['non_none_counts'].get(fam, 0) for off in offsets])
        counts_matrix = np.array(counts_matrix)
        fig, ax = plt.subplots(figsize=(max(6, 0.6 * len(offsets)), 4))
        bottom = np.zeros(len(offsets), dtype=int)
        for i, fam in enumerate(fams):
            ax.bar(range(len(offsets)), counts_matrix[i], bottom=bottom, label=fam)
            bottom += counts_matrix[i]
        # include missing as an overlay (dashed top)
        missing_vals = [stats[off]['missing'] for off in offsets]
        ax.bar(range(len(offsets)), missing_vals, bottom=bottom, color='lightgrey', label='MISSING')
        ax.set_xticks(range(len(offsets)))
        ax.set_xticklabels([str(o) for o in offsets], rotation=45)
        ax.set_ylabel('count')
        ax.set_title('Stacked family distribution across offsets')
        ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=6)
        fig.tight_layout()
        png = os.path.join(outdir, f"{fname_base}_stacked_offsets.png")
        fig.savefig(png, dpi=200)
        plt.close(fig)
    return True

def write_debug_neighbors(outdir, family_id, records):
    """
    Write a TSV with one row per neighbor occurrence (focal occurrence x offset) containing:
    genome, focal_index, focal_geneid, offset, geneid_raw, geneid_norm, family, start, end, strand
    This is a verbatim dump suitable for debugging mismatches between raw attributes and normalized forms.
    """
    dbg_path = os.path.join(outdir, f"{family_id}_debug_neighbors.tsv")
    with open(dbg_path, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        writer.writerow(['genome', 'focal_index', 'focal_geneid', 'offset', 'geneid_raw', 'geneid_norm', 'family', 'start', 'end', 'strand'])
        for r in records:
            focal_idx = r.get('focal_index')
            for off, nb in sorted(r.get('neighbors', {}).items(), key=lambda x: int(x[0]) if isinstance(x[0], int) or (isinstance(x[0], str) and x[0].lstrip('-').isdigit()) else 0):
                if not isinstance(nb, dict):
                    continue
                writer.writerow([r.get('genome'), focal_idx, r.get('focal_geneid'), off, nb.get('geneid_raw'), nb.get('geneid'), nb.get('family'), nb.get('start'), nb.get('end'), nb.get('strand')])
    logging.info("Wrote debug neighbor dump to: %s", dbg_path)

def write_outputs(records, summary_map, offsets_map, outdir, family_id, genome_to_gff=None, write_json=False, write_bed=False, provenance_info=None, consensus_threshold=0.8, plot_level='summary', write_debug=False):
    os.makedirs(outdir, exist_ok=True)
    csv_out = os.path.join(outdir, f"{family_id}_neighborhoods.csv")
    txt_out = os.path.join(outdir, f"{family_id}_neighborhoods_summary.txt")

    # determine offsets deterministically: prefer offsets_map keys (covers all observations),
    # but also include any offsets present in records (robustness)
    seen = set()
    for k in offsets_map.keys():
        try:
            seen.add(int(k))
        except Exception:
            pass
    for r in records:
        for k in r.get('neighbors', {}).keys():
            try:
                seen.add(int(k))
            except Exception:
                pass
    offsets = sorted([o for o in seen if int(o) != 0])

    header = ['genome', 'gff_file', 'contig', 'focal_geneid', 'focal_family', 'focal_index', 'focal_length']
    for off in offsets:
        header.append(f"nbr_{off}_geneid")
        header.append(f"nbr_{off}_length")
        header.append(f"nbr_{off}_family")
        header.append(f"nbr_{off}_coord")
    with open(csv_out, 'w', newline='') as csvfh:
        writer = csv.writer(csvfh)
        writer.writerow(header)
        for r in records:
            row = [r['genome'], r['gff_file'], r['contig'], r['focal_geneid'], r.get('focal_family'), r.get('focal_index'), r.get('focal_length')]
            # collect seen coords & geneids to detect suspicious duplicates
            coords_seen = {}
            geneids_seen = {}
            for off in offsets:
                nb = r['neighbors'].get(off)
                if nb is None:
                    # try string key fallback
                    nb = r['neighbors'].get(str(off), {})
                # pick a consistent display id (prefer normalized, restore ENSB_ prefix when raw suggested ENSB)
                gid = display_geneid_from_pair(nb.get('geneid'), nb.get('geneid_raw'))
                length = nb.get('length')
                fam = nb.get('family')
                coord = ''
                if nb.get('start') is not None:
                    coord = f"{nb.get('start')}-{nb.get('end')}({nb.get('strand')})"
                row.extend([gid, length, fam, coord])

                # debugging checks: duplicate coordinates across different offsets
                if coord:
                    coords_seen.setdefault(coord, []).append(off)
                if gid:
                    geneids_seen.setdefault(gid, []).append(off)
            # after building row, warn if same coords used for multiple offsets or same geneid used for multiple offsets
            for coord, offs in coords_seen.items():
                if len(offs) > 1:
                    logging.warning("SUSPECT: genome=%s focal=%s same_coords=%s reported at offsets=%s (family=%s)", r.get('genome'), r.get('focal_geneid'), coord, offs, r.get('focal_family'))
            for gid, offs in geneids_seen.items():
                if len(offs) > 1:
                    logging.debug("Note: genome=%s focal=%s same_geneid=%s present at offsets=%s", r.get('genome'), r.get('focal_geneid'), gid, offs)
            writer.writerow(row)

    # optionally write debug TSV with raw info to inspect normalization/resolution issues
    if write_debug:
        try:
            write_debug_neighbors(outdir, family_id, records)
        except Exception:
            logging.exception("Failed to write debug neighbor dump.")

    # compute detailed statistics
    stats = detailed_offset_stats(offsets_map)

    with open(txt_out, 'w') as tx:
        tx.write(f"Neighborhood summary for family: {family_id}\n")
        tx.write(f"Total occurrences (genome x loci): {len(records)}\n\n")
        tx.write("Offset\tStatus\tRepresentative_family\tRepresentative_fraction\tRepresentative_count\tTotal_obs\tMissing\n")
        for off in sorted(stats.keys()):
            s = stats[off]
            # derive fraction from summary_map if available
            sm = summary_map.get(off, (s['status'], s['consensus'], 0.0)) if isinstance(summary_map.get(off, None), tuple) else (s['status'], s['consensus'], 0.0)
            status, repfam, frac = sm
            tx.write(f"{off}\t{status}\t{repfam}\t{frac:.2f}\t{s['consensus_count']}\t{s['total']}\t{s['missing']}\n")
        tx.write("\nDetailed distributions per offset (family:count (pct))\n")
        for off in sorted(stats.keys()):
            s = stats[off]
            tx.write(f"\nOffset {off}:\n")
            items = sorted(s['counts'].items(), key=lambda x: -x[1])
            for fam, cnt in items:
                pct = (100.0 * cnt / s['total']) if s['total'] else 0.0
                lab = 'MISSING' if fam is None else fam
                tx.write(f"  {lab}: {cnt} ({pct:.1f}%)\n")
            agree = s['consensus_count']
            disagree = s['total'] - s['missing'] - agree
            tx.write(f"  Agreements on consensus: {agree}\n")
            tx.write(f"  Disagreements (other families observed): {disagree}\n")

    # write GFF match summary if available
    if genome_to_gff is not None:
        matches_out = os.path.join(outdir, f"{family_id}_gff_matches.txt")
        with open(matches_out, 'w') as mfh:
            mfh.write("genome\tmatched_gff\n")
            for g, p in sorted(genome_to_gff.items()):
                mfh.write(f"{g}\t{p if p else 'MISSING'}\n")
        logging.info(f"Wrote GFF match summary to: {matches_out}")

    # optional BED output listing neighbor features
    if write_bed:
        bed_out = os.path.join(outdir, f"{family_id}_neighborhoods.bed")
        with open(bed_out, 'w') as bedf:
            for r in records:
                contig = r.get('contig')
                for off in offsets:
                    nb = r['neighbors'].get(off, {})
                    if contig and nb.get('start') is not None and nb.get('end') is not None:
                        chrom = contig
                        start = max(0, int(nb['start']) - 1)
                        end = int(nb['end'])
                        name = f"{family_id}|{r['genome']}|{r.get('focal_geneid') or 'NA'}|off{off}|{nb.get('family') or 'NA'}|{nb.get('geneid') or 'NA'}"
                        strand = nb.get('strand') or '.'
                        bedf.write(f"{chrom}\t{start}\t{end}\t{name}\t.\t{strand}\n")
        logging.info(f"Wrote BED of neighbors to: {bed_out}")

    # visualizations (best-effort) - respect plot_level (still best-effort)
    plotted = False
    if plt is not None and plot_level != 'none':
        try:
            made = make_heatmap(records, offsets, outdir, f"{family_id}_neighborhood")
            made2 = make_barplots(stats, outdir, f"{family_id}_neighborhood")
            plotted = bool(made or made2)
        except Exception:
            plotted = False
    if plotted:
        logging.info(f"Wrote visualizations to: {outdir}")
    else:
        if plt is None or plot_level == 'none':
            logging.debug("matplotlib not available or plotting disabled; skipping visualizations.")

    logging.info(f"Wrote neighborhoods CSV to: {csv_out}")
    logging.info(f"Wrote summary TXT to: {txt_out}")

    # JSON output when requested
    if write_json:
        try:
            json_out = os.path.join(outdir, f"{family_id}_neighborhoods.json")
            with open(json_out, 'w') as jf:
                json.dump({'records': records, 'stats': stats, 'summary': summary_map}, jf, default=str, indent=2)
            logging.info(f"Wrote JSON output to: {json_out}")
        except Exception:
            logging.exception("Failed to write JSON output.")

    # provenance info: write input parameters and timestamp
    if provenance_info is None:
        provenance_info = {}
    provenance_info.setdefault('generated_at', datetime.utcnow().isoformat() + "Z")
    prov_out = os.path.join(outdir, f"{family_id}_provenance.json")
    try:
        with open(prov_out, 'w') as pf:
            json.dump(provenance_info, pf, indent=2, default=str)
        logging.info(f"Wrote provenance JSON to: {prov_out}")
    except Exception:
        logging.exception("Failed to write provenance JSON.")

def main():
    parser = argparse.ArgumentParser(prog="WMG", description="Report gene neighborhood for a specified gene family from GFFs and gene_presence_absence.csv")
    parser.add_argument("-gff_dir", required=True, help="Directory containing GFF/GFF3 files (one per genome).")
    parser.add_argument("-gpa", required=True, help="Gene presence/absence CSV (Panaroo/Roary/PyamilySeq style).")
    parser.add_argument("-family", required=True, help="Family identifier ('group_7604' in the GPA CSV) to inspect.")
    parser.add_argument("-outdir", required=True, help="Output directory for results.")
    parser.add_argument("-neigh", type=int, default=3, help="Number of neighbors upstream/downstream to report (default=3).")
    parser.add_argument("-format", choices=['panaroo', 'roary', 'pyamilyseq', 'generic'], default='generic', help="Input GPA format hint (future use).")
    parser.add_argument("-verbose", action='store_true', help="Verbose logging.")
    # suggested new CLI options (safe, opt-in)
    parser.add_argument("--cache-gffs", help="Directory to cache parsed GFF pickles (optional).", default=None)
    parser.add_argument("--threads", type=int, help="Number of threads for IO-bound GFF parsing (optional).", default=1)
    parser.add_argument("--json", action='store_true', help="Also write machine-readable JSON output (records + stats).")
    parser.add_argument("--consensus-threshold", type=float, default=0.8, help="Fraction threshold for calling strong consensus (default 0.8).")
    parser.add_argument("--plot-level", choices=['none', 'summary', 'detailed'], default='summary', help="Visualization verbosity.")
    parser.add_argument("--bed", action='store_true', help="Write BED file of neighbor features.")
    parser.add_argument("--debug", action='store_true', help="Enable debug output (neighbor details TSV).")
    parser.add_argument("--feature-types", default="CDS,gene", help="Comma-separated list of GFF feature types to consider when searching (default: 'CDS,gene').")
    args = parser.parse_args()

    # setup logging
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO, format='%(levelname)s: %(message)s')
    logging.info("Starting WMG neighborhood analysis")

    # parse requested feature types into a tuple
    feature_types = tuple([s.strip() for s in args.feature_types.split(',') if s.strip()])
    logging.debug("Using feature types for GFF parsing: %s", feature_types)

    logging.info("Parsing gene presence/absence file...")
    family_map, genome_to_geneids, geneid_to_family = parse_gene_presence_absence(args.gpa, args.family)
    logging.debug(f"Found family entries for {len(family_map)} families in GPA (requested family entries in {len(genome_to_geneids)} genomes).")
    if not genome_to_geneids:
        logging.error(f"No matches for family '{args.family}' in {args.gpa}. Exiting.")
        return

    logging.info("Scanning GFF directory and extracting neighborhoods...")
    records, offsets_map, genome_to_gff = find_neighborhoods(
        args.gff_dir,
        genome_to_geneids,
        geneid_to_family,
        neigh_size=args.neigh,
        family_map=family_map,
        cache_dir=args.cache_gffs,
        threads=args.threads,
        gene_types=feature_types
    )
    logging.info(f"Found {len(records)} neighborhood occurrences across GFFs.")

    # add feature_types to provenance
    summary_map = summarize_conservation(offsets_map, consensus_threshold=args.consensus_threshold)
    prov = {
        'gff_dir': args.gff_dir,
        'gpa': args.gpa,
        'family': args.family,
        'neigh': args.neigh,
        'cache_gffs': args.cache_gffs,
        'threads': args.threads,
        'feature_types': list(feature_types),
        'cmdline': ' '.join(sys.argv)
    }
    write_outputs(records, summary_map, offsets_map, args.outdir, args.family, genome_to_gff=genome_to_gff, write_json=args.json, write_bed=args.bed, provenance_info=prov, consensus_threshold=args.consensus_threshold, plot_level=args.plot_level, write_debug=args.debug)

if __name__ == "__main__":
    main()
