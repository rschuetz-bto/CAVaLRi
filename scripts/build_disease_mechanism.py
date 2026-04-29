#!/usr/bin/env python3
"""
build_disease_mechanism.py
--------------------------
Build data/disease_mechanism.tsv from a ClinVar VCF.

Strategy
--------
For every variant annotated as Pathogenic or Likely_pathogenic in ClinVar,
extract:
  • The gene (GENEINFO INFO field  →  "symbol:ncbi_gene_id")
  • The molecular consequence (MC INFO field  →  SO term descriptions)

Aggregate per gene: count how many P/LP variants fall into each functional
category (LOF, MISSENSE, INFRAME, SPLICE).  Assign mechanism using the
dominant category:

  ≥ LOF_FRAC   of variants are LOF  →  LOF
  ≥ MISS_FRAC  are missense         →  MISSENSE
  ≥ MISS_FRAC  are GOF-type (missense + inframe) →  GOF
  otherwise                         →  ANY

Minimum P/LP variants required: MIN_EVIDENCE (default 3)

Usage
-----
python scripts/build_disease_mechanism.py \\
    --clinvar /Users/rschuetz/Downloads/clinvar.vcf.gz \\
    --out     data/disease_mechanism.tsv

Or to run from the CAVaLRi root with defaults:
python scripts/build_disease_mechanism.py
"""

import argparse
import gzip
import os
import re
import sys
from collections import defaultdict

# --------------------------------------------------------------------------- #
#  Configuration                                                                #
# --------------------------------------------------------------------------- #

# Fraction of P/LP variants that must be a given type to trigger that label
LOF_FRAC  = 0.70   # gene is assigned LOF  if ≥70 % of P/LP variants are LOF
MISS_FRAC = 0.70   # gene is assigned MISSENSE if ≥70 % are missense-only
GOF_FRAC  = 0.70   # gene is assigned GOF if ≥70 % are missense+inframe (no LOF)

# Minimum number of P/LP variants required to assign a non-ANY mechanism
MIN_EVIDENCE = 3

# ClinVar significance strings considered pathogenic
PATHOGENIC_SIGS = {
    'pathogenic',
    'likely_pathogenic',
    'pathogenic/likely_pathogenic',
    'pathogenic,_low_penetrance',
    'pathogenic/likely_pathogenic,_low_penetrance',
}

# Map ClinVar MC SO term descriptions → internal category
# Full list: https://www.ncbi.nlm.nih.gov/clinvar/docs/variation_report/
SO_TO_CATEGORY = {
    # LOF
    'frameshift_variant':             'LOF',
    'frameshift':                     'LOF',
    'stop_gained':                    'LOF',
    'nonsense':                       'LOF',
    'start_lost':                     'LOF',
    'splice_donor_variant':           'LOF',
    'splice_acceptor_variant':        'LOF',
    'splice_donor_5th_base_variant':  'LOF',
    'splice_region_variant':          'SPLICE',
    'exon_loss_variant':              'LOF',
    'transcript_ablation':            'LOF',
    'gene_fusion':                    'LOF',
    # Missense
    'missense_variant':               'MISSENSE',
    # Inframe
    'inframe_insertion':              'INFRAME',
    'inframe_deletion':               'INFRAME',
    'protein_altering_variant':       'INFRAME',
    # Splice (non-essential)
    'intron_variant':                 'SPLICE',
    # Other / non-coding / synonymous
    'synonymous_variant':             'OTHER',
    'stop_retained_variant':          'OTHER',
    '3_prime_utr_variant':            'OTHER',
    '5_prime_utr_variant':            'OTHER',
    'non_coding_transcript_variant':  'OTHER',
    'regulatory_region_variant':      'OTHER',
    'genic_downstream_transcript_variant': 'OTHER',
    'genic_upstream_transcript_variant':   'OTHER',
}


# --------------------------------------------------------------------------- #
#  Parsing helpers                                                              #
# --------------------------------------------------------------------------- #

def parse_info(info_str: str) -> dict:
    """Parse a VCF INFO string into a dict (handles flags and key=value)."""
    d = {}
    for field in info_str.split(';'):
        if '=' in field:
            k, v = field.split('=', 1)
            d[k] = v
        else:
            d[field] = True
    return d


def is_pathogenic(clnsig: str) -> bool:
    """Return True if any component of CLNSIG is pathogenic/likely-pathogenic."""
    for part in re.split(r'[,|/]', clnsig):
        if part.strip().lower().replace(' ', '_') in PATHOGENIC_SIGS:
            return True
    return False


def parse_geneinfo(geneinfo: str) -> list[tuple[str, int]]:
    """
    Parse GENEINFO=SYMBOL1:ID1|SYMBOL2:ID2|... into [(symbol, gene_id), ...].
    Returns empty list if GENEINFO is absent or malformed.
    """
    result = []
    for entry in geneinfo.split('|'):
        if ':' in entry:
            parts = entry.split(':')
            symbol = parts[0]
            try:
                gene_id = int(parts[1])
                result.append((symbol, gene_id))
            except ValueError:
                pass
    return result


def parse_mc(mc: str) -> list[str]:
    """
    Parse MC=SO:xxxxxxx|term,SO:xxxxxxx|term,... into [term, term, ...].
    Each element is the human-readable SO consequence string.
    """
    terms = []
    for entry in mc.split(','):
        if '|' in entry:
            term = entry.split('|', 1)[1].lower()
            terms.append(term)
    return terms


# --------------------------------------------------------------------------- #
#  Main logic                                                                   #
# --------------------------------------------------------------------------- #

def process_clinvar_vcf(vcf_path: str) -> dict[int, dict[str, int]]:
    """
    Stream through a ClinVar VCF (gzipped or plain) and build:
        { gene_id: { 'LOF': n, 'MISSENSE': n, 'INFRAME': n, 'SPLICE': n, 'OTHER': n } }
    counting only P/LP variants.
    """
    counts: dict[int, dict[str, int]] = defaultdict(
        lambda: defaultdict(int)
    )

    opener = gzip.open if vcf_path.endswith('.gz') else open
    mode   = 'rt'

    total = 0
    kept  = 0

    print(f"Processing {vcf_path} ...", flush=True)
    with opener(vcf_path, mode, encoding='latin-1') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            total += 1
            if total % 200_000 == 0:
                print(f"  {total:,} records processed, {kept:,} P/LP kept...", flush=True)

            cols  = line.rstrip('\n').split('\t', 8)
            if len(cols) < 8:
                continue
            info_str = cols[7]

            info = parse_info(info_str)

            clnsig = info.get('CLNSIG', '')
            if not clnsig or not is_pathogenic(clnsig):
                continue

            geneinfo = info.get('GENEINFO', '')
            genes = parse_geneinfo(geneinfo)
            if not genes:
                continue

            mc_raw = info.get('MC', '')
            mc_terms = parse_mc(mc_raw) if mc_raw else []

            # Categorise each consequence term
            categories = []
            for term in mc_terms:
                cat = SO_TO_CATEGORY.get(term)
                if cat is None:
                    # Try substring matching for terms not in the exact map
                    if 'frameshift' in term or 'stop_gained' in term or 'nonsense' in term:
                        cat = 'LOF'
                    elif 'missense' in term:
                        cat = 'MISSENSE'
                    elif 'inframe' in term or 'protein_altering' in term:
                        cat = 'INFRAME'
                    elif 'splice' in term:
                        cat = 'SPLICE'
                    else:
                        cat = 'OTHER'
                categories.append(cat)

            if not categories:
                categories = ['OTHER']

            # Assign single category per variant (most severe)
            priority = ['LOF', 'MISSENSE', 'INFRAME', 'SPLICE', 'OTHER']
            best_cat = next((c for c in priority if c in categories), 'OTHER')

            for symbol, gene_id in genes:
                counts[gene_id][best_cat] += 1

            kept += 1

    print(f"Done. {total:,} total records, {kept:,} P/LP variants across {len(counts):,} genes.", flush=True)
    return counts


def assign_mechanism(cat_counts: dict) -> str:
    """
    Assign a mechanism code from per-category counts.

    Uses module-level threshold constants (MIN_EVIDENCE, LOF_FRAC, MISS_FRAC,
    GOF_FRAC) which may be overridden by command-line arguments.
    """
    total = sum(cat_counts.values())
    if total < MIN_EVIDENCE:
        return 'ANY'

    lof     = cat_counts.get('LOF',      0)
    miss    = cat_counts.get('MISSENSE', 0)
    inframe = cat_counts.get('INFRAME',  0)
    splice  = cat_counts.get('SPLICE',   0)

    _lof_frac  = (lof + splice) / total   # splice treated as LOF-adjacent
    _miss_frac = miss / total
    _gof_frac  = (miss + inframe) / total  # missense + inframe, no LOF

    if _lof_frac >= LOF_FRAC:
        if splice == 0 and lof >= MIN_EVIDENCE:
            return 'NULL'
        return 'LOF'

    if _miss_frac >= MISS_FRAC:
        return 'MISSENSE'

    if _gof_frac >= GOF_FRAC and _lof_frac < 0.10:
        return 'GOF'

    return 'ANY'


def build_tsv(counts: dict, out_path: str):
    lines = ['# gene_id\tgene_mechanism',
             '# Generated from ClinVar P/LP variants',
             '# Mechanism codes: LOF NULL SPLICE MISSENSE GOF INFRAME ANY',
             f'# MIN_EVIDENCE={MIN_EVIDENCE}  LOF_FRAC={LOF_FRAC}  MISS_FRAC={MISS_FRAC}',
             'gene_id\tmechanism']

    assigned = {'LOF': 0, 'NULL': 0, 'MISSENSE': 0, 'GOF': 0, 'INFRAME': 0,
                'SPLICE': 0, 'ANY': 0}

    for gene_id in sorted(counts.keys()):
        mech = assign_mechanism(counts[gene_id])
        assigned[mech] += 1
        lines.append(f'{gene_id}\t{mech}')

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')

    total_genes = sum(assigned.values())
    print(f"\nWrote {total_genes} genes to {out_path}")
    print("Mechanism distribution:")
    for mech, n in sorted(assigned.items(), key=lambda x: -x[1]):
        pct = 100 * n / total_genes if total_genes else 0
        print(f"  {mech:10s}: {n:5d}  ({pct:.1f}%)")


# --------------------------------------------------------------------------- #
#  Entry point                                                                  #
# --------------------------------------------------------------------------- #

def main():
    # Resolve default paths relative to the repo root
    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    parser = argparse.ArgumentParser(
        description='Build data/disease_mechanism.tsv from a ClinVar VCF'
    )
    parser.add_argument(
        '--clinvar', '-c',
        default='/Users/rschuetz/Downloads/clinvar.vcf.gz',
        help='Path to ClinVar VCF (gzipped or plain).  '
             'Default: ~/Downloads/clinvar.vcf.gz'
    )
    parser.add_argument(
        '--out', '-o',
        default=os.path.join(repo_root, 'data', 'disease_mechanism.tsv'),
        help='Output TSV path.  Default: data/disease_mechanism.tsv inside the repo.'
    )
    parser.add_argument(
        '--min-evidence', type=int, default=MIN_EVIDENCE,
        help=f'Minimum P/LP variants required to assign a non-ANY mechanism. '
             f'Default: {MIN_EVIDENCE}'
    )
    parser.add_argument(
        '--lof-frac', type=float, default=LOF_FRAC,
        help=f'Fraction threshold to call LOF. Default: {LOF_FRAC}'
    )
    parser.add_argument(
        '--miss-frac', type=float, default=MISS_FRAC,
        help=f'Fraction threshold to call MISSENSE. Default: {MISS_FRAC}'
    )
    args = parser.parse_args()

    # Allow command-line threshold overrides (module-level vars used by assign_mechanism)
    if args.min_evidence != MIN_EVIDENCE:
        globals()['MIN_EVIDENCE'] = args.min_evidence
    if args.lof_frac != LOF_FRAC:
        globals()['LOF_FRAC'] = args.lof_frac
    if args.miss_frac != MISS_FRAC:
        globals()['MISS_FRAC'] = args.miss_frac

    if not os.path.exists(args.clinvar):
        print(f"ERROR: ClinVar VCF not found at: {args.clinvar}", file=sys.stderr)
        print("Pass the correct path with --clinvar /path/to/clinvar.vcf.gz", file=sys.stderr)
        sys.exit(1)

    counts = process_clinvar_vcf(args.clinvar)
    build_tsv(counts, args.out)


if __name__ == '__main__':
    main()
