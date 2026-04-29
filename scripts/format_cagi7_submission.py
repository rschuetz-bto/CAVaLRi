#!/usr/bin/env python3
"""
format_cagi7_submission.py
---------------------------
Convert CAVaLRi output JSON files into a CAGI7 RGP-CRAM submission file.

Submission format (one line per candidate causal variant or compound-het pair):

  Single variant:
    PROBANDID:CLASS:CHR:LOCUS:REF:ALT:GENOTYPE:VAF:GENES:EPCR

  Compound heterozygous pair (two variants, same line, semicolon-separated):
    PROBANDID:CLASS:CHR:LOCUS:REF:ALT:GENOTYPE:VAF:GENES:EPCR;CLASS:CHR:LOCUS:REF:ALT:GENOTYPE:VAF:GENES:EPCR

Field definitions
-----------------
PROBANDID  : RGP proband ID (from CAVaLRi case_id)
CLASS      : Variant class code (SNV, INDEL, etc.) — inferred from REF/ALT length
CHR        : Chromosome (no 'chr' prefix per CAGI spec)
LOCUS      : GRCh38 1-based position
REF        : Reference allele
ALT        : Alternate allele
GENOTYPE   : 0/1 (het) or 1/1 (hom); inferred from CAVaLRi proband GT
VAF        : Variant allele fraction (from VCF proband sample; default 0.5 if unknown)
GENES      : Affected gene symbol(s), comma-separated, HGNC format
EPCR       : Estimated probability of causal relationship (CAVaLRi posterior_probability)

Usage
-----
# Single case:
python scripts/format_cagi7_submission.py \\
    --case-json  output/cases/RGP_123_3.json \\
    --vcf        data/cagi7/vcfs/RGP_123_3.vcf.gz \\
    --out        submissions/cavalri_rgpcram_model_1.tsv

# Whole cohort (appends each case):
python scripts/format_cagi7_submission.py \\
    --case-dir   output/cases/ \\
    --vcf-dir    data/cagi7/vcfs/ \\
    --out        submissions/cavalri_rgpcram_model_1.tsv \\
    --max-candidates 50
"""

import argparse
import gzip
import json
import os
import re
import sys
from collections import defaultdict


# --------------------------------------------------------------------------- #
#  Variant class inference                                                      #
# --------------------------------------------------------------------------- #

def infer_class(ref: str, alt: str) -> str:
    """
    Return CAGI7 variant class code based on REF/ALT alleles.
    Currently handles the SNV/INDEL distinction for short variants;
    structural variants would need SV caller output.
    """
    ref = ref.strip()
    alt = alt.strip()
    if len(ref) == 1 and len(alt) == 1:
        return 'SNV'
    return 'INDEL'


# --------------------------------------------------------------------------- #
#  Position parser  (CAVaLRi stores "chrX:12345A>G")                          #
# --------------------------------------------------------------------------- #

_POS_RE = re.compile(
    r'^(?:chr)?([^:]+):(\d+)([ACGTNacgtn*-]+)>([ACGTNacgtn*-]+)$'
)


def parse_hg38_position(pos_str: str) -> tuple[str, str, str, str]:
    """
    Parse CAVaLRi hg38_position string → (chrom_no_chr, pos, ref, alt).
    Example: 'chr17:41245464C>T' → ('17', '41245464', 'C', 'T')
    """
    m = _POS_RE.match(pos_str.strip())
    if not m:
        raise ValueError(f"Cannot parse position: {pos_str!r}")
    chrom, pos, ref, alt = m.group(1), m.group(2), m.group(3), m.group(4)
    chrom = chrom.lstrip('chr')
    return chrom, pos, ref, alt


# --------------------------------------------------------------------------- #
#  VCF look-up for GT and VAF                                                  #
# --------------------------------------------------------------------------- #

def load_vcf_index(vcf_path: str) -> dict[tuple, dict]:
    """
    Read a VCF (plain or gzipped) and build a dict keyed by
    (chrom_no_chr, pos, ref, alt) → {'gt': '0/1', 'vaf': 0.5}.

    Only the proband sample column is used (first sample column).
    """
    index = {}
    opener = gzip.open if vcf_path.endswith('.gz') else open

    with opener(vcf_path, 'rt', encoding='latin-1') as fh:
        header = []
        for line in fh:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                header = line.rstrip('\n').split('\t')
                continue

            cols = line.rstrip('\n').split('\t')
            if len(cols) < 9:
                continue

            chrom = cols[0].lstrip('chr')
            pos   = cols[1]
            ref   = cols[3]
            alt   = cols[4]     # may be multi-allelic; take as-is

            fmt_fields = cols[8].split(':')
            # Use first sample (index 9)
            if len(cols) <= 9:
                continue
            sample = cols[9].split(':')

            gt_idx  = fmt_fields.index('GT')  if 'GT'  in fmt_fields else None
            ad_idx  = fmt_fields.index('AD')  if 'AD'  in fmt_fields else None
            af_idx  = fmt_fields.index('AF')  if 'AF'  in fmt_fields else None
            dp_idx  = fmt_fields.index('DP')  if 'DP'  in fmt_fields else None

            # Genotype
            gt = '0/1'
            if gt_idx is not None and gt_idx < len(sample):
                raw_gt = sample[gt_idx].replace('|', '/')
                if raw_gt in ('1/1', '1'):
                    gt = '1/1'
                elif raw_gt.startswith('0/') or raw_gt.startswith('./'):
                    gt = '0/1'
                else:
                    gt = raw_gt

            # VAF
            vaf = 0.5
            try:
                if af_idx is not None and af_idx < len(sample):
                    vaf = float(sample[af_idx].split(',')[0])
                elif ad_idx is not None and ad_idx < len(sample):
                    ads = [int(x) for x in sample[ad_idx].split(',') if x.isdigit()]
                    if len(ads) >= 2 and sum(ads) > 0:
                        vaf = ads[1] / sum(ads)
            except (ValueError, ZeroDivisionError):
                vaf = 0.5

            key = (chrom, pos, ref, alt)
            index[key] = {'gt': gt, 'vaf': round(vaf, 4)}

    return index


# --------------------------------------------------------------------------- #
#  Case JSON → submission lines                                                 #
# --------------------------------------------------------------------------- #

def case_json_to_lines(
    case_json_path: str,
    vcf_index: dict,
    max_candidates: int = 50,
) -> list[str]:
    """
    Convert one CAVaLRi output JSON into CAGI7 submission lines.

    Returns a list of formatted lines (already sorted by EPCR descending).
    """
    with open(case_json_path) as fh:
        data = json.load(fh)

    proband_id = os.path.basename(case_json_path).replace('.json', '')
    genes_data = data.get('genes', {})

    # Collect candidate entries
    candidates = []

    for gene_id, gene_info in genes_data.items():
        gene_data   = gene_info.get('gene_data', {})
        gene_symbol = gene_data.get('symbol', f'GENE{gene_id}')
        variants    = gene_data.get('variants', [])

        # Posterior probability is stored under each OMIM disease entry
        # Take the maximum across diseases (best score)
        pp = 0.0
        for omim_id, omim_data in gene_info.items():
            if omim_id in ('gene_data',):
                continue
            if isinstance(omim_data, dict):
                pp = max(pp, omim_data.get('posterior_probability', 0.0))

        if pp <= 0:
            continue

        # Parse variant positions
        parsed_variants = []
        for v in variants:
            pos_str = v.get('hg38_position', '')
            if not pos_str:
                continue
            try:
                chrom, pos, ref, alt = parse_hg38_position(pos_str)
            except ValueError:
                continue

            vcf_key  = (chrom, pos, ref, alt)
            vcf_data = vcf_index.get(vcf_key, {})
            gt  = vcf_data.get('gt',  '0/1')
            vaf = vcf_data.get('vaf', 0.5)

            variant_class = infer_class(ref, alt)

            parsed_variants.append({
                'class': variant_class,
                'chrom': chrom,
                'pos':   pos,
                'ref':   ref,
                'alt':   alt,
                'gt':    gt,
                'vaf':   vaf,
                'score': v.get('score', 0),
            })

        if not parsed_variants:
            continue

        candidates.append({
            'gene_symbol': gene_symbol,
            'epcr':        round(pp, 4),
            'variants':    parsed_variants,
        })

    # Sort by EPCR descending
    candidates.sort(key=lambda c: c['epcr'], reverse=True)
    candidates = candidates[:max_candidates]

    lines = []
    for cand in candidates:
        sym    = cand['gene_symbol']
        epcr   = cand['epcr']
        vvars  = cand['variants']

        if len(vvars) == 1 or vvars[0]['gt'] == '1/1':
            # Single variant (including homozygous)
            v = vvars[0]
            line = (
                f"{proband_id}:"
                f"{v['class']}:{v['chrom']}:{v['pos']}:{v['ref']}:{v['alt']}:"
                f"{v['gt']}:{v['vaf']}:{sym}:{epcr}"
            )
        else:
            # Compound heterozygous — emit top 2 variants as a pair
            v1, v2 = vvars[0], vvars[1]
            part1 = (
                f"{v1['class']}:{v1['chrom']}:{v1['pos']}:{v1['ref']}:{v1['alt']}:"
                f"{v1['gt']}:{v1['vaf']}:{sym}:{epcr}"
            )
            part2 = (
                f"{v2['class']}:{v2['chrom']}:{v2['pos']}:{v2['ref']}:{v2['alt']}:"
                f"{v2['gt']}:{v2['vaf']}:{sym}:{epcr}"
            )
            line = f"{proband_id}:{part1};{part2}"

        lines.append(line)

    return lines


# --------------------------------------------------------------------------- #
#  Normalise EPCR per proband to sum ≤ 1  (CAGI recommendation)               #
# --------------------------------------------------------------------------- #

def normalise_epcr(lines: list[str]) -> list[str]:
    """
    Re-scale EPCR values per proband so they sum to ≤ 1.

    This is the 'normalised' model variant the CAGI spec recommends for
    at least one submission.
    """
    # Group by proband
    by_proband: dict[str, list[str]] = defaultdict(list)
    for line in lines:
        pid = line.split(':')[0]
        by_proband[pid].append(line)

    result = []
    for pid, plines in by_proband.items():
        # Extract EPCR values (last field)
        epcrs = []
        for l in plines:
            try:
                epcrs.append(float(l.rsplit(':', 1)[-1]))
            except ValueError:
                epcrs.append(0.0)

        total = sum(epcrs)
        if total > 1.0:
            scale = 1.0 / total
        else:
            scale = 1.0

        new_lines = []
        for l, e in zip(plines, epcrs):
            new_e = round(e * scale, 4)
            new_e = max(new_e, 1e-4)   # keep > 0 per spec
            # Replace the last field
            prefix = l.rsplit(':', 1)[0]
            new_lines.append(f"{prefix}:{new_e}")

        result.extend(new_lines)

    return result


# --------------------------------------------------------------------------- #
#  Entry point                                                                  #
# --------------------------------------------------------------------------- #

def main():
    parser = argparse.ArgumentParser(
        description='Format CAVaLRi output as a CAGI7 submission file'
    )
    # Single-case mode
    parser.add_argument('--case-json', help='Single CAVaLRi output JSON')
    parser.add_argument('--vcf',       help='VCF for single case')
    # Cohort mode
    parser.add_argument('--case-dir',  help='Directory of CAVaLRi output JSONs')
    parser.add_argument('--vcf-dir',   help='Directory of per-case VCFs')

    parser.add_argument('--out', '-o', required=True,
                        help='Output submission file path')
    parser.add_argument('--max-candidates', type=int, default=50,
                        help='Max candidate lines per proband (default 50, max 100)')
    parser.add_argument('--normalise', action='store_true',
                        help='Normalise EPCR values per proband to sum ≤ 1')
    args = parser.parse_args()

    all_lines = []

    if args.case_json:
        # Single case
        if not args.vcf:
            sys.exit('ERROR: --vcf required with --case-json')
        print(f"Loading VCF: {args.vcf}")
        vcf_index = load_vcf_index(args.vcf)
        lines = case_json_to_lines(args.case_json, vcf_index, args.max_candidates)
        all_lines.extend(lines)
        print(f"  → {len(lines)} candidate lines for "
              f"{os.path.basename(args.case_json)}")

    elif args.case_dir:
        # Cohort mode — match JSONs to VCFs by case_id prefix
        if not args.vcf_dir:
            sys.exit('ERROR: --vcf-dir required with --case-dir')

        json_files = sorted(
            f for f in os.listdir(args.case_dir) if f.endswith('.json')
        )
        if not json_files:
            sys.exit(f'ERROR: no .json files found in {args.case_dir}')

        # Build VCF lookup: stem → path
        vcf_lookup = {}
        for fn in os.listdir(args.vcf_dir):
            if fn.endswith('.vcf.gz') or fn.endswith('.vcf'):
                stem = fn.replace('.vcf.gz', '').replace('.vcf', '')
                vcf_lookup[stem] = os.path.join(args.vcf_dir, fn)

        for jf in json_files:
            case_id = jf.replace('.json', '')
            json_path = os.path.join(args.case_dir, jf)

            # Find matching VCF (exact stem match or prefix match)
            vcf_path = vcf_lookup.get(case_id)
            if not vcf_path:
                # Try prefix match
                matches = [v for k, v in vcf_lookup.items() if k.startswith(case_id)]
                vcf_path = matches[0] if matches else None

            if not vcf_path:
                print(f"  WARNING: no VCF found for {case_id}, skipping")
                continue

            print(f"Processing: {case_id}")
            vcf_index = load_vcf_index(vcf_path)
            lines = case_json_to_lines(json_path, vcf_index, args.max_candidates)
            all_lines.extend(lines)
            print(f"  → {len(lines)} candidate lines")

    else:
        parser.print_help()
        sys.exit(1)

    if args.normalise:
        all_lines = normalise_epcr(all_lines)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w') as fh:
        fh.write('\n'.join(all_lines) + '\n')

    print(f"\nWrote {len(all_lines)} total lines → {args.out}")


if __name__ == '__main__':
    main()
