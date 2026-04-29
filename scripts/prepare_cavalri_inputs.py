#!/usr/bin/env python3
"""
prepare_cavalri_inputs.py
--------------------------
Convert a GA4GH Phenopacket (JSON) + a CRAM-derived VCF into the input
files expected by CAVaLRi, then write the per-case JSON that
cavalri_case.py / cavalri_cohort.py requires.

Usage
-----
python scripts/prepare_cavalri_inputs.py \\
    --phenopacket  data/cagi7/phenopackets/RGP_123.json \\
    --vcf          data/cagi7/vcfs/RGP_123_3.vcf.gz \\
    --out-dir      data/cagi7/cavalri_inputs/ \\
    [--reference   dependencies/hg38.fa]

Outputs (all inside --out-dir/<proband_id>/)
---------------------------------------------
  <proband_id>.case.json    — CAVaLRi case input JSON
  <proband_id>.hpo.csv      — HPO term list (id column)
  <proband_id>.ped          — Pedigree file (PED format)
  [symlink or copy of VCF]
"""

import argparse
import csv
import json
import os
import sys


# --------------------------------------------------------------------------- #
#  Phenopacket parsing                                                          #
# --------------------------------------------------------------------------- #

def parse_phenopacket(path: str) -> dict:
    """Load and minimally validate a GA4GH phenopacket."""
    with open(path) as fh:
        pp = json.load(fh)
    return pp


def extract_proband_id(pp: dict) -> str:
    """Return the proband individual ID."""
    # v2 schema
    if 'subject' in pp:
        return pp['subject'].get('id', pp.get('id', 'unknown'))
    # v1 schema
    return pp.get('id', 'unknown')


def extract_family_id(pp: dict) -> str:
    """Return the family/proband base ID (strip trailing _3 or similar)."""
    pid = extract_proband_id(pp)
    # RGP IDs look like RGP_123_3 — family is RGP_123
    parts = pid.rsplit('_', 1)
    if len(parts) == 2 and parts[1].isdigit():
        return parts[0]
    return pid


def extract_sex(pp: dict) -> str:
    """Return 'M' or 'F' from the subject sex field."""
    sex_map = {
        'MALE': 'M', 'male': 'M',
        'FEMALE': 'F', 'female': 'F',
        'OTHER': 'M',          # default to M if unknown (conservative)
        'UNKNOWN_SEX': 'M',
    }
    subject = pp.get('subject', {})
    raw = subject.get('sex', 'UNKNOWN_SEX')
    return sex_map.get(raw, 'M')


def extract_hpo_terms(pp: dict) -> list[str]:
    """Return list of observed HPO term IDs from phenotypicFeatures."""
    terms = []
    for feat in pp.get('phenotypicFeatures', []):
        # Skip negated observations
        if feat.get('excluded', False) or feat.get('negated', False):
            continue
        hpo_id = feat.get('type', {}).get('id') or feat.get('hpId')
        if hpo_id and hpo_id.startswith('HP:'):
            terms.append(hpo_id)
    return terms


def extract_pedigree(pp: dict, proband_id: str) -> list[dict]:
    """
    Return a list of pedigree person dicts from the phenopacket.

    Each dict has keys: individual_id, paternal_id, maternal_id, sex,
    affected (1=unaffected, 2=affected).

    Falls back to a singleton pedigree if no pedigree is embedded.
    """
    # GA4GH v2 phenopacket may embed a Family or Pedigree
    persons = []

    # Check for top-level 'family' or 'pedigree' key
    family = pp.get('family') or {}
    ped_data = family.get('pedigree') or pp.get('pedigree') or {}

    raw_persons = ped_data.get('persons', [])
    if not raw_persons:
        # Singleton — proband only
        return [{
            'individual_id': proband_id,
            'paternal_id':   '0',
            'maternal_id':   '0',
            'sex':           extract_sex(pp),
            'affected':      2,
        }]

    sex_map = {'MALE': 1, 'FEMALE': 2, 'OTHER': 0, 'UNKNOWN_SEX': 0}
    status_map = {'AFFECTED': 2, 'UNAFFECTED': 1, 'MISSING': 0, 'UNKNOWN': 0}

    for p in raw_persons:
        persons.append({
            'individual_id': p.get('individualId', ''),
            'paternal_id':   p.get('paternalId', '0') or '0',
            'maternal_id':   p.get('maternalId', '0') or '0',
            'sex':           sex_map.get(p.get('sex', 'UNKNOWN_SEX'), 0),
            'affected':      status_map.get(p.get('affectedStatus', 'UNKNOWN'), 0),
        })

    return persons


def find_proband_in_pedigree(persons: list[dict], proband_id: str) -> dict | None:
    for p in persons:
        if p['individual_id'] == proband_id:
            return p
    return None


def find_parents(persons: list[dict], proband_rec: dict) -> tuple[str, str]:
    """Return (mother_id, father_id) — 'Unavailable' if not present."""
    father_id = proband_rec.get('paternal_id', '0')
    mother_id  = proband_rec.get('maternal_id', '0')
    if father_id == '0' or father_id == '':
        father_id = 'Unavailable'
    if mother_id == '0' or mother_id == '':
        mother_id = 'Unavailable'
    return mother_id, father_id


def is_parent_affected(persons: list[dict], parent_id: str) -> int:
    """Return 1 if parent is affected, 0 if unaffected or unavailable."""
    for p in persons:
        if p['individual_id'] == parent_id:
            return 1 if p['affected'] == 2 else 0
    return 0


# --------------------------------------------------------------------------- #
#  Writers                                                                      #
# --------------------------------------------------------------------------- #

def write_hpo_csv(hpo_terms: list[str], path: str):
    """Write HPO term list as a single-column CSV (header: id)."""
    with open(path, 'w', newline='') as fh:
        writer = csv.writer(fh)
        writer.writerow(['id'])
        for term in hpo_terms:
            writer.writerow([term])
    print(f"  HPO CSV  → {path}  ({len(hpo_terms)} terms)")


def write_ped(persons: list[dict], family_id: str, path: str):
    """Write a standard 6-column PLINK PED file."""
    with open(path, 'w', newline='') as fh:
        writer = csv.writer(fh, delimiter='\t')
        for p in persons:
            writer.writerow([
                family_id,
                p['individual_id'],
                p['paternal_id'],
                p['maternal_id'],
                p['sex'],
                p['affected'],
            ])
    print(f"  PED      → {path}  ({len(persons)} individuals)")


def write_case_json(case_dict: dict, path: str):
    """Write CAVaLRi case input JSON."""
    with open(path, 'w') as fh:
        json.dump(case_dict, fh, indent=2)
    print(f"  Case JSON → {path}")


# --------------------------------------------------------------------------- #
#  Main                                                                         #
# --------------------------------------------------------------------------- #

def build_case(phenopacket_path: str, vcf_path: str, out_dir: str):
    """Build all CAVaLRi input files for one proband."""
    pp = parse_phenopacket(phenopacket_path)

    proband_id = extract_proband_id(pp)
    family_id  = extract_family_id(pp)
    sex        = extract_sex(pp)
    hpo_terms  = extract_hpo_terms(pp)
    persons    = extract_pedigree(pp, proband_id)

    proband_rec = find_proband_in_pedigree(persons, proband_id)
    if proband_rec is None:
        # Insert a synthetic proband record
        proband_rec = {
            'individual_id': proband_id,
            'paternal_id': '0',
            'maternal_id': '0',
            'sex': 1 if sex == 'M' else 2,
            'affected': 2,
        }
        persons.append(proband_rec)

    mother_id, father_id = find_parents(persons, proband_rec)
    mother_affected = is_parent_affected(persons, mother_id)
    father_affected = is_parent_affected(persons, father_id)

    # Output directory
    case_dir = os.path.join(out_dir, proband_id)
    os.makedirs(case_dir, exist_ok=True)

    hpo_path  = os.path.join(case_dir, f'{proband_id}.hpo.csv')
    ped_path  = os.path.join(case_dir, f'{proband_id}.ped')
    json_path = os.path.join(case_dir, f'{proband_id}.case.json')

    # Paths stored inside case JSON are relative to CAVaLRi root
    # vcf_path is passed as-is (user provides absolute or relative)
    abs_vcf = os.path.abspath(vcf_path)

    write_hpo_csv(hpo_terms, hpo_path)
    write_ped(persons, family_id, ped_path)

    case_dict = {
        'case_id':         proband_id,
        'genotype_path':   abs_vcf,
        'phenotype_path':  os.path.abspath(hpo_path),
        'biological_sex':  sex,
        'proband':         proband_id,
        'mother':          mother_id,
        'father':          father_id,
        'mother_affected': mother_affected,
        'father_affected': father_affected,
        'genome_build':    'hg38',
    }

    write_case_json(case_dict, json_path)

    print(f"\n[{proband_id}] Ready:")
    print(f"  Proband: {proband_id}  sex={sex}  "
          f"mother={mother_id}  father={father_id}")
    print(f"  HPO terms: {hpo_terms[:5]}{'...' if len(hpo_terms)>5 else ''}")

    return json_path


def main():
    parser = argparse.ArgumentParser(
        description='Convert phenopacket + VCF into CAVaLRi input files'
    )
    parser.add_argument('--phenopacket', '-p', required=True,
                        help='GA4GH Phenopacket JSON file')
    parser.add_argument('--vcf', '-v', required=True,
                        help='Proband VCF (or VCF.gz) — output of variant caller')
    parser.add_argument('--out-dir', '-o', default='data/cagi7/cavalri_inputs',
                        help='Output directory (default: data/cagi7/cavalri_inputs)')
    args = parser.parse_args()

    if not os.path.exists(args.phenopacket):
        sys.exit(f'ERROR: phenopacket not found: {args.phenopacket}')
    if not os.path.exists(args.vcf):
        sys.exit(f'ERROR: VCF not found: {args.vcf}')

    build_case(args.phenopacket, args.vcf, args.out_dir)


if __name__ == '__main__':
    main()
