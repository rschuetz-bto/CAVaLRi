import sys
import os
import pandas as pd
import json
import math
from scipy.stats import poisson
from .disease_mechanism import filter_variants_by_mechanism


def calculate_genoLR(genotype):
    """
    input:
        genotype -- CAVaLRi Genotype type object
    output:
        dictionary keyed by NCBI gene ID with a float value corresponding to the
        log_10 scaled genotype likelihood ratio

    Disease-mechanism filtering
    ---------------------------
    If the parent Cohort has a `mechanism` attribute (loaded from the
    optional disease_mechanism config key), variants whose consequence
    type is inconsistent with the known mechanism for that gene are
    suppressed before scoring.  For example, a gene whose associated
    disease is caused exclusively by loss-of-function alleles (frameshift,
    stop-gain, canonical splice) will not score a pathogenic-looking
    missense SNV — preventing false-positive prioritisation.
    """

    # Read in the configuration settings of the Cohort object
    config = genotype.case.cohort.config
    root_path = genotype.case.cohort.root_path

    # Mechanism map (may be None if not configured)
    mechanism_map = getattr(genotype.case.cohort, 'mechanism', None)

    # Intialize result dict
    res = {}

    # Read in mode of inheritance
    moi_df = genotype.case.cohort.moi.copy()
    disease_count = len(moi_df.index)
    dominant_codes = set(['AD','XLD'])
    recessive_codes = set(['AR','XLR'])

    pathogenic_df = genotype.pathogenic_variants.copy()

    for g in list(genotype.case.case_data['genes'].keys()):
        
        # Get alt allele count
        g_df = pathogenic_df[pathogenic_df['GENE_ID'] == g]

        # ── Disease-mechanism filter ───────────────────────────────────────
        # Suppress variants whose consequence type is inconsistent with the
        # known mechanism for this gene.  ClinVar pathogenic variants are
        # exempted inside filter_variants_by_mechanism (trusted evidence).
        if mechanism_map:
            g_df = filter_variants_by_mechanism(g_df, g, mechanism_map)
        # ──────────────────────────────────────────────────────────────────
        
        def get_gt(row):
            gt = json.loads(row['proband'])['GT']
            if gt in ['1/1','1|1','1',1,2,3] or (gt in ['0/1','1/0','0|1','1|0'] and genotype.case.biological_sex == 'M' and row['CHROM'] == 'X'):
                return 2
            elif gt in ['0/1','1/0','0|1','1|0']:
                return 1
            else:
                return 0
        
        g_df = pd.concat([g_df, pd.DataFrame({'var_count': g_df.apply(get_gt, axis = 1).to_list()}, index = g_df.index)], axis = 1)
        var_count = g_df['var_count'].sum()
        var_scores = []
        for idx, row in g_df.iterrows():
            if row['var_count'] == 2:
                var_scores.append(row['score'])
                var_scores.append(row['score'])
            if row['var_count'] == 1:
                var_scores.append(row['score'])

        # Determine mode of inheritance
        diseases = [f'OMIM:{d}' for d in genotype.case.case_data['genes'][g].keys()]
        mois = list(moi_df[moi_df['omimId'].isin(diseases)]['moi'].unique())
        mois = ';'.join(mois)
        mois = set(mois.split(';'))

        # Compare variant count to mode of inheritance
        if len(dominant_codes & mois) >= 1 and var_count >= 1:
            score = max(var_scores)
        elif len(recessive_codes & mois) >= 1 and var_count >= 2:
            sorted_scores = sorted(var_scores, reverse=True)
            highest_scores = (sorted_scores[0],sorted_scores[1])
            score = sum(highest_scores) / 2
        else:
            score = 0

        # Multiply score by the length of possible diseases
        score = score * disease_count

        # Square the value if a ClinVar pathogenic is present
        clinvar_count = len(g_df[g_df['clinvar_path_sig']].index)
        if clinvar_count > 0:
            score = score ** 2

        res[g] = 0 if score == 0 else math.log(score, 10)

    return res