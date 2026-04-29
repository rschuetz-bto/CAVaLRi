"""
disease_mechanism.py
--------------------
Maps gene-disease pairs to the variant consequence types that are known
to cause disease in that gene.  This lets calculate_genoLR suppress
implausible variants before scoring — e.g. a gene whose associated
disease is only caused by nonsense / frameshift variants should not
receive a high genoLR score for a pathogenic-looking missense SNV.

Mechanism codes
---------------
ANY          All consequence categories are allowed (default / unknown)
LOF          Loss-of-function only  → null variants + canonical splice
NULL         Truncating only        → frameshift / stopgain (subset of LOF)
SPLICE       Splice-disrupting only
MISSENSE     Missense SNVs only (gain-of-function or dominant-negative)
GOF          Gain-of-function       → missense + in-frame indels
INFRAME      In-frame indels only

These codes map to the exon_func / func categories already produced by
filter_pathogenic_variants.py.

TSV file format (disease_mechanism config key)
-----------------------------------------------
gene_id  mechanism
1234     LOF
5678     MISSENSE
...

Lines starting with '#' are treated as comments.
gene_id must match the integer NCBI GeneID used elsewhere in CAVaLRi.
A gene may appear more than once if different diseases have different
mechanisms; the union of all allowed categories is used.
"""

import os
import pandas as pd

# ── Consequence category tags ──────────────────────────────────────────────────
# Must match the lists in filter_pathogenic_variants.py

_NULL_FUNCS = frozenset([
    'frameshift_elongation', 'frameshift_truncation', 'frameshift_variant',
    'stopgain', 'stop_lost', 'startloss', 'stoploss',
    'frameshift_insertion', 'frameshift_deletion',
])

_SNV_FUNCS = frozenset([
    'missense_variant', 'nonsynonymous_SNV', 'unknown',
])

_INFRAME_FUNCS = frozenset([
    'nonframeshift_insertion', 'nonframeshift_deletion',
    'inframe_insertion', 'inframe_deletion', 'inframe_variant',
])

_SPLICE_FUNC_TAG = 'splicing'   # matched via func column (not exon_func)

# ── Mechanism → allowed exon_func sets ────────────────────────────────────────

MECHANISM_ALLOWED: dict[str, frozenset | None] = {
    'ANY':      None,                                      # no filter
    'LOF':      _NULL_FUNCS | _INFRAME_FUNCS,             # frameshift/stop/splice; inframe covered via func col
    'NULL':     _NULL_FUNCS,                               # strict truncating only
    'SPLICE':   frozenset(),                               # only splice (handled via func col)
    'MISSENSE': _SNV_FUNCS,                                # missense / nonsynonymous
    'GOF':      _SNV_FUNCS | _INFRAME_FUNCS,              # gain-of-function: missense + in-frame
    'INFRAME':  _INFRAME_FUNCS,
}

# Mechanisms that also allow canonical splice variants (checked via func col)
_SPLICE_INCLUSIVE = frozenset(['ANY', 'LOF', 'SPLICE'])


def load_mechanism_df(path: str) -> pd.DataFrame:
    """
    Load a gene-mechanism TSV file.

    Returns a DataFrame with columns [gene_id (int), mechanism (str)].
    """
    df = pd.read_csv(
        path,
        sep='\t',
        comment='#',
        dtype={'gene_id': int, 'mechanism': str},
        usecols=['gene_id', 'mechanism'],
    )
    df['mechanism'] = df['mechanism'].str.upper().str.strip()
    unknown = set(df['mechanism']) - set(MECHANISM_ALLOWED)
    if unknown:
        import warnings
        warnings.warn(f"Unknown mechanism codes in {path}: {unknown}. Treating as ANY.")
        df.loc[df['mechanism'].isin(unknown), 'mechanism'] = 'ANY'
    return df


def build_gene_mechanism_map(df: pd.DataFrame) -> dict[int, frozenset | None]:
    """
    Collapse multiple rows per gene_id (different diseases) into a single
    allowed-exon_func frozenset.  The union of all mechanisms is taken so
    that a gene associated with both an LOF disease and a missense disease
    still scores missense variants.

    Returns dict mapping gene_id (int) → frozenset of allowed exon_func strings,
    or None (meaning 'ANY', no filter).
    """
    result: dict[int, frozenset | None] = {}
    for gene_id, grp in df.groupby('gene_id'):
        mechanisms = grp['mechanism'].tolist()
        # If ANY is present the gene has no restriction
        if 'ANY' in mechanisms:
            result[int(gene_id)] = None
            continue
        # Union of allowed exon_funcs across all diseases
        combined: frozenset = frozenset()
        splice_ok = False
        for mech in mechanisms:
            allowed = MECHANISM_ALLOWED.get(mech)
            if allowed is None:
                result[int(gene_id)] = None
                break
            combined = combined | allowed
            if mech in _SPLICE_INCLUSIVE:
                splice_ok = True
        else:
            result[int(gene_id)] = (combined, splice_ok)
    return result


def filter_variants_by_mechanism(
    g_df: 'pd.DataFrame',
    gene_id: int,
    mechanism_map: dict,
) -> 'pd.DataFrame':
    """
    Return only the rows of g_df whose consequence type is consistent with
    the disease mechanism for gene_id.

    g_df must contain columns 'exon_func' and 'func' (as produced by
    filter_pathogenic_variants).

    If gene_id is not in mechanism_map, or the mechanism is ANY (None),
    the original g_df is returned unchanged.
    """
    if not mechanism_map or gene_id not in mechanism_map:
        return g_df

    entry = mechanism_map[gene_id]

    # None means ANY — no filtering
    if entry is None:
        return g_df

    allowed_exon_funcs, splice_ok = entry

    def _row_allowed(row) -> bool:
        ef = row.get('exon_func', '')
        fn = row.get('func', '')

        # ClinVar pathogenic: always pass through regardless of mechanism —
        # trusted external evidence overrides the mechanism heuristic.
        if row.get('clinvar_path_sig', False):
            return True

        # Splice variants are identified via the 'func' column
        is_splice = (fn == _SPLICE_FUNC_TAG or
                     (isinstance(fn, str) and 'splicing' in fn))
        if is_splice:
            return splice_ok

        return ef in allowed_exon_funcs

    mask = g_df.apply(_row_allowed, axis=1)
    return g_df[mask]
