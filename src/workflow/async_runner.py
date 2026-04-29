"""
async_runner.py
---------------
Drop-in replacement for the Snakemake pipeline.

Architecture
~~~~~~~~~~~~
* Each case is processed by ``process_case_async`` as an independent
  asyncio coroutine.
* All heavy external-tool calls (ANNOVAR, SpliceAI, dbNSFP) are
  async subprocesses that do not block the event loop, so every case
  makes forward progress concurrently.
* Within each case, after the filtered VCF is ready the three scoring
  tools (SpliceAI, SNV/dbNSFP, MutPredIndel) are launched as parallel
  tasks via ``asyncio.gather``.
* Pure-Python blocking work (PyVCF iteration, pandas transforms) is
  offloaded to the default thread-pool via ``asyncio.to_thread`` so it
  does not starve other coroutines.
* A ``asyncio.Semaphore`` gates how many cases annotate / score
  simultaneously (default = CPU count) to avoid thrashing disk I/O.

Usage (called by Workflow.run)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    import asyncio
    from src.workflow.async_runner import run_all_cases_async
    asyncio.run(run_all_cases_async(cohort))
"""

import asyncio
import os
import sys
import json
import pandas as pd
import traceback

# --------------------------------------------------------------------------- #
#  Internal helpers                                                             #
# --------------------------------------------------------------------------- #

def _phenotype_pipeline(case):
    """Run the full phenotype pipeline (blocking — runs in thread pool)."""
    case.phenotype.read_phenotypes()
    case.phenotype.score_phenotypes()
    case.phenotype.calculate_phenotypeLR()


def _post_scoring_pipeline(case):
    """
    Everything after the genoLR / phenoLR are computed (blocking).
    MOI, composite, rankings, summary — all fast Python.
    """
    case.calculate_moiLR()
    case.calculate_compositeLR()
    case.add_rankings()
    case.build_case_summary()


# --------------------------------------------------------------------------- #
#  Per-case async pipeline                                                      #
# --------------------------------------------------------------------------- #

async def process_case_async(case, semaphore: asyncio.Semaphore):
    """
    Process a single CAVaLRi case end-to-end, asynchronously.

    Steps
    -----
    1.  validate_inputs          (fast sync)
    2.  annotate_variants        (ANNOVAR subprocess, async)
    3.  filter_variants          (PyVCF iteration, thread)
    4.  read_filtered_variants   (pandas read, thread)
    5a. run_spliceai             ─┐
    5b. get_snv_scores           ─┤ async subprocess, all three in parallel
    5c. run_mutpredindel         ─┘
    6.  filter_pathogenic_variants  (pandas, thread)
    7.  build_case_data             (pandas, thread)
    8a. phenotype pipeline       ─┐ parallel threads after build_case_data
    8b. calculate_genoLR         ─┘
    9.  moiLR → compositeLR → rankings → summary  (fast Python, thread)
    """
    case_id = case.case_id
    print(f"[CAVaLRi] Starting case: {case_id}")

    try:
        # ── 1. Validate inputs ────────────────────────────────────────────
        case.validate_inputs()

        # ── Acquire semaphore so only N cases annotate concurrently ───────
        async with semaphore:

            # ── 2. ANNOVAR annotation (async subprocess) ──────────────────
            from src.genotype.methods.annotate_variants import annotate_variants_async
            case.genotype.genotype_path = await annotate_variants_async(case.genotype)
            print(f"[CAVaLRi] {case_id}: annotation done")

            # ── 3–4. Filter and read variants (thread) ────────────────────
            await asyncio.to_thread(case.genotype.filter_variants)
            await asyncio.to_thread(case.genotype.read_filtered_variants)
            print(f"[CAVaLRi] {case_id}: filtering done")

            # ── 5. Score pathogenicity — three tools in parallel ──────────
            from src.genotype.methods.spliceai_annotation import run_spliceai_async
            from src.genotype.methods.snv_annotation import get_snv_scores_async
            from src.genotype.methods.mutpredindel_annotation import run_mutpredindel_async

            spliceai_task  = asyncio.create_task(run_spliceai_async(case.genotype))
            snv_task       = asyncio.create_task(get_snv_scores_async(case.genotype))
            mutpred_task   = asyncio.create_task(run_mutpredindel_async(case.genotype))

            results = await asyncio.gather(
                spliceai_task, snv_task, mutpred_task, return_exceptions=True
            )

            # Assign results, falling back to empty DataFrames on error
            _empty_spliceai  = pd.DataFrame(columns=['CHROM','POS','REF','ALT','spliceai_score'])
            _empty_snv       = pd.DataFrame(columns=['CHROM','POS','REF','ALT','snv_score'])
            _empty_mutpred   = pd.DataFrame(columns=['CHROM','POS','REF','ALT','mutpred_score'])

            case.genotype.spliceai_annotations = (
                results[0] if not isinstance(results[0], Exception) else _empty_spliceai
            )
            case.genotype.snv_annotations = (
                results[1] if not isinstance(results[1], Exception) else _empty_snv
            )
            case.genotype.mutpredindel_annotations = (
                results[2] if not isinstance(results[2], Exception) else _empty_mutpred
            )

            for i, (name, exc) in enumerate(
                zip(['SpliceAI','SNV','MutPredIndel'], results)
            ):
                if isinstance(exc, Exception):
                    print(f"[CAVaLRi] {case_id}: WARNING — {name} failed: {exc}")

            print(f"[CAVaLRi] {case_id}: pathogenicity scoring done")

        # ── 6–7. Pathogenic variant filtering and case data (threads) ─────
        await asyncio.to_thread(case.genotype.filter_pathogenic_variants)
        await asyncio.to_thread(case.build_case_data)
        print(f"[CAVaLRi] {case_id}: case data built")

        # ── 8. Phenotype pipeline + genoLR in parallel ────────────────────
        # Both depend on case_data but not on each other.
        pheno_task = asyncio.to_thread(_phenotype_pipeline, case)
        geno_task  = asyncio.to_thread(case.genotype.calculate_genoLR)
        await asyncio.gather(pheno_task, geno_task)
        print(f"[CAVaLRi] {case_id}: phenotype + genotype LR computed")

        # ── 9. MOI → composite → rankings → summary ───────────────────────
        await asyncio.to_thread(_post_scoring_pipeline, case)
        print(f"[CAVaLRi] {case_id}: complete ✓")

    except Exception:
        print(f"[CAVaLRi] ERROR processing case {case_id}:")
        traceback.print_exc()

    return case


# --------------------------------------------------------------------------- #
#  Cohort-level entry point                                                     #
# --------------------------------------------------------------------------- #

async def run_all_cases_async(cohort, max_concurrent: int | None = None):
    """
    Process every case in the cohort concurrently.

    Parameters
    ----------
    cohort        : CAVaLRi Cohort object (cases already added)
    max_concurrent: Maximum number of cases that may be in the
                    annotation/scoring phase simultaneously.
                    Defaults to os.cpu_count() (or 4 if unavailable).
    """
    if max_concurrent is None:
        max_concurrent = os.cpu_count() or 4

    semaphore = asyncio.Semaphore(max_concurrent)

    tasks = [
        process_case_async(case, semaphore)
        for case in cohort.cases.values()
    ]

    print(f"[CAVaLRi] Processing {len(tasks)} case(s) with up to "
          f"{max_concurrent} concurrent annotation worker(s).")

    await asyncio.gather(*tasks)
