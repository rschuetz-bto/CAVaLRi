"""
workflow.py
-----------
Orchestrates end-to-end CAVaLRi processing for a cohort.

Snakemake has been removed.  All cases are now processed concurrently
using asyncio (see async_runner.py).  The pickle-based inter-process
communication used by the old Snakemake pipeline is no longer needed —
case objects live in memory throughout their lifecycle.
"""

import asyncio
import json
import os
import sys


class Workflow:
    """
    Orchestrates CAVaLRi processing for a cohort.

    Call ``run()`` after cases have been added to the cohort via
    ``cohort.add_case(...)``.  Output files are written to
    ``cohort.output_path`` on completion.
    """

    def __init__(self, cohort):
        self.cohort = cohort

    # ---------------------------------------------------------------------- #
    #  Public entry point                                                      #
    # ---------------------------------------------------------------------- #

    def run(self, max_concurrent: int | None = None):
        """
        Run the full CAVaLRi pipeline.

        Parameters
        ----------
        max_concurrent : int | None
            Maximum number of cases processed simultaneously during the
            annotation / scoring phases.  Defaults to os.cpu_count().
        """
        from .async_runner import run_all_cases_async

        # ── Run all cases asynchronously ──────────────────────────────────
        asyncio.run(run_all_cases_async(self.cohort, max_concurrent=max_concurrent))

        # ── Build cohort-level summaries (fast, sequential) ───────────────
        self.cohort.build_cohort_summary()
        self.cohort.calculate_statistics()
        self.cohort.compile_cohort_variants()
        self.cohort.plot_figures()

        # ── Write output files ────────────────────────────────────────────
        self._write_outputs()

    # ---------------------------------------------------------------------- #
    #  Output                                                                  #
    # ---------------------------------------------------------------------- #

    def _write_outputs(self):
        cohort = self.cohort
        cases_dir   = os.path.join(cohort.output_path, 'cases')
        summary_dir = os.path.join(cohort.output_path, 'summary')

        for d in [cases_dir, summary_dir]:
            os.makedirs(d, exist_ok=True)

        # Per-case JSON + summary TSV
        for case in cohort.cases.values():
            json_path = os.path.join(cases_dir, f'{case.case_id}.json')
            tsv_path  = os.path.join(cases_dir, f'{case.case_id}.summary.tsv')
            with open(json_path, 'w') as fh:
                json.dump(case.case_data, fh, indent=4)
            case.case_summary.to_csv(tsv_path, sep='\t', index=False)

        # Cohort-level files
        cohort.cohort_summary.to_csv(
            os.path.join(summary_dir, 'cohort_summary.tsv'), sep='\t', index=False
        )
        cohort.cohort_variants.to_csv(
            os.path.join(summary_dir, 'cohort_variants.tsv'), sep='\t', index=False
        )
        cohort.roc_fig.savefig(os.path.join(summary_dir, 'roc.png'))
        cohort.topn_fig.savefig(os.path.join(summary_dir, 'topn.png'))
        cohort.topn_data.to_csv(
            os.path.join(summary_dir, 'topn_data.csv'), index=False
        )
