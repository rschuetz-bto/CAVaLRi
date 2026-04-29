import os
import re
import shlex
import subprocess
import sys
import json
from numpy import column_stack
import pandas as pd


def worker(cmd):
    """
    Runs a bash command using subprocess module
    """
    try:
        output = subprocess.check_output(cmd, shell=True, stderr=subprocess.STDOUT)
    except subprocess.CalledProcessError as e:
        output = e.output
    return output.decode('utf-8')


def _annovar_command(genotype):
    """Return the ANNOVAR annotation shell command string."""
    config = genotype.case.cohort.config
    conda_bin = genotype.case.cohort.conda_bin
    output = os.path.join(genotype.case.cohort.temp_dir, f"{genotype.case.case_id}.annotated")
    temp_out = os.path.abspath(f'{output}.hg38_multianno.vcf')
    unzipped_out = os.path.abspath(f'{output}.vcf')
    cmd = f"""
            {os.path.join(conda_bin, 'perl')} \
            {os.path.join(config['annovar_scripts'],'table_annovar.pl')} \
            -vcfinput {genotype.genotype_path} \
            {config['annovar_db']} \
            -buildver {config['genome_build']} \
            --out {output} \
            -remove \
            -protocol refGene,clinvar_20220320,gnomad30_genome \
            -operation g,f,f -nastring . \
            && mv {temp_out} {unzipped_out} \
            && bgzip {unzipped_out} \
            && tabix {unzipped_out}.gz
    """
    output_path = f"{output}.vcf.gz"
    return cmd, output_path


def annotate_variants(genotype):
    """Synchronous ANNOVAR annotation."""
    cmd, output_path = _annovar_command(genotype)
    worker(cmd)
    return output_path


async def annotate_variants_async(genotype):
    """Asynchronous ANNOVAR annotation — does not block the event loop."""
    from .async_utils import run_cmd
    cmd, output_path = _annovar_command(genotype)
    await run_cmd(cmd)
    return output_path
    