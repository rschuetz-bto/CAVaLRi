import os
import glob
import re
import subprocess
import logging
import pandas as pd
import argparse


def worker(command):
    """
    Runs a bash command using subprocess module
    """
    try:
        output = subprocess.check_output(command, shell=True, stderr=subprocess.STDOUT)
    except subprocess.CalledProcessError as e:
        output = e.output
    return output.decode('utf-8')


def _spliceai_dirs(genotype):
    """Return (input_folder, output_folder, vcf_path, input_vcf, output_vcf) for a case."""
    from .async_utils import ensure_dirs
    config = genotype.case.cohort.config
    conda_bin = genotype.case.cohort.conda_bin
    # Each case gets its own subdirectory to avoid collisions during parallel runs
    wrk_dir = os.path.join(genotype.case.cohort.temp_dir, genotype.case.case_id, 'spliceAI')
    input_folder  = os.path.join(wrk_dir, 'input')
    output_folder = os.path.join(wrk_dir, 'output')
    ensure_dirs(wrk_dir, input_folder,
                os.path.join(wrk_dir, 'predictions'),
                os.path.join(wrk_dir, 'resource'),
                output_folder)
    vcf_path         = os.path.join(genotype.case.cohort.temp_dir, f'{genotype.case.case_id}.filtered.vcf.gz')
    input_vcf        = os.path.join(input_folder,  f"{genotype.case.case_id}.spliceai.vcf")
    output_vcf       = os.path.join(output_folder, f"{genotype.case.case_id}.spliceai_annotated.vcf")
    filter_cmd = (
        f"{os.path.join(conda_bin, 'bcftools')} filter "
        f"-i 'INFO/Func.refGene==\"splicing\"' -Ov -o {input_vcf} {vcf_path}"
    )
    score_cmd = (
        f"{os.path.join(conda_bin, 'spliceai')} "
        f"-I {input_vcf} -O {output_vcf} -R {config['reference_path']} -A grch38"
    )
    return filter_cmd, score_cmd, output_vcf


def _parse_spliceai_output(output_vcf):
    """Parse SpliceAI output VCF into a scored DataFrame."""
    try:
        spliceai_df = pd.read_csv(output_vcf, sep='\t', comment='#')
    except Exception:
        return pd.DataFrame(columns=['CHROM', 'POS', 'REF', 'ALT', 'spliceai_score'])

    cols = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO']
    spliceai_df.columns = cols + list(range(len(spliceai_df.columns) - len(cols)))

    def parse_info(row):
        try:
            info = {x.split('=')[0]: x.split('=')[1]
                    for x in row['INFO'].split(';') if re.search('=', x)}
            sa = info['SpliceAI'].split('|')
            spliceai_score = max(sa[2:6])
            return 0 if spliceai_score == '.' else spliceai_score
        except Exception:
            return 0

    spliceai_df['spliceai_score'] = spliceai_df.apply(parse_info, axis=1)
    spliceai_df = (
        spliceai_df[['CHROM', 'POS', 'REF', 'ALT', 'spliceai_score']]
        .astype({'spliceai_score': float, 'POS': str, 'CHROM': str})
    )
    spliceai_df['CHROM'] = spliceai_df['CHROM'].str[3:]
    return spliceai_df


def run_spliceai(genotype):
    """Synchronous SpliceAI scoring."""
    filter_cmd, score_cmd, output_vcf = _spliceai_dirs(genotype)
    worker(filter_cmd)
    worker(score_cmd)
    return _parse_spliceai_output(output_vcf)


async def run_spliceai_async(genotype):
    """Asynchronous SpliceAI scoring — does not block the event loop."""
    from .async_utils import run_cmd
    filter_cmd, score_cmd, output_vcf = _spliceai_dirs(genotype)
    await run_cmd(filter_cmd)
    await run_cmd(score_cmd)
    return _parse_spliceai_output(output_vcf)
    