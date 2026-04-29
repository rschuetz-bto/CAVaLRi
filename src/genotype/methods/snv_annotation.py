import os
import subprocess
import pandas as pd
import vcf
import re


def worker(command):
    """
    Runs a bash command using subprocess module
    """
    try:
        output = subprocess.check_output(command, shell=True, stderr=subprocess.STDOUT)
    except subprocess.CalledProcessError as e:
        output = e.output
    return output.decode('utf-8')

def _snv_commands(genotype):
    """Return (filter_cmd, annotate_cmd, snv_input_vcf, snv_annotated_vcf) for a case."""
    from .async_utils import ensure_dirs
    config = genotype.case.cohort.config
    conda_bin = genotype.case.cohort.conda_bin
    # Case-specific subdirectory avoids collisions during parallel runs
    wrk_dir = os.path.join(genotype.case.cohort.temp_dir, genotype.case.case_id, 'snv')
    input_folder  = os.path.join(wrk_dir, 'input')
    output_folder = os.path.join(wrk_dir, 'output')
    ensure_dirs(wrk_dir, input_folder, output_folder)

    vcf_path       = os.path.join(genotype.case.cohort.temp_dir, f'{genotype.case.case_id}.filtered.vcf.gz')
    snv_input_vcf  = os.path.join(input_folder, f"{genotype.case.case_id}.snv.vcf")
    snv_annotated_vcf = os.path.join(input_folder, f"{genotype.case.case_id}.snv.annotated.vcf")

    snv_variant_types = ['missense_variant', 'nonsynonymous_SNV']
    exp = ' | '.join([f'INFO/ExonicFunc.refGene==\"{x}\"' for x in snv_variant_types])
    filter_cmd = (
        f"{os.path.join(conda_bin, 'bcftools')} filter "
        f"-i '{exp}' -Ov -o {snv_input_vcf} {vcf_path}"
    )
    annotate_cmd = f"""
            {os.path.join(conda_bin, 'perl')} \
            {os.path.join(config['annovar_scripts'],'table_annovar.pl')} \
            -vcfinput {snv_input_vcf} \
            {config['annovar_db']} \
            -buildver {config['genome_build']} \
            --out {snv_annotated_vcf} \
            -remove \
            -protocol dbnsfp42a \
            -operation f -nastring . \
            && mv {snv_annotated_vcf}.{config['genome_build']}_multianno.vcf {snv_annotated_vcf} \
            && {os.path.join(conda_bin, 'bgzip')} {snv_annotated_vcf}
            """
    return filter_cmd, annotate_cmd, snv_input_vcf, snv_annotated_vcf


def _parse_snv_scores(genotype, snv_input_vcf, snv_annotated_vcf):
    """Parse dbNSFP-annotated SNV VCF into a scored DataFrame."""
    config = genotype.case.cohort.config
    try:
        snv_df = pd.read_csv(snv_input_vcf, sep='\t', comment='#', header=None).iloc[:, :5]
        snv_df.columns = ['CHROM', 'POS', 'ID', 'REF', 'ALT']
        snv_df = snv_df.drop(columns='ID').astype({'POS': str})

        vcf_reader = vcf.Reader(
            filename=f'{snv_annotated_vcf}.gz', compressed=True, encoding='ISO-8859-1'
        )
        var_list = []
        for var in vcf_reader:
            chrom = var.CHROM
            pos   = var.POS
            ref   = var.REF
            alt   = ','.join([str(i) for i in var.ALT])
            try:
                score = var.INFO[config['dbNSFP_score']][0]
                if re.search('|', str(score)):
                    score = str(score).split('|')[0]
            except Exception:
                score = '0'
            var_list.append([chrom, pos, ref, alt, score])

        scored_df = pd.DataFrame(var_list, columns=['CHROM', 'POS', 'REF', 'ALT', 'SCORE'], dtype=str)
        scored_df = scored_df.astype({'POS': str})

        scored_snv_df = snv_df.merge(scored_df, on=['CHROM', 'POS', 'REF', 'ALT'], how='left')
        scored_snv_df.loc[scored_snv_df['SCORE'] == 'None', 'SCORE'] = 0
        scored_snv_df = (
            scored_snv_df
            .rename(columns={'SCORE': 'snv_score'})
            .reset_index(drop=True)
            .astype({'snv_score': float, 'CHROM': str})
        )
        scored_snv_df['CHROM'] = scored_snv_df['CHROM'].str[3:]
        return scored_snv_df

    except Exception:
        return pd.DataFrame(columns=['CHROM', 'POS', 'REF', 'ALT', 'score'])


def get_snv_scores(genotype):
    """Synchronous SNV dbNSFP scoring."""
    filter_cmd, annotate_cmd, snv_input_vcf, snv_annotated_vcf = _snv_commands(genotype)
    worker(filter_cmd)
    worker(annotate_cmd)
    return _parse_snv_scores(genotype, snv_input_vcf, snv_annotated_vcf)


async def get_snv_scores_async(genotype):
    """Asynchronous SNV dbNSFP scoring — does not block the event loop."""
    from .async_utils import run_cmd
    filter_cmd, annotate_cmd, snv_input_vcf, snv_annotated_vcf = _snv_commands(genotype)
    await run_cmd(filter_cmd)
    await run_cmd(annotate_cmd)
    return _parse_snv_scores(genotype, snv_input_vcf, snv_annotated_vcf)
    