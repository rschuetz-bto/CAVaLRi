#!/usr/bin/env bash
# =============================================================================
# run_cagi7_pipeline.sh
# ---------------------
# Full CAGI7 RGP-CRAM pipeline:
#   1.  GATK HaplotypeCaller  CRAM → per-proband VCF
#   2.  prepare_cavalri_inputs.py  phenopacket + VCF → CAVaLRi input JSON
#   3.  cavalri_cohort.py  → CAVaLRi output JSON per case
#   4.  format_cagi7_submission.py  → CAGI7 TSV (raw + normalised)
#
# Usage
# -----
#   bash scripts/run_cagi7_pipeline.sh \
#       --cram-dir     data/cagi7/crams/ \
#       --pheno-dir    data/cagi7/phenopackets/ \
#       --ref          dependencies/hg38.fa \
#       --out-dir      output/cagi7/ \
#       [--cores       8] \
#       [--skip-gatk]          # if VCFs already exist
#
# Outputs
# -------
#   output/cagi7/vcfs/              per-proband VCFs (GATK)
#   output/cagi7/cavalri_inputs/    CAVaLRi input files per proband
#   output/cagi7/cavalri_outputs/   CAVaLRi output JSONs
#   output/cagi7/submissions/       CAGI7 TSV files (model 1 + model 2)
#
# Requirements
# ------------
#   - GATK 4.x  (gatk command on PATH, or GATK_JAR env var set)
#   - samtools   (for CRAM indexing if needed)
#   - Python 3.10+ with CAVaLRi dependencies installed
#   - conda / virtualenv with cavalri environment active
# =============================================================================

set -euo pipefail

# --------------------------------------------------------------------------- #
#  Defaults                                                                     #
# --------------------------------------------------------------------------- #
CRAM_DIR=""
PHENO_DIR=""
REF=""
OUT_DIR="output/cagi7"
CORES=4
SKIP_GATK=0
MAX_CANDIDATES=100
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

# --------------------------------------------------------------------------- #
#  Argument parsing                                                             #
# --------------------------------------------------------------------------- #
usage() {
    sed -n '2,30p' "$0"
    exit 1
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --cram-dir)     CRAM_DIR="$2";    shift 2 ;;
        --pheno-dir)    PHENO_DIR="$2";   shift 2 ;;
        --ref)          REF="$2";         shift 2 ;;
        --out-dir)      OUT_DIR="$2";     shift 2 ;;
        --cores)        CORES="$2";       shift 2 ;;
        --skip-gatk)    SKIP_GATK=1;      shift   ;;
        --max-candidates) MAX_CANDIDATES="$2"; shift 2 ;;
        -h|--help)      usage ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

# --------------------------------------------------------------------------- #
#  Validate required arguments                                                  #
# --------------------------------------------------------------------------- #
if [[ -z "$PHENO_DIR" ]]; then
    echo "ERROR: --pheno-dir is required"
    usage
fi

if [[ $SKIP_GATK -eq 0 ]]; then
    if [[ -z "$CRAM_DIR" || -z "$REF" ]]; then
        echo "ERROR: --cram-dir and --ref are required unless --skip-gatk is set"
        usage
    fi
fi

# --------------------------------------------------------------------------- #
#  Directory setup                                                              #
# --------------------------------------------------------------------------- #
VCF_DIR="${OUT_DIR}/vcfs"
INPUT_DIR="${OUT_DIR}/cavalri_inputs"
OUTPUT_DIR="${OUT_DIR}/cavalri_outputs"
SUBMISSION_DIR="${OUT_DIR}/submissions"

mkdir -p "${VCF_DIR}" "${INPUT_DIR}" "${OUTPUT_DIR}" "${SUBMISSION_DIR}"

# --------------------------------------------------------------------------- #
#  Helper: detect GATK executable                                               #
# --------------------------------------------------------------------------- #
find_gatk() {
    if command -v gatk &>/dev/null; then
        echo "gatk"
    elif [[ -n "${GATK_JAR:-}" && -f "${GATK_JAR}" ]]; then
        echo "java -jar ${GATK_JAR}"
    else
        echo ""
    fi
}

# --------------------------------------------------------------------------- #
#  Step 1: GATK HaplotypeCaller  CRAM → VCF                                    #
# --------------------------------------------------------------------------- #
if [[ $SKIP_GATK -eq 0 ]]; then
    echo "============================================================"
    echo "STEP 1: GATK HaplotypeCaller"
    echo "============================================================"

    GATK_CMD=$(find_gatk)
    if [[ -z "${GATK_CMD}" ]]; then
        echo "ERROR: GATK not found. Install GATK 4.x or set GATK_JAR=/path/to/gatk.jar"
        exit 1
    fi

    # Ensure reference index and dict exist
    if [[ ! -f "${REF}.fai" ]]; then
        echo "Indexing reference with samtools fai..."
        samtools faidx "${REF}"
    fi
    DICT="${REF%.fa}.dict"
    if [[ ! -f "${DICT}" ]]; then
        echo "Creating sequence dictionary..."
        ${GATK_CMD} CreateSequenceDictionary -R "${REF}"
    fi

    GATK_PIDS=()
    GATK_JOBS=0

    for CRAM_PATH in "${CRAM_DIR}"/*.cram "${CRAM_DIR}"/*.bam; do
        [[ -f "${CRAM_PATH}" ]] || continue

        BASENAME=$(basename "${CRAM_PATH}")
        # Strip extension to get proband ID (e.g. RGP_123_3)
        PROBAND_ID="${BASENAME%.cram}"
        PROBAND_ID="${PROBAND_ID%.bam}"

        OUT_VCF="${VCF_DIR}/${PROBAND_ID}.vcf.gz"

        if [[ -f "${OUT_VCF}" ]]; then
            echo "  [GATK] ${PROBAND_ID}: VCF already exists, skipping"
            continue
        fi

        # Index CRAM if needed
        if [[ ! -f "${CRAM_PATH}.crai" && ! -f "${CRAM_PATH%.cram}.crai" ]]; then
            echo "  [GATK] Indexing ${BASENAME}..."
            samtools index "${CRAM_PATH}"
        fi

        echo "  [GATK] Running HaplotypeCaller for ${PROBAND_ID}..."
        ${GATK_CMD} HaplotypeCaller \
            -R "${REF}" \
            -I "${CRAM_PATH}" \
            -O "${OUT_VCF}" \
            --emit-ref-confidence NONE \
            --sample-name "${PROBAND_ID}" \
            --tmp-dir /tmp \
            --native-pair-hmm-threads 2 \
            > "${VCF_DIR}/${PROBAND_ID}.gatk.log" 2>&1 &

        GATK_PIDS+=($!)
        GATK_JOBS=$((GATK_JOBS + 1))

        # Run up to CORES GATK jobs in parallel
        if [[ $GATK_JOBS -ge $CORES ]]; then
            for pid in "${GATK_PIDS[@]}"; do
                wait "$pid" || echo "  WARNING: GATK job $pid exited with error"
            done
            GATK_PIDS=()
            GATK_JOBS=0
        fi
    done

    # Wait for any remaining GATK jobs
    for pid in "${GATK_PIDS[@]}"; do
        wait "$pid" || echo "  WARNING: GATK job $pid exited with error"
    done

    echo "  GATK HaplotypeCaller complete."
fi


# --------------------------------------------------------------------------- #
#  Step 2: prepare_cavalri_inputs.py                                            #
# --------------------------------------------------------------------------- #
echo "============================================================"
echo "STEP 2: Prepare CAVaLRi inputs from phenopackets"
echo "============================================================"

PREPARE_SCRIPT="${REPO_ROOT}/scripts/prepare_cavalri_inputs.py"

PREPARE_PIDS=()
PREPARE_JOBS=0

for PHENO_PATH in "${PHENO_DIR}"/*.json; do
    [[ -f "${PHENO_PATH}" ]] || continue

    PHENO_BASE=$(basename "${PHENO_PATH}" .json)

    # Match phenopacket to VCF: look for exact match or prefix match
    VCF_PATH=""
    for EXT in ".vcf.gz" ".vcf"; do
        CANDIDATE="${VCF_DIR}/${PHENO_BASE}${EXT}"
        if [[ -f "${CANDIDATE}" ]]; then
            VCF_PATH="${CANDIDATE}"
            break
        fi
    done

    # Try suffix match: phenopacket is RGP_123, VCF is RGP_123_3
    if [[ -z "${VCF_PATH}" ]]; then
        for VCF_CANDIDATE in "${VCF_DIR}/${PHENO_BASE}_"*.vcf.gz \
                             "${VCF_DIR}/${PHENO_BASE}_"*.vcf; do
            if [[ -f "${VCF_CANDIDATE}" ]]; then
                VCF_PATH="${VCF_CANDIDATE}"
                break
            fi
        done
    fi

    if [[ -z "${VCF_PATH}" ]]; then
        echo "  WARNING: No VCF found for phenopacket ${PHENO_BASE}, skipping"
        continue
    fi

    echo "  [PREP] ${PHENO_BASE} + $(basename ${VCF_PATH})"

    python "${PREPARE_SCRIPT}" \
        --phenopacket "${PHENO_PATH}" \
        --vcf         "${VCF_PATH}" \
        --out-dir     "${INPUT_DIR}" \
        > "${INPUT_DIR}/${PHENO_BASE}.prep.log" 2>&1 &

    PREPARE_PIDS+=($!)
    PREPARE_JOBS=$((PREPARE_JOBS + 1))

    if [[ $PREPARE_JOBS -ge $CORES ]]; then
        for pid in "${PREPARE_PIDS[@]}"; do
            wait "$pid" || echo "  WARNING: prepare_cavalri_inputs.py exited with error for ${PHENO_BASE}"
        done
        PREPARE_PIDS=()
        PREPARE_JOBS=0
    fi
done

for pid in "${PREPARE_PIDS[@]}"; do
    wait "$pid" || echo "  WARNING: prepare_cavalri_inputs.py job $pid failed"
done

# Flatten case JSONs into INPUT_DIR (cavalri_cohort.py expects flat dir)
echo "  Collecting case JSON files..."
CASE_JSON_DIR="${INPUT_DIR}/cases_flat"
mkdir -p "${CASE_JSON_DIR}"

find "${INPUT_DIR}" -name "*.case.json" | while read -r JSON_PATH; do
    PROBAND_ID=$(basename "${JSON_PATH}" .case.json)
    cp "${JSON_PATH}" "${CASE_JSON_DIR}/${PROBAND_ID}.json"
done

N_CASES=$(find "${CASE_JSON_DIR}" -name "*.json" | wc -l | tr -d ' ')
echo "  Prepared ${N_CASES} case(s)."


# --------------------------------------------------------------------------- #
#  Step 3: CAVaLRi cohort run                                                   #
# --------------------------------------------------------------------------- #
echo "============================================================"
echo "STEP 3: CAVaLRi scoring (async, ${CORES} workers)"
echo "============================================================"

cd "${REPO_ROOT}"

python cavalri_cohort.py \
    --input_dir  "${CASE_JSON_DIR}" \
    --output_dir "${OUTPUT_DIR}" \
    2>&1 | tee "${OUTPUT_DIR}/cavalri_run.log"

echo "  CAVaLRi run complete."


# --------------------------------------------------------------------------- #
#  Step 4: Format CAGI7 submission                                              #
# --------------------------------------------------------------------------- #
echo "============================================================"
echo "STEP 4: Format CAGI7 submission"
echo "============================================================"

FORMAT_SCRIPT="${REPO_ROOT}/scripts/format_cagi7_submission.py"
CASE_OUTPUT_DIR="${OUTPUT_DIR}/cases"

# Model 1 — raw posterior probabilities
MODEL1="${SUBMISSION_DIR}/cavalri_rgpcram_model1.tsv"
echo "  Building Model 1 (raw EPCR)..."
python "${FORMAT_SCRIPT}" \
    --case-dir       "${CASE_OUTPUT_DIR}" \
    --vcf-dir        "${VCF_DIR}" \
    --out            "${MODEL1}" \
    --max-candidates "${MAX_CANDIDATES}"

# Model 2 — normalised EPCR (sums to ≤1 per proband)
MODEL2="${SUBMISSION_DIR}/cavalri_rgpcram_model2.tsv"
echo "  Building Model 2 (normalised EPCR)..."
python "${FORMAT_SCRIPT}" \
    --case-dir       "${CASE_OUTPUT_DIR}" \
    --vcf-dir        "${VCF_DIR}" \
    --out            "${MODEL2}" \
    --max-candidates "${MAX_CANDIDATES}" \
    --normalise


# --------------------------------------------------------------------------- #
#  Summary                                                                      #
# --------------------------------------------------------------------------- #
echo ""
echo "============================================================"
echo "  CAGI7 Pipeline Complete"
echo "============================================================"
echo ""
echo "  VCFs:             ${VCF_DIR}/"
echo "  CAVaLRi inputs:   ${INPUT_DIR}/"
echo "  CAVaLRi outputs:  ${OUTPUT_DIR}/"
echo ""
echo "  Submission files:"
echo "    Model 1 (raw):        ${MODEL1}"
echo "    Model 2 (normalised): ${MODEL2}"
echo ""
echo "  Lines in Model 1: $(wc -l < "${MODEL1}" 2>/dev/null || echo '?')"
echo "  Lines in Model 2: $(wc -l < "${MODEL2}" 2>/dev/null || echo '?')"
echo ""
echo "  Next step: submit to Synapse with scripts/submit_synapse.py"
echo "    python scripts/submit_synapse.py \\"
echo "        --file   ${MODEL1} \\"
echo "        --name   'CAVaLRi_Model1' \\"
echo "        --eval-id <evaluation_id>"
echo ""
