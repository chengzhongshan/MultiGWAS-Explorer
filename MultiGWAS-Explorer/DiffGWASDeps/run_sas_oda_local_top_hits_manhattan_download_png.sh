#!/usr/bin/env bash
set -euo pipefail

DEPS_DIR="${DEPS_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)}"
WORKDIR="${WORKDIR:-$(cd "${DEPS_DIR}/.." && pwd -P)}"
SAS_ODA_FAILURE_GUARD="${SAS_ODA_FAILURE_GUARD:-${DEPS_DIR}/sas_oda_failure_guard.sh}"
if [[ ! -r "${SAS_ODA_FAILURE_GUARD}" ]]; then
  echo "ERROR: Required SAS ODA failure guard is unavailable: ${SAS_ODA_FAILURE_GUARD}" >&2
  exit 2
fi
# shellcheck source=sas_oda_failure_guard.sh
source "${SAS_ODA_FAILURE_GUARD}"
ODA_HELPER_SCRIPT="${ODA_HELPER_SCRIPT:-${DEPS_DIR}/run_sas_codes_or_script_in_ODA.pl}"
if [[ ! -f "${ODA_HELPER_SCRIPT}" ]]; then
  ODA_HELPER_SCRIPT="${WORKDIR}/run_sas_codes_or_script_in_ODA.pl"
fi
if [[ -f "${ODA_HELPER_SCRIPT}" ]]; then
  ODA_PERL_BASE=(perl "${ODA_HELPER_SCRIPT}")
else
  ODA_PERL_BASE=(perl -S run_sas_codes_or_script_in_ODA.pl)
fi
RUNNER_CONFIG_JSON="${RUNNER_CONFIG_JSON:-}"
CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES-__UNSET__}"
if [[ -n "${RUNNER_CONFIG_JSON}" ]]; then
  eval "$("perl" "${DEPS_DIR}/emit_diff_gwas_runner_env.pl" --config "${RUNNER_CONFIG_JSON}")"
fi
if [[ "${CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" != "__UNSET__" ]]; then
  LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}"
fi
PROJECT_TAG="${PROJECT_TAG:-PGC_SCZ}"
DEFAULT_DATA_GZ="/mnt/e/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Sex_Stratified_GWASs/PGC_SCZ_female_vs_male_diff_effects.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz"
DATA_GZ="${DATA_GZ:-${DEFAULT_DATA_GZ}}"
DEFAULT_REMOTE_DATA_BASENAME="PGC_SCZ_female_vs_male_diff_effects.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz"
REMOTE_DATA_BASENAME="${REMOTE_DATA_BASENAME:-$(basename "${DATA_GZ}")}"
TOP_HIT_FOCUS_PVAR="${TOP_HIT_FOCUS_PVAR:-ASN_STD_P}"
TOP_HIT_FILTER_EXPR="${TOP_HIT_FILTER_EXPR:-((ASN_STD_P>0) and (ASN_STD_P<1E-6)) or ((EUR_STD_P>0) and (EUR_STD_P<1E-6))}"
TOP_HIT_SIGNAL_THRSHD="${TOP_HIT_SIGNAL_THRSHD:-1e-6}"
TOP_HIT_DIST_BP="${TOP_HIT_DIST_BP:-1e6}"
TOP_HIT_SELECTION_METHOD="${TOP_HIT_SELECTION_METHOD:-ld}"
TOP_HIT_LD_SOURCE="${TOP_HIT_LD_SOURCE:-PLINK2_1KG}"
TOP_HIT_LD_PFILE="${TOP_HIT_LD_PFILE:-${WORKDIR}/cache/plink2_1kg_phase3/all_phase3}"
TOP_HIT_LD_PLINK2="${TOP_HIT_LD_PLINK2:-${WORKDIR}/cache/plink2_bin/plink2.exe}"
TOP_HIT_LD_R2_THRESHOLD="${TOP_HIT_LD_R2_THRESHOLD:-0.1}"
TOP_HIT_LD_POPULATIONS="${TOP_HIT_LD_POPULATIONS:-EUR ASN}"
TOP_HIT_LD_POPULATION_RULE="${TOP_HIT_LD_POPULATION_RULE:-ANY}"
TOP_HIT_LD_WINDOW_KB="${TOP_HIT_LD_WINDOW_KB:-1000}"
TOP_HIT_LD_LEADS_TSV="${TOP_HIT_LD_LEADS_TSV:-}"
TOP_HIT_LD_PRECLUMPED=0
TOP_HIT_LD_QUERY_FAILURE_ACTION="${TOP_HIT_LD_QUERY_FAILURE_ACTION:-DISTANCE}"
TOP_HIT_LD_CACHE_TSV="${TOP_HIT_LD_CACHE_TSV:-}"
TOP_HIT_LD_CACHE_MIN_R2="${TOP_HIT_LD_CACHE_MIN_R2:-0.2}"
TOP_HIT_LD_CACHE_MISS_ACTION="${TOP_HIT_LD_CACHE_MISS_ACTION:-WEB}"
LOCAL_WINDOW_BP="${LOCAL_WINDOW_BP:-1e7}"
TARGET_SNP_LIST="${TARGET_SNP_LIST:-}"
TARGET_SNP_GENES="${TARGET_SNP_GENES:-}"

normalize_reference_build_shell() {
  local value="${1:-hg38}"
  value="$(printf '%s' "${value}" | tr '[:upper:]' '[:lower:]')"
  case "${value}" in
    hg19|grch37|b37|build37|lift37) printf '%s' 'hg19' ;;
    t2t|hs1|chm13|chm13v2|chm13v2.0|t2t-chm13) printf '%s' 't2t' ;;
    *) printf '%s' 'hg38' ;;
  esac
}
REFERENCE_BUILD="$(normalize_reference_build_shell "${REFERENCE_BUILD:-hg38}")"
REFERENCE_CHROMOSOME_LENGTHS="$(
  perl -I"${DEPS_DIR}" -MChromosomeBounds=chromosome_length \
    -e 'print join(q{,}, map { chromosome_length($ARGV[0], $_) || 0 } 1..24)' \
    "${REFERENCE_BUILD}"
)"
case "${REFERENCE_BUILD}" in
  hg19)
    DEFAULT_GTF_DSD="FM.GTF_HG19"
    DEFAULT_GTF_LOCAL_DSD="gtf_hg19"
    DEFAULT_GTF_GZ_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh37_mapping/gencode.v49lift37.annotation.gtf.gz"
    ;;
  t2t)
    DEFAULT_GTF_DSD="FM.GTF_T2T"
    DEFAULT_GTF_LOCAL_DSD="gtf_t2t"
    DEFAULT_GTF_GZ_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/genes/hs1.ncbiRefSeq.gtf.gz"
    ;;
  *)
    DEFAULT_GTF_DSD="FM.GTF_HG38"
    DEFAULT_GTF_LOCAL_DSD="gtf_local_hits_manhattan"
    DEFAULT_GTF_GZ_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gtf.gz"
    ;;
esac

GTF_DSD="${GTF_DSD:-${DEFAULT_GTF_DSD}}"
# Local SAS has no ODA shared-library directory. Resolve its configured HOME
# inside SAS, after the runner has created the dedicated staging directory.
if [[ -n "${SAS_LOCAL_HOME_DIR:-}" ]]; then
  FM_LIBPATH="${FM_LIBPATH:-%sysfunc(pathname(HOME))}"
else
  FM_LIBPATH="${FM_LIBPATH:-/home/cheng.zhong.shan/my_shared_file_links/cheng.zhong.shan/F_vs_M_Covid19_Hosp}"
fi
GTF_LOCAL_DSD="${GTF_LOCAL_DSD:-${DEFAULT_GTF_LOCAL_DSD}}"
GTF_GZ_URL="${GTF_GZ_URL:-${DEFAULT_GTF_GZ_URL}}"
GET_GTF_MACRO_SAS="${GET_GTF_MACRO_SAS:-${DEPS_DIR}/get_genecode_gtf_data.sas}"
LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES:-1}"
MACRO_SAS="${DEPS_DIR}/Manhattan4DiffGWASs_png.sas"
TOP_HIT_DIST_MACRO_SAS="${DEPS_DIR}/get_top_signal_within_dist.sas"
TOP_HIT_LD_MACRO_SAS="${DEPS_DIR}/get_top_signal_with_ld.sas"
HAPLOREG_LD_QUERY_MACRO_SAS="${DEPS_DIR}/QueryLD_SNPs_at_Haploreg4.sas"
RUN_SAS_TEMPLATE="${DEPS_DIR}/run_sas_oda_local_top_hits_manhattan.sas"
SCHEMA_CONFIG_JSON="${SCHEMA_CONFIG_JSON:-${EXTRACTOR_CONFIG_JSON:-${WORKDIR}/configs/preset_pgc_scz_sex_diff.json}}"
SCHEMA_INCLUDE_HELPER="${SCHEMA_INCLUDE_HELPER:-${DEPS_DIR}/generate_sas_wide_import_include.pl}"
RENDER_SAS_HELPER="${RENDER_SAS_HELPER:-${DEPS_DIR}/render_sas_template.pl}"
LOCAL_SAS_DEBUG_EMITTER="${LOCAL_SAS_DEBUG_EMITTER:-${DEPS_DIR}/emit_local_sas_debug_script.pl}"
LOCAL_TOP_HITS_CSV_HELPER="${LOCAL_TOP_HITS_CSV_HELPER:-${DEPS_DIR}/generate_requested_top_hits_csv.pl}"
SINGLE_SNP_WIDE_HELPER="${SINGLE_SNP_WIDE_HELPER:-${DEPS_DIR}/extract_single_snp_wide_diff_gwas.pl}"

fresh_tabix_index_exists() {
  local data_path="$1"
  local index_path
  [[ -s "${data_path}" ]] || return 1
  for index_path in "${data_path}.tbi" "${data_path}.csi"; do
    [[ -s "${index_path}" ]] || continue
    [[ ! "${data_path}" -nt "${index_path}" ]] && return 0
  done
  return 1
}

resolve_existing_tabix_source() {
  local source_path="$1"
  local stem candidate
  fresh_tabix_index_exists "${source_path}" && { printf '%s' "${source_path}"; return 0; }
  stem="${source_path%.gz}"
  for candidate in \
    "${stem%.tsv}.tabix_ready.tsv.gz" \
    "${stem}.tabix_ready.tsv.gz"; do
    fresh_tabix_index_exists "${candidate}" || continue
    printf '%s' "${candidate}"
    return 0
  done
  printf '%s' "${source_path}"
}

manifest_metric_value() {
  local key="$1"
  local manifest="$2"
  awk -F '\t' -v wanted="${key}" '$1==wanted { print $2; exit }' "${manifest}"
}

if [[ -n "${SOURCE_LONG_GZ:-}" ]]; then
  SOURCE_LONG_GZ="$(resolve_existing_tabix_source "${SOURCE_LONG_GZ}")"
  if fresh_tabix_index_exists "${SOURCE_LONG_GZ}"; then
    echo "[prep] Using indexed long GWAS source for local Manhattan extraction: ${SOURCE_LONG_GZ}"
  fi
fi
SESSION_ID="${SESSION_ID:-mysession}"
USE_PERSISTENT_SESSION="${USE_PERSISTENT_SESSION:-0}"
CLEAN_ODA_INPUT="${CLEAN_ODA_INPUT:-1}"
CLEAN_ODA_OUTPUT="${CLEAN_ODA_OUTPUT:-1}"
SKIP_DATA_UPLOAD="${SKIP_DATA_UPLOAD:-0}"
KEEP_REMOTE_PLOT_DATA="${KEEP_REMOTE_PLOT_DATA:-0}"
EMIT_LOCAL_SAS_DEBUG="${EMIT_LOCAL_SAS_DEBUG:-0}"
LOCAL_SAS_DEBUG_ONLY="${LOCAL_SAS_DEBUG_ONLY:-0}"
MANHATTAN_GWAS_MODE="${LOCAL_MANHATTAN_GWAS_MODE:-${MANHATTAN_GWAS_MODE:-multi}}"
DEFAULT_MULTI_P_VAR="ALL_STD_P"
DEFAULT_MULTI_OTHER_P_VARS="ASN_STD_P EUR_STD_P ALL_DIFF_P ASN_DIFF_P EUR_DIFF_P"
DEFAULT_MULTI_GWAS_LABEL_NAMES="All standardized P|Asian standardized P|European standardized P|All female-vs-male diff P|Asian female-vs-male diff P|European female-vs-male diff P"
DEFAULT_SINGLE_P_VAR="ALL_STD_P"
DEFAULT_SINGLE_OTHER_P_VARS=""
DEFAULT_SINGLE_GWAS_LABEL_NAMES="All standardized P"
if [[ "${MANHATTAN_GWAS_MODE}" == "single" ]]; then
  DEFAULT_MANHATTAN_P_VAR="${DEFAULT_SINGLE_P_VAR}"
  DEFAULT_MANHATTAN_OTHER_P_VARS="${DEFAULT_SINGLE_OTHER_P_VARS}"
  DEFAULT_MANHATTAN_GWAS_LABEL_NAMES="${DEFAULT_SINGLE_GWAS_LABEL_NAMES}"
  DEFAULT_MANHATTAN_FIG_HEIGHT="760"
else
  DEFAULT_MANHATTAN_P_VAR="${DEFAULT_MULTI_P_VAR}"
  DEFAULT_MANHATTAN_OTHER_P_VARS="${DEFAULT_MULTI_OTHER_P_VARS}"
  DEFAULT_MANHATTAN_GWAS_LABEL_NAMES="${DEFAULT_MULTI_GWAS_LABEL_NAMES}"
  DEFAULT_MANHATTAN_FIG_HEIGHT="1000"
fi
MANHATTAN_P_VAR="${LOCAL_MANHATTAN_P_VAR:-${MANHATTAN_P_VAR:-${DEFAULT_MANHATTAN_P_VAR}}}"
GTF_LD_SNPS="${GTF_LD_SNPS:-}"
GTF_LD_MARKER_SYMBOL="${GTF_LD_MARKER_SYMBOL:-star}"
GTF_LD_MARKER_COLOR="${GTF_LD_MARKER_COLOR:-black}"
GTF_LD_DISPLAY_MODE="${GTF_LD_DISPLAY_MODE:-none}"
GTF_LD_R2_VALUES="${GTF_LD_R2_VALUES:-}"
GTF_LD_HEATMAP_COLORS="${GTF_LD_HEATMAP_COLORS:-CXF7FBFF CX6BAED6 CX54278F}"
GTF_LD_HEATMAP_LEGEND_TITLE="${GTF_LD_HEATMAP_LEGEND_TITLE:-LD r2 (EUR)}"
case "$(printf '%s' "${GTF_LD_DISPLAY_MODE}" | tr '[:upper:]' '[:lower:]')" in
  none|markers|heatmap|both) ;;
  *) echo "ERROR: Unsupported GTF_LD_DISPLAY_MODE=${GTF_LD_DISPLAY_MODE}" >&2; exit 2 ;;
esac
case "$(printf '%s' "${GTF_LD_MARKER_SYMBOL}" | tr '[:upper:]' '[:lower:]')" in
  star) GTF_LD_MARKER_CHAR='%str(*)' ;;
  plus) GTF_LD_MARKER_CHAR='+' ;;
  cross) GTF_LD_MARKER_CHAR='x' ;;
  circle) GTF_LD_MARKER_CHAR='o' ;;
  square) GTF_LD_MARKER_CHAR='#' ;;
  triangle) GTF_LD_MARKER_CHAR='^' ;;
  diamond) GTF_LD_MARKER_CHAR='<>' ;;
  *) echo "ERROR: Unsupported GTF_LD_MARKER_SYMBOL=${GTF_LD_MARKER_SYMBOL}" >&2; exit 2 ;;
esac
if [[ "${GTF_LD_MARKER_COLOR}" =~ ^#[0-9A-Fa-f]{6}$ ]]; then
  GTF_LD_MARKER_SAS_COLOR="CX${GTF_LD_MARKER_COLOR#\#}"
else
  GTF_LD_MARKER_SAS_COLOR="${GTF_LD_MARKER_COLOR}"
fi
MANHATTAN_OTHER_P_VARS="${LOCAL_MANHATTAN_OTHER_P_VARS-${MANHATTAN_OTHER_P_VARS:-${DEFAULT_MANHATTAN_OTHER_P_VARS}}}"
MANHATTAN_GWAS_LABEL_NAMES="${LOCAL_MANHATTAN_GWAS_LABEL_NAMES:-${MANHATTAN_GWAS_LABEL_NAMES:-${DEFAULT_MANHATTAN_GWAS_LABEL_NAMES}}}"
DEFAULT_MANHATTAN_FIG_WIDTH="${DEFAULT_MANHATTAN_FIG_WIDTH:-1800}"
MANHATTAN_FIG_WIDTH="${LOCAL_MANHATTAN_FIG_WIDTH:-${MANHATTAN_FIG_WIDTH:-${DEFAULT_MANHATTAN_FIG_WIDTH}}}"
MANHATTAN_FIG_HEIGHT="${LOCAL_MANHATTAN_FIG_HEIGHT:-${MANHATTAN_FIG_HEIGHT:-${DEFAULT_MANHATTAN_FIG_HEIGHT}}}"
LOCAL_MAX_HITS_PER_FIG="${LOCAL_MAX_HITS_PER_FIG:-6}"
LOCAL_MANHATTAN_ANGLE4XAXIS_LABEL="${LOCAL_MANHATTAN_ANGLE4XAXIS_LABEL:-}"
LOCAL_MANHATTAN_XGRP_Y_POS="${LOCAL_MANHATTAN_XGRP_Y_POS:-}"
LOCAL_MANHATTAN_YOFFSET_TOP="${LOCAL_MANHATTAN_YOFFSET_TOP:-}"
LOCAL_MANHATTAN_YOFFSET_BOTTOM="${LOCAL_MANHATTAN_YOFFSET_BOTTOM:-}"
LOCAL_MANHATTAN_FONTSIZE="${LOCAL_MANHATTAN_FONTSIZE:-}"
LOCAL_MANHATTAN_Y_AXIS_LABEL_SIZE="${LOCAL_MANHATTAN_Y_AXIS_LABEL_SIZE:-}"
LOCAL_MANHATTAN_Y_AXIS_VALUE_SIZE="${LOCAL_MANHATTAN_Y_AXIS_VALUE_SIZE:-}"
TOP_HIT_MAF_THRESHOLD="${TOP_HIT_MAF_THRESHOLD:-0}"
TOP_HIT_MAX_LOCI="${TOP_HIT_MAX_LOCI:-0}"

open_html_result() {
  local target="${1:-}"
  [[ -n "${target}" && -e "${target}" ]] || return 1
  if command -v cygstart >/dev/null 2>&1; then
    echo "Opening HTML result with cygstart..."
    cygstart "${target}" >/dev/null 2>&1 &
    return 0
  fi
  if [[ "$(uname -s 2>/dev/null || printf '')" == "Darwin" ]] && command -v open >/dev/null 2>&1; then
    echo "Opening HTML result with open..."
    open "${target}" >/dev/null 2>&1 &
    return 0
  fi
  if command -v xdg-open >/dev/null 2>&1; then
    echo "Opening HTML result with xdg-open..."
    xdg-open "${target}" >/dev/null 2>&1 &
    return 0
  fi
  if command -v python3 >/dev/null 2>&1; then
    echo "Opening HTML result with python3 webbrowser..."
    python3 -c 'import pathlib, sys, webbrowser; webbrowser.open(pathlib.Path(sys.argv[1]).resolve().as_uri())' "${target}" >/dev/null 2>&1 &
    return 0
  fi
  if command -v python >/dev/null 2>&1; then
    echo "Opening HTML result with python webbrowser..."
    python -c 'import pathlib, sys, webbrowser; webbrowser.open(pathlib.Path(sys.argv[1]).resolve().as_uri())' "${target}" >/dev/null 2>&1 &
    return 0
  fi
  echo "WARN: Could not auto-open ${target}. Install xdg-open, use macOS open, or set OPEN_RESULT=0." >&2
  return 1
}
TOP_HIT_GNOMAD_FREQ_FILE="${TOP_HIT_GNOMAD_FREQ_FILE:-}"
TOP_HIT_GNOMAD_POP_MAP="${TOP_HIT_GNOMAD_POP_MAP:-}"
LOCAL_OUTPUT_PREFIX="${LOCAL_OUTPUT_PREFIX:-${OUTPUT_PREFIX:-${PROJECT_TAG}_SAS_local_top_hits_manhattan}}"
LOCAL_HTML_TITLE="${LOCAL_MANHATTAN_HTML_TITLE:-${LOCAL_HTML_TITLE:-${HTML_TITLE:-${PROJECT_TAG} Local Top Hits Manhattan Plot}}}"
LOCAL_TOP_HITS_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME:-${LOCAL_OUTPUT_PREFIX}_top_hits.csv}"
TOP_HIT_LD_AUDIT_BASENAME="${TOP_HIT_LD_AUDIT_BASENAME:-${LOCAL_TOP_HITS_CSV_BASENAME%.csv}_ld_audit.tsv}"
if [[ -n "${TARGET_SNP_LIST}" ]]; then
  IFS=',' read -r -a _target_snp_csv_names <<< "${TARGET_SNP_LIST}"
  if [[ "${#_target_snp_csv_names[@]}" -eq 1 ]]; then
    _single_target_csv_tag="$(printf '%s' "${_target_snp_csv_names[0]}" | tr -c 'A-Za-z0-9._-' '_')"
  else
    _single_target_csv_tag="targets_$(printf '%s' "${TARGET_SNP_LIST}" | perl -MDigest::MD5=md5_hex -ne 'print substr(md5_hex($_),0,12)')"
  fi
  LOCAL_TOP_HITS_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME%.csv}_${_single_target_csv_tag}.csv"
  echo "[prep] TARGET_SNP_LIST is set, so a target-specific local-top-hit CSV will be used: ${LOCAL_TOP_HITS_CSV_BASENAME}"
fi
REQUESTED_TOP_HITS_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME%.csv}_requested_input.csv"
OPEN_RESULT="${OPEN_RESULT:-1}"
platform_is_linux=0
if [[ "$(uname -s)" == "Linux" ]]; then
  platform_is_linux=1
fi
if [[ -z "${LOCAL_MH_SUBMIT_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" ]]; then
    LOCAL_MH_SUBMIT_TIMEOUT_SECONDS=3600
  else
    LOCAL_MH_SUBMIT_TIMEOUT_SECONDS=1200
  fi
fi
if [[ -z "${LOCAL_MH_SUBMIT_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  LOCAL_MH_SUBMIT_TIMEOUT_GRACE_SECONDS=30
fi
if [[ -z "${ODA_HELPER_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" ]]; then
    ODA_HELPER_TIMEOUT_SECONDS=1200
  else
    ODA_HELPER_TIMEOUT_SECONDS=300
  fi
fi
if [[ -z "${ODA_HELPER_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  ODA_HELPER_TIMEOUT_GRACE_SECONDS=20
fi
if [[ -z "${ODA_DELETE_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" ]]; then
    ODA_DELETE_TIMEOUT_SECONDS=180
  else
    ODA_DELETE_TIMEOUT_SECONDS="${ODA_HELPER_TIMEOUT_SECONDS}"
  fi
fi
if [[ -z "${ODA_DELETE_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  ODA_DELETE_TIMEOUT_GRACE_SECONDS=20
fi
INCLUDE_PREFLIGHT_STANDALONE_DEBUG="${INCLUDE_PREFLIGHT_STANDALONE_DEBUG:-0}"
export SAS_ODA_RUN_TIMEOUT_SECONDS="${SAS_ODA_RUN_TIMEOUT_SECONDS:-${LOCAL_MH_SUBMIT_TIMEOUT_SECONDS}}"
export SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS="${SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS:-${LOCAL_MH_SUBMIT_TIMEOUT_GRACE_SECONDS}}"
export STANDALONE_INCLUDE_TARGET_DEBUG="${INCLUDE_PREFLIGHT_STANDALONE_DEBUG}"
# Dependencies are uploaded and verified below while holding the global lock;
# avoid refreshing the same %include files again during submit.
export INCLUDE_PREFLIGHT_REFRESH_REMOTE="${INCLUDE_PREFLIGHT_REFRESH_REMOTE:-0}"
LOCAL_MH_REUSE_CACHE_DIR="${LOCAL_MH_REUSE_CACHE_DIR:-${WORKDIR}/cache/local_manhattan_reuse}"

cd "${WORKDIR}"

if [[ "${USE_PERSISTENT_SESSION}" == "1" ]]; then
  ODA_PERL=("${ODA_PERL_BASE[@]}" --persistent --session-id "${SESSION_ID}")
else
  ODA_PERL=("${ODA_PERL_BASE[@]}")
fi

stamp="$(date +%Y%m%d_%H%M%S)"
PNG_OUT="${WORKDIR}/${LOCAL_OUTPUT_PREFIX}.png"
HTML_OUT="${WORKDIR}/${LOCAL_OUTPUT_PREFIX}.html"
CSV_OUT="${WORKDIR}/${LOCAL_TOP_HITS_CSV_BASENAME}"
REQUESTED_CSV_OUT="${WORKDIR}/cache/requested_top_hits/${REQUESTED_TOP_HITS_CSV_BASENAME}"
CANDIDATE_CSV_OUT="${REQUESTED_CSV_OUT%.csv}_candidates.csv"
LD_AUDIT_OUT="${WORKDIR}/${TOP_HIT_LD_AUDIT_BASENAME}"
TOP_HIT_LD_CACHE_BASENAME=""
if [[ -n "${TOP_HIT_LD_CACHE_TSV}" ]]; then
  if [[ ! -s "${TOP_HIT_LD_CACHE_TSV}" ]]; then
    echo "ERROR: TOP_HIT_LD_CACHE_TSV does not exist or is empty: ${TOP_HIT_LD_CACHE_TSV}" >&2
    exit 1
  fi
  TOP_HIT_LD_CACHE_BASENAME="$(basename "${TOP_HIT_LD_CACHE_TSV}")"
  perl -e 'exit(($ARGV[0]+0) < ($ARGV[1]+0) ? 1 : 0)' \
    "${TOP_HIT_LD_R2_THRESHOLD}" "${TOP_HIT_LD_CACHE_MIN_R2}" || {
      echo "ERROR: LD cutoff ${TOP_HIT_LD_R2_THRESHOLD} is below cache minimum ${TOP_HIT_LD_CACHE_MIN_R2}. Use live queries or raise the cutoff." >&2
      exit 1
    }
fi
RUN_SAS_RENDERED="${WORKDIR}/run_sas_oda_local_top_hits_manhattan.${stamp}.sas"
LOCAL_DEBUG_SAS_RENDERED="${WORKDIR}/run_sas_local_debug_local_top_hits_manhattan.${stamp}.sas"
IMPORT_BLOCK_RENDERED="${WORKDIR}/auto_wide_import_local_hits.${stamp}.sas"
GET_GTF_MACRO_UPLOAD_DIR="${WORKDIR}/.autogen_get_gtf_macro_local_mh_${stamp}"
GET_GTF_MACRO_BASENAME="get_genecode_gtf_data_local_mh_${stamp}.sas"
GET_GTF_MACRO_NAME="gtfdlmh_${stamp}"
GET_GTF_MACRO_UPLOAD="${GET_GTF_MACRO_UPLOAD_DIR}/${GET_GTF_MACRO_BASENAME}"
RUN_PREFIX="run_local_hits_manhattan_png_${stamp}"
RUN_LOG_DIR="${WORKDIR}/${RUN_PREFIX}"
RUN_LOG_FILE="${RUN_LOG_DIR}/output.html.info.txt"
TARGET_SNP_AUG_DIR="${WORKDIR}/.target_snp_wide_aug_local_mh_${stamp}"
TARGET_SNP_AUG_GZ="${WORKDIR}/target_snp_augmented_local_mh_${stamp}.tsv.gz"
TARGET_SNP_AUG_CACHE_MANAGED=0

if [[ ! -f "${ODA_HELPER_SCRIPT}" ]]; then
  echo "ERROR: SAS ODA helper script was not found: ${ODA_HELPER_SCRIPT}" >&2
  exit 1
fi

echo "[helper] Using SAS ODA helper: ${ODA_HELPER_SCRIPT}"
echo "[helper] Include preflight standalone target debug: ${STANDALONE_INCLUDE_TARGET_DEBUG}"

cleanup_generated_artifacts() {
  rm -f "${RUN_SAS_RENDERED}" "${IMPORT_BLOCK_RENDERED}"
  if [[ "${TARGET_SNP_AUG_CACHE_MANAGED}" != "1" ]]; then
    rm -f "${TARGET_SNP_AUG_GZ}"
  fi
  rm -rf "${GET_GTF_MACRO_UPLOAD_DIR}" "${TARGET_SNP_AUG_DIR}"
}

trap cleanup_generated_artifacts EXIT

run_oda_helper() {
  run_oda_helper_with_timeout "${ODA_HELPER_TIMEOUT_SECONDS}" "${ODA_HELPER_TIMEOUT_GRACE_SECONDS}" "$@"
}

run_oda_helper_with_timeout() {
  local timeout_seconds="$1"
  local grace_seconds="$2"
  shift 2
  if [[ -x /usr/bin/timeout && "${timeout_seconds}" =~ ^[0-9]+$ && "${timeout_seconds}" -gt 0 ]]; then
    /usr/bin/timeout --kill-after="${grace_seconds}s" "${timeout_seconds}s" \
      "${ODA_PERL[@]}" "$@"
    return $?
  fi
  "${ODA_PERL[@]}" "$@"
}

oda_upload_timeout_for_file() {
  local local_path="$1"
  local configured_timeout="${ODA_DATA_UPLOAD_TIMEOUT_SECONDS:-0}"
  local base_seconds="${ODA_UPLOAD_TIMEOUT_BASE_SECONDS:-300}"
  local per_mb_seconds="${ODA_UPLOAD_TIMEOUT_SECONDS_PER_MB:-10}"
  local size_bytes size_mb computed_timeout
  if [[ "${configured_timeout}" =~ ^[0-9]+$ && "${configured_timeout}" -gt 0 ]]; then
    printf '%s\n' "${configured_timeout}"
    return 0
  fi
  [[ "${base_seconds}" =~ ^[0-9]+$ ]] || base_seconds=300
  [[ "${per_mb_seconds}" =~ ^[0-9]+$ ]] || per_mb_seconds=10
  size_bytes="$(wc -c < "${local_path}" | tr -d '[:space:]')"
  [[ "${size_bytes}" =~ ^[0-9]+$ ]] || size_bytes=0
  size_mb=$(( (size_bytes + 1048575) / 1048576 ))
  computed_timeout=$(( base_seconds + size_mb * per_mb_seconds ))
  if (( computed_timeout < ODA_HELPER_TIMEOUT_SECONDS )); then
    computed_timeout="${ODA_HELPER_TIMEOUT_SECONDS}"
  fi
  printf '%s\n' "${computed_timeout}"
}

run_oda_upload_helper() {
  local local_path="$1"
  shift
  local upload_timeout
  upload_timeout="$(oda_upload_timeout_for_file "${local_path}")"
  echo "[upload] Allowing up to ${upload_timeout}s for $(basename "${local_path}") based on its byte size."
  # Match the Perl bulk-transfer deadline to the shell's upload allowance.
  SAS_ODA_SESSION_UPLOAD_TIMEOUT_SECONDS="${upload_timeout}" \
    run_oda_helper_with_timeout "${upload_timeout}" "${ODA_HELPER_TIMEOUT_GRACE_SECONDS}" \
      --run-timeout-seconds "${upload_timeout}" "$@"
}

oda_upload_many() {
  local output_prefix="$1"
  shift
  run_oda_helper "$@" --output-prefix "${output_prefix}"
}

oda_download_many() {
  local output_prefix="$1"
  shift
  run_oda_helper "$@" --output-prefix "${output_prefix}"
}

oda_delete_many() {
  local output_prefix="$1"
  shift
  run_oda_helper_with_timeout "${ODA_DELETE_TIMEOUT_SECONDS}" "${ODA_DELETE_TIMEOUT_GRACE_SECONDS}" \
    "$@" --output-prefix "${output_prefix}"
}

declare -a ODA_DELETE_MANIFEST=()
queue_oda_delete() {
  local remote_file="$1"
  local queued
  [[ -n "${remote_file}" ]] || return 0
  for queued in "${ODA_DELETE_MANIFEST[@]:-}"; do
    [[ "${queued}" == "${remote_file}" ]] && return 0
  done
  ODA_DELETE_MANIFEST+=("${remote_file}")
}

flush_oda_delete_manifest() {
  local remote_file
  local -a delete_args=()
  [[ "${#ODA_DELETE_MANIFEST[@]}" -gt 0 ]] || return 0
  echo "[cleanup manifest] Deleting ${#ODA_DELETE_MANIFEST[@]} SAS ODA file(s) in one session:"
  for remote_file in "${ODA_DELETE_MANIFEST[@]}"; do
    echo "  - ${remote_file}"
    delete_args+=(--delete-file "${remote_file}")
  done
  oda_delete_many "cleanup_local_hits_manhattan_manifest_${stamp}" "${delete_args[@]}" || true
  ODA_DELETE_MANIFEST=()
}

manhattan_submit_needs_retry() {
  [[ ! -s "${RUN_LOG_FILE}" ]] && return 0
  if grep -Eiq 'We failed in getConnection|The application could not log on to the server|server configuration is invalid|SAS process has terminated unexpectedly|SAS submit timed out' "${RUN_LOG_FILE}"; then
    return 0
  fi
  if grep -Eq 'HTML output saved to:|SAS job is completed!' "${RUN_LOG_FILE}"; then
    return 1
  fi
  local bytes
  bytes="$(wc -c < "${RUN_LOG_FILE}")"
  [[ "${bytes}" -lt 500 ]] && return 0
  return 1
}

manhattan_log_has_terminal_failure() {
  sas_oda_log_has_terminal_sas_error "${RUN_LOG_FILE}"
}

run_manhattan_submit() {
  if [[ -x /usr/bin/timeout ]]; then
    /usr/bin/timeout --kill-after="${LOCAL_MH_SUBMIT_TIMEOUT_GRACE_SECONDS}s" "${LOCAL_MH_SUBMIT_TIMEOUT_SECONDS}s" \
      "${ODA_PERL[@]}" \
      --file "${RUN_SAS_RENDERED}" \
      --output-prefix "${RUN_PREFIX}"
    return $?
  fi

  "${ODA_PERL[@]}" \
    --file "${RUN_SAS_RENDERED}" \
    --output-prefix "${RUN_PREFIX}"
}

cleanup_remote_generated_outputs() {
  if [[ "${CLEAN_ODA_OUTPUT}" != "1" ]]; then
    echo "[cleanup] Keeping generated remote Manhattan outputs because CLEAN_ODA_OUTPUT=${CLEAN_ODA_OUTPUT}."
    return 0
  fi

  local remote_png seen
  seen=""
  echo "[cleanup] Queueing generated remote Manhattan outputs for one SAS ODA cleanup manifest..."
  queue_oda_delete "${LOCAL_OUTPUT_PREFIX}.html"
  queue_oda_delete "${LOCAL_TOP_HITS_CSV_BASENAME}"
  queue_oda_delete "${REQUESTED_TOP_HITS_CSV_BASENAME}"
  queue_oda_delete "${TOP_HIT_LD_AUDIT_BASENAME}"

  while IFS= read -r remote_png; do
    [[ -z "${remote_png}" ]] && continue
    [[ "${remote_png}" =~ ^${LOCAL_OUTPUT_PREFIX}(_part[0-9]+)?\.png$ ]] || continue
    case "|${seen}|" in
      *"|${remote_png}|"*) continue ;;
    esac
    seen="${seen}|${remote_png}"
    queue_oda_delete "${remote_png}"
  done <<EOF
${remote_pngs:-}
EOF
}

remote_data_exists() {
  local check_output
  check_output="$(
    run_oda_helper \
      --dir4listing '~' \
      --output-prefix "check_remote_local_manhattan_data_${stamp}" 2>&1 || true
  )"
  printf '%s\n' "${check_output}" | grep -Fxq "${REMOTE_DATA_BASENAME}"
}

remote_data_size_bytes() {
  local info_output
  info_output="$(
    run_oda_helper \
      --file-info "~/${REMOTE_DATA_BASENAME}" \
      --output-prefix "check_remote_local_manhattan_size_${stamp}" 2>&1 || true
  )"
  printf '%s\n' "${info_output}" | awk -F '\t' '$1=="SIZE"{print $2}' | tail -n 1
}

remote_data_matches_local_size() {
  [[ -s "${DATA_GZ}" ]] || return 1
  local local_size remote_size
  local_size="$(wc -c < "${DATA_GZ}" | tr -d '[:space:]')"
  remote_size="$(remote_data_size_bytes | tr -d '[:space:]')"
  [[ -n "${local_size}" && -n "${remote_size}" && "${local_size}" == "${remote_size}" ]]
}

remote_data_known_to_oda() {
  local remote_size
  remote_size="$(remote_data_size_bytes | tr -d '[:space:]')"
  [[ -n "${remote_size}" ]] && return 0
  remote_data_exists
}

remote_home_file_size_bytes() {
  local remote_basename="$1"
  local info_output
  info_output="$(
    run_oda_helper \
      --file-info "~/${remote_basename}" \
      --output-prefix "check_remote_home_file_${stamp}" 2>&1 || true
  )"
  printf '%s\n' "${info_output}" | awk -F '\t' '$1=="SIZE"{print $2}' | tail -n 1
}

remote_home_file_matches_local_size() {
  local local_path="$1"
  local remote_basename="$2"
  [[ -s "${local_path}" ]] || return 1
  local local_size remote_size
  local_size="$(wc -c < "${local_path}" | tr -d '[:space:]')"
  remote_size="$(remote_home_file_size_bytes "${remote_basename}" | tr -d '[:space:]')"
  [[ -n "${local_size}" && -n "${remote_size}" && "${local_size}" == "${remote_size}" ]]
}

upload_home_file_if_needed() {
  local step_label="$1"
  local local_path="$2"
  local remote_basename="$3"
  local output_prefix="$4"
  local upload_path="${local_path}"
  local upload_attempt max_attempts
  [[ -s "${local_path}" ]] || return 1
  if remote_home_file_matches_local_size "${local_path}" "${remote_basename}"; then
    echo "${step_label} Reusing existing remote file in SAS ODA home: ${remote_basename}"
    return 0
  fi
  echo "${step_label} Uploading $(basename "${local_path}") to SAS ODA home as ${remote_basename}..."
  if [[ "$(basename "${local_path}")" != "${remote_basename}" ]]; then
    mkdir -p "${WORKDIR}/.oda_upload_aliases"
    upload_path="${WORKDIR}/.oda_upload_aliases/${remote_basename}"
    cp -f "${local_path}" "${upload_path}"
  fi
  max_attempts="${ODA_SMALL_UPLOAD_MAX_ATTEMPTS:-2}"
  upload_attempt=1
  while [[ "${upload_attempt}" -le "${max_attempts}" ]]; do
    run_oda_helper \
      --upload-file "${upload_path}" \
      --output-prefix "${output_prefix}_try${upload_attempt}"
    if remote_home_file_matches_local_size "${local_path}" "${remote_basename}"; then
      if [[ "${upload_path}" != "${local_path}" ]]; then
        rm -f "${upload_path}"
      fi
      return 0
    fi
    echo "[retry] Remote verification failed for ${remote_basename} after upload ${upload_attempt}/${max_attempts}." >&2
    run_oda_helper --delete-file "${remote_basename}" --output-prefix "delete_bad_${output_prefix}_${upload_attempt}" >/dev/null 2>&1 || true
    upload_attempt=$((upload_attempt+1))
  done
  if [[ "${upload_path}" != "${local_path}" ]]; then
    rm -f "${upload_path}"
  fi
  echo "ERROR: Could not upload and verify ${remote_basename} after ${max_attempts} attempt(s)." >&2
  return 1
}

delete_partial_remote_data() {
  echo "[repair] Removing partial or stale remote data file: ${REMOTE_DATA_BASENAME}"
  run_oda_helper \
    --delete-file "${REMOTE_DATA_BASENAME}" \
    --output-prefix "delete_partial_local_hits_subset_${stamp}" >/dev/null 2>&1 || true
}

upload_data_with_integrity_check() {
  local local_size remote_size verify_attempt upload_attempt max_upload_attempts max_verify_attempts
  local_size="$(wc -c < "${DATA_GZ}" | tr -d '[:space:]')"
  max_upload_attempts="${ODA_UPLOAD_MAX_ATTEMPTS:-2}"
  max_verify_attempts="${ODA_UPLOAD_VERIFY_ATTEMPTS:-4}"

  upload_attempt=1
  while [[ "${upload_attempt}" -le "${max_upload_attempts}" ]]; do
    run_oda_upload_helper "${DATA_GZ}" \
      --upload-file "${DATA_GZ}" \
      --output-prefix "upload_local_hits_subset_${stamp}_try${upload_attempt}"

    verify_attempt=1
    while [[ "${verify_attempt}" -le "${max_verify_attempts}" ]]; do
      remote_size="$(remote_data_size_bytes | tr -d '[:space:]')"
      if [[ -n "${remote_size}" && "${remote_size}" == "${local_size}" ]]; then
        return 0
      fi
      if [[ "${verify_attempt}" -lt "${max_verify_attempts}" ]]; then
        echo "[retry] Remote size check for ${REMOTE_DATA_BASENAME} did not stabilize yet (attempt ${verify_attempt}/${max_verify_attempts}, remote=${remote_size:-missing}). Reconnecting and retrying..."
        sleep "${ODA_UPLOAD_VERIFY_RETRY_SLEEP_SECONDS:-3}"
      fi
      verify_attempt=$((verify_attempt+1))
    done

    if [[ "${upload_attempt}" -lt "${max_upload_attempts}" ]]; then
      echo "[retry] Remote upload integrity check failed for ${REMOTE_DATA_BASENAME} after upload attempt ${upload_attempt}/${max_upload_attempts}. Re-uploading..."
      delete_partial_remote_data
      sleep "${ODA_UPLOAD_RETRY_SLEEP_SECONDS:-5}"
    fi
    upload_attempt=$((upload_attempt+1))
  done

  echo "ERROR: Remote upload size mismatch for ${REMOTE_DATA_BASENAME}. local=${local_size} remote=${remote_size:-missing}" >&2
  delete_partial_remote_data
  return 1
}

generate_requested_top_hits_csv_locally() {
  [[ -x "${LOCAL_TOP_HITS_CSV_HELPER}" || -f "${LOCAL_TOP_HITS_CSV_HELPER}" ]] || return 1
  local output_csv="${REQUESTED_CSV_OUT}"
  if [[ -z "${TARGET_SNP_LIST}" && "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" \
      && "$(printf '%s' "${TOP_HIT_LD_SOURCE}" | tr '[:lower:]' '[:upper:]')" == "PLINK2_1KG" \
      && "${LOCAL_SAS_DEBUG_ONLY}" != "1" && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" ]]; then
    output_csv="${CANDIDATE_CSV_OUT}"
  fi
  mkdir -p "$(dirname "${output_csv}")"
  echo "[prep] Preparing requested local-top-hit CSV locally..."
  local candidate_dist_bp="${TOP_HIT_DIST_BP}"
  local candidate_max_hits="${TOP_HIT_MAX_LOCI}"
  if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" && -z "${TARGET_SNP_LIST}" ]]; then
    candidate_dist_bp="0"
    candidate_max_hits="0"
    echo "[prep] Preparing all MAF-passing significant candidates for LD clumping."
  fi
  local -a cmd=(
    perl "${LOCAL_TOP_HITS_CSV_HELPER}"
    --input "${DATA_GZ}"
    --output "${output_csv}"
    --reuse-cache
    --top-hit-mode "${TOP_HIT_MODE:-differential}"
    --top-hit-focus-pvar "${TOP_HIT_FOCUS_PVAR}"
    --top-hit-signal-thrshd "${TOP_HIT_SIGNAL_THRSHD}"
    --top-hit-signal-thrshds "${TOP_HIT_SIGNAL_THRSHDS:-${TOP_HIT_SIGNAL_THRSHD}}"
    --top-hit-dist-bp "${candidate_dist_bp}"
    --maf-threshold "${TOP_HIT_MAF_THRESHOLD}"
    --max-hits "${candidate_max_hits}"
  )
  if [[ -n "${RUNNER_CONFIG_JSON}" ]]; then
    cmd+=(--runner-config "${RUNNER_CONFIG_JSON}")
  fi
  if [[ -n "${TARGET_SNP_LIST}" ]]; then
    cmd+=(--target-snps "${TARGET_SNP_LIST}")
  fi
  if [[ -n "${TARGET_SNP_GENES}" ]]; then
    cmd+=(--target-snp-genes "${TARGET_SNP_GENES}")
  fi
  if [[ -n "${TOP_HIT_GNOMAD_FREQ_FILE}" ]]; then
    cmd+=(--gnomad-freq-file "${TOP_HIT_GNOMAD_FREQ_FILE}")
  fi
  if [[ -n "${TOP_HIT_GNOMAD_POP_MAP}" ]]; then
    cmd+=(--gnomad-pop-map "${TOP_HIT_GNOMAD_POP_MAP}")
  fi
  "${cmd[@]}"
}

stable_hash_text() {
  perl -MDigest::MD5=md5_hex -e 'print md5_hex(join("\0", @ARGV));' "$@"
}

stable_hash_file() {
  perl -MDigest::MD5 -e 'open my $fh, q{<:raw}, $ARGV[0] or die $!; print Digest::MD5->new->addfile($fh)->hexdigest' "$1"
}

clump_requested_top_hits_locally() {
  [[ -z "${TARGET_SNP_LIST}" ]] || return 0
  [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" && "$(printf '%s' "${TOP_HIT_LD_SOURCE}" | tr '[:lower:]' '[:upper:]')" == "PLINK2_1KG" ]] || return 0
  [[ "${LOCAL_SAS_DEBUG_ONLY}" != "1" && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" ]] || return 0
  [[ -s "${CANDIDATE_CSV_OUT}" ]] || { echo "ERROR: Missing local LD candidate CSV: ${CANDIDATE_CSV_OUT}" >&2; return 1; }

  local ld_key ld_dir ld_base
  ld_key="$(stable_hash_text "$(stable_hash_file "${CANDIDATE_CSV_OUT}")" "${REFERENCE_BUILD}" \
    "${TOP_HIT_LD_POPULATIONS}" "${TOP_HIT_LD_POPULATION_RULE}" \
    "${TOP_HIT_LD_R2_THRESHOLD}" "${TOP_HIT_LD_WINDOW_KB}" "${TOP_HIT_DIST_BP}" \
    "${TOP_HIT_MAX_LOCI}" "${TOP_HIT_LD_PLINK2}" "${TOP_HIT_LD_PFILE}")"
  ld_dir="${WORKDIR}/cache/top_hit_ld"
  mkdir -p "${ld_dir}"
  ld_base="${ld_dir}/${SAFE_PROJECT_TAG}_${ld_key}"
  TOP_HIT_LD_LEADS_TSV="${ld_base}.leads.csv"
  if [[ -s "${TOP_HIT_LD_LEADS_TSV}" && -s "${ld_base}.audit.tsv" \
      && -s "${ld_base}.cache.tsv" && -s "${ld_base}.status.tsv" ]]; then
    echo "[skip] Reusing local PLINK2/1KG LD-clumped top hits: ${TOP_HIT_LD_LEADS_TSV}"
  else
    local -a ld_args=(
      --candidates "${CANDIDATE_CSV_OUT}" --build "${REFERENCE_BUILD}"
      --plink2 "${TOP_HIT_LD_PLINK2}"
      --populations "${TOP_HIT_LD_POPULATIONS}"
      --population-rule "${TOP_HIT_LD_POPULATION_RULE}"
      --r2-threshold "${TOP_HIT_LD_R2_THRESHOLD}"
      --window-kb "${TOP_HIT_LD_WINDOW_KB}"
      --fallback-dist-bp "${TOP_HIT_DIST_BP}"
      --max-leads "${TOP_HIT_MAX_LOCI}"
      --output-leads "${TOP_HIT_LD_LEADS_TSV}"
      --output-audit "${ld_base}.audit.tsv"
      --output-cache "${ld_base}.cache.tsv"
      --output-status "${ld_base}.status.tsv"
    )
    if [[ "${REFERENCE_BUILD}" == "hg38" ]]; then
      ld_args+=(--panel-dir "${WORKDIR}/cache/plink2_1kg_hg38")
    else
      ld_args+=(--pfile "${TOP_HIT_LD_PFILE}")
    fi
    echo "[prep] LD-clumping local Manhattan top hits with build-matched PLINK2/1KG genotypes."
    perl "${DEPS_DIR}/clump_top_hits_by_build.pl" "${ld_args[@]}"
  fi
  [[ -s "${TOP_HIT_LD_LEADS_TSV}" ]] || { echo "ERROR: Local LD clumping produced no lead table." >&2; return 1; }
  cp -f "${TOP_HIT_LD_LEADS_TSV}" "${REQUESTED_CSV_OUT}"
  cp -f "${ld_base}.audit.tsv" "${LD_AUDIT_OUT}"
  TOP_HIT_LD_PRECLUMPED=1
  echo "[prep] Uploading $(($(wc -l < "${REQUESTED_CSV_OUT}") - 1)) lead(s) after local LD assessment to SAS ODA; see ${LD_AUDIT_OUT} for unresolved variants."
}

compact_merged_target_windows() {
  [[ "${SOURCE_MODE:-}" == "merged_gwas_table" && -n "${TARGET_SNP_LIST}" ]] || return 0
  [[ -s "${DATA_GZ}" ]] || { echo "ERROR: Merged wide table is missing: ${DATA_GZ}" >&2; return 1; }
  if ! generate_requested_top_hits_csv_locally || [[ ! -s "${REQUESTED_CSV_OUT}" ]]; then
    echo "ERROR: Cannot locate the requested SNPs for a compact merged-wide local Manhattan input." >&2
    return 1
  fi
  LOCAL_TOP_HITS_CSV_PREGENERATED=1
  mkdir -p "${LOCAL_MH_REUSE_CACHE_DIR}/loci"
  local native_source indexed_hash indexed_wide compact_key compact_wide
  native_source="${DATA_GZ}"
  if command -v cygpath >/dev/null 2>&1; then
    native_source="$(cygpath -m "${DATA_GZ}")"
  fi
  indexed_hash="$(perl -MDigest::SHA=sha1_hex -e 'print substr(sha1_hex($ARGV[0]),0,12)' "${native_source}")"
  indexed_wide="${WORKDIR}/cache/gnuplot_wide_index/$(basename "${DATA_GZ}").${indexed_hash}.bgz"
  compact_key="$(stable_hash_text "${native_source}" "$(perl -e 'my @s=stat($ARGV[0]); die $! unless @s; print "$s[7]:$s[9]"' "${DATA_GZ}")" "${TARGET_SNP_LIST}" "${LOCAL_WINDOW_BP}" "sas-numeric-chr-v1" "$(perl -MDigest::MD5 -e 'open my $fh, q{<:raw}, $ARGV[0] or die $!; print Digest::MD5->new->addfile($fh)->hexdigest' "${REQUESTED_CSV_OUT}")")"
  compact_wide="${LOCAL_MH_REUSE_CACHE_DIR}/target_windows_${SAFE_PROJECT_TAG}_${compact_key}.tsv.gz"
  if [[ ! -s "${compact_wide}" ]]; then
    echo "[prep] Extracting requested merged-wide local Manhattan windows with tabix..."
    perl "${DEPS_DIR}/gnuplot/index_merged_wide_tabix.pl" --input "${DATA_GZ}" --output "${indexed_wide}"
    perl "${DEPS_DIR}/gnuplot/extract_merged_locus_wide_batch.pl" \
      --input "${DATA_GZ}" --indexed-input "${indexed_wide}" \
      --output-dir "${LOCAL_MH_REUSE_CACHE_DIR}/loci" \
      --window-bp "${LOCAL_WINDOW_BP}" --reference-build "${REFERENCE_BUILD}" \
      --targets-csv "${REQUESTED_CSV_OUT}" --combined-output "${compact_wide}" \
      --combined-numeric-chr
  else
    echo "[prep] Reusing compact merged-wide target windows: ${compact_wide}"
  fi
  [[ -s "${compact_wide}" ]] || { echo "ERROR: Compact local Manhattan input is missing: ${compact_wide}" >&2; return 1; }
  DATA_GZ="${compact_wide}"
  REMOTE_DATA_BASENAME="$(basename "${compact_wide}")"
  echo "[prep] SAS local Manhattan will upload only the requested full SNP windows: ${DATA_GZ}"
}

augment_data_gz_with_target_snp_windows() {
  [[ -n "${TARGET_SNP_LIST}" ]] || return 0
  [[ "${SOURCE_MODE:-}" == "merged_gwas_table" ]] && return 0

  if [[ -z "${SOURCE_LONG_GZ:-}" || ! -s "${SOURCE_LONG_GZ}" ]]; then
    echo "WARNING: TARGET_SNP_LIST was provided, but SOURCE_LONG_GZ is unavailable for building a compact local Manhattan subset." >&2
    return 0
  fi
  if [[ -z "${SCHEMA_CONFIG_JSON:-}" || ! -s "${SCHEMA_CONFIG_JSON}" ]]; then
    echo "WARNING: TARGET_SNP_LIST was provided, but SCHEMA_CONFIG_JSON is unavailable for building a compact local Manhattan subset." >&2
    return 0
  fi

  mkdir -p "${LOCAL_MH_REUSE_CACHE_DIR}"
  local target_cache_key target_cache_base schema_checksum source_stamp
  schema_checksum="$(perl -MDigest::MD5 -e 'open my $fh, q{<:raw}, $ARGV[0] or die $!; print Digest::MD5->new->addfile($fh)->hexdigest' "${SCHEMA_CONFIG_JSON}")"
  source_stamp="$(perl -e 'my @s=stat($ARGV[0]); die $! unless @s; print "$s[7]:$s[9]"' "${SOURCE_LONG_GZ}")"
  target_cache_key="$(
    stable_hash_text \
      "${PROJECT_TAG}" \
      "${TARGET_SNP_LIST}" \
      "${LOCAL_WINDOW_BP}" \
      "${SOURCE_LONG_GZ}" \
      "${source_stamp}" \
      "${SCHEMA_CONFIG_JSON}" \
      "${schema_checksum}"
  )"
  target_cache_base="${LOCAL_MH_REUSE_CACHE_DIR}/target_snp_augmented_${SAFE_PROJECT_TAG}_${target_cache_key}"
  if [[ -s "${target_cache_base}.tsv.gz" ]]; then
    TARGET_SNP_AUG_GZ="${target_cache_base}.tsv.gz"
    DATA_GZ="${TARGET_SNP_AUG_GZ}"
    REMOTE_DATA_BASENAME="$(basename "${TARGET_SNP_AUG_GZ}")"
    TARGET_SNP_AUG_CACHE_MANAGED=1
    echo "[prep] Reusing cached compact target-SNP local Manhattan subset: ${DATA_GZ}"
    return 0
  fi

  mkdir -p "${TARGET_SNP_AUG_DIR}"
  local snp safe_snp single_out single_manifest
  local coordinate_manifest coordinate_snp coordinate_chr coordinate_bp
  local -a target_snp_array=()
  local -a extra_args=()
  local -a hint_args=()
  echo "[prep] Building a compact local Manhattan subset directly from SOURCE_LONG_GZ for the requested target SNP(s)..."
  IFS=',' read -r -a target_snp_array <<< "${TARGET_SNP_LIST}"
  for snp in "${target_snp_array[@]}"; do
    snp="$(printf '%s' "${snp}" | sed 's/^[[:space:]]*//; s/[[:space:]]*$//')"
    [[ -n "${snp}" ]] || continue
    safe_snp="$(printf '%s' "${snp}" | tr -c 'A-Za-z0-9._-' '_')"
    single_out="${TARGET_SNP_AUG_DIR}/${safe_snp}.wide.tsv.gz"
    single_manifest="${TARGET_SNP_AUG_DIR}/${safe_snp}.manifest.tsv"
    hint_args=()
    for coordinate_manifest in "$(dirname "${SOURCE_LONG_GZ}")"/*"${safe_snp}"*.manifest.tsv; do
      [[ -s "${coordinate_manifest}" ]] || continue
      coordinate_snp="$(manifest_metric_value target_snp "${coordinate_manifest}" || true)"
      [[ "$(printf '%s' "${coordinate_snp}" | tr '[:upper:]' '[:lower:]')" == "$(printf '%s' "${snp}" | tr '[:upper:]' '[:lower:]')" ]] || continue
      coordinate_chr="$(manifest_metric_value target_chr "${coordinate_manifest}" || true)"
      coordinate_bp="$(manifest_metric_value target_bp "${coordinate_manifest}" || true)"
      if [[ -n "${coordinate_chr}" && "${coordinate_bp}" =~ ^[0-9]+$ ]]; then
        hint_args=(--target-chr "${coordinate_chr}" --target-bp "${coordinate_bp}")
        echo "[prep] Reusing cached target coordinate ${coordinate_chr}:${coordinate_bp} for ${snp}; the locus will be queried with Tabix."
        break
      fi
    done
    perl "${SINGLE_SNP_WIDE_HELPER}" \
      --config "${SCHEMA_CONFIG_JSON}" \
      --input "${SOURCE_LONG_GZ}" \
      --target-snp "${snp}" \
      --window-bp "${LOCAL_WINDOW_BP}" \
      --output "${single_out}" \
      --manifest "${single_manifest}" \
      "${hint_args[@]}"
    if [[ -s "${single_out}" ]]; then
      extra_args+=("${single_out}")
    else
      echo "WARNING: Failed to build a supplemental wide subset for target SNP ${snp}." >&2
    fi
  done

  [[ ${#extra_args[@]} -gt 0 ]] || return 0

  perl -MIO::Uncompress::Gunzip=gunzip,\$GunzipError -MIO::Compress::Gzip=gzip,\$GzipError -e '
    use strict;
    use warnings;
    my ($out_path, @inputs) = @ARGV;
    die "Need at least one input\n" unless @inputs;
    my $out = IO::Compress::Gzip->new($out_path) or die "Cannot write $out_path: $GzipError\n";
    my %seen;
    my @master_header;
    my %master_idx;
    my @datasets;
    for my $path (@inputs) {
      my $fh = IO::Uncompress::Gunzip->new($path) or die "Cannot open $path: $GunzipError\n";
      my $hdr = <$fh>;
      die "Missing header in $path\n" unless defined $hdr;
      chomp $hdr;
      my @h = split /\t/, $hdr, -1;
      for my $col (@h) {
        next if exists $master_idx{$col};
        $master_idx{$col} = scalar @master_header;
        push @master_header, $col;
      }
      push @datasets, [$path, \@h];
    }
    print {$out} join("\t", @master_header), "\n";
    for my $ds (@datasets) {
      my ($path, $header_ref) = @{$ds};
      my $fh = IO::Uncompress::Gunzip->new($path) or die "Cannot reopen $path: $GunzipError\n";
      <$fh>;
      my %idx;
      @idx{@{$header_ref}} = (0 .. $#{$header_ref});
      die "Required base columns missing in $path\n" unless exists $idx{CHR} && exists $idx{BP} && exists $idx{A1} && exists $idx{A2} && exists $idx{SNP};
      while (my $line = <$fh>) {
        chomp $line;
        next unless length $line;
        my @f = split /\t/, $line, -1;
        my $key = join("\t", @f[@idx{qw(CHR BP A1 A2 SNP)}]);
        next if $seen{$key}++;
        my %row;
        @row{@{$header_ref}} = @f;
        print {$out} join("\t", map { defined $row{$_} ? $row{$_} : q{} } @master_header), "\n";
      }
    }
    close $out or die "Failed closing $out_path: $!\n";
  ' "${TARGET_SNP_AUG_GZ}" "${extra_args[@]}"

  if [[ -s "${TARGET_SNP_AUG_GZ}" ]]; then
    cp -f "${TARGET_SNP_AUG_GZ}" "${target_cache_base}.tsv.gz"
    TARGET_SNP_AUG_GZ="${target_cache_base}.tsv.gz"
    TARGET_SNP_AUG_CACHE_MANAGED=1
    DATA_GZ="${TARGET_SNP_AUG_GZ}"
    REMOTE_DATA_BASENAME="$(basename "${TARGET_SNP_AUG_GZ}")"
    echo "[prep] Using compact target-SNP local Manhattan subset: ${DATA_GZ}"
  fi
}

SAFE_PROJECT_TAG="$(printf '%s' "${PROJECT_TAG}" | tr -c 'A-Za-z0-9._-' '_')"
compact_merged_target_windows
augment_data_gz_with_target_snp_windows

if [[ "${LOCAL_TOP_HITS_CSV_PREGENERATED:-0}" != "1" ]] && ! generate_requested_top_hits_csv_locally; then
  echo "ERROR: Local top-hit selection failed; refusing unfiltered SAS fallback." >&2
  exit 1
fi
clump_requested_top_hits_locally

perl "${SCHEMA_INCLUDE_HELPER}" \
  --config "${SCHEMA_CONFIG_JSON}" \
  --input-file "${DATA_GZ}" \
  --dataset scz_mh \
  --source-type gzip \
  --remote-basename "${REMOTE_DATA_BASENAME}" > "${IMPORT_BLOCK_RENDERED}"

perl "${RENDER_SAS_HELPER}" \
  --template "${RUN_SAS_TEMPLATE}" \
  --output "${RUN_SAS_RENDERED}" \
  --replace "TOP_HIT_FOCUS_PVAR=${TOP_HIT_FOCUS_PVAR}" \
  --replace "TOP_HIT_MODE=${TOP_HIT_MODE:-differential}" \
  --replace "TOP_HIT_FILTER_EXPR=${TOP_HIT_FILTER_EXPR}" \
  --replace "TOP_HIT_SIGNAL_THRSHD=${TOP_HIT_SIGNAL_THRSHD}" \
  --replace "TOP_HIT_SIGNAL_THRSHDS=${TOP_HIT_SIGNAL_THRSHDS:-${TOP_HIT_SIGNAL_THRSHD}}" \
  --replace "TOP_HIT_DIST_BP=${TOP_HIT_DIST_BP}" \
  --replace "TOP_HIT_SELECTION_METHOD=${TOP_HIT_SELECTION_METHOD}" \
  --replace "TOP_HIT_LD_PRECLUMPED=${TOP_HIT_LD_PRECLUMPED}" \
  --replace "TOP_HIT_LD_R2_THRESHOLD=${TOP_HIT_LD_R2_THRESHOLD}" \
  --replace "TOP_HIT_LD_POPULATIONS=${TOP_HIT_LD_POPULATIONS}" \
  --replace "TOP_HIT_LD_POPULATION_RULE=${TOP_HIT_LD_POPULATION_RULE}" \
  --replace "TOP_HIT_LD_QUERY_FAILURE_ACTION=${TOP_HIT_LD_QUERY_FAILURE_ACTION}" \
  --replace "TOP_HIT_LD_CACHE_BASENAME=${TOP_HIT_LD_CACHE_BASENAME}" \
  --replace "TOP_HIT_LD_CACHE_MIN_R2=${TOP_HIT_LD_CACHE_MIN_R2}" \
  --replace "TOP_HIT_LD_CACHE_MISS_ACTION=${TOP_HIT_LD_CACHE_MISS_ACTION}" \
  --replace "TOP_HIT_MAX_LOCI=${TOP_HIT_MAX_LOCI}" \
  --replace "TOP_HIT_LD_AUDIT_BASENAME=${TOP_HIT_LD_AUDIT_BASENAME}" \
  --replace "TARGET_SNP_LIST=${TARGET_SNP_LIST}" \
  --replace "TARGET_SNP_GENES=${TARGET_SNP_GENES}" \
  --replace "GTF_LD_SNPS=${GTF_LD_SNPS//,/ }" \
  --replace "GTF_LD_MARKER_SYMBOL=${GTF_LD_MARKER_CHAR}" \
  --replace "GTF_LD_MARKER_COLOR=${GTF_LD_MARKER_SAS_COLOR}" \
  --replace "GTF_LD_DISPLAY_MODE=${GTF_LD_DISPLAY_MODE}" \
  --replace "GTF_LD_R2_VALUES=${GTF_LD_R2_VALUES//,/ }" \
  --replace "GTF_LD_HEATMAP_COLORS=${GTF_LD_HEATMAP_COLORS}" \
  --replace "GTF_LD_HEATMAP_LEGEND_TITLE=${GTF_LD_HEATMAP_LEGEND_TITLE}" \
  --replace "COMMON_ASSOC_P_VARS=${COMMON_ASSOC_P_VARS:-}" \
  --replace "LOCAL_WINDOW_BP=${LOCAL_WINDOW_BP}" \
  --replace "REFERENCE_CHROMOSOME_LENGTHS=${REFERENCE_CHROMOSOME_LENGTHS}" \
  --replace "GTF_DSD=${GTF_DSD}" \
  --replace "FM_LIBPATH=${FM_LIBPATH}" \
  --replace "GTF_LOCAL_DSD=${GTF_LOCAL_DSD}" \
  --replace "GTF_GZ_URL=${GTF_GZ_URL}" \
  --replace "GTF_INCLUDE_NON_PROTEIN_CODING=${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" \
  --replace "GET_GTF_MACRO_BASENAME=${GET_GTF_MACRO_BASENAME}" \
  --replace "GET_GTF_MACRO_NAME=${GET_GTF_MACRO_NAME}" \
  --replace "MANHATTAN_P_VAR=${MANHATTAN_P_VAR}" \
  --replace "MANHATTAN_OTHER_P_VARS=${MANHATTAN_OTHER_P_VARS}" \
  --replace "MANHATTAN_GWAS_LABEL_NAMES=${MANHATTAN_GWAS_LABEL_NAMES}" \
  --replace "MANHATTAN_FIG_WIDTH=${MANHATTAN_FIG_WIDTH}" \
  --replace "MANHATTAN_FIG_HEIGHT=${MANHATTAN_FIG_HEIGHT}" \
  --replace "LOCAL_MAX_HITS_PER_FIG=${LOCAL_MAX_HITS_PER_FIG}" \
  --replace "LOCAL_MANHATTAN_ANGLE4XAXIS_LABEL=${LOCAL_MANHATTAN_ANGLE4XAXIS_LABEL}" \
  --replace "LOCAL_MANHATTAN_XGRP_Y_POS=${LOCAL_MANHATTAN_XGRP_Y_POS}" \
  --replace "LOCAL_MANHATTAN_YOFFSET_TOP=${LOCAL_MANHATTAN_YOFFSET_TOP}" \
  --replace "LOCAL_MANHATTAN_YOFFSET_BOTTOM=${LOCAL_MANHATTAN_YOFFSET_BOTTOM}" \
  --replace "LOCAL_MANHATTAN_FONTSIZE=${LOCAL_MANHATTAN_FONTSIZE}" \
  --replace "LOCAL_MANHATTAN_Y_AXIS_LABEL_SIZE=${LOCAL_MANHATTAN_Y_AXIS_LABEL_SIZE}" \
  --replace "LOCAL_MANHATTAN_Y_AXIS_VALUE_SIZE=${LOCAL_MANHATTAN_Y_AXIS_VALUE_SIZE}" \
  --replace "LOCAL_TOP_HITS_CSV_BASENAME=${LOCAL_TOP_HITS_CSV_BASENAME}" \
  --replace "REQUESTED_TOP_HITS_CSV_BASENAME=${REQUESTED_TOP_HITS_CSV_BASENAME}" \
  --replace "OUTPUT_PREFIX=${LOCAL_OUTPUT_PREFIX}" \
  --replace "HTML_TITLE=${LOCAL_HTML_TITLE}" \
  --replace-file "WIDE_IMPORT_BLOCK=${IMPORT_BLOCK_RENDERED}"

rm -f "${PNG_OUT}" "${HTML_OUT}" "${CSV_OUT}"
mkdir -p "${GET_GTF_MACRO_UPLOAD_DIR}"

cat > "${GET_GTF_MACRO_UPLOAD}" <<'EOF'
%macro __GET_GTF_MACRO_NAME__(gtf_gz_url=,outdsd=,region_chrs=,region_starts=,region_ends=);
  %local _basename _home _cache_path _download_rc _n_regions _ri;
  %if %sysevalf(%superq(gtf_gz_url)=,boolean) %then %do;
    %put ERROR: get_genecode_gtf_data requires gtf_gz_url=;
    %abort 255;
  %end;
  %if %sysevalf(%superq(outdsd)=,boolean) %then %let outdsd=gtf_hg38;
  %let _n_regions=%sysfunc(countw(%superq(region_chrs),|));

  %let _basename=%scan(%superq(gtf_gz_url),-1,/);
  %if %sysevalf(%superq(_basename)=,boolean) %then %let _basename=&outdsd..gtf.gz;
  %let _home=%sysfunc(coalescec(%sysget(HOME),%sysfunc(pathname(work))));
  %let _cache_path=&_home/%superq(_basename);

  %if %sysfunc(fileexist("&_cache_path")) %then %do;
    %put NOTE: Reusing cached GTF.gz from SAS ODA home: &_cache_path;
  %end;
  %else %do;
    %put NOTE: No cached GTF.gz found in SAS ODA home. Downloading &_basename from &gtf_gz_url;
    filename _gtfraw "&_cache_path" recfm=n;
    proc http url="&gtf_gz_url" method="GET" out=_gtfraw;
    run;
    %let _download_rc=&SYS_PROCHTTP_STATUS_CODE;
    filename _gtfraw clear;
    %if %sysevalf(%superq(_download_rc)=,boolean) or &_download_rc >= 400 %then %do;
      %put ERROR: Failed to download &gtf_gz_url into &_cache_path (HTTP=&_download_rc).;
      %abort 255;
    %end;
  %end;

  filename _gtfgz zip "&_cache_path" gzip;
  data &outdsd;
    length seqname chr chr_raw source $64 feature type $32 score $16 strand $4 frame $8 attribute $1;
    length gene_id gene_name transcript_id transcript_name gene_type transcript_type gene genesymbol ensembl $256;
    length start end st en bp1 bp2 txStart txEnd protein_coding 8 attribute_raw $32767;
    infile _gtfgz dlm='09'x dsd truncover lrecl=1048576 firstobs=1;
    input seqname :$64.
          source :$64.
          feature :$32.
          start
          end
          score :$16.
          strand :$4.
          frame :$8.
          attribute_raw :$32767.;
    if missing(seqname) then delete;
    if substr(seqname,1,1)='#' then delete;
    if lowcase(feature) ne 'gene' then delete;

    chr_raw=seqname;
    chr=prxchange('s/^chr//i',1,strip(seqname));
    st=start;
    en=end;
    bp1=start;
    bp2=end;
    txStart=start;
    txEnd=end;

    %if &_n_regions > 0 %then %do;
    _keep_region=0;
    %do _ri=1 %to &_n_regions;
      if upcase(compress(strip(chr),'CHR')) = "%upcase(%scan(%superq(region_chrs),&_ri,|))"
         and end >= %scan(%superq(region_starts),&_ri,|)
         and start <= %scan(%superq(region_ends),&_ri,|) then _keep_region=1;
    %end;
    if _keep_region=0 then delete;
    %end;

    gene_id=prxchange('s/.*gene_id "([^"]+)".*/$1/i',1,attribute_raw);
    if gene_id=attribute_raw then gene_id='';
    gene_name=prxchange('s/.*gene_name "([^"]+)".*/$1/i',1,attribute_raw);
    if gene_name=attribute_raw then gene_name='';
    transcript_id='';
    transcript_name='';
    gene_type=prxchange('s/.*gene_type "([^"]+)".*/$1/i',1,attribute_raw);
    if gene_type=attribute_raw then gene_type='';
    transcript_type='';
    gene=coalescec(gene_name,gene_id,transcript_name,transcript_id,feature);
    genesymbol=coalescec(gene_name,gene,transcript_name,gene_id,transcript_id,feature);
    ensembl=coalescec(source,'gencode');
    type='gene';
    attribute='';
    protein_coding=(index(lowcase(coalescec(gene_type,attribute_raw,'')),'protein_coding')>0);
  run;
  filename _gtfgz clear;
%mend;
EOF
perl -0pi -e 's/__GET_GTF_MACRO_NAME__/\Q'"${GET_GTF_MACRO_NAME}"'\E/g' "${GET_GTF_MACRO_UPLOAD}"

if [[ "${EMIT_LOCAL_SAS_DEBUG}" == "1" || "${LOCAL_SAS_DEBUG_ONLY}" == "1" ]]; then
  perl "${LOCAL_SAS_DEBUG_EMITTER}" \
    --mode local_manhattan \
    --input "${RUN_SAS_RENDERED}" \
    --output "${LOCAL_DEBUG_SAS_RENDERED}" \
    --workdir "${WORKDIR}" \
    --deps-dir "${DEPS_DIR}" \
    --data-gz "${DATA_GZ}" \
    --top-hits-csv "${REQUESTED_CSV_OUT}" \
    --gtf-macro-upload "${GET_GTF_MACRO_UPLOAD}" \
    --gtf-local-dataset "${GTF_LOCAL_DSD}" \
    --manhattan-macro "${MACRO_SAS}" \
    --output-html-basename "$(basename "${HTML_OUT}")" >/dev/null
  echo "[local-sas] Emitted local-SAS debug script: ${LOCAL_DEBUG_SAS_RENDERED}"
fi

if [[ "${LOCAL_SAS_DEBUG_ONLY}" == "1" ]]; then
  echo "[local-sas] LOCAL_SAS_DEBUG_ONLY=1, skipping SAS ODA submit."
  exit 0
fi

# SAS ODA home filenames and plot outputs are shared across sessions. Serialize
# staging, submission, download, and cleanup to prevent cross-job corruption.
mkdir -p "${WORKDIR}/cache"
SAS_ODA_PIPELINE_LOCK_FILE="${SAS_ODA_PIPELINE_LOCK_FILE:-${WORKDIR}/cache/sas_oda_pipeline.lock}"
echo "[lock] Waiting for exclusive SAS ODA pipeline access: ${SAS_ODA_PIPELINE_LOCK_FILE}"
pipeline_uname="$(uname -s 2>/dev/null || printf 'unknown')"
if [[ "${pipeline_uname}" != CYGWIN* ]] && command -v flock >/dev/null 2>&1; then
  exec 9>"${SAS_ODA_PIPELINE_LOCK_FILE}"
  flock -w "${SAS_ODA_PIPELINE_LOCK_TIMEOUT_SECONDS:-14400}" 9 || {
    echo "ERROR: Timed out waiting for the SAS ODA pipeline lock." >&2
    exit 1
  }
else
  # macOS lacks flock, and Cygwin child processes can inherit a flock file
  # descriptor after a timed-out helper exits.  An atomic directory cannot be
  # inherited by SASPy/Java and is safely reclaimed using the owning PID.
  SAS_ODA_PIPELINE_LOCK_DIR="${SAS_ODA_PIPELINE_LOCK_FILE}.d"
  lock_waited=0
  lock_timeout="${SAS_ODA_PIPELINE_LOCK_TIMEOUT_SECONDS:-14400}"
  while ! mkdir "${SAS_ODA_PIPELINE_LOCK_DIR}" 2>/dev/null; do
    if [[ -r "${SAS_ODA_PIPELINE_LOCK_DIR}/pid" ]]; then
      read -r lock_owner < "${SAS_ODA_PIPELINE_LOCK_DIR}/pid" || lock_owner=''
      if [[ "${lock_owner}" =~ ^[0-9]+$ ]] && ! kill -0 "${lock_owner}" 2>/dev/null; then
        rm -f "${SAS_ODA_PIPELINE_LOCK_DIR}/pid"
        rmdir "${SAS_ODA_PIPELINE_LOCK_DIR}" 2>/dev/null || true
        continue
      fi
    fi
    if (( lock_waited >= lock_timeout )); then
      echo "ERROR: Timed out waiting for the SAS ODA pipeline lock." >&2
      exit 1
    fi
    sleep 1
    lock_waited=$((lock_waited + 1))
  done
  printf '%s\n' "$$" > "${SAS_ODA_PIPELINE_LOCK_DIR}/pid"
  cleanup_sas_oda_pipeline_lock() {
    rm -f "${SAS_ODA_PIPELINE_LOCK_DIR}/pid"
    rmdir "${SAS_ODA_PIPELINE_LOCK_DIR}" 2>/dev/null || true
  }
  trap cleanup_sas_oda_pipeline_lock EXIT HUP INT TERM
fi
echo "[lock] Acquired exclusive SAS ODA pipeline access."

echo "[1/5] Uploading and verifying SAS include dependencies..."
oda_upload_many \
  "upload_local_hits_support_${stamp}" \
  --upload-file "${MACRO_SAS}" \
  --upload-file "${DEPS_DIR}/rank4grps.sas" \
  --upload-file "${DEPS_DIR}/totobsindsd.sas" \
  --upload-file "${TOP_HIT_DIST_MACRO_SAS}" \
  --upload-file "${DEPS_DIR}/get_top_hits4Manhattan.sas" \
  --upload-file "${DEPS_DIR}/get_tgt_hits4Manhattan.sas" \
  --upload-file "${TOP_HIT_LD_MACRO_SAS}" \
  --upload-file "${HAPLOREG_LD_QUERY_MACRO_SAS}" \
  --upload-file "${GET_GTF_MACRO_UPLOAD}"

if [[ -n "${TOP_HIT_LD_CACHE_TSV}" ]]; then
  upload_home_file_if_needed \
    "[1a/5]" \
    "${TOP_HIT_LD_CACHE_TSV}" \
    "${TOP_HIT_LD_CACHE_BASENAME}" \
    "upload_local_hits_ld_cache_${stamp}"
fi

if [[ -s "${REQUESTED_CSV_OUT}" ]]; then
  upload_home_file_if_needed \
    "[1b/5]" \
    "${REQUESTED_CSV_OUT}" \
    "${REQUESTED_TOP_HITS_CSV_BASENAME}" \
    "upload_local_hits_requested_csv_${stamp}"
fi

if [[ "${SKIP_DATA_UPLOAD}" == "1" ]]; then
  echo "[2/5] Reusing already-uploaded gzipped local-top-hit Manhattan subset in SAS ODA: ${REMOTE_DATA_BASENAME}"
elif [[ "${KEEP_REMOTE_PLOT_DATA}" == "1" ]] && remote_data_matches_local_size; then
  echo "[2/5] Keeping and reusing existing remote local-top-hit Manhattan subset in SAS ODA: ${REMOTE_DATA_BASENAME}"
else
  echo "[2/5] Uploading gzipped local-top-hit Manhattan subset to SAS ODA..."
  if remote_data_known_to_oda && ! remote_data_matches_local_size; then
    echo "[repair] Existing remote file has the wrong size and will be replaced."
    delete_partial_remote_data
  fi
  # Large GWAS subset uploads are more reliable through a one-shot ODA
  # connection than through the persistent session server.
  upload_data_with_integrity_check
fi

echo "[3/5] Running SAS local top-hits Manhattan plot..."
LOCAL_MH_SUBMIT_MAX_ATTEMPTS="${LOCAL_MH_SUBMIT_MAX_ATTEMPTS:-2}"
LOCAL_MH_SUBMIT_RETRY_SLEEP_SECONDS="${LOCAL_MH_SUBMIT_RETRY_SLEEP_SECONDS:-10}"
local_mh_submit_attempt=1
local_mh_submit_log_incomplete_after_success=0
while :; do
  rm -f "${RUN_LOG_FILE}"
  local_mh_submit_rc=0
  if run_manhattan_submit; then
    local_mh_submit_rc=0
  else
    local_mh_submit_rc=$?
    echo "[3b/5] Local Manhattan SAS submit attempt ${local_mh_submit_attempt} exited with status ${local_mh_submit_rc}."
  fi
  if sas_oda_report_space_exhaustion "${RUN_LOG_FILE}" "local-Manhattan SAS submit attempt ${local_mh_submit_attempt}"; then
    exit "${SAS_ODA_SPACE_EXHAUSTION_EXIT_CODE:-73}"
  fi
  if sas_oda_report_native_abort "${local_mh_submit_rc}" "${RUN_LOG_DIR}/output.run.status.json" "local-Manhattan SAS submit attempt ${local_mh_submit_attempt}"; then
    exit 134
  fi
  if sas_oda_report_remote_termination "${RUN_LOG_FILE}" "${RUN_LOG_DIR}/output.run.status.json" "local-Manhattan SAS submit attempt ${local_mh_submit_attempt}" "${local_mh_submit_rc}"; then
    exit "${SAS_ODA_REMOTE_TERMINATION_EXIT_CODE:-74}"
  fi
  if manhattan_log_has_terminal_failure; then
    echo "ERROR: Local Manhattan SAS log contains a deterministic terminal error; preserving the log and not retrying: ${RUN_LOG_FILE}" >&2
    exit 1
  fi
  if [[ "${local_mh_submit_rc}" -eq 0 ]] && ! manhattan_submit_needs_retry; then
    break
  fi
  if [[ "${local_mh_submit_attempt}" -ge "${LOCAL_MH_SUBMIT_MAX_ATTEMPTS}" ]]; then
    if [[ "${local_mh_submit_rc}" -ne 0 ]]; then
      echo "ERROR: Local Manhattan SAS submit failed with status ${local_mh_submit_rc} after ${local_mh_submit_attempt} attempt(s)." >&2
      exit 1
    else
      echo "WARNING: Local Manhattan SAS submit log still looks incomplete after ${local_mh_submit_attempt} attempt(s): ${RUN_LOG_FILE}" >&2
      echo "WARNING: Proceeding to remote artifact download/recovery because the SAS submit itself exited with status 0." >&2
      local_mh_submit_log_incomplete_after_success=1
      break
    fi
  fi
  next_attempt=$((local_mh_submit_attempt + 1))
  if [[ "${local_mh_submit_rc}" -ne 0 ]]; then
    echo "[3b/5] Local Manhattan SAS submit attempt ${local_mh_submit_attempt} failed or timed out; retrying attempt ${next_attempt}/${LOCAL_MH_SUBMIT_MAX_ATTEMPTS} after ${LOCAL_MH_SUBMIT_RETRY_SLEEP_SECONDS}s..."
  else
    echo "[3b/5] Local Manhattan SAS submit attempt ${local_mh_submit_attempt} looked incomplete; retrying attempt ${next_attempt}/${LOCAL_MH_SUBMIT_MAX_ATTEMPTS} after ${LOCAL_MH_SUBMIT_RETRY_SLEEP_SECONDS}s..."
  fi
  sleep "${LOCAL_MH_SUBMIT_RETRY_SLEEP_SECONDS}"
  local_mh_submit_attempt="${next_attempt}"
done

echo "[4/5] Downloading PNG and small HTML wrapper..."
support_download_args=(
  --download-file "~/${LOCAL_OUTPUT_PREFIX}.html"
  --download-local-path "${HTML_OUT}"
  --download-file "~/${LOCAL_TOP_HITS_CSV_BASENAME}"
  --download-local-path "${CSV_OUT}"
)
# Explicit target SNPs bypass LD clumping, so SAS does not create an LD audit.
if [[ -z "${TARGET_SNP_LIST}" && "${TOP_HIT_LD_PRECLUMPED}" != "1" ]]; then
  support_download_args+=(
    --download-file "~/${TOP_HIT_LD_AUDIT_BASENAME}"
    --download-local-path "${LD_AUDIT_OUT}"
  )
fi
oda_download_many "download_local_hits_manhattan_support_${stamp}" "${support_download_args[@]}" || true

remote_pngs="$(
  run_oda_helper \
    --dir4listing '~' \
    --output-prefix "list_local_hits_manhattan_png_${stamp}" 2>&1 || true
)"

downloaded_pngs=()
png_download_args=()
while IFS= read -r remote_png; do
  [[ -z "${remote_png}" ]] && continue
  [[ "${remote_png}" =~ ^${LOCAL_OUTPUT_PREFIX}(_part[0-9]+)?\.png$ ]] || continue
  png_download_args+=(--download-file "~/${remote_png}" --download-local-path "${WORKDIR}/${remote_png}")
done <<< "${remote_pngs}"

if [[ ${#png_download_args[@]} -gt 0 ]]; then
  oda_download_many \
    "download_local_hits_manhattan_pngs_${stamp}" \
    "${png_download_args[@]}"
fi

downloaded_pngs=()
while IFS= read -r remote_png; do
  [[ -z "${remote_png}" ]] && continue
  [[ "${remote_png}" =~ ^${LOCAL_OUTPUT_PREFIX}(_part[0-9]+)?\.png$ ]] || continue
  if [[ -s "${WORKDIR}/${remote_png}" ]]; then
    downloaded_pngs+=("${remote_png}")
  fi
done <<< "${remote_pngs}"

if [[ ! -s "${PNG_OUT}" ]]; then
  if [[ "${local_mh_submit_log_incomplete_after_success}" == "1" ]]; then
    echo "ERROR: The SAS submit exited successfully, but no PNG artifact could be downloaded after log-based recovery fallback." >&2
    echo "ERROR: Check the saved SAS submit log: ${RUN_LOG_FILE}" >&2
  fi
  echo "ERROR: Expected downloaded PNG was not created or is empty: ${PNG_OUT}" >&2
  exit 1
fi

if [[ "${#downloaded_pngs[@]}" -gt 0 ]]; then
  ordered_pngs=()
  if [[ -s "${PNG_OUT}" ]]; then
    ordered_pngs+=("$(basename "${PNG_OUT}")")
  fi
  while IFS= read -r local_png; do
    [[ -z "${local_png}" ]] && continue
    [[ "${local_png}" == "$(basename "${PNG_OUT}")" ]] && continue
    ordered_pngs+=("${local_png}")
  done < <(printf '%s\n' "${downloaded_pngs[@]}" | grep '_part[0-9]\+\.png$' | sort -V)

  reference_png_width="$(perl -e 'open my $f,q{<:raw},$ARGV[0] or die $!; read($f,my $h,24)==24 or die q{Invalid PNG header}; print unpack(q{N},substr($h,16,4))' "${PNG_OUT}")"
  {
    echo '<!doctype html>'
    echo '<html><head><meta charset="utf-8">'
    echo "<title>${LOCAL_HTML_TITLE}</title>"
    echo '<style>body{margin:0;padding:16px;font-family:Arial,sans-serif;background:#fff;} img{width:100%;height:auto;display:block;}</style>'
    echo '</head><body>'
    echo "<div style=\"max-width:${reference_png_width}px\">"
    part_idx=1
    for local_png in "${ordered_pngs[@]}"; do
      image_width_pct="$(perl -e 'open my $f,q{<:raw},$ARGV[0] or die $!; read($f,my $h,24)==24 or die q{Invalid PNG header}; printf q{%.10g},100*unpack(q{N},substr($h,16,4))/$ARGV[1]' "${WORKDIR}/${local_png}" "${reference_png_width}")"
      echo "<section style=\"margin-bottom:24px;width:${image_width_pct}%\"><img src=\"${local_png}\" alt=\"${LOCAL_HTML_TITLE} part ${part_idx} of ${#ordered_pngs[@]}\"></section>"
      part_idx=$((part_idx+1))
    done
    echo '</div></body></html>'
  } > "${HTML_OUT}"
fi

if [[ ! -s "${HTML_OUT}" ]]; then
  if [[ "${local_mh_submit_log_incomplete_after_success}" == "1" ]]; then
    echo "ERROR: The SAS submit exited successfully, but no HTML wrapper could be downloaded or rebuilt after log-based recovery fallback." >&2
    echo "ERROR: Check the saved SAS submit log: ${RUN_LOG_FILE}" >&2
  fi
  echo "ERROR: Expected downloaded or rebuilt HTML was not created or is empty: ${HTML_OUT}" >&2
  exit 1
fi

if [[ ! -s "${CSV_OUT}" ]]; then
  if [[ "${local_mh_submit_log_incomplete_after_success}" == "1" ]]; then
    echo "ERROR: The SAS submit exited successfully, but no top-hit CSV could be downloaded after log-based recovery fallback." >&2
    echo "ERROR: Check the saved SAS submit log: ${RUN_LOG_FILE}" >&2
  fi
  echo "ERROR: Expected downloaded top-hit CSV was not created or is empty: ${CSV_OUT}" >&2
  exit 1
fi

echo "Verified PNG:  ${PNG_OUT} ($(wc -c < "${PNG_OUT}") bytes)"
echo "Verified HTML: ${HTML_OUT} ($(wc -c < "${HTML_OUT}") bytes)"
echo "Verified CSV:  ${CSV_OUT} ($(wc -c < "${CSV_OUT}") bytes)"
if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" && -s "${LD_AUDIT_OUT}" ]]; then
  echo "Verified LD audit: ${LD_AUDIT_OUT} ($(wc -c < "${LD_AUDIT_OUT}") bytes)"
fi

cleanup_remote_generated_outputs

if [[ "${KEEP_REMOTE_PLOT_DATA}" == "1" ]]; then
  echo "[5/5] Keeping uploaded gz input in SAS ODA because KEEP_REMOTE_PLOT_DATA=${KEEP_REMOTE_PLOT_DATA}."
elif [[ "${CLEAN_ODA_INPUT}" == "1" ]]; then
  echo "[5/5] Queueing uploaded gz input for SAS ODA cleanup..."
  queue_oda_delete "${REMOTE_DATA_BASENAME}"
else
  echo "[5/5] Keeping uploaded gz input in SAS ODA because CLEAN_ODA_INPUT=${CLEAN_ODA_INPUT}."
fi

flush_oda_delete_manifest

echo "Done."
echo "Downloaded PNG:  ${PNG_OUT}"
echo "Downloaded HTML: ${HTML_OUT}"
echo "Downloaded CSV:  ${CSV_OUT}"

if [[ "${OPEN_RESULT}" == "1" ]]; then
  open_html_result "${HTML_OUT}" || true
else
  echo "Not opening result because OPEN_RESULT=${OPEN_RESULT}."
fi

if ! perl "${DEPS_DIR}/cleanup_successful_oda_artifacts.pl" \
  --workdir "${WORKDIR}" \
  --run-dir "${RUN_LOG_DIR}" \
  --require-output "${PNG_OUT}" \
  --require-output "${HTML_OUT}" \
  --require-output "${CSV_OUT}" \
  --related-dir "${WORKDIR}/upload_local_hits_support_${stamp}" \
  --related-dir "${GET_GTF_MACRO_UPLOAD_DIR}"; then
  echo "WARN: Completed plot is available, but local SAS ODA helper-folder cleanup failed." >&2
fi
