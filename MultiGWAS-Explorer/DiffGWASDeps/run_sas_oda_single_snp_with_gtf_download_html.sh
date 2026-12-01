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
RUNNER_CONFIG_JSON="${RUNNER_CONFIG_JSON:-}"
CALLER_TARGET_SNP="${TARGET_SNP-__UNSET__}"
CALLER_OUTPUT_HTML_BASENAME="${OUTPUT_HTML_BASENAME-__UNSET__}"
CALLER_LOCAL_WINDOW_BP="${LOCAL_WINDOW_BP-__UNSET__}"
CALLER_LOCAL_GTF_HTML_TITLE="${LOCAL_GTF_HTML_TITLE-__UNSET__}"
CALLER_GTF_LABEL_SNPS="${GTF_LABEL_SNPS-__UNSET__}"
CALLER_GTF_LABEL_LAYOUT="${GTF_LABEL_LAYOUT-__UNSET__}"
CALLER_GTF_LABEL_POSITIONS="${GTF_LABEL_POSITIONS-__UNSET__}"
CALLER_GTF_LABEL_FONT_SIZE="${GTF_LABEL_FONT_SIZE-__UNSET__}"
CALLER_GTF_LABEL_HEADROOM_FRAC="${GTF_LABEL_HEADROOM_FRAC-__UNSET__}"
CALLER_GTF_LABEL_CENTER_OFFSET="${GTF_LABEL_CENTER_OFFSET-__UNSET__}"
CALLER_GTF_LD_SNPS="${GTF_LD_SNPS-__UNSET__}"
CALLER_GTF_LD_DISPLAY_MODE="${GTF_LD_DISPLAY_MODE-__UNSET__}"
CALLER_GTF_LD_R2_VALUES="${GTF_LD_R2_VALUES-__UNSET__}"
CALLER_GTF_LD_R2_CACHE="${GTF_LD_R2_CACHE-__UNSET__}"
CALLER_GTF_LD_REFERENCE_SNP="${GTF_LD_REFERENCE_SNP-__UNSET__}"
CALLER_LOCAL_LD_POPULATION="${LOCAL_LD_POPULATION-__UNSET__}"
CALLER_GTF_LD_HEATMAP_COLORS="${GTF_LD_HEATMAP_COLORS-__UNSET__}"
CALLER_GTF_LD_HEATMAP_LEGEND_TITLE="${GTF_LD_HEATMAP_LEGEND_TITLE-__UNSET__}"
CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES-__UNSET__}"
CALLER_OPEN_RESULT="${OPEN_RESULT-__UNSET__}"
CALLER_DATA_GZ="${DATA_GZ-__UNSET__}"
CALLER_REMOTE_DATA_BASENAME="${REMOTE_DATA_BASENAME-__UNSET__}"
if [[ -n "${RUNNER_CONFIG_JSON}" ]]; then
  eval "$("perl" "${DEPS_DIR}/emit_diff_gwas_runner_env.pl" --config "${RUNNER_CONFIG_JSON}")"
fi
if [[ "${CALLER_TARGET_SNP}" != "__UNSET__" ]]; then
  TARGET_SNP="${CALLER_TARGET_SNP}"
fi
if [[ "${CALLER_OUTPUT_HTML_BASENAME}" != "__UNSET__" ]]; then
  OUTPUT_HTML_BASENAME="${CALLER_OUTPUT_HTML_BASENAME}"
fi
if [[ "${CALLER_LOCAL_WINDOW_BP}" != "__UNSET__" ]]; then
  LOCAL_WINDOW_BP="${CALLER_LOCAL_WINDOW_BP}"
fi
if [[ "${CALLER_LOCAL_GTF_HTML_TITLE}" != "__UNSET__" ]]; then
  LOCAL_GTF_HTML_TITLE="${CALLER_LOCAL_GTF_HTML_TITLE}"
fi
if [[ "${CALLER_GTF_LABEL_SNPS}" != "__UNSET__" ]]; then
  GTF_LABEL_SNPS="${CALLER_GTF_LABEL_SNPS}"
fi
if [[ "${CALLER_GTF_LABEL_LAYOUT}" != "__UNSET__" ]]; then
  GTF_LABEL_LAYOUT="${CALLER_GTF_LABEL_LAYOUT}"
fi
if [[ "${CALLER_GTF_LABEL_POSITIONS}" != "__UNSET__" ]]; then
  GTF_LABEL_POSITIONS="${CALLER_GTF_LABEL_POSITIONS}"
fi
if [[ "${CALLER_GTF_LABEL_FONT_SIZE}" != "__UNSET__" ]]; then
  GTF_LABEL_FONT_SIZE="${CALLER_GTF_LABEL_FONT_SIZE}"
fi
if [[ "${CALLER_GTF_LABEL_HEADROOM_FRAC}" != "__UNSET__" ]]; then
  GTF_LABEL_HEADROOM_FRAC="${CALLER_GTF_LABEL_HEADROOM_FRAC}"
fi
if [[ "${CALLER_GTF_LABEL_CENTER_OFFSET}" != "__UNSET__" ]]; then
  GTF_LABEL_CENTER_OFFSET="${CALLER_GTF_LABEL_CENTER_OFFSET}"
fi
if [[ "${CALLER_GTF_LD_SNPS}" != "__UNSET__" ]]; then
  GTF_LD_SNPS="${CALLER_GTF_LD_SNPS}"
fi
if [[ "${CALLER_GTF_LD_DISPLAY_MODE}" != "__UNSET__" ]]; then
  GTF_LD_DISPLAY_MODE="${CALLER_GTF_LD_DISPLAY_MODE}"
fi
if [[ "${CALLER_GTF_LD_R2_VALUES}" != "__UNSET__" ]]; then
  GTF_LD_R2_VALUES="${CALLER_GTF_LD_R2_VALUES}"
fi
if [[ "${CALLER_GTF_LD_R2_CACHE}" != "__UNSET__" ]]; then
  GTF_LD_R2_CACHE="${CALLER_GTF_LD_R2_CACHE}"
fi
if [[ "${CALLER_GTF_LD_REFERENCE_SNP}" != "__UNSET__" ]]; then
  GTF_LD_REFERENCE_SNP="${CALLER_GTF_LD_REFERENCE_SNP}"
fi
if [[ "${CALLER_LOCAL_LD_POPULATION}" != "__UNSET__" ]]; then
  LOCAL_LD_POPULATION="${CALLER_LOCAL_LD_POPULATION}"
fi
if [[ "${CALLER_GTF_LD_HEATMAP_COLORS}" != "__UNSET__" ]]; then
  GTF_LD_HEATMAP_COLORS="${CALLER_GTF_LD_HEATMAP_COLORS}"
fi
if [[ "${CALLER_GTF_LD_HEATMAP_LEGEND_TITLE}" != "__UNSET__" ]]; then
  GTF_LD_HEATMAP_LEGEND_TITLE="${CALLER_GTF_LD_HEATMAP_LEGEND_TITLE}"
fi
if [[ "${CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" != "__UNSET__" ]]; then
  LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}"
fi
if [[ "${CALLER_OPEN_RESULT}" != "__UNSET__" ]]; then
  OPEN_RESULT="${CALLER_OPEN_RESULT}"
fi
if [[ "${CALLER_DATA_GZ}" != "__UNSET__" ]]; then
  DATA_GZ="${CALLER_DATA_GZ}"
fi
if [[ "${CALLER_REMOTE_DATA_BASENAME}" != "__UNSET__" ]]; then
  REMOTE_DATA_BASENAME="${CALLER_REMOTE_DATA_BASENAME}"
fi
PROJECT_TAG="${PROJECT_TAG:-PGC_SCZ}"
LOCAL_GTF_HTML_TITLE="${LOCAL_GTF_HTML_TITLE:-${LOCAL_HTML_TITLE:-${PROJECT_TAG} Local Manhattan and GTF Plot}}"
DEFAULT_SOURCE_LONG_GZ="/mnt/e/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Sex_Stratified_GWASs/PGC_SCZ_female_vs_male_diff_effects.stdized.tsv.gz"
SOURCE_LONG_GZ="${SOURCE_LONG_GZ:-${DEFAULT_SOURCE_LONG_GZ}}"
DATA_GZ="${DATA_GZ:-}"
GENOME_WIDE_DATA_GZ_FOR_LOOKUP="${DATA_GZ}"
REMOTE_DATA_BASENAME="${REMOTE_DATA_BASENAME:-}"
LOCAL_WIDE_HELPER="${LOCAL_WIDE_HELPER:-${DEPS_DIR}/extract_single_snp_wide_diff_gwas.pl}"
EXTRACTOR_CONFIG_JSON="${EXTRACTOR_CONFIG_JSON:-}"
SCHEMA_CONFIG_JSON="${SCHEMA_CONFIG_JSON:-${EXTRACTOR_CONFIG_JSON:-${WORKDIR}/configs/preset_pgc_scz_sex_diff.json}}"
SCHEMA_INCLUDE_HELPER="${SCHEMA_INCLUDE_HELPER:-${DEPS_DIR}/generate_sas_wide_import_include.pl}"
GTF_IMPORT_INCLUDE_HELPER="${GTF_IMPORT_INCLUDE_HELPER:-${DEPS_DIR}/generate_sas_gtf_import_include.pl}"
GTF_SUBSET_HELPER="${GTF_SUBSET_HELPER:-${DEPS_DIR}/extract_gencode_gtf_subset.pl}"
RENDER_SAS_HELPER="${RENDER_SAS_HELPER:-${DEPS_DIR}/render_sas_template.pl}"
LOCAL_WIDE_MANIFEST=""
LOCAL_WIDE_AUTOGEN=0
LOCAL_WIDE_CACHE_MANAGED=0

TARGET_SNP="${TARGET_SNP:-}"
if [[ -z "${TARGET_SNP}" ]]; then
  echo "ERROR: TARGET_SNP is required, for example TARGET_SNP=rs42067 ./run_sas_oda_single_snp_with_gtf_download_html.sh" >&2
  exit 2
fi
SAFE_TARGET_SNP="$(printf '%s' "${TARGET_SNP}" | tr -c 'A-Za-z0-9._-' '_')"
OUTPUT_HTML_BASENAME="${OUTPUT_HTML_BASENAME:-}"
LOCAL_WINDOW_BP="${LOCAL_WINDOW_BP:-1e6}"
if ! perl -e 'my $v = shift // q{}; exit(($v =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i && $v > 0) ? 0 : 1)' "${LOCAL_WINDOW_BP}"; then
  echo "ERROR: LOCAL_WINDOW_BP for the local GTF plot must be a positive number of base pairs: ${LOCAL_WINDOW_BP}" >&2
  exit 2
fi
echo "[window] local GTF half-window: ${LOCAL_WINDOW_BP} bp on each side."
GTF_LABEL_SNPS="${GTF_LABEL_SNPS:-${TARGET_SNP}}"
GTF_LABEL_SNPS="${GTF_LABEL_SNPS//,/ }"
GTF_LABEL_LAYOUT="${GTF_LABEL_LAYOUT:-auto}"
GTF_LABEL_POSITIONS="${GTF_LABEL_POSITIONS:-}"
GTF_LABEL_FONT_SIZE="${GTF_LABEL_FONT_SIZE:-10}"
GTF_LABEL_HEADROOM_FRAC="${GTF_LABEL_HEADROOM_FRAC:-}"
GTF_LABEL_CENTER_OFFSET="${GTF_LABEL_CENTER_OFFSET:-}"
read -r -a _gtf_label_array <<< "${GTF_LABEL_SNPS}"
case "$(printf '%s' "${GTF_LABEL_LAYOUT}" | tr '[:upper:]' '[:lower:]')" in
  auto)
    if (( ${#_gtf_label_array[@]} > 1 )); then
      GTF_LABEL_TEXT_ROTATE_ANGLE=90
    else
      GTF_LABEL_TEXT_ROTATE_ANGLE=0
    fi
    ;;
  vertical) GTF_LABEL_TEXT_ROTATE_ANGLE=90 ;;
  horizontal) GTF_LABEL_TEXT_ROTATE_ANGLE=0 ;;
  *) echo "ERROR: GTF_LABEL_LAYOUT must be auto, vertical, or horizontal" >&2; exit 2 ;;
esac
echo "[labels] ${#_gtf_label_array[@]} SNP label(s); layout=${GTF_LABEL_LAYOUT}; angle=${GTF_LABEL_TEXT_ROTATE_ANGLE}."
GTF_LD_SNPS="${GTF_LD_SNPS:-}"
GTF_LD_SNPS="${GTF_LD_SNPS//,/ }"
GTF_LD_DISPLAY_MODE="${GTF_LD_DISPLAY_MODE:-none}"
GTF_LD_R2_VALUES="${GTF_LD_R2_VALUES:-}"
if [[ "${CALLER_GTF_LD_R2_CACHE}" == "" ]]; then
  GTF_LD_R2_CACHE=""
else
  GTF_LD_R2_CACHE="${GTF_LD_R2_CACHE:-${LOCAL_LD_CACHE_TSV:-}}"
fi
GTF_LD_REFERENCE_SNP="${GTF_LD_REFERENCE_SNP:-${LOCAL_LD_REFERENCE_SNP:-${TARGET_SNP}}}"
GTF_LD_HEATMAP_COLORS="${GTF_LD_HEATMAP_COLORS:-CXF7FBFF CX6BAED6 CX54278F}"
GTF_LD_HEATMAP_LEGEND_TITLE="${GTF_LD_HEATMAP_LEGEND_TITLE:-LD r2 (EUR)}"
case "$(printf '%s' "${GTF_LD_DISPLAY_MODE}" | tr '[:upper:]' '[:lower:]')" in
  none|markers|heatmap|both) ;;
  *) echo "ERROR: Unsupported GTF_LD_DISPLAY_MODE=${GTF_LD_DISPLAY_MODE}" >&2; exit 2 ;;
esac

# The runner config's DATA_GZ is a genome-wide input. Keep its path for
# locating a reusable indexed locus, but never upload or LD-augment the whole
# table for a single-SNP plot. An explicit caller DATA_GZ is already local.
if [[ "${CALLER_DATA_GZ}" == "__UNSET__" && -n "${DATA_GZ}" ]]; then
  echo "[prep] Extracting a target window from runner DATA_GZ: ${DATA_GZ}"
  DATA_GZ=""
  REMOTE_DATA_BASENAME=""
fi
if [[ "${SINGLE_SNP_ALLOW_GENERIC_OUTPUT_BASENAME:-0}" != "1" && -n "${OUTPUT_HTML_BASENAME}" && "${OUTPUT_HTML_BASENAME}" == *_local_top_hits_with_gtf*.html ]]; then
  echo "[prep] Ignoring generic OUTPUT_HTML_BASENAME from runner config for single-SNP mode: ${OUTPUT_HTML_BASENAME}"
  OUTPUT_HTML_BASENAME=""
fi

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
    DEFAULT_GTF_LOCAL_DSD=""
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
SNP_LOCAL_MACRO_SAS="${SNP_LOCAL_MACRO_SAS:-${DEPS_DIR}/SNP_Local_Manhattan_With_GTF.sas}"
PATCHED_LATTICE_MACRO_SAS="${PATCHED_LATTICE_MACRO_SAS:-${DEPS_DIR}/Lattice_gscatter_over_bed_track.sas}"
RANK4GRPS_MACRO_SAS="${RANK4GRPS_MACRO_SAS:-${DEPS_DIR}/rank4grps.sas}"
GTF_LABEL_SAS_PLANNER="${GTF_LABEL_SAS_PLANNER:-${DEPS_DIR}/Plan_Local_GTF_Target_Labels.sas}"
MAP_GRP_ASSOC_MACRO_SAS="${MAP_GRP_ASSOC_MACRO_SAS:-${DEPS_DIR}/map_grp_assoc2gene4covidsexgwas.sas}"
MULT_GSCATTER_GENE_MACRO_SAS="${MULT_GSCATTER_GENE_MACRO_SAS:-${DEPS_DIR}/Multgscatter_with_gene_exons.sas}"
ADJ_CLOSE_GENE_GRP_MACRO_SAS="${ADJ_CLOSE_GENE_GRP_MACRO_SAS:-${DEPS_DIR}/adj_grpnum4close_gene_bed_regs.sas}"
GTF_CACHE_DIR="${GTF_CACHE_DIR:-${WORKDIR}/cache/gtf}"
LOCAL_GTF_REUSE_CACHE_DIR="${LOCAL_GTF_REUSE_CACHE_DIR:-${WORKDIR}/cache/local_gtf_reuse}"
LOCAL_TOP_HITS_CSV_HELPER="${LOCAL_TOP_HITS_CSV_HELPER:-${DEPS_DIR}/generate_requested_top_hits_csv.pl}"
SINGLE_SNP_TOP_HITS_CSV_BASENAME="${SINGLE_SNP_TOP_HITS_CSV_BASENAME:-}"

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

SOURCE_LONG_GZ="$(resolve_existing_tabix_source "${SOURCE_LONG_GZ}")"
if fresh_tabix_index_exists "${SOURCE_LONG_GZ}"; then
  echo "[prep] Using indexed long GWAS source for single-SNP extraction: ${SOURCE_LONG_GZ}"
fi

GTF_ASSOC_PVARS="${GTF_ASSOC_PVARS:-ALL_DIFF_P ASN_DIFF_P EUR_DIFF_P}"
GTF_ZSCORE_VARS="${GTF_ZSCORE_VARS:-ALL_DIFF_Z ASN_DIFF_Z EUR_DIFF_Z}"
GTF_LABELS="${GTF_LABELS:-All_Diff Asian_Diff European_Diff}"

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

infer_effect_metric_label_from_shell_words() {
  local text="${1:-}"
  local token u seen=0 all_z=1 all_beta=1 all_or=1
  for token in ${text}; do
    seen=1
    u="$(printf '%s' "${token}" | tr '[:lower:]' '[:upper:]')"
    [[ "${u}" =~ (^|_)Z(SCORE)?($|_) ]] || all_z=0
    [[ "${u}" == *BETA* ]] || all_beta=0
    [[ "${u}" =~ (^|_)OR($|_) || "${u}" == *ODDSRATIO* ]] || all_or=0
  done
  if [[ "${seen}" -eq 0 ]]; then
    printf '%s' 'Effect metric'
  elif [[ "${all_z}" -eq 1 ]]; then
    printf '%s' 'Z score'
  elif [[ "${all_beta}" -eq 1 ]]; then
    printf '%s' 'Beta'
  elif [[ "${all_or}" -eq 1 ]]; then
    printf '%s' 'Odds ratio'
  else
    printf '%s' 'Effect metric'
  fi
}
GTF_YAXIS_LABEL="${GTF_YAXIS_LABEL:--log10(P)}"
GTF_COLORBAR_LABEL="${GTF_COLORBAR_LABEL:-$(infer_effect_metric_label_from_shell_words "${GTF_ZSCORE_VARS}")}"
VISIBLE_YLABEL_ENABLED="${VISIBLE_YLABEL_ENABLED:-0}"
VISIBLE_YLABEL_LEFT_PAD_PX="${VISIBLE_YLABEL_LEFT_PAD_PX:-110}"
VISIBLE_YLABEL_POINTSIZE="${VISIBLE_YLABEL_POINTSIZE:-30}"
VISIBLE_YLABEL_FILL="${VISIBLE_YLABEL_FILL:-#20304f}"
VISIBLE_COLORBAR_LABEL_ENABLED="${VISIBLE_COLORBAR_LABEL_ENABLED:-0}"
VISIBLE_COLORBAR_LABEL_RIGHT_PAD_PX="${VISIBLE_COLORBAR_LABEL_RIGHT_PAD_PX:-90}"
VISIBLE_COLORBAR_LABEL_POINTSIZE="${VISIBLE_COLORBAR_LABEL_POINTSIZE:-24}"
VISIBLE_COLORBAR_LABEL_FILL="${VISIBLE_COLORBAR_LABEL_FILL:-#20304f}"
MAGICK_BIN="${MAGICK_BIN:-}"
GTF_DIST2SNP="${GTF_DIST2SNP:-500000}"
GTF_DESIGN_WIDTH="${GTF_DESIGN_WIDTH:-950}"
GTF_DESIGN_HEIGHT="${GTF_DESIGN_HEIGHT:-1000}"
GTF_IMAGE_DPI="${GTF_IMAGE_DPI:-150}"
GTF_DIST2SEP_GENES="${GTF_DIST2SEP_GENES:-100000}"
GTF_SHIFT_TEXT_YVAL="${GTF_SHIFT_TEXT_YVAL:-0.2}"
# Match the multi-hit local-GTF default so single-SNP manuscript reruns keep
# a larger, easier-to-read bottom gene track.
GTF_PCT4NEG_Y="${GTF_PCT4NEG_Y:-1.4}"
GTF_ADJVAL4HEADER="${GTF_ADJVAL4HEADER:--0.6}"
GTF_YOFFSET4TEXTLABELS="${GTF_YOFFSET4TEXTLABELS:-1.5}"
LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES:-0}"

RUN_SAS_TEMPLATE="${DEPS_DIR}/run_sas_oda_single_snp_with_gtf.sas"
SESSION_ID="${SESSION_ID:-mysession}"
USE_PERSISTENT_SESSION="${USE_PERSISTENT_SESSION:-0}"
CLEAN_ODA_INPUT="${CLEAN_ODA_INPUT:-1}"
CLEAN_ODA_OUTPUT="${CLEAN_ODA_OUTPUT:-1}"
CLEAN_ODA_MACROS="${CLEAN_ODA_MACROS:-1}"
SINGLE_SNP_REUSE_SHARED_MACROS="${SINGLE_SNP_REUSE_SHARED_MACROS:-0}"
if [[ "${SINGLE_SNP_REUSE_SHARED_MACROS}" == "1" && "${CLEAN_ODA_MACROS}" != "0" ]]; then
  echo "ERROR: Shared SAS macros can be reused only when CLEAN_ODA_MACROS=0." >&2
  exit 2
fi
CLEAN_LOCAL_AUTOGEN="${CLEAN_LOCAL_AUTOGEN:-1}"
OPEN_RESULT="${OPEN_RESULT:-1}"
SINGLE_SNP_PREP_ONLY="${SINGLE_SNP_PREP_ONLY:-0}"
platform_is_linux=0
platform_is_cygwin=0
if [[ "$(uname -s)" == "Linux" ]]; then
  platform_is_linux=1
elif [[ "$(uname -s)" == CYGWIN* ]]; then
  platform_is_cygwin=1
fi
if [[ -z "${SINGLE_SNP_GTF_SUBMIT_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" || "${platform_is_cygwin}" == "1" ]]; then
    SINGLE_SNP_GTF_SUBMIT_TIMEOUT_SECONDS=3600
  else
    SINGLE_SNP_GTF_SUBMIT_TIMEOUT_SECONDS=1200
  fi
fi
if [[ -z "${SINGLE_SNP_GTF_SUBMIT_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  SINGLE_SNP_GTF_SUBMIT_TIMEOUT_GRACE_SECONDS=30
fi
if [[ -z "${ODA_HELPER_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" || "${platform_is_cygwin}" == "1" ]]; then
    ODA_HELPER_TIMEOUT_SECONDS=1200
  else
    ODA_HELPER_TIMEOUT_SECONDS=300
  fi
fi
if [[ -z "${ODA_HELPER_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  ODA_HELPER_TIMEOUT_GRACE_SECONDS=20
fi
if [[ -z "${ODA_DELETE_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" || "${platform_is_cygwin}" == "1" ]]; then
    ODA_DELETE_TIMEOUT_SECONDS=180
  else
    ODA_DELETE_TIMEOUT_SECONDS="${ODA_HELPER_TIMEOUT_SECONDS}"
  fi
fi
if [[ -z "${ODA_DELETE_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  ODA_DELETE_TIMEOUT_GRACE_SECONDS=20
fi
INCLUDE_PREFLIGHT_STANDALONE_DEBUG="${INCLUDE_PREFLIGHT_STANDALONE_DEBUG:-0}"
INCLUDE_PREFLIGHT_REFRESH_REMOTE="${INCLUDE_PREFLIGHT_REFRESH_REMOTE:-0}"
# This fast runner uploads the plotting entry points, while their shared
# utility dependencies are loaded from ~/Macros below.
# The five plotting entry points below have transitive dependencies on the
# shared ~/Macros library (for example NTOKENS, FileOrDirExist, and NUMARGS).
# A partial explicit upload is not dependency-complete and can let SAS write a
# misleading completion marker without producing a figure.  Persistent ODA
# sessions cache this bootstrap, so correctness costs only the first submit.
SAS_ODA_AUTOLOAD_MACROS="${SAS_ODA_AUTOLOAD_MACROS:-1}"
export SAS_ODA_RUN_TIMEOUT_SECONDS="${SAS_ODA_RUN_TIMEOUT_SECONDS:-${SINGLE_SNP_GTF_SUBMIT_TIMEOUT_SECONDS}}"
export SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS="${SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS:-${SINGLE_SNP_GTF_SUBMIT_TIMEOUT_GRACE_SECONDS}}"
export SAS_ODA_AUTOLOAD_MACROS
export STANDALONE_INCLUDE_TARGET_DEBUG="${INCLUDE_PREFLIGHT_STANDALONE_DEBUG}"
export INCLUDE_PREFLIGHT_REFRESH_REMOTE

cd "${WORKDIR}"

if [[ -z "${ODA_HELPER_SCRIPT:-}" ]]; then
  # The helper is installed at the pipeline root, not inside DiffGWASDeps.
  # Never fall back to `perl -S` here: a different, older helper elsewhere in
  # PATH can silently change session/transport behavior for a long ODA job.
  for helper_candidate in \
    "${WORKDIR}/run_sas_codes_or_script_in_ODA.pl" \
    "${DEPS_DIR}/../run_sas_codes_or_script_in_ODA.pl"
  do
    if [[ -f "${helper_candidate}" ]]; then
      ODA_HELPER_SCRIPT="${helper_candidate}"
      break
    fi
  done
fi
if [[ -z "${ODA_HELPER_SCRIPT:-}" || ! -f "${ODA_HELPER_SCRIPT}" ]]; then
  echo "ERROR: Cannot find the pipeline SAS ODA helper run_sas_codes_or_script_in_ODA.pl." >&2
  echo "Set ODA_HELPER_SCRIPT to its absolute path; PATH fallback is intentionally disabled." >&2
  exit 2
fi
ODA_PERL_BASE=(perl "${ODA_HELPER_SCRIPT}")
echo "[helper] SAS ODA command helper: ${ODA_HELPER_SCRIPT}"
sas_target="$(printf '%s' "${SASPY_CFGNAME:-oda}" | tr '[:upper:]' '[:lower:]')"
if [[ "${sas_target}" == winlocal || "${sas_target}" == winlocal_com ]] && [[ -n "${SAS_LOCAL_MACRO_DIR:-}" ]]; then
  echo "[helper] Windows SAS will use the configured autocall library when available."
else
  echo "[helper] Global SAS macro bootstrap: ${SAS_ODA_AUTOLOAD_MACROS} (cached by persistent sessions)"
fi
if [[ "${USE_PERSISTENT_SESSION}" == "1" ]]; then
  ODA_PERL=("${ODA_PERL_BASE[@]}" --persistent --session-id "${SESSION_ID}")
else
  ODA_PERL=("${ODA_PERL_BASE[@]}")
fi

echo "[helper] Include preflight standalone target debug: ${STANDALONE_INCLUDE_TARGET_DEBUG}"
echo "[helper] Include preflight remote refresh: ${INCLUDE_PREFLIGHT_REFRESH_REMOTE} (support files are uploaded and size-verified before submit)"

stamp="$(date +%Y%m%d_%H%M%S)"
if [[ -z "${GTF_LOCAL_DSD}" ]]; then
  GTF_LOCAL_DSD="FM.GTFSP_${stamp//_/}"
fi
GWAS_DATASET="SCZMH_${stamp//_/}"
TARGET_HIT_DATASET="THIT_${stamp//_/}"
TARGET_LOCAL_DATASET="TLOC_${stamp//_/}"
RUN_SAS_RENDERED="${WORKDIR}/run_sas_oda_single_snp_with_gtf.${stamp}.sas"
RENDERED_SAS_BASENAME="$(basename "${RUN_SAS_RENDERED}")"
RUN_SAS_RENDERED_SUBMIT="./${RENDERED_SAS_BASENAME}"
IMPORT_BLOCK_RENDERED="${WORKDIR}/auto_wide_import_single_snp.${stamp}.sas"
GTF_IMPORT_BLOCK_RENDERED="${WORKDIR}/auto_gtf_import_single_snp.${stamp}.sas"
LOCAL_GTF_SUBSET="${WORKDIR}/local_gtf_subset_${SAFE_TARGET_SNP}_${stamp}.tsv"
LOCAL_GTF_SUBSET_GZ="${LOCAL_GTF_SUBSET}.gz"
LOCAL_GTF_SUBSET_CACHE_MANAGED=0
LOCAL_LD_AUGMENTED_GZ=""
LOCAL_SAS_NUMERIC_CHR_GZ=""
REMOTE_GTF_BASENAME="$(basename "${LOCAL_GTF_SUBSET_GZ}")"
PNG_OUT=""
RAW_HTML_OUT=""
RUN_PREFIX="run_single_snp_with_gtf_${stamp}"
RUN_LOG_DIR="${WORKDIR}/${RUN_PREFIX}"
RUN_LOG_FILE="${RUN_LOG_DIR}/output.html.info.txt"

cleanup_local_artifacts() {
  rm -f "${RUN_SAS_RENDERED}" "${IMPORT_BLOCK_RENDERED}" "${GTF_IMPORT_BLOCK_RENDERED}" || true
  if [[ "${CLEAN_LOCAL_AUTOGEN}" == "1" && -n "${LOCAL_LD_AUGMENTED_GZ}" ]]; then
    rm -f "${LOCAL_LD_AUGMENTED_GZ}" || true
  fi
  if [[ "${CLEAN_LOCAL_AUTOGEN}" == "1" && -n "${LOCAL_SAS_NUMERIC_CHR_GZ}" ]]; then
    rm -f "${LOCAL_SAS_NUMERIC_CHR_GZ}" || true
  fi
  if [[ "${CLEAN_LOCAL_AUTOGEN}" == "1" && "${LOCAL_GTF_SUBSET_CACHE_MANAGED}" != "1" ]]; then
    rm -f "${LOCAL_GTF_SUBSET}" "${LOCAL_GTF_SUBSET_GZ}" || true
  fi
  if [[ "${LOCAL_WIDE_AUTOGEN}" == "1" && "${LOCAL_WIDE_CACHE_MANAGED}" != "1" && "${CLEAN_LOCAL_AUTOGEN}" == "1" ]]; then
    [[ -z "${DATA_GZ}" ]] || rm -f "${DATA_GZ}" || true
    [[ -z "${LOCAL_WIDE_MANIFEST}" ]] || rm -f "${LOCAL_WIDE_MANIFEST}" || true
  fi
  return 0
}

trap cleanup_local_artifacts EXIT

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
  oda_delete_many "cleanup_single_snp_with_gtf_manifest_${stamp}" "${delete_args[@]}" || true
  ODA_DELETE_MANIFEST=()
}

remote_home_file_size_bytes() {
  local remote_basename="$1"
  local info_output
  info_output="$(
    run_oda_helper \
      --file-info "~/${remote_basename}" \
      --output-prefix "check_remote_single_snp_home_size_${stamp}" 2>&1 || true
  )"
  printf '%s\n' "${info_output}" | awk -F '\t' '$1=="SIZE"{print $2}' | tail -n 1
}

remote_home_file_exists() {
  local remote_basename="$1"
  local info_output
  info_output="$(
    run_oda_helper \
      --file-info "~/${remote_basename}" \
      --output-prefix "check_remote_single_snp_home_exists_${stamp}" 2>&1 || true
  )"
  [[ "$(printf '%s\n' "${info_output}" | awk -F '\t' '$1=="EXISTS"{print $2}' | tail -n 1 | tr -d '[:space:]')" == "1" ]]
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

delete_partial_remote_home_file() {
  local remote_basename="$1"
  run_oda_helper \
    --delete-file "${remote_basename}" \
    --output-prefix "delete_partial_single_snp_home_${stamp}" >/dev/null 2>&1 || true
}

extract_target_row_from_local_subset() {
  local data_path="$1"
  local target_snp="$2"
  perl -MIO::Uncompress::Gunzip=gunzip,\$GunzipError -e '
    use strict;
    use warnings;
    my ($path, $target) = @ARGV;
    my $fh;
    if ($path =~ /\.gz$/i) {
      $fh = IO::Uncompress::Gunzip->new($path)
        or die "Cannot open $path: $GunzipError\n";
    } else {
      open $fh, q{<}, $path or die "Cannot open $path: $!\n";
    }
    my $header = <$fh>;
    while (my $line = <$fh>) {
      chomp $line;
      $line =~ s/\r$//;
      next if $line =~ /^\s*$/;
      my @f = split /\t/, $line, -1;
      next unless @f >= 5;
      next unless defined $f[4] && $f[4] eq $target;
      print $line;
      exit 0;
    }
    exit 1;
  ' "${data_path}" "${target_snp}" 2>/dev/null
}

manifest_metric_value() {
  local metric="$1"
  local manifest_path="$2"
  [[ -s "${manifest_path}" ]] || return 1
  awk -F '\t' -v key="${metric}" '$1==key{print $2; exit}' "${manifest_path}"
}

wide_manifest_has_plot_columns() {
  perl -MJSON::PP -e '
    use strict; use warnings;
    my ($manifest, $preset, $pvars) = @ARGV;
    open my $mf, q{<}, $manifest or exit 1;
    my $columns = q{};
    while (<$mf>) { chomp; if (/^columns\t(.*)$/) { $columns=$1; last } }
    my %available = map { $_ => 1 } split /,/, $columns;
    my %alias;
    if ($preset && -s $preset) {
      open my $pf, q{<}, $preset or exit 1;
      local $/; my $cfg = decode_json(<$pf>);
      %alias = (%{ $cfg->{alias_map} || {} }, %{ $cfg->{post_alias_map} || {} });
    }
    for my $p (grep { length } split /\s+/, $pvars) {
      exit 1 unless $available{$p} || $available{$alias{$p} || q{}};
    }
  ' "$1" "${SCHEMA_CONFIG_JSON:-}" "${GTF_ASSOC_PVARS}"
}

target_locus_from_csv() {
  local csv_path="$1"
  local target_snp="$2"
  [[ -s "${csv_path}" ]] || return 1
  perl -MText::ParseWords=parse_line -e '
    use strict;
    use warnings;
    my ($path, $target) = @ARGV;
    open my $fh, q{<}, $path or exit 1;
    my $header = <$fh>;
    exit 1 unless defined $header;
    chomp $header;
    $header =~ s/\r$//;
    my @cols = parse_line(q{,}, 0, $header);
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    exit 1 unless exists $idx{SNP} && exists $idx{CHR} && exists $idx{BP};
    while (my $line = <$fh>) {
      chomp $line;
      $line =~ s/\r$//;
      my @f = parse_line(q{,}, 0, $line);
      next unless defined $f[$idx{SNP}] && $f[$idx{SNP}] eq $target;
      next unless defined $f[$idx{CHR}] && length $f[$idx{CHR}]
               && defined $f[$idx{BP}] && $f[$idx{BP}] =~ /^\d+(?:\.0+)?$/;
      print $f[$idx{CHR}], qq{\t}, $f[$idx{BP}], qq{\n};
      exit 0;
    }
    exit 1;
  ' "${csv_path}" "${target_snp}"
}

log_local_subset_target_summary_if_available() {
  [[ -n "${LOCAL_WIDE_MANIFEST:-}" && -s "${LOCAL_WIDE_MANIFEST}" ]] || return 0
  local found present missing count all_prefixes
  found="$(manifest_metric_value "target_row_found_in_window" "${LOCAL_WIDE_MANIFEST}" || true)"
  present="$(manifest_metric_value "target_row_groups_present" "${LOCAL_WIDE_MANIFEST}" || true)"
  missing="$(manifest_metric_value "target_row_groups_missing" "${LOCAL_WIDE_MANIFEST}" || true)"
  count="$(manifest_metric_value "target_row_group_count" "${LOCAL_WIDE_MANIFEST}" || true)"
  all_prefixes="$(manifest_metric_value "target_row_has_all_prefixes" "${LOCAL_WIDE_MANIFEST}" || true)"
  [[ -n "${found}" ]] || return 0
  echo "[prep] Local single-SNP subset manifest for ${TARGET_SNP}: target_row_found=${found} group_count=${count:-0} present_groups=${present:-none} missing_groups=${missing:-none} all_prefixes=${all_prefixes:-0}"
  if [[ "${all_prefixes}" == "0" && -n "${missing}" ]]; then
    echo "[prep] Note: ${TARGET_SNP} is still a valid centered target even though some subgroup prefix blocks are blank in the emitted wide row: missing=${missing}."
  fi
}

run_log_reports_missing_target_snp() {
  [[ -s "${RUN_LOG_FILE}" ]] || return 1
  # The submitted source is echoed into the SAS log, including the dormant
  # %put statement. Only an unnumbered ERROR line proves that branch executed.
  grep -Eiq '^ERROR:[[:space:]]+Target SNP .+ was not found in the uploaded GWAS subset\.' "${RUN_LOG_FILE}"
}

resolve_magick_bin() {
  local candidate resolved
  for candidate in \
    "${MAGICK_BIN:-}" \
    magick \
    magick.exe \
    /mnt/c/Users/cheng/Downloads/cygwin-portable-20210411/cygwin-portable/App/cygwin/bin/magick.exe \
    /cygdrive/c/Users/cheng/Downloads/cygwin-portable-20210411/cygwin-portable/App/cygwin/bin/magick.exe; do
    [[ -n "${candidate}" ]] || continue
    resolved="$(command -v "${candidate}" 2>/dev/null || true)"
    if [[ -n "${resolved}" && -x "${resolved}" ]]; then
      printf '%s\n' "${resolved}"
      return 0
    fi
    if [[ -x "${candidate}" ]]; then
      printf '%s\n' "${candidate}"
      return 0
    fi
  done
  return 1
}

annotate_png_with_visible_axis_labels_if_needed() {
  local png_path="$1"
  local ylabel="${2:-}"
  local colorbar_label="${3:-}"
  local magick_bin=""
  local canvas_png=""
  local label_png=""
  local final_png=""
  local y_enabled=0
  local cbar_enabled=0
  local left_pad=0
  local right_pad=0
  local y_label_png=""
  local cbar_label_png=""

  [[ -s "${png_path}" ]] || return 0

  if [[ "${VISIBLE_YLABEL_ENABLED}" == "1" && -n "${ylabel}" ]]; then
    y_enabled=1
    left_pad="${VISIBLE_YLABEL_LEFT_PAD_PX}"
  fi
  if [[ "${VISIBLE_COLORBAR_LABEL_ENABLED}" == "1" && -n "${colorbar_label}" ]]; then
    cbar_enabled=1
    right_pad="${VISIBLE_COLORBAR_LABEL_RIGHT_PAD_PX}"
  fi
  (( y_enabled == 1 || cbar_enabled == 1 )) || return 0

  magick_bin="$(resolve_magick_bin || true)"
  if [[ -z "${magick_bin}" ]]; then
    echo "[recover] Skipping visible axis annotation because ImageMagick is unavailable."
    return 0
  fi

  canvas_png="${png_path}.ylabel_canvas.png"
  final_png="${png_path}.ylabel_final.png"
  y_label_png="${png_path}.ylabel_label.png"
  cbar_label_png="${png_path}.cbar_label.png"

  if ! "${magick_bin}" "${png_path}" -background white -gravity center -splice "${left_pad}x0" -gravity east -splice "${right_pad}x0" "${canvas_png}" >/dev/null 2>&1; then
    rm -f "${canvas_png}" "${y_label_png}" "${cbar_label_png}" "${final_png}"
    echo "[recover] WARNING: Could not extend the PNG canvas for visible axis labels: ${png_path}" >&2
    return 0
  fi

  if (( y_enabled == 1 )); then
    if ! "${magick_bin}" -background none -fill "${VISIBLE_YLABEL_FILL}" -font Arial -pointsize "${VISIBLE_YLABEL_POINTSIZE}" label:"${ylabel}" -rotate 90 "${y_label_png}" >/dev/null 2>&1; then
      rm -f "${canvas_png}" "${y_label_png}" "${cbar_label_png}" "${final_png}"
      echo "[recover] WARNING: Could not render a visible y-axis label overlay: ${ylabel}" >&2
      return 0
    fi
    if ! "${magick_bin}" "${canvas_png}" "${y_label_png}" -gravity west -geometry +24+0 -composite "${final_png}" >/dev/null 2>&1; then
      rm -f "${canvas_png}" "${y_label_png}" "${cbar_label_png}" "${final_png}"
      echo "[recover] WARNING: Could not composite the visible y-axis label onto ${png_path}" >&2
      return 0
    fi
    mv -f "${final_png}" "${canvas_png}"
  fi

  if (( cbar_enabled == 1 )); then
    if ! "${magick_bin}" -background none -fill "${VISIBLE_COLORBAR_LABEL_FILL}" -font Arial -pointsize "${VISIBLE_COLORBAR_LABEL_POINTSIZE}" label:"${colorbar_label}" -rotate 270 "${cbar_label_png}" >/dev/null 2>&1; then
      rm -f "${canvas_png}" "${y_label_png}" "${cbar_label_png}" "${final_png}"
      echo "[recover] WARNING: Could not render a visible colorbar label overlay: ${colorbar_label}" >&2
      return 0
    fi
    if ! "${magick_bin}" "${canvas_png}" "${cbar_label_png}" -gravity east -geometry +18+0 -composite "${final_png}" >/dev/null 2>&1; then
      rm -f "${canvas_png}" "${y_label_png}" "${cbar_label_png}" "${final_png}"
      echo "[recover] WARNING: Could not composite the visible colorbar label onto ${png_path}" >&2
      return 0
    fi
    mv -f "${final_png}" "${canvas_png}"
  fi

  mv -f "${canvas_png}" "${png_path}"
  rm -f "${y_label_png}" "${cbar_label_png}" "${final_png}"
  if (( y_enabled == 1 )) && (( cbar_enabled == 1 )); then
    echo "[recover] Added visible y-axis label '${ylabel}' and colorbar label '${colorbar_label}' to local GTF PNG: ${png_path}"
  elif (( y_enabled == 1 )); then
    echo "[recover] Added visible y-axis label '${ylabel}' to local GTF PNG: ${png_path}"
  else
    echo "[recover] Added visible colorbar label '${colorbar_label}' to local GTF PNG: ${png_path}"
  fi
}

extract_embedded_png_from_html_path_if_present() {
  local html_path="$1"
  local png_path="$2"
  [[ -s "${html_path}" ]] || return 1
  [[ -s "${png_path}" ]] && return 0
  perl -MMIME::Base64 -0777 -ne '
    BEGIN { $png_path = pop @ARGV; }
    if (m{data:image/png;base64,([^"'\'' ]+)}s) {
      open my $fh, ">:raw", $png_path or die "open $png_path: $!";
      print {$fh} MIME::Base64::decode_base64($1);
      close $fh;
      exit 0;
    }
    exit 1;
  ' "${html_path}" "${png_path}" 2>/dev/null || return 1
  [[ -s "${png_path}" ]]
}

extract_embedded_png_data_uri_from_html_path() {
  local html_path="$1"
  [[ -s "${html_path}" ]] || return 1
  perl -0777 -ne '
    if (m{(data:image/png;base64,[^"'\'' ]+)}s) {
      print $1;
      exit 0;
    }
    exit 1;
  ' "${html_path}" 2>/dev/null
}

build_completed_html_from_single_snp_assets_if_available() {
  local raw_html_path="$1"
  local png_path="$2"
  local final_html_path="$3"
  local figure_title="${4:-Single-SNP Local GTF Plot}"
  local image_alt="${5:-Single-SNP local GTF plot}"
  local image_src=""
  local use_iframe=0

  if [[ -s "${png_path}" ]]; then
    annotate_png_with_visible_axis_labels_if_needed "${png_path}" "${GTF_YAXIS_LABEL}" "${GTF_COLORBAR_LABEL}"
    image_src="$(basename "${png_path}")"
  else
    if extract_embedded_png_from_html_path_if_present "${raw_html_path}" "${png_path}"; then
      [[ -s "${png_path}" ]] || return 0
      annotate_png_with_visible_axis_labels_if_needed "${png_path}" "${GTF_YAXIS_LABEL}" "${GTF_COLORBAR_LABEL}"
      image_src="$(basename "${png_path}")"
    else
      image_src="$(extract_embedded_png_data_uri_from_html_path "${raw_html_path}" || true)"
      if [[ -z "${image_src}" ]]; then
        use_iframe=1
      fi
    fi
  fi
  [[ -s "${raw_html_path}" ]] || return 0

  if [[ "${use_iframe}" -eq 1 ]]; then
    cp -f "${raw_html_path}" "${final_html_path}"
    echo "[recover] Kept the downloaded SAS HTML as the final HTML because no standalone PNG could be extracted: ${final_html_path}"
    return 0
  fi

  {
    echo '<!DOCTYPE html>'
    echo "<html lang=\"en\"><head><meta charset=\"utf-8\"><title>${figure_title}</title></head><body style=\"font-family:Arial,Helvetica,sans-serif;margin:24px\">"
    echo "<h1 style=\"font-size:20px\">${figure_title}</h1>"
    echo "<div style=\"display:flex;align-items:center;gap:14px\">"
    if [[ "${VISIBLE_YLABEL_ENABLED}" == "1" ]]; then
      echo "<div style=\"writing-mode:vertical-rl;transform:rotate(180deg);font-size:20px;font-weight:600;color:${VISIBLE_YLABEL_FILL};line-height:1\">${GTF_YAXIS_LABEL}</div>"
    fi
    echo "<div><img src=\"${image_src}\" alt=\"${image_alt}\" style=\"max-width:100%;height:auto;border:1px solid #ccc\"></div>"
    echo '</div>'
    echo '</body></html>'
  } > "${final_html_path}"
  echo "[recover] Replaced the opened HTML with a figure-first wrapper because a final PNG was generated: ${final_html_path}"
}

single_snp_submit_needs_retry() {
  [[ ! -s "${RUN_LOG_FILE}" ]] && return 0
  if grep -Eiq 'We failed in getConnection|The application could not log on to the server|server configuration is invalid|SAS process has terminated unexpectedly|SAS submit timed out' "${RUN_LOG_FILE}"; then
    return 0
  fi
  if grep -Eq 'HTML output saved to:|The final figure is put here:|SAS job is completed!' "${RUN_LOG_FILE}"; then
    return 1
  fi
  local bytes
  bytes="$(wc -c < "${RUN_LOG_FILE}")"
  [[ "${bytes}" -lt 500 ]] && return 0
  return 1
}

run_log_has_fatal_sas_compile_error() {
  [[ -s "${RUN_LOG_FILE}" ]] || return 1
  grep -Eiq \
    'Apparent invocation of macro [A-Za-z_][A-Za-z0-9_]* not resolved|ERROR [0-9]+-[0-9]+:|ERROR: Macro [A-Za-z_][A-Za-z0-9_]* not resolved|ERROR: The macro [A-Za-z_][A-Za-z0-9_]*' \
    "${RUN_LOG_FILE}"
}

run_single_snp_submit() {
  if [[ -x /usr/bin/timeout ]]; then
    /usr/bin/timeout --kill-after="${SINGLE_SNP_GTF_SUBMIT_TIMEOUT_GRACE_SECONDS}s" "${SINGLE_SNP_GTF_SUBMIT_TIMEOUT_SECONDS}s" \
      "${ODA_PERL[@]}" \
      --file "${RUN_SAS_RENDERED_SUBMIT}" \
      --output-prefix "${RUN_PREFIX}"
    return $?
  fi

  "${ODA_PERL[@]}" \
    --file "${RUN_SAS_RENDERED_SUBMIT}" \
    --output-prefix "${RUN_PREFIX}"
}

cleanup_remote_generated_outputs() {
  if [[ "${CLEAN_ODA_OUTPUT}" != "1" ]]; then
    echo "[cleanup] Keeping generated remote single-SNP GTF outputs because CLEAN_ODA_OUTPUT=${CLEAN_ODA_OUTPUT}."
    return 0
  fi

  local remote_png_base=""
  echo "[cleanup] Queueing generated remote single-SNP GTF outputs for one SAS ODA cleanup manifest..."
  queue_oda_delete "${OUTPUT_HTML_BASENAME}"
  queue_oda_delete "${OUTPUT_DONE_BASENAME}"
  if [[ -n "${remote_png_path:-}" ]]; then
    remote_png_base="$(basename "${remote_png_path}")"
    if [[ -n "${remote_png_base}" ]]; then
      queue_oda_delete "${remote_png_base}"
    fi
  fi
}

TARGET_CHR="${GTF_TARGET_CHR_HINT:-}"
TARGET_BP="${GTF_TARGET_BP_HINT:-}"

mkdir -p "${GTF_CACHE_DIR}" "${LOCAL_GTF_REUSE_CACHE_DIR}"
echo "[prep] Shared full-GTF BGZF/tabix cache: ${GTF_CACHE_DIR}"
SAFE_LOCAL_WINDOW_BP="$(printf '%s' "${LOCAL_WINDOW_BP}" | tr -c 'A-Za-z0-9._-' '_')"
if [[ -z "${DATA_GZ}" && "${SOURCE_MODE:-}" == "merged_gwas_table" ]]; then
  [[ -s "${GENOME_WIDE_DATA_GZ_FOR_LOOKUP}" ]] \
    || { echo "ERROR: Merged-wide GWAS source is unavailable: ${GENOME_WIDE_DATA_GZ_FOR_LOOKUP}" >&2; exit 2; }
  echo "[prep] Preparing a sorted tabix-indexed merged-wide GWAS locus for ${TARGET_SNP}."
  indexed_locus_out="$(perl "${DEPS_DIR}/gnuplot/prepare_indexed_merged_locus.pl" \
    --input "${GENOME_WIDE_DATA_GZ_FOR_LOOKUP}" \
    --target-snp "${TARGET_SNP}" --window-bp "${LOCAL_WINDOW_BP}" \
    --output-dir "$(dirname "${GENOME_WIDE_DATA_GZ_FOR_LOOKUP}")" \
    --cache-dir "${WORKDIR}/cache/gnuplot_wide_index")"
  DATA_GZ="$(printf '%s\n' "${indexed_locus_out}" | awk -F '\t' '$1=="OUTPUT"{print $2}')"
  LOCAL_WIDE_MANIFEST="$(printf '%s\n' "${indexed_locus_out}" | awk -F '\t' '$1=="MANIFEST"{print $2}')"
  TARGET_CHR="$(printf '%s\n' "${indexed_locus_out}" | awk -F '\t' '$1=="TARGET_CHR"{print $2}')"
  TARGET_BP="$(printf '%s\n' "${indexed_locus_out}" | awk -F '\t' '$1=="TARGET_BP"{print $2}')"
  [[ -s "${DATA_GZ}" && -s "${LOCAL_WIDE_MANIFEST}" ]] \
    || { echo "ERROR: Indexed merged-wide target extraction failed." >&2; printf '%s\n' "${indexed_locus_out}" >&2; exit 2; }
  LOCAL_WIDE_AUTOGEN=1
  LOCAL_WIDE_CACHE_MANAGED=1
  printf '%s\n' "${indexed_locus_out}" | grep -E '^\[locus\]|^\[tabix\]' || true
  echo "[prep] Using tabix-extracted target locus: ${DATA_GZ}"
fi
if [[ -z "${DATA_GZ}" && -n "${GENOME_WIDE_DATA_GZ_FOR_LOOKUP}" ]]; then
  shared_locus_dir="$(dirname "${GENOME_WIDE_DATA_GZ_FOR_LOOKUP}")"
  shared_locus_data="${shared_locus_dir}/gnuplot_locus_${SAFE_TARGET_SNP}_window_${SAFE_LOCAL_WINDOW_BP}.wide.tsv.gz"
  shared_locus_manifest="${shared_locus_dir}/gnuplot_locus_${SAFE_TARGET_SNP}_window_${SAFE_LOCAL_WINDOW_BP}.wide.manifest.tsv"
  if [[ -s "${shared_locus_data}" && -s "${shared_locus_manifest}" ]]; then
    shared_target_snp="$(manifest_metric_value target_snp "${shared_locus_manifest}" || true)"
    shared_window_bp="$(manifest_metric_value window_bp "${shared_locus_manifest}" || true)"
    if [[ "${shared_target_snp}" == "${TARGET_SNP}" ]] \
        && wide_manifest_has_plot_columns "${shared_locus_manifest}" \
        && perl -e 'exit((0+$ARGV[0])==(0+$ARGV[1]) ? 0 : 1)' "${shared_window_bp:-0}" "${LOCAL_WINDOW_BP}"; then
      DATA_GZ="${shared_locus_data}"
      LOCAL_WIDE_MANIFEST="${shared_locus_manifest}"
      TARGET_CHR="$(manifest_metric_value target_chr "${LOCAL_WIDE_MANIFEST}" || true)"
      TARGET_BP="$(manifest_metric_value target_bp "${LOCAL_WIDE_MANIFEST}" || true)"
      LOCAL_WIDE_CACHE_MANAGED=1
      echo "[prep] Reusing shared tabix-extracted target locus from the gnuplot cache: ${DATA_GZ}"
    fi
  fi
fi

if [[ -z "${DATA_GZ}" ]]; then
  single_cache_base="${LOCAL_GTF_REUSE_CACHE_DIR}/single_snp_wide_${PROJECT_TAG}_${SAFE_TARGET_SNP}_window_${SAFE_LOCAL_WINDOW_BP}"
  if [[ -s "${single_cache_base}.tsv.gz" && -s "${single_cache_base}.manifest.tsv" ]]; then
    cached_target_snp="$(manifest_metric_value target_snp "${single_cache_base}.manifest.tsv" || true)"
    cached_window_bp="$(manifest_metric_value window_bp "${single_cache_base}.manifest.tsv" || true)"
    if [[ "${cached_target_snp}" == "${TARGET_SNP}" ]] \
        && wide_manifest_has_plot_columns "${single_cache_base}.manifest.tsv" \
        && perl -e 'exit((0+$ARGV[0])==(0+$ARGV[1]) ? 0 : 1)' "${cached_window_bp:-0}" "${LOCAL_WINDOW_BP}"; then
      DATA_GZ="${single_cache_base}.tsv.gz"
      LOCAL_WIDE_MANIFEST="${single_cache_base}.manifest.tsv"
      TARGET_CHR="$(manifest_metric_value target_chr "${LOCAL_WIDE_MANIFEST}" || true)"
      TARGET_BP="$(manifest_metric_value target_bp "${LOCAL_WIDE_MANIFEST}" || true)"
      LOCAL_WIDE_CACHE_MANAGED=1
      echo "[prep] Reusing cached single-SNP wide locus: ${DATA_GZ}"
    fi
  fi
fi

if [[ -z "${DATA_GZ}" && (-z "${TARGET_CHR}" || -z "${TARGET_BP}") && -n "${SINGLE_SNP_TOP_HITS_CSV_BASENAME}" ]]; then
  existing_target_csv="${WORKDIR}/${SINGLE_SNP_TOP_HITS_CSV_BASENAME}"
  existing_target_locus="$(target_locus_from_csv "${existing_target_csv}" "${TARGET_SNP}" || true)"
  if [[ -n "${existing_target_locus}" ]]; then
    TARGET_CHR="$(printf '%s\n' "${existing_target_locus}" | awk -F '\t' 'NR==1{print $1}')"
    TARGET_BP="$(printf '%s\n' "${existing_target_locus}" | awk -F '\t' 'NR==1{print $2}')"
    echo "[prep] Recovered target coordinates from the existing target-SNP CSV; full SNP lookup scan skipped: ${TARGET_SNP} chr${TARGET_CHR}:${TARGET_BP}"
  fi
fi

if [[ -z "${DATA_GZ}" ]]; then
  if [[ -z "${EXTRACTOR_CONFIG_JSON}" && ! -s "${SOURCE_LONG_GZ}" ]]; then
    echo "ERROR: SOURCE_LONG_GZ does not exist or is empty: ${SOURCE_LONG_GZ}" >&2
    exit 2
  fi
  if [[ ! -f "${LOCAL_WIDE_HELPER}" ]]; then
    echo "ERROR: Local helper script not found: ${LOCAL_WIDE_HELPER}" >&2
    exit 2
  fi

  echo "[prep] Building a single-SNP wide local subset from the long standardized GWAS..."
  single_cache_base="${LOCAL_GTF_REUSE_CACHE_DIR}/single_snp_wide_${PROJECT_TAG}_${SAFE_TARGET_SNP}_window_${SAFE_LOCAL_WINDOW_BP}"
  helper_cmd=(perl "${LOCAL_WIDE_HELPER}" --target-snp "${TARGET_SNP}" --window-bp "${LOCAL_WINDOW_BP}" --output-dir "${WORKDIR}" --input "${SOURCE_LONG_GZ}" --output "${single_cache_base}.tsv.gz" --manifest "${single_cache_base}.manifest.tsv")
  if [[ -s "${SCHEMA_CONFIG_JSON}" ]]; then
    helper_cmd+=(--config "${SCHEMA_CONFIG_JSON}")
  fi
  if [[ -n "${TARGET_CHR}" && -n "${TARGET_BP}" ]]; then
    helper_cmd+=(--target-chr "${TARGET_CHR}" --target-bp "${TARGET_BP}")
  fi
  helper_out="$("${helper_cmd[@]}")"

  DATA_GZ="$(printf '%s\n' "${helper_out}" | awk -F '\t' '$1=="OUTPUT"{print $2}')"
  LOCAL_WIDE_MANIFEST="$(printf '%s\n' "${helper_out}" | awk -F '\t' '$1=="MANIFEST"{print $2}')"
  TARGET_CHR="$(printf '%s\n' "${helper_out}" | awk -F '\t' '$1=="TARGET_CHR"{print $2}')"
  TARGET_BP="$(printf '%s\n' "${helper_out}" | awk -F '\t' '$1=="TARGET_BP"{print $2}')"
  LOCAL_WIDE_AUTOGEN=1
  LOCAL_WIDE_CACHE_MANAGED=1

  if [[ -z "${DATA_GZ}" || ! -s "${DATA_GZ}" ]]; then
    echo "ERROR: Helper did not produce a valid local wide subset." >&2
    printf '%s\n' "${helper_out}" >&2
    exit 1
  fi
  if [[ -z "${TARGET_CHR}" || -z "${TARGET_BP}" ]]; then
    echo "ERROR: Helper did not emit target chr/bp metadata." >&2
    printf '%s\n' "${helper_out}" >&2
    exit 1
  fi
else
  TARGET_CHR="${TARGET_CHR:-NA}"
  TARGET_BP="${TARGET_BP:-NA}"
fi

local_target_row="$(
  extract_target_row_from_local_subset "${DATA_GZ}" "${TARGET_SNP}" || true
)"
if [[ -z "${local_target_row}" ]]; then
  echo "ERROR: The local single-SNP wide subset does not contain ${TARGET_SNP}: ${DATA_GZ}" >&2
  if [[ -n "${LOCAL_WIDE_MANIFEST:-}" && -s "${LOCAL_WIDE_MANIFEST}" ]]; then
    echo "Manifest: ${LOCAL_WIDE_MANIFEST}" >&2
  fi
  exit 1
fi
echo "[prep] Verified that the local single-SNP wide subset contains ${TARGET_SNP}."
log_local_subset_target_summary_if_available

ld_display_mode_normalized="$(printf '%s' "${GTF_LD_DISPLAY_MODE}" | tr '[:upper:]' '[:lower:]')"
if [[ "${ld_display_mode_normalized}" == "heatmap" || "${ld_display_mode_normalized}" == "both" ]] \
    && [[ -z "${GTF_LD_R2_CACHE}" ]]; then
  case "${REFERENCE_BUILD}" in
    hg38)
      ld_chr="${TARGET_CHR#chr}"
      ld_chr="${ld_chr#CHR}"
      case "${ld_chr}" in
        23|x|X) ld_chr="X" ;;
      esac
      ld_panel_dir="${WORKDIR}/cache/plink2_1kg_hg38"
      ld_plink2="${TOP_HIT_LD_PLINK2:-${WORKDIR}/cache/plink2_bin/plink2.exe}"
      ld_window_kb="${TOP_HIT_LD_WINDOW_KB:-1000}"
      ld_population="${LOCAL_LD_POPULATION:-EUR}"
      ld_min_r2="${LOCAL_LD_R2_THRESHOLD:-0}"
      [[ "${ld_window_kb}" =~ ^[0-9]+$ ]] || { echo "ERROR: TOP_HIT_LD_WINDOW_KB must be an integer." >&2; exit 2; }
      [[ "${TARGET_BP}" =~ ^[0-9]+$ ]] || { echo "ERROR: Target BP is required for PLINK2 LD." >&2; exit 2; }
      ld_from=$(( TARGET_BP - ld_window_kb * 1000 ))
      (( ld_from > 0 )) || ld_from=1
      ld_to=$(( TARGET_BP + ld_window_kb * 1000 ))
      ld_population_tag="$(printf '%s' "${ld_population}" | tr -c 'A-Za-z0-9' '_')"
      ld_r2_tag="$(printf '%s' "${ld_min_r2}" | tr -c 'A-Za-z0-9' '_')"
      ld_cache_dir="${WORKDIR}/cache/plink2_ld"
      mkdir -p "${ld_cache_dir}"
      ld_cache="${ld_cache_dir}/sas_gtf_${SAFE_TARGET_SNP}_chr${ld_chr}_${ld_population_tag}_r2_${ld_r2_tag}_w${ld_window_kb}_hg38.tsv"
      perl "${DEPS_DIR}/prepare_plink2_1kg_hg38_chr.pl" \
        --chr "${ld_chr}" --output-dir "${ld_panel_dir}" --plink2 "${ld_plink2}"
      if [[ ! -s "${ld_cache}" ]]; then
        echo "[prep] Calculating phased 1000 Genomes Phase 3 LD for ${TARGET_SNP} with PLINK2."
        perl "${DEPS_DIR}/resolve_plink2_local_ld.pl" \
          --query-snp "${TARGET_SNP}" \
          --pfile "${ld_panel_dir}/chr${ld_chr}_hg38" \
          --plink2 "${ld_plink2}" \
          --chr "${ld_chr}" --from-bp "${ld_from}" --to-bp "${ld_to}" \
          --window-kb "${ld_window_kb}" --min-r2 "${ld_min_r2}" \
          --populations "${ld_population}" --reference-build GRCh38_hg38 \
          --output "${ld_cache}" --quiet
      fi
      [[ -s "${ld_cache}" ]] || { echo "ERROR: PLINK2 LD cache is missing or empty for ${TARGET_SNP}: ${ld_cache}" >&2; exit 2; }
      if awk -F '\t' -v query="${TARGET_SNP}" 'NR>1 && $1==query && $2!=query {found=1; exit} END {exit !found}' "${ld_cache}"; then
        GTF_LD_R2_CACHE="${ld_cache}"
        echo "[prep] Using build-matched PLINK2 LD cache: ${GTF_LD_R2_CACHE}"
      else
        echo "WARNING: No PLINK2 LD proxies were estimated for ${TARGET_SNP}; plotting Z-scores without LD colors." >&2
        GTF_LD_DISPLAY_MODE=none
        GTF_LD_R2_CACHE=""
        GTF_COLORBAR_LABEL="$(infer_effect_metric_label_from_shell_words "${GTF_ZSCORE_VARS}")"
      fi
      ;;
    hg19)
      ld_pfile="${TOP_HIT_LD_PFILE:-}"
      ld_bfile="${TOP_HIT_LD_BFILE:-}"
      ld_plink2="${TOP_HIT_LD_PLINK2:-${WORKDIR}/cache/plink2_bin/plink2.exe}"
      ld_window_kb="${TOP_HIT_LD_WINDOW_KB:-1000}"
      ld_population="${LOCAL_LD_POPULATION:-EUR}"
      ld_min_r2="${LOCAL_LD_R2_THRESHOLD:-0}"
      ld_population_tag="$(printf '%s' "${ld_population}" | tr -c 'A-Za-z0-9' '_')"
      ld_r2_tag="$(printf '%s' "${ld_min_r2}" | tr -c 'A-Za-z0-9' '_')"
      ld_cache_dir="${WORKDIR}/cache/plink2_ld"
      mkdir -p "${ld_cache_dir}"
      ld_cache="${ld_cache_dir}/sas_gtf_${SAFE_TARGET_SNP}_${ld_population_tag}_r2_${ld_r2_tag}_w${ld_window_kb}_hg19.tsv"
      ld_reference_args=()
      if [[ -s "${ld_pfile}.pgen" && -s "${ld_pfile}.psam" ]] \
          && [[ -s "${ld_pfile}.pvar" || -s "${ld_pfile}.pvar.zst" ]]; then
        ld_reference_args=(--pfile "${ld_pfile}")
      elif [[ -s "${ld_bfile}.bed" && -s "${ld_bfile}.bim" && -s "${ld_bfile}.fam" ]]; then
        ld_reference_args=(--bfile "${ld_bfile}")
      else
        echo "ERROR: hg19 signed-LD GTF plot needs the 1000 Genomes Phase 3 PLINK2 reference at TOP_HIT_LD_PFILE or TOP_HIT_LD_BFILE." >&2
        exit 2
      fi
      if [[ ! -s "${ld_cache}" ]]; then
        echo "[prep] Calculating phased 1000 Genomes Phase 3 hg19 LD for ${TARGET_SNP} with PLINK2."
        perl "${DEPS_DIR}/resolve_plink2_local_ld.pl" \
          --query-snp "${TARGET_SNP}" "${ld_reference_args[@]}" \
          --plink2 "${ld_plink2}" --window-kb "${ld_window_kb}" \
          --min-r2 "${ld_min_r2}" --populations "${ld_population}" \
          --reference-build GRCh37_hg19 --output "${ld_cache}" --quiet
      fi
      [[ -s "${ld_cache}" ]] || { echo "ERROR: PLINK2 LD cache is missing or empty for ${TARGET_SNP}: ${ld_cache}" >&2; exit 2; }
      if awk -F '\t' -v query="${TARGET_SNP}" 'NR>1 && $1==query && $2!=query {found=1; exit} END {exit !found}' "${ld_cache}"; then
        GTF_LD_R2_CACHE="${ld_cache}"
        echo "[prep] Using build-matched PLINK2 LD cache: ${GTF_LD_R2_CACHE}"
      else
        echo "WARNING: No PLINK2 LD proxies were estimated for ${TARGET_SNP}; plotting Z-scores without LD colors." >&2
        GTF_LD_DISPLAY_MODE=none
        GTF_LD_R2_CACHE=""
        GTF_COLORBAR_LABEL="$(infer_effect_metric_label_from_shell_words "${GTF_ZSCORE_VARS}")"
      fi
      ;;
    *)
      echo "ERROR: ${REFERENCE_BUILD} signed-LD GTF heatmap needs a PLINK2 LD cache; pass GTF_LD_R2_CACHE." >&2
      exit 2
      ;;
  esac
fi

if [[ -n "${GTF_LD_R2_CACHE}" ]]; then
  if [[ ! -s "${GTF_LD_R2_CACHE}" ]]; then
    echo "ERROR: GTF_LD_R2_CACHE does not exist or is empty: ${GTF_LD_R2_CACHE}" >&2
    exit 2
  fi
  LOCAL_LD_AUGMENTED_GZ="${WORKDIR}/single_snp_ld_augmented_${SAFE_TARGET_SNP}_${stamp}.tsv.gz"
  echo "[prep] Adding PLINK2 LD_R2 values for ${GTF_LD_REFERENCE_SNP} from ${GTF_LD_R2_CACHE}"
  perl "${DEPS_DIR}/augment_gwas_with_ld_r2.pl" \
    --input "${DATA_GZ}" \
    --ld-cache "${GTF_LD_R2_CACHE}" \
    --reference-snp "${GTF_LD_REFERENCE_SNP}" \
    --output "${LOCAL_LD_AUGMENTED_GZ}" >/dev/null
  DATA_GZ="${LOCAL_LD_AUGMENTED_GZ}"
  REMOTE_DATA_BASENAME="$(basename "${DATA_GZ}")"
fi

# The indexed GWAS source may label chromosome X as text, but the SAS plotting
# macros join GWAS and GTF rows on numeric chromosome 23. Convert only this
# per-locus upload; leave the indexed source and all autosome caches intact.
case "${TARGET_CHR#chr}" in
  23|X|x)
    LOCAL_SAS_NUMERIC_CHR_GZ="${WORKDIR}/single_snp_sas_chr23_${SAFE_TARGET_SNP}_${stamp}.tsv.gz"
    perl "${DEPS_DIR}/normalize_wide_chr_for_sas.pl" \
      --input "${DATA_GZ}" --output "${LOCAL_SAS_NUMERIC_CHR_GZ}"
    DATA_GZ="${LOCAL_SAS_NUMERIC_CHR_GZ}"
    REMOTE_DATA_BASENAME="$(basename "${DATA_GZ}")"
    ;;
esac

if [[ -n "${SINGLE_SNP_TOP_HITS_CSV_BASENAME}" ]]; then
  SINGLE_SNP_TOP_HITS_CSV_OUT="${WORKDIR}/${SINGLE_SNP_TOP_HITS_CSV_BASENAME}"
  perl -MIO::Uncompress::Gunzip=gunzip,\$GunzipError -e '
    use strict;
    use warnings;
    my ($input, $output, $target, $gene_map) = @ARGV;
    my %gene_for;
    for my $item (split /,/, ($gene_map // q{})) {
      my ($snp, $gene) = split /:/, $item, 2;
      $gene_for{$snp} = $gene if defined $snp && length $snp && defined $gene;
    }
    my $fh = IO::Uncompress::Gunzip->new($input) or die "Cannot open $input: $GunzipError\n";
    my $header = <$fh>;
    die "Missing header in $input\n" unless defined $header;
    chomp $header;
    $header =~ s/\r$//;
    my @cols = split /\t/, $header, -1;
    my %idx = map { $cols[$_] => $_ } 0 .. $#cols;
    die "Missing SNP/CHR/BP columns in $input\n" unless exists $idx{SNP} && exists $idx{CHR} && exists $idx{BP};
    my @row;
    while (my $line = <$fh>) {
      chomp $line;
      $line =~ s/\r$//;
      my @f = split /\t/, $line, -1;
      next unless ($f[$idx{SNP}] // q{}) eq $target;
      @row = @f;
      last;
    }
    close $fh;
    die "Target $target was not found in $input\n" unless @row;
    my $gene = $gene_for{$target} // q{};
    my @extra = grep { $_ ne q{CHR} && $_ ne q{BP} && $_ ne q{SNP} } @cols;
    my @out_cols = (qw(hit_order panel_index CHR BP SNP gene snp_gene gene_source), @extra);
    my %values;
    @values{@cols} = @row;
    @values{qw(hit_order panel_index CHR BP SNP gene snp_gene gene_source)} = (
      1, 1, $row[$idx{CHR}], $row[$idx{BP}], $target, $gene,
      $target . q{:} . (length($gene) ? $gene : q{NA}),
      (length($gene) ? q{USER} : q{NA}),
    );
    my $csv = sub {
      my ($value) = @_;
      $value = q{} unless defined $value;
      $value =~ s/"/""/g;
      return qq{"$value"} if $value =~ /[",\r\n]/;
      return $value;
    };
    open my $out, q{>}, $output or die "Cannot write $output: $!\n";
    print {$out} join(q{,}, map { $csv->($_) } @out_cols), "\n";
    print {$out} join(q{,}, map { $csv->($values{$_}) } @out_cols), "\n";
    close $out or die "Cannot close $output: $!\n";
  ' "${DATA_GZ}" "${SINGLE_SNP_TOP_HITS_CSV_OUT}" "${TARGET_SNP}" "${TARGET_SNP_GENES:-}"
  [[ -s "${SINGLE_SNP_TOP_HITS_CSV_OUT}" ]] || { echo "ERROR: Failed to generate ${SINGLE_SNP_TOP_HITS_CSV_OUT}" >&2; exit 1; }
  echo "[prep] Generated target-SNP metadata CSV from the compact locus: ${SINGLE_SNP_TOP_HITS_CSV_OUT}"
fi

REMOTE_DATA_BASENAME="${REMOTE_DATA_BASENAME:-$(basename "${DATA_GZ}")}"

if [[ "${TARGET_CHR}" == "NA" || "${TARGET_BP}" == "NA" || -z "${TARGET_CHR}" || -z "${TARGET_BP}" ]]; then
  locus_out="$(
    perl -MIO::Uncompress::Gunzip=gunzip,\$GunzipError -e '
      use strict;
      use warnings;
      my ($path, $target) = @ARGV;
      my $fh = IO::Uncompress::Gunzip->new($path)
        or die "Cannot open $path: $GunzipError\n";
      my $header = <$fh>;
      while (my $line = <$fh>) {
        chomp $line;
        my @f = split /\t/, $line;
        next unless @f >= 5;
        next unless defined $f[4] && $f[4] eq $target;
        print $f[0], "\t", $f[1], "\n";
        exit 0;
      }
      exit 1;
    ' "${DATA_GZ}" "${TARGET_SNP}" 2>/dev/null || true
  )"
  if [[ -n "${locus_out}" ]]; then
    TARGET_CHR="$(printf '%s\n' "${locus_out}" | awk -F '\t' 'NR==1{print $1}')"
    TARGET_BP="$(printf '%s\n' "${locus_out}" | awk -F '\t' 'NR==1{print $2}')"
  fi
fi

if [[ -z "${OUTPUT_HTML_BASENAME}" ]]; then
  OUTPUT_HTML_BASENAME="${PROJECT_TAG}_SAS_single_snp_with_gtf_${SAFE_TARGET_SNP}_chr${TARGET_CHR}_bp${TARGET_BP}.html"
fi
OUTPUT_DONE_BASENAME="${OUTPUT_HTML_BASENAME}.complete.tsv"
HTML_OUT="${WORKDIR}/${OUTPUT_HTML_BASENAME}"
PNG_OUT="${WORKDIR}/${OUTPUT_HTML_BASENAME%.html}.png"
RAW_HTML_OUT="${WORKDIR}/${OUTPUT_HTML_BASENAME%.html}.sasraw.html"

if [[ -z "${TARGET_CHR}" || -z "${TARGET_BP}" || "${TARGET_CHR}" == "NA" || "${TARGET_BP}" == "NA" ]]; then
  echo "ERROR: Could not resolve target chr/bp for ${TARGET_SNP} from ${DATA_GZ}." >&2
  exit 1
fi

read -r REGION_START REGION_END < <(
  perl -I"${DEPS_DIR}" -MChromosomeBounds=locus_window \
    -e 'print join(q{ }, locus_window($ARGV[0], $ARGV[1], 0+$ARGV[2], 0+$ARGV[3])), "\n"' \
    "${REFERENCE_BUILD}" "${TARGET_CHR}" "${TARGET_BP}" "${LOCAL_WINDOW_BP}"
)

GTF_SOURCE_CACHE_TAG="$(perl -MDigest::MD5=md5_hex -e 'print substr(md5_hex($ARGV[0]), 0, 12)' "${REFERENCE_BUILD}|${GTF_GZ_URL}")"
single_gtf_cache_base="${LOCAL_GTF_REUSE_CACHE_DIR}/single_snp_gtf_${REFERENCE_BUILD}_src${GTF_SOURCE_CACHE_TAG}_${SAFE_TARGET_SNP}_chr${TARGET_CHR}_${REGION_START}_${REGION_END}_npc${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}"
if [[ -s "${single_gtf_cache_base}.tsv.gz" ]]; then
  LOCAL_GTF_SUBSET="${single_gtf_cache_base}.tsv"
  LOCAL_GTF_SUBSET_GZ="${single_gtf_cache_base}.tsv.gz"
  LOCAL_GTF_SUBSET_CACHE_MANAGED=1
  echo "[prep] Reusing cached local GTF subset for ${TARGET_SNP}: ${LOCAL_GTF_SUBSET_GZ}"
else
  shared_gtf_path="$(dirname "${DATA_GZ}")/gnuplot_locus_${SAFE_TARGET_SNP}_window_${SAFE_LOCAL_WINDOW_BP}_npc${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}.gtf.tsv"
  if [[ -s "${shared_gtf_path}" ]]; then
    echo "[prep] Reusing the gnuplot target/window GTF subset for SAS ODA: ${shared_gtf_path}"
    gzip -c "${shared_gtf_path}" > "${single_gtf_cache_base}.tsv.gz"
  else
    echo "[prep] Building local GTF subset for ${TARGET_SNP} at chr${TARGET_CHR}:${REGION_START}-${REGION_END}..."
    gtf_helper_out="$(
      perl "${GTF_SUBSET_HELPER}" \
        --gtf-url "${GTF_GZ_URL}" \
        --cache-dir "${GTF_CACHE_DIR}" \
        --output "${single_gtf_cache_base}.tsv" \
        --region "${TARGET_CHR}:${REGION_START}:${REGION_END}" \
        $( [[ "${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" == "1" ]] && printf '%s' "--include-non-protein-coding" || printf '%s' "--no-include-non-protein-coding" )
    )"
    if [[ ! -s "${single_gtf_cache_base}.tsv" ]]; then
      echo "ERROR: Failed to build local GTF subset for ${TARGET_SNP}." >&2
      printf '%s\n' "${gtf_helper_out}" >&2
      exit 1
    fi
    gzip -c "${single_gtf_cache_base}.tsv" > "${single_gtf_cache_base}.tsv.gz"
  fi
  LOCAL_GTF_SUBSET="${single_gtf_cache_base}.tsv"
  LOCAL_GTF_SUBSET_GZ="${single_gtf_cache_base}.tsv.gz"
  LOCAL_GTF_SUBSET_CACHE_MANAGED=1
fi
if [[ ! -s "${LOCAL_GTF_SUBSET_GZ}" ]]; then
  echo "ERROR: Failed to gzip local GTF subset for ${TARGET_SNP}." >&2
  exit 1
fi
REMOTE_GTF_BASENAME="$(basename "${LOCAL_GTF_SUBSET_GZ}")"

schema_import_extra_args=()
if [[ -n "${GTF_LD_R2_CACHE}" ]]; then
  schema_import_extra_args+=(--extra-numeric-cols LD_R2)
fi
perl "${SCHEMA_INCLUDE_HELPER}" \
  --config "${SCHEMA_CONFIG_JSON}" \
  --input-file "${DATA_GZ}" \
  --dataset "${GWAS_DATASET}" \
  --source-type gzip \
  --remote-basename "${REMOTE_DATA_BASENAME}" \
  "${schema_import_extra_args[@]}" > "${IMPORT_BLOCK_RENDERED}"

perl "${GTF_IMPORT_INCLUDE_HELPER}" \
  --dataset "${GTF_LOCAL_DSD}" \
  --remote-basename "${REMOTE_GTF_BASENAME}" > "${GTF_IMPORT_BLOCK_RENDERED}"

perl "${RENDER_SAS_HELPER}" \
  --template "${RUN_SAS_TEMPLATE}" \
  --output "${RUN_SAS_RENDERED}" \
  --replace "TARGET_SNP=${TARGET_SNP}" \
  --replace "LOCAL_WINDOW_BP=${LOCAL_WINDOW_BP}" \
  --replace "REFERENCE_CHROMOSOME_LENGTHS=${REFERENCE_CHROMOSOME_LENGTHS}" \
  --replace "GTF_LABEL_SNPS=${GTF_LABEL_SNPS}" \
  --replace "GTF_LABEL_TEXT_ROTATE_ANGLE=${GTF_LABEL_TEXT_ROTATE_ANGLE}" \
  --replace "GTF_LABEL_POSITIONS=${GTF_LABEL_POSITIONS}" \
  --replace "GTF_LABEL_FONT_SIZE=${GTF_LABEL_FONT_SIZE}" \
  --replace "GTF_LABEL_LAYOUT=${GTF_LABEL_LAYOUT}" \
  --replace "GTF_LABEL_HEADROOM_FRAC=${GTF_LABEL_HEADROOM_FRAC}" \
  --replace "GTF_LABEL_CENTER_OFFSET=${GTF_LABEL_CENTER_OFFSET}" \
  --replace "GTF_LD_REFERENCE_SNP=${GTF_LD_REFERENCE_SNP}" \
  --replace "GTF_LD_SNPS=${GTF_LD_SNPS}" \
  --replace "GTF_LD_DISPLAY_MODE=${GTF_LD_DISPLAY_MODE}" \
  --replace "GTF_LD_R2_VALUES=${GTF_LD_R2_VALUES//,/ }" \
  --replace "GTF_LD_HEATMAP_COLORS=${GTF_LD_HEATMAP_COLORS}" \
  --replace "GTF_LD_HEATMAP_LEGEND_TITLE=${GTF_LD_HEATMAP_LEGEND_TITLE}" \
  --replace "OUTPUT_HTML=${OUTPUT_HTML_BASENAME}" \
  --replace "OUTPUT_DONE=${OUTPUT_DONE_BASENAME}" \
  --replace "GWAS_DATASET=${GWAS_DATASET}" \
  --replace "TARGET_HIT_DATASET=${TARGET_HIT_DATASET}" \
  --replace "TARGET_LOCAL_DATASET=${TARGET_LOCAL_DATASET}" \
  --replace "GTF_DSD=${GTF_DSD}" \
  --replace "FM_LIBPATH=${FM_LIBPATH}" \
  --replace "GTF_LOCAL_DSD=${GTF_LOCAL_DSD}" \
  --replace "GTF_GZ_URL=${GTF_GZ_URL}" \
  --replace "GTF_ASSOC_PVARS=${GTF_ASSOC_PVARS}" \
  --replace "GTF_ZSCORE_VARS=${GTF_ZSCORE_VARS}" \
  --replace "GTF_LABELS=${GTF_LABELS}" \
  --replace "GTF_DIST2SNP=${GTF_DIST2SNP}" \
  --replace "GTF_DESIGN_WIDTH=${GTF_DESIGN_WIDTH}" \
  --replace "GTF_DESIGN_HEIGHT=${GTF_DESIGN_HEIGHT}" \
  --replace "GTF_IMAGE_DPI=${GTF_IMAGE_DPI}" \
  --replace "GTF_DIST2SEP_GENES=${GTF_DIST2SEP_GENES}" \
  --replace "GTF_SHIFT_TEXT_YVAL=${GTF_SHIFT_TEXT_YVAL}" \
  --replace "GTF_PCT4NEG_Y=${GTF_PCT4NEG_Y}" \
  --replace "GTF_ADJVAL4HEADER=${GTF_ADJVAL4HEADER}" \
  --replace "GTF_YAXIS_LABEL=${GTF_YAXIS_LABEL}" \
  --replace "GTF_COLORBAR_LABEL=${GTF_COLORBAR_LABEL}" \
  --replace "GTF_YOFFSET4TEXTLABELS=${GTF_YOFFSET4TEXTLABELS}" \
  --replace "GTF_INCLUDE_NON_PROTEIN_CODING=${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" \
  --replace-file "WIDE_IMPORT_BLOCK=${IMPORT_BLOCK_RENDERED}" \
  --replace-file "GTF_IMPORT_BLOCK=${GTF_IMPORT_BLOCK_RENDERED}"

if [[ "${SINGLE_SNP_PREP_ONLY}" == "1" ]]; then
  echo "[prep-only] Single-SNP SAS ODA inputs are ready; upload, submit, download, and remote cleanup were skipped."
  echo "[prep-only] GWAS locus: ${DATA_GZ}"
  echo "[prep-only] GTF subset: ${LOCAL_GTF_SUBSET_GZ}"
  [[ -n "${SINGLE_SNP_TOP_HITS_CSV_BASENAME}" ]] && echo "[prep-only] Target CSV: ${WORKDIR}/${SINGLE_SNP_TOP_HITS_CSV_BASENAME}"
  exit 0
fi

rm -f "${HTML_OUT}"

upload_support_args=(--upload-file "${LOCAL_GTF_SUBSET_GZ}" --upload-file "${DATA_GZ}")
if [[ "${SINGLE_SNP_REUSE_SHARED_MACROS}" == "1" ]]; then
  echo "[1/6] Reusing shared SAS macros verified by an earlier locus; uploading only this SNP's GWAS and GTF subsets."
else
  upload_support_args=(--upload-file "${RANK4GRPS_MACRO_SAS}" "${upload_support_args[@]}")
  upload_support_args=(--upload-file "${GTF_LABEL_SAS_PLANNER}" "${upload_support_args[@]}")
  upload_support_args=(--upload-file "${PATCHED_LATTICE_MACRO_SAS}" "${upload_support_args[@]}")
  if [[ -f "${MAP_GRP_ASSOC_MACRO_SAS}" ]]; then
    upload_support_args=(--upload-file "${MAP_GRP_ASSOC_MACRO_SAS}" "${upload_support_args[@]}")
  fi
  if [[ -f "${MULT_GSCATTER_GENE_MACRO_SAS}" ]]; then
    upload_support_args=(--upload-file "${MULT_GSCATTER_GENE_MACRO_SAS}" "${upload_support_args[@]}")
  fi
  if [[ -f "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}" ]]; then
    upload_support_args=(--upload-file "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}" "${upload_support_args[@]}")
  fi
  if [[ -f "${SNP_LOCAL_MACRO_SAS}" ]]; then
    echo "[1/6] Uploading SNP_Local_Manhattan_With_GTF macro and support files..."
    upload_support_args=(--upload-file "${SNP_LOCAL_MACRO_SAS}" "${upload_support_args[@]}")
  else
    echo "[1/6] Local SNP_Local_Manhattan_With_GTF macro not found; relying on the SAS ODA built-in macro." >&2
    echo "[1/6] Uploading support files..."
  fi
fi
oda_upload_many \
  "upload_single_snp_with_gtf_support_${stamp}" \
  "${upload_support_args[@]}" \
  --skip-upload-if-same \
  --delete-file "${OUTPUT_HTML_BASENAME}" \
  --delete-file "${OUTPUT_DONE_BASENAME}"
echo "[1b/6] Bulk upload helper verified remote sizes for the complete upload manifest in the same SASPy connection."
echo "[1c/6] Removed any previous remote HTML with the same basename before SAS submit."

echo "[5/6] Running SAS single-SNP local Manhattan gene-track plot..."
SINGLE_SNP_GTF_SUBMIT_MAX_ATTEMPTS="${SINGLE_SNP_GTF_SUBMIT_MAX_ATTEMPTS:-2}"
SINGLE_SNP_GTF_SUBMIT_RETRY_SLEEP_SECONDS="${SINGLE_SNP_GTF_SUBMIT_RETRY_SLEEP_SECONDS:-10}"
single_snp_submit_attempt=1
while :; do
  rm -f "${RUN_LOG_FILE}"
  single_snp_submit_rc=0
  if run_single_snp_submit; then
    single_snp_submit_rc=0
  else
    single_snp_submit_rc=$?
    echo "[5b/6] Single-SNP GTF SAS submit attempt ${single_snp_submit_attempt} exited with status ${single_snp_submit_rc}."
  fi
  if sas_oda_report_space_exhaustion "${RUN_LOG_FILE}" "single-SNP local-GTF submit attempt ${single_snp_submit_attempt}"; then
    exit "${SAS_ODA_SPACE_EXHAUSTION_EXIT_CODE:-73}"
  fi
  if sas_oda_report_remote_termination "${RUN_LOG_FILE}" "${RUN_LOG_DIR}/output.run.status.json" "single-SNP local-GTF submit attempt ${single_snp_submit_attempt}" "${single_snp_submit_rc}"; then
    exit "${SAS_ODA_REMOTE_TERMINATION_EXIT_CODE:-74}"
  fi
  if [[ "${single_snp_submit_rc}" -eq 0 ]] && ! single_snp_submit_needs_retry; then
    break
  fi
  if [[ "${single_snp_submit_rc}" -ne 0 ]] \
      && ! run_log_has_fatal_sas_compile_error \
      && remote_home_file_exists "${OUTPUT_DONE_BASENAME}"; then
    echo "[recover] The SAS helper exited with status ${single_snp_submit_rc}, but the current run wrote its completion marker ${OUTPUT_DONE_BASENAME}. Continuing with download and local recovery."
    break
  fi
  if [[ "${single_snp_submit_rc}" -ne 0 ]] && run_log_has_fatal_sas_compile_error; then
    echo "ERROR: SAS reported a compile or unresolved-macro failure; ignoring ${OUTPUT_DONE_BASENAME} because it does not prove that a figure was rendered." >&2
  fi
  if [[ "${single_snp_submit_rc}" -ne 0 ]] && run_log_reports_missing_target_snp; then
    if [[ -n "${local_target_row}" ]]; then
      echo "[retry] SAS reported ${TARGET_SNP} missing from the uploaded GWAS subset, but the local subset still contains the target row. Re-uploading ${REMOTE_DATA_BASENAME} before the next retry..."
      delete_partial_remote_home_file "${REMOTE_DATA_BASENAME}"
      run_oda_helper --upload-file "${DATA_GZ}" --output-prefix "reupload_single_snp_missing_target_${stamp}_try${single_snp_submit_attempt}" || true
    else
      echo "ERROR: SAS reported ${TARGET_SNP} missing and the local subset also does not contain that target row: ${DATA_GZ}" >&2
      exit 1
    fi
  fi
  if [[ "${single_snp_submit_attempt}" -ge "${SINGLE_SNP_GTF_SUBMIT_MAX_ATTEMPTS}" ]]; then
    if [[ "${single_snp_submit_rc}" -ne 0 ]]; then
      echo "ERROR: Single-SNP GTF SAS submit failed with status ${single_snp_submit_rc} after ${single_snp_submit_attempt} attempt(s)." >&2
    else
      echo "ERROR: Single-SNP GTF SAS submit log still looks incomplete after ${single_snp_submit_attempt} attempts: ${RUN_LOG_FILE}" >&2
    fi
    exit 1
  fi
  if [[ "${single_snp_submit_rc}" -ne 0 ]]; then
    echo "[5b/6] Single-SNP GTF SAS submit attempt ${single_snp_submit_attempt} failed or timed out; retrying attempt $((single_snp_submit_attempt + 1))/${SINGLE_SNP_GTF_SUBMIT_MAX_ATTEMPTS} after ${SINGLE_SNP_GTF_SUBMIT_RETRY_SLEEP_SECONDS}s..."
  else
    echo "[5b/6] Single-SNP GTF SAS submit attempt ${single_snp_submit_attempt} looked incomplete; retrying attempt $((single_snp_submit_attempt + 1))/${SINGLE_SNP_GTF_SUBMIT_MAX_ATTEMPTS} after ${SINGLE_SNP_GTF_SUBMIT_RETRY_SLEEP_SECONDS}s..."
  fi
  sleep "${SINGLE_SNP_GTF_SUBMIT_RETRY_SLEEP_SECONDS}"
  single_snp_submit_attempt=$((single_snp_submit_attempt + 1))
done

echo "[6/6] Downloading HTML result..."
rm -f "${HTML_OUT}" "${RAW_HTML_OUT}" "${PNG_OUT}"
remote_png_path="$(
  perl "${DEPS_DIR}/extract_sas_figure_path.pl" "${RUN_LOG_FILE}" 2>/dev/null || true
)"
download_manifest=(
  --download-file "~/${OUTPUT_HTML_BASENAME}"
  --download-local-path "${RAW_HTML_OUT}"
)
if [[ -n "${remote_png_path}" ]]; then
  download_manifest+=(--download-file "${remote_png_path}" --download-local-path "${PNG_OUT}")
fi
echo "[6/6] Downloading $(( ${#download_manifest[@]} / 4 )) result file(s) in one SASPy connection..."
oda_download_many \
  "download_single_snp_with_gtf_results_${stamp}" \
  "${download_manifest[@]}" || true

if [[ ! -s "${RAW_HTML_OUT}" ]]; then
  fallback_raw_html="$(
    find "${RUN_LOG_DIR}" -maxdepth 1 -type f -name 'sas_res_*.html' 2>/dev/null | head -n 1
  )"
  if [[ -n "${fallback_raw_html}" && -s "${fallback_raw_html}" ]]; then
    cp "${fallback_raw_html}" "${RAW_HTML_OUT}"
    echo "[recover] Reused local raw SAS HTML sidecar because the remote HTML download was unavailable: ${RAW_HTML_OUT}"
  fi
fi

if [[ ! -s "${RAW_HTML_OUT}" ]]; then
  echo "ERROR: Expected downloaded HTML was not created or is empty: ${RAW_HTML_OUT}" >&2
  exit 1
fi
if ! grep -Eiq '<(img|svg)([[:space:]>])' "${RAW_HTML_OUT}"; then
  echo "ERROR: Downloaded SAS HTML has no rendered img/svg figure and will not be accepted: ${RAW_HTML_OUT}" >&2
  exit 1
fi

build_completed_html_from_single_snp_assets_if_available \
  "${RAW_HTML_OUT}" \
  "${PNG_OUT}" \
  "${HTML_OUT}" \
    "${LOCAL_GTF_HTML_TITLE}: ${TARGET_SNP}" \
  "Local GTF plot for ${TARGET_SNP}" || true

if [[ ! -s "${HTML_OUT}" ]]; then
  cp "${RAW_HTML_OUT}" "${HTML_OUT}"
fi
rm -f "${RAW_HTML_OUT}"

echo "Verified HTML: ${HTML_OUT} ($(wc -c < "${HTML_OUT}") bytes)"
if [[ -s "${PNG_OUT}" ]]; then
  echo "Verified PNG: ${PNG_OUT} ($(wc -c < "${PNG_OUT}") bytes)"
fi
if [[ -n "${LOCAL_WIDE_MANIFEST}" && -s "${LOCAL_WIDE_MANIFEST}" ]]; then
  echo "Local subset manifest: ${LOCAL_WIDE_MANIFEST}"
fi
if [[ "${LOCAL_WIDE_AUTOGEN}" == "1" ]]; then
  echo "Auto-generated local wide subset: ${DATA_GZ}"
fi

if [[ "${CLEAN_ODA_INPUT}" == "1" ]]; then
  echo "[cleanup] Queueing uploaded GWAS and local GTF subsets for SAS ODA cleanup..."
  queue_oda_delete "${REMOTE_DATA_BASENAME}"
  queue_oda_delete "${REMOTE_GTF_BASENAME}"
else
  echo "[cleanup] Keeping uploaded GWAS and local GTF subsets because CLEAN_ODA_INPUT=${CLEAN_ODA_INPUT}."
fi

cleanup_remote_generated_outputs

if [[ "${CLEAN_ODA_MACROS}" == "1" ]]; then
  echo "[cleanup] Queueing uploaded SAS helper files for SAS ODA cleanup..."
  queue_oda_delete "$(basename "${PATCHED_LATTICE_MACRO_SAS}")"
  queue_oda_delete "$(basename "${RANK4GRPS_MACRO_SAS}")"
  queue_oda_delete "$(basename "${GTF_LABEL_SAS_PLANNER}")"
  queue_oda_delete "${RENDERED_SAS_BASENAME}"
  if [[ -f "${MAP_GRP_ASSOC_MACRO_SAS}" ]]; then
    queue_oda_delete "$(basename "${MAP_GRP_ASSOC_MACRO_SAS}")"
  fi
  if [[ -f "${MULT_GSCATTER_GENE_MACRO_SAS}" ]]; then
    queue_oda_delete "$(basename "${MULT_GSCATTER_GENE_MACRO_SAS}")"
  fi
  if [[ -f "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}" ]]; then
    queue_oda_delete "$(basename "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}")"
  fi
  if [[ -f "${SNP_LOCAL_MACRO_SAS}" ]]; then
    queue_oda_delete "$(basename "${SNP_LOCAL_MACRO_SAS}")"
  fi
else
  echo "[cleanup] Keeping uploaded SAS helper files because CLEAN_ODA_MACROS=${CLEAN_ODA_MACROS}."
fi

flush_oda_delete_manifest

echo "Done."
echo "Downloaded HTML: ${HTML_OUT}"

if [[ "${OPEN_RESULT}" == "1" ]]; then
  open_html_result "${HTML_OUT}" || true
else
  echo "Not opening result because OPEN_RESULT=${OPEN_RESULT}."
fi

if [[ -s "${PNG_OUT}" ]]; then
  if ! perl "${DEPS_DIR}/cleanup_successful_oda_artifacts.pl" \
    --workdir "${WORKDIR}" \
    --run-dir "${RUN_LOG_DIR}" \
    --require-output "${PNG_OUT}" \
    --require-output "${HTML_OUT}" \
    --related-dir "${WORKDIR}/upload_single_snp_with_gtf_support_${stamp}"; then
    echo "WARN: Completed plot is available, but local SAS ODA helper-folder cleanup failed." >&2
  fi
fi
