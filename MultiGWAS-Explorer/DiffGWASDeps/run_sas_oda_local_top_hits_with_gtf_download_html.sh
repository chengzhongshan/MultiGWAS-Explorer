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
CALLER_LOCAL_GTF_WINDOW_BP="${LOCAL_GTF_WINDOW_BP-__UNSET__}"
CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES-__UNSET__}"
if [[ -n "${RUNNER_CONFIG_JSON}" ]]; then
  eval "$("perl" "${DEPS_DIR}/emit_diff_gwas_runner_env.pl" --config "${RUNNER_CONFIG_JSON}")"
fi
if [[ "${CALLER_LOCAL_GTF_WINDOW_BP}" != "__UNSET__" ]]; then
  LOCAL_GTF_WINDOW_BP="${CALLER_LOCAL_GTF_WINDOW_BP}"
fi
if [[ "${CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" != "__UNSET__" ]]; then
  LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${CALLER_LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}"
fi
PROJECT_TAG="${PROJECT_TAG:-PGC_SCZ}"
LOCAL_GTF_HTML_TITLE="${LOCAL_GTF_HTML_TITLE:-${LOCAL_HTML_TITLE:-${PROJECT_TAG} Local Top Hits Manhattan and GTF Plot}}"
DEFAULT_DATA_GZ="/mnt/e/LongCOVID_HGI_GWAS/PGC_Large_GWASs/PGC_SCZ_Sex_Stratified_GWASs/PGC_SCZ_female_vs_male_diff_effects.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz"
DATA_GZ="${DATA_GZ:-${DEFAULT_DATA_GZ}}"
DEFAULT_REMOTE_DATA_BASENAME="PGC_SCZ_female_vs_male_diff_effects.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz"
REMOTE_DATA_BASENAME="${REMOTE_DATA_BASENAME:-$(basename "${DATA_GZ}")}"
SCHEMA_CONFIG_JSON="${SCHEMA_CONFIG_JSON:-${EXTRACTOR_CONFIG_JSON:-${WORKDIR}/configs/preset_pgc_scz_sex_diff.json}}"
SCHEMA_INCLUDE_HELPER="${SCHEMA_INCLUDE_HELPER:-${DEPS_DIR}/generate_sas_wide_import_include.pl}"
GTF_IMPORT_INCLUDE_HELPER="${GTF_IMPORT_INCLUDE_HELPER:-${DEPS_DIR}/generate_sas_gtf_import_include.pl}"
GTF_SUBSET_HELPER="${GTF_SUBSET_HELPER:-${DEPS_DIR}/extract_gencode_gtf_subset.pl}"
SINGLE_SNP_WIDE_HELPER="${SINGLE_SNP_WIDE_HELPER:-${DEPS_DIR}/extract_single_snp_wide_diff_gwas.pl}"
RENDER_SAS_HELPER="${RENDER_SAS_HELPER:-${DEPS_DIR}/render_sas_template.pl}"
LOCAL_SAS_DEBUG_EMITTER="${LOCAL_SAS_DEBUG_EMITTER:-${DEPS_DIR}/emit_local_sas_debug_script.pl}"
LOCAL_TOP_HITS_CSV_HELPER="${LOCAL_TOP_HITS_CSV_HELPER:-${DEPS_DIR}/generate_requested_top_hits_csv.pl}"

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
TOP_HIT_LD_QUERY_FAILURE_ACTION="${TOP_HIT_LD_QUERY_FAILURE_ACTION:-DISTANCE}"
TOP_HIT_LD_CACHE_TSV="${TOP_HIT_LD_CACHE_TSV:-}"
TOP_HIT_LD_CACHE_MIN_R2="${TOP_HIT_LD_CACHE_MIN_R2:-0.2}"
TOP_HIT_LD_CACHE_MISS_ACTION="${TOP_HIT_LD_CACHE_MISS_ACTION:-WEB}"
TOP_HIT_LD_LEADS_TSV="${TOP_HIT_LD_LEADS_TSV:-}"
TOP_HIT_MAF_THRESHOLD="${TOP_HIT_MAF_THRESHOLD:-0}"
TOP_HIT_GNOMAD_FREQ_FILE="${TOP_HIT_GNOMAD_FREQ_FILE:-}"
TOP_HIT_GNOMAD_POP_MAP="${TOP_HIT_GNOMAD_POP_MAP:-}"
LOCAL_WINDOW_BP="${LOCAL_WINDOW_BP:-1e7}"
LOCAL_GTF_WINDOW_BP="${LOCAL_GTF_WINDOW_BP:-2.5e5}"
if ! perl -e 'my $v = shift // q{}; exit(($v =~ /^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i && $v > 0) ? 0 : 1)' "${LOCAL_GTF_WINDOW_BP}"; then
  echo "ERROR: LOCAL_GTF_WINDOW_BP must be a positive number of base pairs: ${LOCAL_GTF_WINDOW_BP}" >&2
  exit 2
fi
echo "[window] local GTF half-window: ${LOCAL_GTF_WINDOW_BP} bp on each side."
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
    DEFAULT_GTF_LOCAL_DSD="gtf_hg38"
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
SNP_LOCAL_MACRO_SAS="${SNP_LOCAL_MACRO_SAS:-${DEPS_DIR}/SNP_Local_Manhattan_With_GTF.sas}"
PATCHED_LATTICE_MACRO_SAS="${PATCHED_LATTICE_MACRO_SAS:-${DEPS_DIR}/Lattice_gscatter_over_bed_track.sas}"
MAP_GRP_ASSOC_MACRO_SAS="${MAP_GRP_ASSOC_MACRO_SAS:-${DEPS_DIR}/map_grp_assoc2gene4covidsexgwas.sas}"
MULT_GSCATTER_GENE_MACRO_SAS="${MULT_GSCATTER_GENE_MACRO_SAS:-${DEPS_DIR}/Multgscatter_with_gene_exons.sas}"
ADJ_CLOSE_GENE_GRP_MACRO_SAS="${ADJ_CLOSE_GENE_GRP_MACRO_SAS:-${DEPS_DIR}/adj_grpnum4close_gene_bed_regs.sas}"
TOP_HIT_DIST_MACRO_SAS="${TOP_HIT_DIST_MACRO_SAS:-${DEPS_DIR}/get_top_signal_within_dist.sas}"
TOP_HIT_LD_MACRO_SAS="${TOP_HIT_LD_MACRO_SAS:-${DEPS_DIR}/get_top_signal_with_ld.sas}"
HAPLOREG_LD_QUERY_MACRO_SAS="${HAPLOREG_LD_QUERY_MACRO_SAS:-${DEPS_DIR}/QueryLD_SNPs_at_Haploreg4.sas}"
GTF_CACHE_DIR="${GTF_CACHE_DIR:-${WORKDIR}/cache/gtf}"
LOCAL_GTF_REUSE_CACHE_DIR="${LOCAL_GTF_REUSE_CACHE_DIR:-${WORKDIR}/cache/local_gtf_reuse}"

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

if [[ -n "${SOURCE_LONG_GZ:-}" ]]; then
  SOURCE_LONG_GZ="$(resolve_existing_tabix_source "${SOURCE_LONG_GZ}")"
  if fresh_tabix_index_exists "${SOURCE_LONG_GZ}"; then
    echo "[prep] Using indexed long GWAS source for local-GTF extraction: ${SOURCE_LONG_GZ}"
  fi
fi
if [[ -z "${GTF_ASSOC_PVARS:-}" || -z "${GTF_ZSCORE_VARS:-}" || -z "${GTF_LABELS:-}" ]]; then
  case "${TOP_HIT_FOCUS_PVAR}" in
    ASN_*)
      DEFAULT_GTF_ASSOC_PVARS="ASN_FEMALE_P ASN_MALE_P ASN_DIFF_P"
      DEFAULT_GTF_ZSCORE_VARS="ASN_FEMALE_Z ASN_MALE_Z ASN_DIFF_Z"
      DEFAULT_GTF_LABELS="Asian_Female Asian_Male Asian_Diff"
      ;;
    EUR_*)
      DEFAULT_GTF_ASSOC_PVARS="EUR_FEMALE_P EUR_MALE_P EUR_DIFF_P"
      DEFAULT_GTF_ZSCORE_VARS="EUR_FEMALE_Z EUR_MALE_Z EUR_DIFF_Z"
      DEFAULT_GTF_LABELS="European_Female European_Male European_Diff"
      ;;
    *)
      DEFAULT_GTF_ASSOC_PVARS="ALL_FEMALE_P ALL_MALE_P ALL_DIFF_P"
      DEFAULT_GTF_ZSCORE_VARS="ALL_FEMALE_Z ALL_MALE_Z ALL_DIFF_Z"
      DEFAULT_GTF_LABELS="All_Female All_Male All_Diff"
      ;;
  esac
fi
GTF_ASSOC_PVARS="${GTF_ASSOC_PVARS:-${DEFAULT_GTF_ASSOC_PVARS}}"
GTF_ZSCORE_VARS="${GTF_ZSCORE_VARS:-${DEFAULT_GTF_ZSCORE_VARS}}"
GTF_LABELS="${GTF_LABELS:-${DEFAULT_GTF_LABELS}}"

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
# For local GTF plots, the requested local GTF window should define the actual
# displayed genomic half-window in the final figure.
GTF_DIST2SNP="${LOCAL_GTF_WINDOW_BP}"
GTF_DESIGN_WIDTH="${GTF_DESIGN_WIDTH:-950}"
GTF_IMAGE_DPI="${GTF_IMAGE_DPI:-150}"
count_shell_words() {
  local text="${1:-}"
  local count=0
  local token
  for token in ${text}; do
    count=$((count + 1))
  done
  printf '%s' "${count}"
}
GTF_SCATTER_TRACK_COUNT="$(count_shell_words "${GTF_ASSOC_PVARS}")"
if [[ -z "${GTF_SCATTER_TRACK_COUNT}" || "${GTF_SCATTER_TRACK_COUNT}" -le 0 ]]; then
  GTF_SCATTER_TRACK_COUNT=3
fi
if [[ -n "${GTF_DESIGN_HEIGHT:-}" ]]; then
  GTF_DESIGN_HEIGHT="${GTF_DESIGN_HEIGHT}"
else
  GTF_DESIGN_HEIGHT="$((700 + (45 * GTF_SCATTER_TRACK_COUNT)))"
  if (( GTF_DESIGN_HEIGHT < 1000 )); then
    GTF_DESIGN_HEIGHT=1000
  fi
  if (( GTF_DESIGN_HEIGHT > 1400 )); then
    GTF_DESIGN_HEIGHT=1400
  fi
fi
GTF_DIST2SEP_GENES="${GTF_DIST2SEP_GENES:-100000}"
GTF_SHIFT_TEXT_YVAL="${GTF_SHIFT_TEXT_YVAL:-0.2}"
# Give the bottom gene track a bit more vertical share by default so the
# manuscript local-GTF panels keep nearby genes readable without requiring
# per-run tuning.
GTF_PCT4NEG_Y="${GTF_PCT4NEG_Y:-1.4}"
GTF_ADJVAL4HEADER="${GTF_ADJVAL4HEADER:--0.6}"
GTF_YAXIS_OFFSET4MAX="${GTF_YAXIS_OFFSET4MAX:-}"
GTF_YOFFSET4TEXTLABELS="${GTF_YOFFSET4TEXTLABELS:-2.5}"
GTF_YOFFSET4MAX_DRAWMARKERSONTOP="${GTF_YOFFSET4MAX_DRAWMARKERSONTOP:-0.25}"
GTF_LABEL_SNPS="${GTF_LABEL_SNPS:-}"
GTF_LD_SNPS="${GTF_LD_SNPS:-}"
GTF_LD_MARKER_SYMBOL="${GTF_LD_MARKER_SYMBOL:-star}"
GTF_LD_MARKER_COLOR="${GTF_LD_MARKER_COLOR:-black}"
GTF_LD_DISPLAY_MODE="${GTF_LD_DISPLAY_MODE:-none}"
GTF_LD_R2_VALUES="${GTF_LD_R2_VALUES:-}"
GTF_LD_R2_CACHE="${GTF_LD_R2_CACHE:-${TOP_HIT_LD_CACHE_TSV:-}}"
GTF_LD_REFERENCE_SNP="${GTF_LD_REFERENCE_SNP:-${LOCAL_LD_REFERENCE_SNP:-}}"
GTF_LD_HEATMAP_COLORS="${GTF_LD_HEATMAP_COLORS:-CXF7FBFF CX6BAED6 CX54278F}"
GTF_LD_HEATMAP_LEGEND_TITLE="${GTF_LD_HEATMAP_LEGEND_TITLE:-LD r2 (EUR)}"

augment_data_gz_with_ld_r2_column() {
  [[ -s "${GTF_LD_R2_CACHE}" ]] || return 0
  [[ -s "${DATA_GZ}" ]] || return 0
  local out="${DATA_GZ%.gz}.with_ld_r2.tsv.gz"
  if [[ ! -s "${out}" || "${GTF_LD_R2_CACHE}" -nt "${out}" || "${DATA_GZ}" -nt "${out}" ]]; then
    echo "[prep] Adding numeric LD_R2 column to uploaded plotting data from ${GTF_LD_R2_CACHE}"
    perl "${DEPS_DIR}/augment_gwas_with_ld_r2.pl" --input "${DATA_GZ}" --ld-cache "${GTF_LD_R2_CACHE}" --reference-snp "${GTF_LD_REFERENCE_SNP:-}" --output "${out}" >/dev/null
  fi
  DATA_GZ="${out}"
  REMOTE_DATA_BASENAME="$(basename "${out}")"
}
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
GTF_LABEL_LAYOUT="${GTF_LABEL_LAYOUT:-auto}"
LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES="${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES:-0}"
LOCAL_GTF_MAX_HITS_PER_FIG="${LOCAL_GTF_MAX_HITS_PER_FIG:-${LOCAL_MAX_HITS_PER_FIG:-1}}"
LOCAL_MAX_HITS_PER_FIG="${LOCAL_GTF_MAX_HITS_PER_FIG}"
TOP_HIT_MAX_LOCI="${TOP_HIT_MAX_LOCI:-0}"
LOCAL_TOP_HITS_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME:-${PROJECT_TAG}_SAS_local_top_hits_manhattan_top_hits.csv}"
TOP_HIT_LD_AUDIT_BASENAME="${TOP_HIT_LD_AUDIT_BASENAME:-${LOCAL_TOP_HITS_CSV_BASENAME%.csv}_ld_audit.tsv}"
LOCAL_TOP_HITS_INPUT_CSV_BASENAME="${LOCAL_TOP_HITS_INPUT_CSV_BASENAME:-}"
if [[ -n "${TARGET_SNP_LIST}" && -z "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" ]]; then
  IFS=',' read -r -a _target_snp_csv_names <<< "${TARGET_SNP_LIST}"
  if [[ "${#_target_snp_csv_names[@]}" -eq 1 ]]; then
    _single_target_csv_tag="$(printf '%s' "${_target_snp_csv_names[0]}" | tr -c 'A-Za-z0-9._-' '_')"
  else
    _single_target_csv_tag="targets_$(printf '%s' "${TARGET_SNP_LIST}" | perl -MDigest::MD5=md5_hex -ne 'print substr(md5_hex($_),0,12)')"
  fi
  LOCAL_TOP_HITS_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME%.csv}_${_single_target_csv_tag}.csv"
  LOCAL_TOP_HITS_INPUT_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME}"
  echo "[prep] TARGET_SNP_LIST is set, so a target-specific local-top-hit CSV will be used: ${LOCAL_TOP_HITS_CSV_BASENAME}"
fi

RUN_SAS_TEMPLATE="${DEPS_DIR}/run_sas_oda_local_top_hits_with_gtf.sas"
SESSION_ID="${SESSION_ID:-mysession}"
USE_PERSISTENT_SESSION="${USE_PERSISTENT_SESSION:-0}"
CLEAN_ODA_INPUT="${CLEAN_ODA_INPUT:-1}"
CLEAN_ODA_OUTPUT="${CLEAN_ODA_OUTPUT:-1}"
SKIP_DATA_UPLOAD="${SKIP_DATA_UPLOAD:-0}"
KEEP_REMOTE_PLOT_DATA="${KEEP_REMOTE_PLOT_DATA:-0}"
OPEN_RESULT="${OPEN_RESULT:-1}"
OUTPUT_HTML_BASENAME="${OUTPUT_HTML_BASENAME:-${PROJECT_TAG}_SAS_local_top_hits_with_gtf.html}"
EMIT_LOCAL_SAS_DEBUG="${EMIT_LOCAL_SAS_DEBUG:-0}"
LOCAL_SAS_DEBUG_ONLY="${LOCAL_SAS_DEBUG_ONLY:-0}"
ASSUME_REMOTE_GTF_SUPPORT_READY="${ASSUME_REMOTE_GTF_SUPPORT_READY:-0}"
ASSUME_REMOTE_GTF_DYNAMIC_INPUTS_READY="${ASSUME_REMOTE_GTF_DYNAMIC_INPUTS_READY:-0}"

cd "${WORKDIR}"

ODA_HELPER_SCRIPT="${ODA_HELPER_SCRIPT:-${DEPS_DIR}/run_sas_codes_or_script_in_ODA.pl}"
if [[ ! -f "${ODA_HELPER_SCRIPT}" ]]; then
  ODA_HELPER_SCRIPT="${WORKDIR}/run_sas_codes_or_script_in_ODA.pl"
fi
if [[ -f "${ODA_HELPER_SCRIPT}" ]]; then
  ODA_PERL_BASE=(perl "${ODA_HELPER_SCRIPT}")
else
  ODA_PERL_BASE=(perl -S run_sas_codes_or_script_in_ODA.pl)
fi
# Default to one-shot SAS ODA submits/uploads because that path has proven
# much faster and more reliable than the local persistent-session relay for
# this pipeline. Users can still opt back into session reuse explicitly.
if [[ "${USE_PERSISTENT_SESSION}" == "1" ]]; then
  ODA_PERL=("${ODA_PERL_BASE[@]}" --persistent --session-id "${SESSION_ID}")
else
  ODA_PERL=("${ODA_PERL_BASE[@]}")
fi

stamp="$(date +%Y%m%d_%H%M%S)"
ODA_UPLOAD_ALIAS_DIR="${WORKDIR}/.oda_upload_aliases/${stamp}_$$"
HTML_OUT="${WORKDIR}/${OUTPUT_HTML_BASENAME}"
CSV_OUT="${WORKDIR}/${LOCAL_TOP_HITS_CSV_BASENAME}"
CANDIDATE_CSV_OUT="${WORKDIR}/cache/requested_top_hits/${LOCAL_TOP_HITS_CSV_BASENAME}"
LOCAL_TOP_HITS_CSV_PREGENERATED=0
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
RAW_HTML_OUT="${HTML_OUT%.html}.sasraw.html"
PNG_OUT="${HTML_OUT%.html}.png"
VERIFY_TOP_HITS_TSV=""
if [[ "${TOP_HIT_MODE:-differential}" == "common_association" ]]; then
  data_base="$(basename "${DATA_GZ}")"
  data_prefix="${data_base%.stdized.wide_beta_se_p_p_lt_0p05.meta_ivw.final.tsv.gz}"
  [[ "${data_prefix}" != "${data_base}" ]] || data_prefix="${data_base%.stdized.wide_beta_se_p_p_lt_0p05.final.tsv.gz}"
  VERIFY_TOP_HITS_TSV="$(dirname "${DATA_GZ}")/${data_prefix}.common_assoc_verify.tsv"
fi
RUN_SAS_RENDERED="${WORKDIR}/run_sas_oda_local_top_hits_with_gtf.${stamp}.sas"
LOCAL_DEBUG_SAS_RENDERED="${WORKDIR}/run_sas_local_debug_local_top_hits_with_gtf.${stamp}.sas"
IMPORT_BLOCK_RENDERED="${WORKDIR}/auto_wide_import_local_hits_with_gtf.${stamp}.sas"
GTF_IMPORT_BLOCK_RENDERED="${WORKDIR}/auto_gtf_import_local_hits_with_gtf.${stamp}.sas"
SAFE_PROJECT_TAG="$(printf '%s' "${PROJECT_TAG}" | tr -c 'A-Za-z0-9._-' '_')"
SAFE_LOCAL_GTF_WINDOW_BP="$(printf '%s' "${LOCAL_GTF_WINDOW_BP}" | tr -c 'A-Za-z0-9._-' '_')"
LOCAL_GTF_SUBSET="${WORKDIR}/local_gtf_subset_local_hits_${stamp}.tsv"
LOCAL_GTF_SUBSET_GZ="${LOCAL_GTF_SUBSET}.gz"
REMOTE_GTF_BASENAME="local_gtf_subset_${SAFE_PROJECT_TAG}_window_${SAFE_LOCAL_GTF_WINDOW_BP}_npc${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}.tsv.gz"
GET_GTF_MACRO_UPLOAD_DIR="${WORKDIR}/.autogen_get_gtf_macro_${stamp}"
GET_GTF_MACRO_BASENAME="get_genecode_gtf_data_local_top_hits.sas"
GET_GTF_MACRO_NAME="get_genecode_gtf_data"
GET_GTF_MACRO_UPLOAD="${GET_GTF_MACRO_UPLOAD_DIR}/${GET_GTF_MACRO_BASENAME}"
RUN_PREFIX="run_local_hits_with_gtf_${stamp}"
RUN_LOG_DIR="${WORKDIR}/${RUN_PREFIX}"
RUN_LOG_FILE="${RUN_LOG_DIR}/output.html.info.txt"
TARGET_SNP_AUG_DIR="${WORKDIR}/.target_snp_wide_aug_${stamp}"
TARGET_SNP_AUG_GZ="${WORKDIR}/target_snp_augmented_local_gtf_${stamp}.tsv.gz"
platform_is_linux=0
if [[ "$(uname -s)" == "Linux" ]]; then
  platform_is_linux=1
fi
if [[ -z "${GTF_SUBMIT_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" ]]; then
    GTF_SUBMIT_TIMEOUT_SECONDS=3600
  else
    GTF_SUBMIT_TIMEOUT_SECONDS=1200
  fi
fi
if [[ -z "${GTF_SUBMIT_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  GTF_SUBMIT_TIMEOUT_GRACE_SECONDS=30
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
if [[ -z "${ODA_PNG_DOWNLOAD_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" ]]; then
    ODA_PNG_DOWNLOAD_TIMEOUT_SECONDS=180
  else
    ODA_PNG_DOWNLOAD_TIMEOUT_SECONDS="${ODA_HELPER_TIMEOUT_SECONDS}"
  fi
fi
if [[ -z "${ODA_PNG_DOWNLOAD_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  ODA_PNG_DOWNLOAD_TIMEOUT_GRACE_SECONDS=20
fi
if [[ -z "${ODA_RESULT_DOWNLOAD_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" ]]; then
    ODA_RESULT_DOWNLOAD_TIMEOUT_SECONDS=180
  else
    ODA_RESULT_DOWNLOAD_TIMEOUT_SECONDS="${ODA_HELPER_TIMEOUT_SECONDS}"
  fi
fi
if [[ -z "${ODA_RESULT_DOWNLOAD_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  ODA_RESULT_DOWNLOAD_TIMEOUT_GRACE_SECONDS=20
fi
if [[ -z "${ODA_REMOTE_INFO_TIMEOUT_SECONDS:-}" ]]; then
  if [[ "${platform_is_linux}" == "1" ]]; then
    ODA_REMOTE_INFO_TIMEOUT_SECONDS=90
  else
    ODA_REMOTE_INFO_TIMEOUT_SECONDS="${ODA_HELPER_TIMEOUT_SECONDS}"
  fi
fi
if [[ -z "${ODA_REMOTE_INFO_TIMEOUT_GRACE_SECONDS:-}" ]]; then
  ODA_REMOTE_INFO_TIMEOUT_GRACE_SECONDS=15
fi
if [[ -z "${FORCE_DYNAMIC_GTF_SUPPORT_UPLOADS_ON_LINUX:-}" ]]; then
  FORCE_DYNAMIC_GTF_SUPPORT_UPLOADS_ON_LINUX=0
fi
INCLUDE_PREFLIGHT_STANDALONE_DEBUG="${INCLUDE_PREFLIGHT_STANDALONE_DEBUG:-0}"
INCLUDE_PREFLIGHT_REFRESH_REMOTE="${INCLUDE_PREFLIGHT_REFRESH_REMOTE:-0}"
BATCH_INCLUDE_PREFLIGHT_REFRESH_REMOTE="${BATCH_INCLUDE_PREFLIGHT_REFRESH_REMOTE:-0}"
BATCH1_INCLUDE_PREFLIGHT_REFRESH_REMOTE="${BATCH1_INCLUDE_PREFLIGHT_REFRESH_REMOTE:-0}"
BATCH_INCLUDE_PREFLIGHT_ENABLED="${BATCH_INCLUDE_PREFLIGHT_ENABLED:-0}"
BATCH1_INCLUDE_PREFLIGHT_ENABLED="${BATCH1_INCLUDE_PREFLIGHT_ENABLED:-0}"
KEEP_RENDERED_DEBUG_FILES="${KEEP_RENDERED_DEBUG_FILES:-0}"
export SAS_ODA_RUN_TIMEOUT_SECONDS="${SAS_ODA_RUN_TIMEOUT_SECONDS:-${GTF_SUBMIT_TIMEOUT_SECONDS}}"
export SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS="${SAS_ODA_RUN_TIMEOUT_GRACE_SECONDS:-${GTF_SUBMIT_TIMEOUT_GRACE_SECONDS}}"
export STANDALONE_INCLUDE_TARGET_DEBUG="${INCLUDE_PREFLIGHT_STANDALONE_DEBUG}"
export INCLUDE_PREFLIGHT_REFRESH_REMOTE="${INCLUDE_PREFLIGHT_REFRESH_REMOTE}"

mkdir -p "${GTF_CACHE_DIR}" "${LOCAL_GTF_REUSE_CACHE_DIR}"
echo "[prep] Shared full-GTF BGZF/tabix cache: ${GTF_CACHE_DIR}"

LOCAL_GTF_SUBSET_CACHE_MANAGED=0
TARGET_SNP_AUG_CACHE_MANAGED=0

cleanup_generated_artifacts() {
  if [[ "${KEEP_RENDERED_DEBUG_FILES}" != "1" ]]; then
    rm -f "${RUN_SAS_RENDERED}" "${IMPORT_BLOCK_RENDERED}" "${GTF_IMPORT_BLOCK_RENDERED}"
    if [[ "${LOCAL_GTF_SUBSET_CACHE_MANAGED}" != "1" ]]; then
      rm -f "${LOCAL_GTF_SUBSET}" "${LOCAL_GTF_SUBSET_GZ}"
    fi
    if [[ "${TARGET_SNP_AUG_CACHE_MANAGED}" != "1" ]]; then
      rm -f "${TARGET_SNP_AUG_GZ}"
    fi
    rm -rf "${GET_GTF_MACRO_UPLOAD_DIR}" "${ODA_UPLOAD_ALIAS_DIR}" "${TARGET_SNP_AUG_DIR}"
  else
    rm -rf "${ODA_UPLOAD_ALIAS_DIR}"
  fi
}

trap cleanup_generated_artifacts EXIT

echo "[helper] Include preflight standalone target debug: ${STANDALONE_INCLUDE_TARGET_DEBUG}"
echo "[helper] Include preflight remote refresh: ${INCLUDE_PREFLIGHT_REFRESH_REMOTE}"
echo "[helper] Batch-1 include preflight enabled: ${BATCH1_INCLUDE_PREFLIGHT_ENABLED}"
echo "[helper] Batch include preflight enabled: ${BATCH_INCLUDE_PREFLIGHT_ENABLED}"
echo "[helper] Batch-1 include preflight remote refresh: ${BATCH1_INCLUDE_PREFLIGHT_REFRESH_REMOTE}"
echo "[helper] Batch include preflight remote refresh: ${BATCH_INCLUDE_PREFLIGHT_REFRESH_REMOTE}"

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

oda_download_many_with_timeout() {
  local timeout_seconds="$1"
  local grace_seconds="$2"
  local output_prefix="$3"
  shift 3
  run_oda_helper_with_timeout "${timeout_seconds}" "${grace_seconds}" "$@" --output-prefix "${output_prefix}"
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
  oda_delete_many "cleanup_local_hits_with_gtf_manifest_${stamp}" "${delete_args[@]}" || true
  ODA_DELETE_MANIFEST=()
}

cleanup_remote_generated_outputs() {
  if [[ "${CLEAN_ODA_OUTPUT}" != "1" ]]; then
    echo "[cleanup] Keeping generated remote local-GTF outputs because CLEAN_ODA_OUTPUT=${CLEAN_ODA_OUTPUT}."
    return 0
  fi

  local remote_listing remote_name remote_png_base
  remote_listing="$(
    run_oda_helper \
      --dir4listing '~' \
      --output-prefix "list_local_hits_with_gtf_outputs_${stamp}" 2>&1 || true
  )"

  echo "[cleanup] Queueing generated remote local-GTF outputs for one SAS ODA cleanup manifest..."
  queue_oda_delete "${OUTPUT_HTML_BASENAME}"
  if [[ -n "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME:-}" && "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" == "${LOCAL_TOP_HITS_CSV_BASENAME}" ]]; then
    echo "[cleanup] Preserving remote requested top-hit CSV because it is also the active local-GTF input: ${LOCAL_TOP_HITS_CSV_BASENAME}"
  else
    queue_oda_delete "${LOCAL_TOP_HITS_CSV_BASENAME}"
  fi
  queue_oda_delete "${OUTPUT_HTML_BASENAME%.html}.prep.html"
  queue_oda_delete "${TOP_HIT_LD_AUDIT_BASENAME}"

  while IFS= read -r remote_name; do
    [[ -z "${remote_name}" ]] && continue
    if [[ "${remote_name}" =~ ^${OUTPUT_HTML_BASENAME%.html}_part[0-9]+\.html$ ]]; then
      queue_oda_delete "${remote_name}"
    fi
    if [[ "${remote_name}" =~ ^${LOCAL_TOP_HITS_CSV_BASENAME%.csv}_part[0-9]+\.csv$ ]]; then
      queue_oda_delete "${remote_name}"
    fi
  done <<EOF
${remote_listing}
EOF

  if [[ -n "${remote_png_path:-}" ]]; then
    remote_png_base="$(basename "${remote_png_path}")"
    if [[ -n "${remote_png_base}" ]]; then
      queue_oda_delete "${remote_png_base}"
    fi
  fi
}

clear_stale_remote_expected_outputs() {
  if [[ "${SKIP_PRECLEAR_REMOTE_GTF_OUTPUTS:-0}" == "1" ]]; then
    echo "[cleanup] Skipping pre-submit remote local-GTF output cleanup because SKIP_PRECLEAR_REMOTE_GTF_OUTPUTS=${SKIP_PRECLEAR_REMOTE_GTF_OUTPUTS}."
    return 0
  fi
  local -a delete_args=(
    --delete-file "${OUTPUT_HTML_BASENAME}"
    --delete-file "${OUTPUT_HTML_BASENAME%.html}.prep.html"
  )
  echo "[cleanup] Clearing stale remote local-GTF outputs before submit..."
  if [[ -n "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME:-}" && "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" == "${LOCAL_TOP_HITS_CSV_BASENAME}" ]]; then
    echo "[cleanup] Preserving remote requested top-hit CSV before submit because it is also the active local-GTF input: ${LOCAL_TOP_HITS_CSV_BASENAME}"
  else
    delete_args+=(--delete-file "${LOCAL_TOP_HITS_CSV_BASENAME}")
  fi
  oda_delete_many "preclear_local_hits_with_gtf_outputs_${stamp}" "${delete_args[@]}" || true
}

cleanup_remote_local_gtf_subset() {
  if [[ ! -s "${LOCAL_GTF_SUBSET_GZ}" ]]; then
    return 0
  fi
  if [[ "${CLEAN_ODA_INPUT}" != "1" ]]; then
    echo "[cleanup] Keeping uploaded local GTF subset in SAS ODA because CLEAN_ODA_INPUT=${CLEAN_ODA_INPUT}."
    return 0
  fi
  echo "[cleanup] Queueing uploaded local GTF subset for SAS ODA cleanup..."
  queue_oda_delete "${REMOTE_GTF_BASENAME}"
}

gtf_submit_needs_retry() {
  [[ ! -s "${RUN_LOG_FILE}" ]] && return 0
  if grep -Eiq 'We failed in getConnection|The application could not log on to the server|server configuration is invalid|SAS process has terminated unexpectedly' "${RUN_LOG_FILE}"; then
    return 0
  fi
  if grep -Eq 'HTML output saved to:|The final figure is put here:' "${RUN_LOG_FILE}"; then
    return 1
  fi
  local bytes
  bytes="$(wc -c < "${RUN_LOG_FILE}")"
  [[ "${bytes}" -lt 500 ]] && return 0
  return 1
}

gtf_submit_needs_retry_for_log() {
  local logfile="$1"
  [[ ! -s "${logfile}" ]] && return 0
  if grep -Eiq 'We failed in getConnection|The application could not log on to the server|server configuration is invalid|SAS process has terminated unexpectedly' "${logfile}"; then
    return 0
  fi
  if grep -Eq 'HTML output saved to:|The final figure is put here:' "${logfile}"; then
    return 1
  fi
  local bytes
  bytes="$(wc -c < "${logfile}")"
  [[ "${bytes}" -lt 500 ]] && return 0
  return 1
}

gtf_log_has_terminal_failure() {
  local logfile="$1"
  [[ -s "${logfile}" ]] || return 1
  # Match real SAS error records, but not numbered source lines echoed in the
  # log (for example, "123  ERROR: ..." inside submitted source text).
  if sas_oda_log_has_terminal_sas_error "${logfile}"; then
    return 0
  fi
  if grep -Eiq 'ERROR: Insufficient space in file WORK\.|ERROR: File WORK\..* is damaged|ERROR: Sort initialization failure|We failed in getConnection|The application could not log on to the server|server configuration is invalid|No SAS process attached|SAS process has terminated unexpectedly|ERROR: The SAS job likely failed before producing the final figure' "${logfile}"; then
    return 0
  fi
  return 1
}

run_gtf_submit() {
  if [[ -x /usr/bin/timeout ]]; then
    /usr/bin/timeout --kill-after="${GTF_SUBMIT_TIMEOUT_GRACE_SECONDS}s" "${GTF_SUBMIT_TIMEOUT_SECONDS}s" \
      "${ODA_PERL[@]}" \
      --file "${RUN_SAS_RENDERED}" \
      --output-prefix "${RUN_PREFIX}"
    return $?
  fi

  "${ODA_PERL[@]}" \
    --file "${RUN_SAS_RENDERED}" \
    --output-prefix "${RUN_PREFIX}"
}

run_gtf_submit_for_file() {
  local sas_file="$1"
  local output_prefix="$2"
  local include_preflight_enabled="${3:-1}"
  local include_preflight_refresh_remote="${4:-${INCLUDE_PREFLIGHT_REFRESH_REMOTE}}"
  if [[ -x /usr/bin/timeout ]]; then
    env INCLUDE_PREFLIGHT_ENABLED="${include_preflight_enabled}" INCLUDE_PREFLIGHT_REFRESH_REMOTE="${include_preflight_refresh_remote}" \
      /usr/bin/timeout --kill-after="${GTF_SUBMIT_TIMEOUT_GRACE_SECONDS}s" "${GTF_SUBMIT_TIMEOUT_SECONDS}s" \
      "${ODA_PERL[@]}" \
      --file "${sas_file}" \
      --output-prefix "${output_prefix}"
    return $?
  fi

  env INCLUDE_PREFLIGHT_ENABLED="${include_preflight_enabled}" INCLUDE_PREFLIGHT_REFRESH_REMOTE="${include_preflight_refresh_remote}" \
    "${ODA_PERL[@]}" \
    --file "${sas_file}" \
    --output-prefix "${output_prefix}"
}

recover_html_from_submit_artifacts() {
  [[ -s "${HTML_OUT}" ]] && return 0
  local runner_html
  runner_html="$(find "${RUN_LOG_DIR}" -maxdepth 1 -type f -name 'sas_res_*.html' | head -n 1)"
  if [[ -n "${runner_html}" && -s "${runner_html}" ]]; then
    cp -f "${runner_html}" "${HTML_OUT}"
    echo "[recover] Reused the HTML artifact already saved by the submit helper: ${runner_html}"
    return 0
  fi
  return 1
}

recover_html_from_submit_artifacts_for_logdir() {
  local logdir="$1"
  local target_html="$2"
  [[ -s "${target_html}" ]] && return 0
  local runner_html
  runner_html="$(find "${logdir}" -maxdepth 1 -type f -name 'sas_res_*.html' | head -n 1)"
  if [[ -n "${runner_html}" && -s "${runner_html}" ]]; then
    cp -f "${runner_html}" "${target_html}"
    echo "[recover] Reused the HTML artifact already saved by the submit helper: ${runner_html}"
    return 0
  fi
  return 1
}

recover_remote_html_after_session_termination() {
  local remote_html_basename="$1"
  local target_html="$2"
  local target_png="$3"
  local output_prefix="$4"

  # ODA can finish writing ODS HTML and then drop the SASPy connection while
  # the helper is collecting the SAS log.  The expected remote HTML is safe to
  # trust here because stale expected outputs are deleted before submission.
  rm -f "${target_html}" "${target_png}"
  echo "[recover] Checking for completed remote HTML after the ODA session terminated: ${remote_html_basename}"
  oda_download_many_with_timeout \
    "${ODA_RESULT_DOWNLOAD_TIMEOUT_SECONDS}" \
    "${ODA_RESULT_DOWNLOAD_TIMEOUT_GRACE_SECONDS}" \
    "${output_prefix}" \
    --download-file "~/${remote_html_basename}" \
    --download-local-path "${target_html}" || true

  [[ -s "${target_html}" ]] || return 1
  if extract_embedded_png_from_html_path_if_present "${target_html}" "${target_png}"; then
    echo "[recover] ODA completed the figure before disconnecting; recovered HTML and embedded PNG."
    return 0
  fi

  echo "[recover] Remote HTML was present but did not contain a rendered PNG; preserving the remote-termination failure." >&2
  return 1
}

recover_csv_from_existing_local_copy() {
  [[ -s "${CSV_OUT}" ]] && return 0
  return 1
}

extract_remote_png_path_from_log_file() {
  local logfile="$1"
  [[ -s "${logfile}" ]] || return 1
  perl "${DEPS_DIR}/extract_sas_figure_path.pl" "${logfile}"
}

extract_remote_png_path_from_run_log() {
  extract_remote_png_path_from_log_file "${RUN_LOG_FILE}"
}

download_remote_png_to_path_if_reported() {
  local remote_png="$1"
  local png_path="$2"
  local output_prefix="$3"
  local remote_png_basename=""
  local remote_png_home=""
  [[ -n "${remote_png}" ]] || return 0
  rm -f "${png_path}"
  echo "[recover] Downloading remote PNG reported by SAS log: ${remote_png}"
  oda_download_many_with_timeout \
    "${ODA_PNG_DOWNLOAD_TIMEOUT_SECONDS}" \
    "${ODA_PNG_DOWNLOAD_TIMEOUT_GRACE_SECONDS}" \
    "${output_prefix}" \
    --download-file "${remote_png}" \
    --download-local-path "${png_path}" || true
  [[ -s "${png_path}" ]] && return 0

  remote_png_basename="$(basename "${remote_png}")"
  if [[ -n "${remote_png_basename}" && "${remote_png_basename}" != "${remote_png}" ]]; then
    echo "[recover] Direct remote PNG download did not succeed. Retrying with SAS ODA home-relative path: ~/${remote_png_basename}"
    oda_download_many_with_timeout \
      "${ODA_PNG_DOWNLOAD_TIMEOUT_SECONDS}" \
      "${ODA_PNG_DOWNLOAD_TIMEOUT_GRACE_SECONDS}" \
      "${output_prefix}_home" \
      --download-file "~/${remote_png_basename}" \
      --download-local-path "${png_path}" || true
    [[ -s "${png_path}" ]] && return 0
  fi

  if [[ -n "${remote_png_basename}" ]]; then
    echo "[recover] Direct remote PNG download still did not succeed. Retrying with basename only: ${remote_png_basename}"
    oda_download_many_with_timeout \
      "${ODA_PNG_DOWNLOAD_TIMEOUT_SECONDS}" \
      "${ODA_PNG_DOWNLOAD_TIMEOUT_GRACE_SECONDS}" \
      "${output_prefix}_base" \
      --download-file "${remote_png_basename}" \
      --download-local-path "${png_path}" || true
  fi
}

download_remote_png_if_reported() {
  local remote_png="$1"
  download_remote_png_to_path_if_reported "${remote_png}" "${PNG_OUT}" "download_local_hits_with_gtf_png_${stamp}"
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

extract_embedded_png_from_html_if_present() {
  extract_embedded_png_from_html_path_if_present "${HTML_OUT}" "${PNG_OUT}"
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

extract_embedded_png_data_uri_from_html() {
  extract_embedded_png_data_uri_from_html_path "${HTML_OUT}"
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

build_completed_html_from_png_assets_if_available() {
  local html_path="$1"
  local png_path="$2"
  local raw_html_path="$3"
  local csv_path="${4:-}"
  local figure_title="${5:-Local Manhattan and GTF plot for top hits}"
  local image_alt="${6:-Local top-hit GTF plot}"
  local image_src=""

  if [[ -s "${png_path}" ]]; then
    annotate_png_with_visible_axis_labels_if_needed "${png_path}" "${GTF_YAXIS_LABEL}" "${GTF_COLORBAR_LABEL}"
    image_src="$(basename "${png_path}")"
  else
    if extract_embedded_png_from_html_path_if_present "${html_path}" "${png_path}"; then
      [[ -s "${png_path}" ]] || return 0
      annotate_png_with_visible_axis_labels_if_needed "${png_path}" "${GTF_YAXIS_LABEL}" "${GTF_COLORBAR_LABEL}"
      image_src="$(basename "${png_path}")"
    else
      image_src="$(extract_embedded_png_data_uri_from_html_path "${html_path}" || true)"
      if [[ -z "${image_src}" ]]; then
        # The submit helper's HTML can contain only textual SAS output. Do not
        # wrap that file in an iframe and call it a completed plot; leave the
        # artifact unready so the remote PNG recovery path must run.
        return 1
      fi
    fi
  fi
  [[ -s "${html_path}" ]] || return 0

  # The raw SAS HTML is only an input to recovery. Do not retain a final
  # .sasraw.html sidecar when a standalone PNG is available.
  rm -f "${raw_html_path}"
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
    if [[ -n "${csv_path}" && -s "${csv_path}" ]]; then
      echo "<p><a href=\"$(basename "${csv_path}")\">Top-hit CSV</a></p>"
    fi
    echo '</body></html>'
  } > "${html_path}"
  echo "[recover] Replaced the opened HTML with a figure-first wrapper because a final PNG was generated: ${html_path}"
}

build_completed_html_from_png_if_available() {
  build_completed_html_from_png_assets_if_available \
    "${HTML_OUT}" \
    "${PNG_OUT}" \
    "${RAW_HTML_OUT}" \
    "${CSV_OUT}" \
    "${LOCAL_GTF_HTML_TITLE}" \
    "Local top-hit GTF plot"
}

html_has_rendered_plot() {
  [[ -s "${HTML_OUT}" ]] || return 1
  perl -0777 -ne '
    exit 0 if /<img\b/i;
    exit 0 if /data:image\/png;base64,/i;
    exit 0 if /<svg\b/i;
    exit 1;
  ' "${HTML_OUT}" 2>/dev/null
}

delivered_gtf_artifact_ready() {
  [[ -s "${PNG_OUT}" ]] || return 1
  html_has_rendered_plot
}

remote_data_exists() {
  local check_output
  check_output="$(
    run_oda_helper_with_timeout \
      "${ODA_REMOTE_INFO_TIMEOUT_SECONDS}" \
      "${ODA_REMOTE_INFO_TIMEOUT_GRACE_SECONDS}" \
      --dir4listing '~' \
      --output-prefix "check_remote_local_gtf_data_${stamp}" 2>&1 || true
  )"
  printf '%s\n' "${check_output}" | grep -Fxq "${REMOTE_DATA_BASENAME}"
}

remote_home_file_size_bytes() {
  local remote_basename="$1"
  local info_output
  info_output="$(
    run_oda_helper_with_timeout \
      "${ODA_REMOTE_INFO_TIMEOUT_SECONDS}" \
      "${ODA_REMOTE_INFO_TIMEOUT_GRACE_SECONDS}" \
      --file-info "~/${remote_basename}" \
      --output-prefix "check_remote_home_size_${stamp}" 2>&1 || true
  )"
  printf '%s\n' "${info_output}" | awk -F '\t' '$1=="SIZE"{print $2}' | tail -n 1
}

remote_data_size_bytes() {
  remote_home_file_size_bytes "${REMOTE_DATA_BASENAME}"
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

remote_data_matches_local_size() {
  remote_home_file_matches_local_size "${DATA_GZ}" "${REMOTE_DATA_BASENAME}"
}

remote_data_known_to_oda() {
  local remote_size
  remote_size="$(remote_data_size_bytes | tr -d '[:space:]')"
  [[ -n "${remote_size}" ]] && return 0
  remote_data_exists
}

delete_partial_remote_data() {
  run_oda_helper \
    --delete-file "${REMOTE_DATA_BASENAME}" \
    --output-prefix "delete_partial_local_gtf_subset_${stamp}" >/dev/null 2>&1 || true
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
      --output-prefix "upload_local_hits_with_gtf_subset_${stamp}_try${upload_attempt}"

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

upload_home_file_if_needed() {
  local step_label="$1"
  local local_path="$2"
  local remote_basename="$3"
  local output_prefix="$4"
  local upload_path="${local_path}"
  if remote_home_file_matches_local_size "${local_path}" "${remote_basename}"; then
    echo "${step_label} Reusing existing remote file in SAS ODA home: ${remote_basename}"
    return 0
  fi
  echo "${step_label} Uploading $(basename "${local_path}") to SAS ODA home as ${remote_basename}..."
  if [[ "$(basename "${local_path}")" != "${remote_basename}" ]]; then
    mkdir -p "${ODA_UPLOAD_ALIAS_DIR}"
    upload_path="${ODA_UPLOAD_ALIAS_DIR}/${remote_basename}"
    cp -f "${local_path}" "${upload_path}"
  fi
  run_oda_helper \
    --upload-file "${upload_path}" \
    --output-prefix "${output_prefix}"
  if [[ "${upload_path}" != "${local_path}" ]]; then
    rm -f "${upload_path}"
  fi
}

generate_requested_top_hits_csv_locally() {
  [[ -x "${LOCAL_TOP_HITS_CSV_HELPER}" || -f "${LOCAL_TOP_HITS_CSV_HELPER}" ]] || return 1
  mkdir -p "$(dirname "${CANDIDATE_CSV_OUT}")"
  echo "[prep] Preparing requested local-top-hit CSV locally..."
  local candidate_dist_bp="${TOP_HIT_DIST_BP}"
  local candidate_max_hits="${TOP_HIT_MAX_LOCI}"
  if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" && -z "${TARGET_SNP_LIST}" ]]; then
    candidate_dist_bp="0"
    candidate_max_hits="0"
    echo "[prep] Preparing all MAF-passing significant candidates; LD independence is not asserted for this list."
  fi
  local -a cmd=(
    perl "${LOCAL_TOP_HITS_CSV_HELPER}"
    --input "${DATA_GZ}"
    --output "${CANDIDATE_CSV_OUT}"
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
  "${cmd[@]}" || return $?
  [[ -s "${CANDIDATE_CSV_OUT}" ]] || return 1
  cp -f "${CANDIDATE_CSV_OUT}" "${CSV_OUT}"
}

explicit_target_csv_matches_request() {
  [[ -n "${TARGET_SNP_LIST}" && -s "${CSV_OUT}" ]] || return 1
  # A target CSV derived from an older compact GWAS subset must be rebuilt.
  [[ ! "${DATA_GZ}" -nt "${CSV_OUT}" ]] || return 1
  perl -e '
    use strict;
    use warnings;
    my ($csv, $target_text, $gene_text) = @ARGV;
    open my $fh, q{<}, $csv or exit 1;
    my $header = <$fh>;
    defined $header or exit 1;
    chomp $header;
    $header =~ s/\r$//;
    my @h = split /,/, $header, -1;
    my %idx = map { $h[$_] => $_ } 0 .. $#h;
    exit 1 unless exists $idx{SNP} && exists $idx{CHR} && exists $idx{BP};
    my (%seen, %gene);
    while (my $line = <$fh>) {
      chomp $line;
      $line =~ s/\r$//;
      next unless length $line;
      my @f = split /,/, $line, -1;
      my $snp = uc($f[$idx{SNP}] // q{});
      next unless length $snp;
      next unless length($f[$idx{CHR}] // q{}) && length($f[$idx{BP}] // q{});
      $seen{$snp}=1;
      $gene{$snp}=$f[$idx{gene}] if exists $idx{gene};
    }
    close $fh;
    my @targets = grep { length } map { my $v=$_; $v =~ s/^\s+|\s+$//g; uc($v) } split /,/, $target_text;
    exit 1 unless @targets && !grep { !$seen{$_} } @targets;
    for my $pair (grep { length } split /,/, ($gene_text // q{})) {
      next unless $pair =~ /^\s*([^:]+):(.+?)\s*$/;
      my ($snp, $expected) = (uc($1), $2);
      $expected =~ s/^\s+|\s+$//g;
      next unless length $expected;
      exit 1 unless defined($gene{$snp}) && uc($gene{$snp}) eq uc($expected);
    }
    exit 0;
  ' "${CSV_OUT}" "${TARGET_SNP_LIST}" "${TARGET_SNP_GENES}"
}

stage_alias_upload_if_needed() {
  local local_path="$1"
  local remote_basename="$2"
  if remote_home_file_matches_local_size "${local_path}" "${remote_basename}"; then
    echo "[bulk] Reusing existing remote file in SAS ODA home: ${remote_basename}"
    return 1
  fi
  mkdir -p "${ODA_UPLOAD_ALIAS_DIR}"
  local upload_path="${ODA_UPLOAD_ALIAS_DIR}/${remote_basename}"
  cp -f "${local_path}" "${upload_path}"
  bulk_upload_args+=(--upload-file "${upload_path}")
  return 0
}

stable_hash_text() {
  perl -MDigest::MD5=md5_hex -e 'print md5_hex(join("\n", @ARGV))' "$@"
}

stable_hash_file() {
  local path="$1"
  perl -MDigest::MD5=md5_hex -e '
    use strict;
    use warnings;
    my ($path) = @ARGV;
    open my $fh, q{<}, $path or die "Cannot open $path: $!\n";
    binmode $fh;
    my $ctx = Digest::MD5->new;
    $ctx->addfile($fh);
    print $ctx->hexdigest;
  ' "${path}"
}

find_missing_target_snps_in_data_gz() {
  [[ -n "${TARGET_SNP_LIST}" ]] || return 0
  [[ -s "${DATA_GZ}" ]] || return 0
  perl -MIO::Uncompress::Gunzip=gunzip,\$GunzipError -e '
    use strict;
    use warnings;
    my ($path, $target_text) = @ARGV;
    my @targets = grep { length } map { s/^\s+|\s+$//gr } split /,/, ($target_text // q{});
    exit 0 unless @targets;
    my %want = map { $_ => 1 } @targets;
    my $fh = IO::Uncompress::Gunzip->new($path) or die "Cannot open $path: $GunzipError\n";
    my $hdr = <$fh>;
    exit 0 unless defined $hdr;
    chomp $hdr;
    my @h = split /\t/, $hdr, -1;
    my %idx;
    @idx{@h} = (0 .. $#h);
    die "SNP column not found in $path\n" unless exists $idx{SNP};
    while (my $line = <$fh>) {
      chomp $line;
      my @f = split /\t/, $line, -1;
      my $snp = $f[$idx{SNP}] // q{};
      delete $want{$snp} if exists $want{$snp};
      last unless %want;
    }
    print "$_\n" for @targets ? grep { exists $want{$_} } @targets : ();
  ' "${DATA_GZ}" "${TARGET_SNP_LIST}"
}

augment_data_gz_with_missing_target_snps() {
  [[ -n "${TARGET_SNP_LIST}" ]] || return 0

  if [[ -z "${SOURCE_LONG_GZ:-}" || ! -s "${SOURCE_LONG_GZ}" ]]; then
    echo "WARNING: TARGET_SNP_LIST was provided, but SOURCE_LONG_GZ is unavailable for building a compact target-only plotting subset." >&2
    return 0
  fi
  if [[ -z "${SCHEMA_CONFIG_JSON:-}" || ! -s "${SCHEMA_CONFIG_JSON}" ]]; then
    echo "WARNING: TARGET_SNP_LIST was provided, but SCHEMA_CONFIG_JSON is unavailable for building a compact target-only plotting subset." >&2
    return 0
  fi

  local target_cache_key target_cache_base
  target_cache_key="$(
    stable_hash_text \
      "${PROJECT_TAG}" \
      "${TARGET_SNP_LIST}" \
      "${LOCAL_GTF_WINDOW_BP}" \
      "${SOURCE_LONG_GZ}" \
      "${SCHEMA_CONFIG_JSON}"
  )"
  target_cache_base="${LOCAL_GTF_REUSE_CACHE_DIR}/target_snp_augmented_${SAFE_PROJECT_TAG}_${target_cache_key}"
  if [[ -s "${target_cache_base}.tsv.gz" ]]; then
    TARGET_SNP_AUG_GZ="${target_cache_base}.tsv.gz"
    DATA_GZ="${TARGET_SNP_AUG_GZ}"
    REMOTE_DATA_BASENAME="$(basename "${TARGET_SNP_AUG_GZ}")"
    TARGET_SNP_AUG_CACHE_MANAGED=1
    echo "[prep] Reusing cached compact target-SNP local GTF plotting subset: ${DATA_GZ}"
    return 0
  fi

  mkdir -p "${TARGET_SNP_AUG_DIR}"
  local snp safe_snp single_out single_manifest extra_args=()
  local -a target_snp_array=()
  echo "[prep] Building a compact local GTF plotting subset directly from SOURCE_LONG_GZ for the requested target SNP(s)..."
  IFS=',' read -r -a target_snp_array <<< "${TARGET_SNP_LIST}"
  for snp in "${target_snp_array[@]}"; do
    snp="$(printf '%s' "${snp}" | sed 's/^[[:space:]]*//; s/[[:space:]]*$//')"
    [[ -n "${snp}" ]] || continue
    safe_snp="$(printf '%s' "${snp}" | tr -c 'A-Za-z0-9._-' '_')"
    single_out="${TARGET_SNP_AUG_DIR}/${safe_snp}.wide.tsv.gz"
    single_manifest="${TARGET_SNP_AUG_DIR}/${safe_snp}.manifest.tsv"
    perl "${SINGLE_SNP_WIDE_HELPER}" \
      --config "${SCHEMA_CONFIG_JSON}" \
      --input "${SOURCE_LONG_GZ}" \
      --target-snp "${snp}" \
      --window-bp "${LOCAL_GTF_WINDOW_BP}" \
      --output "${single_out}" \
      --manifest "${single_manifest}"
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
    echo "[prep] Using compact target-SNP local GTF plotting subset: ${DATA_GZ}"
  fi
}

augment_data_gz_with_missing_target_snps
augment_data_gz_with_ld_r2_column

# Region selection must use the explicit target list, not a stale or
# genome-wide common-association verifier. Generate the target/top-hit CSV
# before deriving GTF intervals so first-time single-SNP runs remain local.
if [[ -n "${TARGET_SNP_LIST}" ]]; then
  if explicit_target_csv_matches_request; then
    LOCAL_TOP_HITS_CSV_PREGENERATED=1
    echo "[prep] Reusing target CSV validated against the requested SNP list and compact GWAS subset: ${CSV_OUT}"
  elif generate_requested_top_hits_csv_locally && [[ -s "${CSV_OUT}" ]]; then
    LOCAL_TOP_HITS_CSV_PREGENERATED=1
    echo "[prep] Generated explicit-target CSV before local GTF region extraction: ${CSV_OUT}"
  else
    echo "ERROR: Could not generate the explicit-target CSV needed for local GTF region extraction: ${TARGET_SNP_LIST}" >&2
    echo "ERROR: Refusing to fall back to the genome-wide common-association verifier for an explicit target run." >&2
    exit 1
  fi
fi

GTF_LD_DISPLAY_MODE_NORMALIZED="$(printf '%s' "${GTF_LD_DISPLAY_MODE}" | tr '[:upper:]' '[:lower:]')"
dispatch_selected_signed_ld_gtf() {
  [[ -z "${TARGET_SNP_LIST}" ]] || return 1
  [[ "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "heatmap" || "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "both" ]] || return 1
  [[ "${LOCAL_SAS_DEBUG_ONLY}" != "1" && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" ]] || return 1
  local selected_hits="${CSV_OUT}"
  if [[ -n "${TOP_HIT_LD_LEADS_TSV}" ]]; then
    selected_hits="${TOP_HIT_LD_LEADS_TSV}"
    echo "[prep] Using precomputed PLINK2/1000 Genomes LD-pruned leads for local-GTF dispatch: ${selected_hits}"
  fi
  [[ -s "${selected_hits}" ]] || {
    echo "ERROR: Signed-LD local GTF plots require an existing selected-hit table: ${selected_hits}" >&2
    exit 1
  }
  perl "${DEPS_DIR}/run_selected_signed_ld_gtf.pl" \
    --targets-csv "${selected_hits}" \
    --runner-config "${RUNNER_CONFIG_JSON}" \
    --output-html "${HTML_OUT}" \
    --single-runner "${DEPS_DIR}/run_sas_oda_single_snp_with_gtf_download_html.sh" \
    --window-bp "${LOCAL_GTF_WINDOW_BP}" \
    --population "${LOCAL_LD_POPULATION:-EUR}" \
    --mode "${GTF_LD_DISPLAY_MODE}"
}

# Common/differential candidates are selected locally from the complete wide table.
# Upload only their full (unfiltered) locus windows to SAS ODA, preserving
# nonsignificant in-window SNPs needed by the local association/GTF panels.
if [[ "${SOURCE_MODE:-}" == "merged_gwas_table" \
    && -z "${TARGET_SNP_LIST}" \
    && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" ]] \
    && [[ "${TOP_HIT_MODE:-}" == "common_association" \
        || "${TOP_HIT_MODE:-}" == "common_and_differential" ]]; then
  if ! generate_requested_top_hits_csv_locally || [[ ! -s "${CSV_OUT}" ]]; then
    echo "ERROR: Could not select top-hit loci for a compact local-GTF upload." >&2
    exit 1
  fi
  LOCAL_TOP_HITS_CSV_PREGENERATED=1
  LOCAL_TOP_HITS_INPUT_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME}"
  if [[ ( "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "heatmap" || "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "both" ) \
      && "${LOCAL_SAS_DEBUG_ONLY}" != "1" \
      && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" ]]; then
    echo "[prep] Dispatching locally selected hits one at a time; no combined GWAS/GTF upload will be made."
    dispatch_selected_signed_ld_gtf
    exit 0
  fi
  indexed_source="${DATA_GZ}"
  if command -v cygpath >/dev/null 2>&1; then
    indexed_source="$(cygpath -m "${DATA_GZ}")"
  fi
  indexed_hash="$(perl -MDigest::SHA=sha1_hex -e 'print substr(sha1_hex($ARGV[0]),0,12)' "${indexed_source}")"
  indexed_wide="${WORKDIR}/cache/gnuplot_wide_index/$(basename "${DATA_GZ}").${indexed_hash}.bgz"
  compact_dir="${WORKDIR}/cache/local_gtf_reuse"
  mkdir -p "${compact_dir}"
  compact_wide="${compact_dir}/${PROJECT_TAG}_common_local_gtf_${stamp}.tsv.gz"
  perl "${DEPS_DIR}/gnuplot/index_merged_wide_tabix.pl" \
    --input "${DATA_GZ}" --output "${indexed_wide}"
  perl "${DEPS_DIR}/gnuplot/extract_merged_locus_wide_batch.pl" \
    --input "${DATA_GZ}" --indexed-input "${indexed_wide}" \
    --output-dir "${compact_dir}" --window-bp "${LOCAL_GTF_WINDOW_BP}" \
    --targets-csv "${CSV_OUT}" --combined-output "${compact_wide}"
  DATA_GZ="${compact_wide}"
  REMOTE_DATA_BASENAME="$(basename "${compact_wide}")"
  echo "[prep] SAS local-GTF GWAS upload contains only the selected locus windows: ${DATA_GZ}"
fi

# For automatic differential top hits, obtain candidate coordinates before
# building the GTF subset. The explicit HaploReg route may still use a later
# SAS prep pass; the default PLINK2 route clumps these candidates locally.
# Without it, the prep pass falls back to the legacy full-GTF SAS macro, whose
# interface does not accept the region_chrs/starts/ends parameters.
if [[ -z "${TARGET_SNP_LIST}" && "${LOCAL_TOP_HITS_CSV_PREGENERATED}" != "1" ]]; then
  if generate_requested_top_hits_csv_locally && [[ -s "${CSV_OUT}" ]]; then
    LOCAL_TOP_HITS_CSV_PREGENERATED=1
    echo "[prep] Using locally selected candidate coordinates for the GTF subset before SAS LD clumping: ${CSV_OUT}"
  else
    echo "ERROR: Could not select candidate coordinates for local GTF extraction; refusing the full-GTF SAS fallback." >&2
    exit 1
  fi
fi

# The PLINK2/1KG choice must select independent leads locally. In particular,
# hg38 needs its chromosome-specific 1KG files rather than the hg19 all_phase3
# fileset. Keep this step before every SAS upload, then hand the selected loci
# to the existing one-locus-at-a-time signed-LD dispatcher.
if [[ -z "${TARGET_SNP_LIST}" \
    && "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" \
    && "$(printf '%s' "${TOP_HIT_LD_SOURCE}" | tr '[:lower:]' '[:upper:]')" == "PLINK2_1KG" \
    && "${LOCAL_SAS_DEBUG_ONLY}" != "1" \
    && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" ]]; then
  if [[ ! -s "${TOP_HIT_LD_LEADS_TSV}" ]]; then
    ld_clump_key="$(stable_hash_text \
      "$(stable_hash_file "${CSV_OUT}")" "${REFERENCE_BUILD}" \
      "${TOP_HIT_LD_POPULATIONS}" "${TOP_HIT_LD_POPULATION_RULE}" \
      "${TOP_HIT_LD_R2_THRESHOLD}" "${TOP_HIT_LD_WINDOW_KB:-1000}" "${TOP_HIT_DIST_BP}" \
      "${TOP_HIT_MAX_LOCI}" "${TOP_HIT_LD_PLINK2:-}" \
      "${TOP_HIT_LD_PFILE:-}")"
    ld_clump_dir="${WORKDIR}/cache/top_hit_ld"
    mkdir -p "${ld_clump_dir}"
    ld_clump_base="${ld_clump_dir}/${SAFE_PROJECT_TAG}_${ld_clump_key}"
    TOP_HIT_LD_LEADS_TSV="${ld_clump_base}.leads.csv"
    if [[ -s "${TOP_HIT_LD_LEADS_TSV}" && -s "${ld_clump_base}.audit.tsv" \
        && -s "${ld_clump_base}.cache.tsv" && -s "${ld_clump_base}.status.tsv" ]]; then
      echo "[skip] Reusing local PLINK2/1KG LD-clumped top hits: ${TOP_HIT_LD_LEADS_TSV}"
    else
      ld_clump_args=(
        --candidates "${CSV_OUT}" --build "${REFERENCE_BUILD}"
        --plink2 "${TOP_HIT_LD_PLINK2:-${WORKDIR}/cache/plink2_bin/plink2.exe}"
        --populations "${TOP_HIT_LD_POPULATIONS}"
        --population-rule "${TOP_HIT_LD_POPULATION_RULE}"
        --r2-threshold "${TOP_HIT_LD_R2_THRESHOLD}"
        --window-kb "${TOP_HIT_LD_WINDOW_KB:-1000}"
        --fallback-dist-bp "${TOP_HIT_DIST_BP}"
        --max-leads "${TOP_HIT_MAX_LOCI}"
        --output-leads "${TOP_HIT_LD_LEADS_TSV}"
        --output-audit "${ld_clump_base}.audit.tsv"
        --output-cache "${ld_clump_base}.cache.tsv"
        --output-status "${ld_clump_base}.status.tsv"
      )
      if [[ "${REFERENCE_BUILD}" == "hg38" ]]; then
        ld_clump_args+=(--panel-dir "${WORKDIR}/cache/plink2_1kg_hg38")
      else
        ld_clump_args+=(--pfile "${TOP_HIT_LD_PFILE}")
      fi
      echo "[prep] LD-clumping automatic top hits locally with build-matched PLINK2/1KG genotypes."
      perl "${DEPS_DIR}/clump_top_hits_by_build.pl" "${ld_clump_args[@]}"
    fi
  fi
  [[ -s "${TOP_HIT_LD_LEADS_TSV}" ]] || {
    echo "ERROR: Local PLINK2/1KG LD clumping did not produce a lead table." >&2
    exit 1
  }
  if [[ "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "heatmap" \
      || "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "both" ]]; then
    echo "[prep] Dispatching local PLINK2/1KG leads one locus at a time to SAS ODA."
    dispatch_selected_signed_ld_gtf
    exit 0
  fi
  cp -f "${TOP_HIT_LD_LEADS_TSV}" "${CSV_OUT}"
  LOCAL_TOP_HITS_CSV_PREGENERATED=1
  LOCAL_TOP_HITS_INPUT_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME}"
fi

schema_import_extra_args=()
if [[ -s "${GTF_LD_R2_CACHE}" ]]; then
  schema_import_extra_args+=(--extra-numeric-cols LD_R2)
fi

perl "${SCHEMA_INCLUDE_HELPER}" \
  --config "${SCHEMA_CONFIG_JSON}" \
  --input-file "${DATA_GZ}" \
  --dataset scz_mh \
  --source-type gzip \
  --remote-basename "${REMOTE_DATA_BASENAME}" \
  "${schema_import_extra_args[@]}" > "${IMPORT_BLOCK_RENDERED}"

: > "${GTF_IMPORT_BLOCK_RENDERED}"

gtf_region_source=""
gtf_region_args=()
if [[ -s "${CSV_OUT}" ]]; then
  gtf_region_source="${CSV_OUT}"
  while IFS= read -r gtf_region_arg; do
    gtf_region_args+=("${gtf_region_arg}")
  done < <(
    perl -I"${DEPS_DIR}" -MChromosomeBounds=locus_window -e '
      use strict;
      use warnings;
      my ($csv, $win, $build) = @ARGV;
      open my $fh, q{<}, $csv or die "Cannot open $csv: $!\n";
      my $header = <$fh>;
      defined $header or exit 0;
      chomp $header;
      my @h = split /,/, $header;
      my %idx;
      for my $i (0 .. $#h) { $idx{$h[$i]} = $i; }
      die "CSV is missing CHR/BP columns\n" unless exists $idx{CHR} && exists $idx{BP};
      my %seen;
      while (my $line = <$fh>) {
        chomp $line;
        next unless length $line;
        my @f = split /,/, $line;
        next unless defined $f[$idx{CHR}] && defined $f[$idx{BP}];
        my $chr = $f[$idx{CHR}];
        my $bp  = $f[$idx{BP}];
        next unless defined $chr && defined $bp;
        next unless $chr =~ /^\d+$/ && $bp =~ /^\d+(?:\.\d+)?$/;
        my ($start, $end) = locus_window($build, $chr, int($bp), int($win));
        my $region = $chr . q{:} . $start . q{:} . $end;
        next if $seen{$region}++;
        print "--region\n", $region, "\n";
      }
      close $fh;
    ' "${CSV_OUT}" "${LOCAL_GTF_WINDOW_BP}" "${REFERENCE_BUILD}"
  )
elif [[ -n "${TARGET_SNP_LIST}" ]]; then
  echo "ERROR: Explicit target SNPs were requested but their target CSV is unavailable: ${TARGET_SNP_LIST}" >&2
  exit 1
elif [[ -n "${VERIFY_TOP_HITS_TSV}" && -s "${VERIFY_TOP_HITS_TSV}" ]]; then
  gtf_region_source="${VERIFY_TOP_HITS_TSV}"
  while IFS= read -r gtf_region_arg; do
    gtf_region_args+=("${gtf_region_arg}")
  done < <(
    perl -I"${DEPS_DIR}" -MChromosomeBounds=locus_window -e '
      use strict;
      use warnings;
      my ($tsv, $win, $build) = @ARGV;
      open my $fh, q{<}, $tsv or die "Cannot open $tsv: $!\n";
      my $header = <$fh>;
      defined $header or exit 0;
      chomp $header;
      my @h = split /\t/, $header;
      my %idx;
      for my $i (0 .. $#h) { $idx{$h[$i]} = $i; }
      die "TSV is missing CHR/BP columns\n" unless exists $idx{CHR} && exists $idx{BP};
      my %seen;
      while (my $line = <$fh>) {
        chomp $line;
        next unless length $line;
        my @f = split /\t/, $line;
        next unless defined $f[$idx{CHR}] && defined $f[$idx{BP}];
        my $chr = $f[$idx{CHR}];
        my $bp  = $f[$idx{BP}];
        next unless defined $chr && defined $bp;
        next unless $chr =~ /^\d+$/ && $bp =~ /^\d+(?:\.\d+)?$/;
        my ($start, $end) = locus_window($build, $chr, int($bp), int($win));
        my $region = $chr . q{:} . $start . q{:} . $end;
        next if $seen{$region}++;
        print "--region\n", $region, "\n";
      }
      close $fh;
    ' "${VERIFY_TOP_HITS_TSV}" "${LOCAL_GTF_WINDOW_BP}" "${REFERENCE_BUILD}"
  )
fi

if [[ ${#gtf_region_args[@]} -gt 0 ]]; then
  canonical_gtf_regions="$(
    for ((gtf_arg_i=0; gtf_arg_i<${#gtf_region_args[@]}; gtf_arg_i++)); do
      if [[ "${gtf_region_args[$gtf_arg_i]}" == "--region" && $((gtf_arg_i + 1)) -lt ${#gtf_region_args[@]} ]]; then
        printf '%s\n' "${gtf_region_args[$((gtf_arg_i + 1))]}"
      fi
    done | /usr/bin/sort -u
  )"
  gtf_region_key="$(
    stable_hash_text \
      "${PROJECT_TAG}" \
      "${REFERENCE_BUILD}" \
      "${LOCAL_GTF_WINDOW_BP}" \
      "${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" \
      "${GTF_GZ_URL}" \
      "${canonical_gtf_regions}"
  )"
  gtf_subset_cache_base="${LOCAL_GTF_REUSE_CACHE_DIR}/local_gtf_subset_${SAFE_PROJECT_TAG}_${gtf_region_key}"
  if [[ -s "${gtf_subset_cache_base}.tsv.gz" ]]; then
    LOCAL_GTF_SUBSET="${gtf_subset_cache_base}.tsv"
    LOCAL_GTF_SUBSET_GZ="${gtf_subset_cache_base}.tsv.gz"
    LOCAL_GTF_SUBSET_CACHE_MANAGED=1
    echo "[prep] Reusing cached local GTF subset from ${gtf_region_source:-region list} using window ${LOCAL_GTF_WINDOW_BP}: ${LOCAL_GTF_SUBSET_GZ}"
  else
    echo "[prep] Building local GTF subset from ${gtf_region_source:-region list} using window ${LOCAL_GTF_WINDOW_BP}..."
    gtf_subset_cmd=(
      perl "${GTF_SUBSET_HELPER}"
      --reference-build "${REFERENCE_BUILD}"
      --gtf-url "${GTF_GZ_URL}"
      --cache-dir "${GTF_CACHE_DIR}"
      --output "${LOCAL_GTF_SUBSET}"
      "${gtf_region_args[@]}"
    )
    if [[ "${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" == "1" ]]; then
      gtf_subset_cmd+=(--include-non-protein-coding)
    else
      gtf_subset_cmd+=(--no-include-non-protein-coding)
    fi
    "${gtf_subset_cmd[@]}"

    if [[ -s "${LOCAL_GTF_SUBSET}" ]]; then
      gzip -c "${LOCAL_GTF_SUBSET}" > "${LOCAL_GTF_SUBSET_GZ}"
      cp -f "${LOCAL_GTF_SUBSET}" "${gtf_subset_cache_base}.tsv"
      cp -f "${LOCAL_GTF_SUBSET_GZ}" "${gtf_subset_cache_base}.tsv.gz"
      LOCAL_GTF_SUBSET="${gtf_subset_cache_base}.tsv"
      LOCAL_GTF_SUBSET_GZ="${gtf_subset_cache_base}.tsv.gz"
      LOCAL_GTF_SUBSET_CACHE_MANAGED=1
    fi
  fi

  if [[ -s "${LOCAL_GTF_SUBSET_GZ}" ]]; then
    perl "${GTF_IMPORT_INCLUDE_HELPER}" \
      --dataset "${GTF_LOCAL_DSD}" \
      --remote-basename "${REMOTE_GTF_BASENAME}" > "${GTF_IMPORT_BLOCK_RENDERED}"
  fi
fi

render_gtf_runner() {
  local output_sas="$1"
  local output_html_basename="$2"
  local output_csv_basename="$3"
  local input_csv_basename="${4:-}"
  local prep_only="${5:-0}"
  local label_snps="${GTF_LABEL_SNPS}"
  local ld_snps="${GTF_LD_SNPS//,/ }"
  local label_text_rotate_angle=""

  label_snps="${label_snps//,/ }"
  case "${GTF_LABEL_LAYOUT}" in
    vertical|VERTICAL)
      label_text_rotate_angle="90"
      ;;
    horizontal|HORIZONTAL)
      label_text_rotate_angle="0"
      ;;
    *)
      label_text_rotate_angle=""
      ;;
  esac

  perl "${RENDER_SAS_HELPER}" \
    --template "${RUN_SAS_TEMPLATE}" \
    --output "${output_sas}" \
    --replace "TOP_HIT_FOCUS_PVAR=${TOP_HIT_FOCUS_PVAR}" \
    --replace "TOP_HIT_MODE=${TOP_HIT_MODE:-differential}" \
    --replace "TOP_HIT_FILTER_EXPR=${TOP_HIT_FILTER_EXPR}" \
    --replace "TOP_HIT_SIGNAL_THRSHD=${TOP_HIT_SIGNAL_THRSHD}" \
    --replace "TOP_HIT_SIGNAL_THRSHDS=${TOP_HIT_SIGNAL_THRSHDS:-${TOP_HIT_SIGNAL_THRSHD}}" \
    --replace "TOP_HIT_DIST_BP=${TOP_HIT_DIST_BP}" \
    --replace "TOP_HIT_SELECTION_METHOD=${TOP_HIT_SELECTION_METHOD}" \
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
    --replace "LOCAL_MAX_HITS_PER_FIG=${LOCAL_MAX_HITS_PER_FIG}" \
    --replace "LOCAL_TOP_HITS_CSV_BASENAME=${output_csv_basename}" \
    --replace "LOCAL_TOP_HITS_INPUT_CSV_BASENAME=${input_csv_basename}" \
    --replace "COMMON_ASSOC_P_VARS=${COMMON_ASSOC_P_VARS:-}" \
    --replace "PREP_ONLY=${prep_only}" \
    --replace "LOCAL_WINDOW_BP=${LOCAL_GTF_WINDOW_BP}" \
    --replace "REFERENCE_CHROMOSOME_LENGTHS=${REFERENCE_CHROMOSOME_LENGTHS}" \
    --replace "OUTPUT_HTML=${output_html_basename}" \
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
    --replace "GTF_YAXIS_OFFSET4MAX=${GTF_YAXIS_OFFSET4MAX}" \
    --replace "GTF_YOFFSET4TEXTLABELS=${GTF_YOFFSET4TEXTLABELS}" \
    --replace "GTF_YOFFSET4MAX_DRAWMARKERSONTOP=${GTF_YOFFSET4MAX_DRAWMARKERSONTOP}" \
    --replace "GTF_LABEL_SNPS=${label_snps}" \
    --replace "GTF_LD_SNPS=${ld_snps}" \
    --replace "GTF_LD_MARKER_SYMBOL=${GTF_LD_MARKER_CHAR}" \
    --replace "GTF_LD_MARKER_COLOR=${GTF_LD_MARKER_SAS_COLOR}" \
    --replace "GTF_LD_DISPLAY_MODE=${GTF_LD_DISPLAY_MODE}" \
    --replace "GTF_LD_R2_VALUES=${GTF_LD_R2_VALUES//,/ }" \
    --replace "GTF_LD_REFERENCE_SNP=${GTF_LD_REFERENCE_SNP}" \
    --replace "GTF_LD_HEATMAP_COLORS=${GTF_LD_HEATMAP_COLORS}" \
    --replace "GTF_LD_HEATMAP_LEGEND_TITLE=${GTF_LD_HEATMAP_LEGEND_TITLE}" \
    --replace "GTF_LABEL_TEXT_ROTATE_ANGLE=${label_text_rotate_angle}" \
    --replace "GTF_INCLUDE_NON_PROTEIN_CODING=${LOCAL_GTF_INCLUDE_NON_PROTEIN_CODING_GENES}" \
    --replace "GET_GTF_MACRO_BASENAME=${GET_GTF_MACRO_BASENAME}" \
    --replace "GET_GTF_MACRO_NAME=${GET_GTF_MACRO_NAME}" \
    --replace-file "WIDE_IMPORT_BLOCK=${IMPORT_BLOCK_RENDERED}" \
    --replace-file "GTF_IMPORT_BLOCK=${GTF_IMPORT_BLOCK_RENDERED}"
}

render_gtf_runner \
  "${RUN_SAS_RENDERED}" \
  "${OUTPUT_HTML_BASENAME}" \
  "${LOCAL_TOP_HITS_CSV_BASENAME}" \
  "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" \
  "0"

if [[ "${LOCAL_TOP_HITS_CSV_PREGENERATED}" != "1" ]] && ! generate_requested_top_hits_csv_locally; then
  echo "WARNING: Local MAF-aware top-hit CSV generation did not succeed. The wrapper will fall back to the prep-only SAS export path if needed." >&2
fi
if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" && -z "${TARGET_SNP_LIST}" && -s "${CSV_OUT}" ]]; then
  LOCAL_TOP_HITS_INPUT_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME}"
  render_gtf_runner \
    "${RUN_SAS_RENDERED}" \
    "${OUTPUT_HTML_BASENAME}" \
    "${LOCAL_TOP_HITS_CSV_BASENAME}" \
    "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" \
    "0"
fi

if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" != "LD" \
    && -z "${TARGET_SNP_LIST}" \
    && ( "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "heatmap" || "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "both" ) \
    && "${LOCAL_SAS_DEBUG_ONLY}" != "1" \
    && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" \
    && -s "${CSV_OUT}" ]]; then
  dispatch_selected_signed_ld_gtf
  exit 0
fi

rm -f "${HTML_OUT}" "${PNG_OUT}"
mkdir -p "${GET_GTF_MACRO_UPLOAD_DIR}"

if [[ -f "${GET_GTF_MACRO_SAS}" ]]; then
  cp "${GET_GTF_MACRO_SAS}" "${GET_GTF_MACRO_UPLOAD}"
else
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
    length seqname chr chr_raw source $64 feature $32 score $32 strand $4 frame $8 attribute $32767;
    length gene_id gene_name transcript_id transcript_name gene_type transcript_type exon_id exon_number level $256;
    length gene havana_gene havana_transcript transcript_support_level tag $256;
    length start end st en bp1 bp2 txStart txEnd 8;
    infile _gtfgz dlm='09'x dsd truncover lrecl=1048576 firstobs=1;
    input seqname :$64.
          source :$64.
          feature :$32.
          start
          end
          score :$32.
          strand :$4.
          frame :$8.
          attribute :$32767.;
    if missing(seqname) then delete;
    if substr(seqname,1,1)='#' then delete;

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

    gene_id=prxchange('s/.*gene_id "([^"]+)".*/$1/i',1,attribute);
    if gene_id=attribute then gene_id='';
    gene_name=prxchange('s/.*gene_name "([^"]+)".*/$1/i',1,attribute);
    if gene_name=attribute then gene_name='';
    transcript_id=prxchange('s/.*transcript_id "([^"]+)".*/$1/i',1,attribute);
    if transcript_id=attribute then transcript_id='';
    transcript_name=prxchange('s/.*transcript_name "([^"]+)".*/$1/i',1,attribute);
    if transcript_name=attribute then transcript_name='';
    gene_type=prxchange('s/.*gene_type "([^"]+)".*/$1/i',1,attribute);
    if gene_type=attribute then gene_type='';
    transcript_type=prxchange('s/.*transcript_type "([^"]+)".*/$1/i',1,attribute);
    if transcript_type=attribute then transcript_type='';
    exon_id=prxchange('s/.*exon_id "([^"]+)".*/$1/i',1,attribute);
    if exon_id=attribute then exon_id='';
    exon_number=prxchange('s/.*exon_number "([^"]+)".*/$1/i',1,attribute);
    if exon_number=attribute then exon_number='';
    level=prxchange('s/.*level "([^"]+)".*/$1/i',1,attribute);
    if level=attribute then level='';
    havana_gene=prxchange('s/.*havana_gene "([^"]+)".*/$1/i',1,attribute);
    if havana_gene=attribute then havana_gene='';
    havana_transcript=prxchange('s/.*havana_transcript "([^"]+)".*/$1/i',1,attribute);
    if havana_transcript=attribute then havana_transcript='';
    transcript_support_level=prxchange('s/.*transcript_support_level "([^"]+)".*/$1/i',1,attribute);
    if transcript_support_level=attribute then transcript_support_level='';
    tag=prxchange('s/.*tag "([^"]+)".*/$1/i',1,attribute);
    if tag=attribute then tag='';
    gene=coalescec(gene_name,gene_id,transcript_name,transcript_id,feature);
  run;
  filename _gtfgz clear;
%mend;
EOF
  perl -0pi -e 's/__GET_GTF_MACRO_NAME__/\Q'"${GET_GTF_MACRO_NAME}"'\E/g' "${GET_GTF_MACRO_UPLOAD}"
  echo "WARNING: ${GET_GTF_MACRO_SAS} not found; uploading an auto-generated downloader macro instead." >&2
fi

if [[ "${EMIT_LOCAL_SAS_DEBUG}" == "1" || "${LOCAL_SAS_DEBUG_ONLY}" == "1" ]]; then
  perl "${LOCAL_SAS_DEBUG_EMITTER}" \
    --mode local_gtf \
    --input "${RUN_SAS_RENDERED}" \
    --output "${LOCAL_DEBUG_SAS_RENDERED}" \
    --workdir "${WORKDIR}" \
    --deps-dir "${DEPS_DIR}" \
    --data-gz "${DATA_GZ}" \
    --gtf-subset-gz "${LOCAL_GTF_SUBSET_GZ}" \
    --top-hits-csv "${CSV_OUT}" \
    --gtf-macro-upload "${GET_GTF_MACRO_UPLOAD}" \
    --gtf-local-dataset "${GTF_LOCAL_DSD}" \
    --output-html-basename "${OUTPUT_HTML_BASENAME}" >/dev/null
  echo "[local-sas] Emitted local-SAS debug script: ${LOCAL_DEBUG_SAS_RENDERED}"
fi

if [[ "${LOCAL_SAS_DEBUG_ONLY}" == "1" ]]; then
  echo "[local-sas] LOCAL_SAS_DEBUG_ONLY=1, skipping SAS ODA submit."
  exit 0
fi

generate_top_hits_csv_for_batching() {
  local prep_run_sas_rendered="${WORKDIR}/run_sas_oda_local_top_hits_with_gtf.${stamp}.prep.sas"
  local prep_output_html_basename="${OUTPUT_HTML_BASENAME%.html}.prep.html"
  local prep_output_html="${WORKDIR}/${prep_output_html_basename}"

  echo "[prep] No local top-hits CSV is available yet. Running a prep-only SAS pass to export the hit list before batching..."
  render_gtf_runner \
    "${prep_run_sas_rendered}" \
    "${prep_output_html_basename}" \
    "${LOCAL_TOP_HITS_CSV_BASENAME}" \
    "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" \
    "1"

  run_oda_helper \
    --file "${prep_run_sas_rendered}" \
    --output-prefix "${RUN_PREFIX}_prep"

  run_oda_helper \
    --download-file "~/${LOCAL_TOP_HITS_CSV_BASENAME}" \
    --download-local-path "${CSV_OUT}" \
    --output-prefix "download_local_hits_with_gtf_prep_csv_${stamp}" || true
  if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" ]]; then
    run_oda_helper \
      --download-file "~/${TOP_HIT_LD_AUDIT_BASENAME}" \
      --download-local-path "${LD_AUDIT_OUT}" \
      --output-prefix "download_local_hits_with_gtf_prep_ld_audit_${stamp}" || true
  fi

  rm -f "${prep_run_sas_rendered}" "${prep_output_html}"
  if [[ -s "${CSV_OUT}" ]]; then
    LOCAL_TOP_HITS_INPUT_CSV_BASENAME="${LOCAL_TOP_HITS_CSV_BASENAME}"
    render_gtf_runner \
      "${RUN_SAS_RENDERED}" \
      "${OUTPUT_HTML_BASENAME}" \
      "${LOCAL_TOP_HITS_CSV_BASENAME}" \
      "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" \
      "0"
    return 0
  fi
  return 1
}

write_batched_html_index() {
  local completed_parts="$1"
  local idx
  : > "${HTML_OUT}"
  echo '<!doctype html>' >> "${HTML_OUT}"
  echo "<html><head><meta charset=\"utf-8\"><title>${LOCAL_GTF_HTML_TITLE}</title></head>" >> "${HTML_OUT}"
  echo '<body style="font-family:Arial,Helvetica,sans-serif;margin:24px">' >> "${HTML_OUT}"
  echo "<h1 style=\"font-size:20px\">${LOCAL_GTF_HTML_TITLE}</h1>" >> "${HTML_OUT}"
  echo "<p>Top hits were split into ${completed_parts} batch runs to keep the SAS ODA job size manageable.</p>" >> "${HTML_OUT}"
  echo '<ul>' >> "${HTML_OUT}"
  idx=1
  while [[ "${idx}" -le "${completed_parts}" ]]; do
    echo "<li><a href=\"${OUTPUT_HTML_BASENAME%.html}_part${idx}.html\">Part ${idx}</a></li>" >> "${HTML_OUT}"
    idx=$((idx+1))
  done
  echo '</ul>' >> "${HTML_OUT}"
  if [[ -s "${CSV_OUT}" ]]; then
    echo "<p><a href=\"$(basename "${CSV_OUT}")\">Combined top-hit CSV</a></p>" >> "${HTML_OUT}"
  fi
  echo '</body></html>' >> "${HTML_OUT}"
}

# Build the complete upload inventory locally before opening SASPy. The ODA
# helper processes repeated --upload-file arguments through one SAS session,
# including same-size reuse checks and post-upload size verification.
declare -a bulk_upload_args=()
declare -a bulk_upload_alias_paths=()
queue_bulk_oda_upload() {
  local local_path="$1"
  local remote_basename="$2"
  local label="$3"
  local upload_path="${local_path}"
  [[ -s "${local_path}" ]] || return 0
  if [[ "$(basename "${local_path}")" != "${remote_basename}" ]]; then
    mkdir -p "${ODA_UPLOAD_ALIAS_DIR}"
    upload_path="${ODA_UPLOAD_ALIAS_DIR}/${remote_basename}"
    cp -f "${local_path}" "${upload_path}"
    bulk_upload_alias_paths+=("${upload_path}")
  fi
  bulk_upload_args+=(--upload-file "${upload_path}")
  echo "[manifest] ${label}: $(basename "${local_path}") -> ${remote_basename}"
}

if [[ "${ASSUME_REMOTE_GTF_SUPPORT_READY}" == "1" ]]; then
  echo "[manifest] Static local-GTF support macros are declared ready remotely."
else
  [[ -f "${SNP_LOCAL_MACRO_SAS}" ]] &&
    queue_bulk_oda_upload "${SNP_LOCAL_MACRO_SAS}" "$(basename "${SNP_LOCAL_MACRO_SAS}")" "static support"
  [[ -f "${MAP_GRP_ASSOC_MACRO_SAS}" ]] &&
    queue_bulk_oda_upload "${MAP_GRP_ASSOC_MACRO_SAS}" "$(basename "${MAP_GRP_ASSOC_MACRO_SAS}")" "static support"
  [[ -f "${MULT_GSCATTER_GENE_MACRO_SAS}" ]] &&
    queue_bulk_oda_upload "${MULT_GSCATTER_GENE_MACRO_SAS}" "$(basename "${MULT_GSCATTER_GENE_MACRO_SAS}")" "static support"
  [[ -f "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}" ]] &&
    queue_bulk_oda_upload "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}" "$(basename "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}")" "static support"
  queue_bulk_oda_upload "${PATCHED_LATTICE_MACRO_SAS}" "$(basename "${PATCHED_LATTICE_MACRO_SAS}")" "static support"
  queue_bulk_oda_upload "${TOP_HIT_DIST_MACRO_SAS}" "$(basename "${TOP_HIT_DIST_MACRO_SAS}")" "static support"
  queue_bulk_oda_upload "${TOP_HIT_LD_MACRO_SAS}" "$(basename "${TOP_HIT_LD_MACRO_SAS}")" "static support"
  queue_bulk_oda_upload "${HAPLOREG_LD_QUERY_MACRO_SAS}" "$(basename "${HAPLOREG_LD_QUERY_MACRO_SAS}")" "static support"
  [[ -n "${TOP_HIT_LD_CACHE_TSV}" ]] &&
    queue_bulk_oda_upload "${TOP_HIT_LD_CACHE_TSV}" "${TOP_HIT_LD_CACHE_BASENAME}" "LD cache"
fi

if [[ "${ASSUME_REMOTE_GTF_DYNAMIC_INPUTS_READY}" == "1" ]]; then
  echo "[manifest] Dynamic local-GTF inputs are declared ready remotely."
else
  if [[ -s "${CSV_OUT}" && -n "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME:-}" ]]; then
    queue_bulk_oda_upload "${CSV_OUT}" "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" "target/top-hit CSV"
  fi
  queue_bulk_oda_upload "${GET_GTF_MACRO_UPLOAD}" "${GET_GTF_MACRO_BASENAME}" "GTF import macro"
  queue_bulk_oda_upload "${LOCAL_GTF_SUBSET_GZ}" "${REMOTE_GTF_BASENAME}" "indexed local GTF subset"
fi

if [[ "${SKIP_DATA_UPLOAD}" == "1" ]]; then
  echo "[manifest] GWAS subset is declared ready remotely: ${REMOTE_DATA_BASENAME}"
elif [[ "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" && "${KEEP_REMOTE_PLOT_DATA}" == "1" ]] \
    && remote_data_matches_local_size; then
  echo "[manifest] Reusing size-verified remote GWAS subset: ${REMOTE_DATA_BASENAME}"
else
  queue_bulk_oda_upload "${DATA_GZ}" "${REMOTE_DATA_BASENAME}" "GWAS plotting subset"
fi

if [[ "${ODA_TRANSFER_MANIFEST_ONLY:-0}" == "1" ]]; then
  echo "[manifest] ODA_TRANSFER_MANIFEST_ONLY=1; planned $(( ${#bulk_upload_args[@]} / 2 )) upload file(s) and will not connect to SAS ODA."
  if [[ "${#bulk_upload_alias_paths[@]}" -gt 0 ]]; then
    rm -f "${bulk_upload_alias_paths[@]}"
  fi
  exit 0
fi

if [[ "${#bulk_upload_args[@]}" -gt 0 ]]; then
  echo "[1-3/5] Upload manifest contains $(( ${#bulk_upload_args[@]} / 2 )) file(s); transferring/reusing them in one SASPy connection..."
  bulk_reuse_arg="--skip-upload-if-same"
  if [[ "${platform_is_linux}" == "1" && "${FORCE_DYNAMIC_GTF_SUPPORT_UPLOADS_ON_LINUX}" == "1" ]]; then
    bulk_reuse_arg="--no-skip-upload-if-same"
  fi
  oda_upload_many "upload_local_hits_with_gtf_manifest_${stamp}"     "${bulk_upload_args[@]}" "${bulk_reuse_arg}"
else
  echo "[1-3/5] Upload manifest is empty; all inputs were explicitly declared ready remotely."
fi
if [[ "${#bulk_upload_alias_paths[@]}" -gt 0 ]]; then
  rm -f "${bulk_upload_alias_paths[@]}"
fi

# Retain the former per-file implementation below as a compatibility reference,
# but do not execute it; the manifest path above replaces it.
if [[ "0" == "1" ]]; then
support_uploads_performed=0
upload_support_file_if_needed() {
  local local_path="$1"
  local remote_basename="$2"
  local label="$3"
  local upload_path
  if [[ ! -f "${local_path}" && ! -s "${local_path}" ]]; then
    return 1
  fi
  if [[ "${label}" == "[dynamic]" && "${platform_is_linux}" == "1" && "${FORCE_DYNAMIC_GTF_SUPPORT_UPLOADS_ON_LINUX}" == "1" && "${remote_basename}" == "${REMOTE_GTF_BASENAME}" ]]; then
    if [[ "${support_uploads_performed}" -eq 0 ]]; then
      echo "[1-2c/5] Uploading local-top-hit GTF support files to SAS ODA..."
    fi
    echo "${label} Linux portable mode: uploading $(basename "${local_path}") to SAS ODA home as ${remote_basename} without remote size preflight..."
    upload_path="${local_path}"
    if [[ "$(basename "${local_path}")" != "${remote_basename}" ]]; then
      mkdir -p "${ODA_UPLOAD_ALIAS_DIR}"
      upload_path="${ODA_UPLOAD_ALIAS_DIR}/${remote_basename}"
      cp -f "${local_path}" "${upload_path}"
    fi
    run_oda_helper \
      --upload-file "${upload_path}" \
      --output-prefix "upload_local_hits_with_gtf_support_${stamp}"
    if [[ "${upload_path}" != "${local_path}" ]]; then
      rm -f "${upload_path}"
    fi
    support_uploads_performed=1
    return 0
  fi
  if remote_home_file_matches_local_size "${local_path}" "${remote_basename}"; then
    echo "[bulk] Reusing existing remote file in SAS ODA home: ${remote_basename}"
    return 1
  fi
  if [[ "${support_uploads_performed}" -eq 0 ]]; then
    echo "[1-2c/5] Uploading local-top-hit GTF support files to SAS ODA..."
  fi
  upload_home_file_if_needed "${label}" "${local_path}" "${remote_basename}" "upload_local_hits_with_gtf_support_${stamp}"
  support_uploads_performed=1
  return 0
}

upload_dynamic_local_gtf_inputs_if_needed() {
  local dynamic_uploads_performed=0
  local -a dynamic_bulk_upload_args=()
  local -a dynamic_alias_paths=()

  if [[ "${ASSUME_REMOTE_GTF_DYNAMIC_INPUTS_READY}" == "1" ]]; then
    echo "[1-2c/5] Assuming dynamic local-top-hit GTF inputs are already present in SAS ODA home."
    return 0
  fi

  if [[ "${platform_is_linux}" == "1" && "${FORCE_DYNAMIC_GTF_SUPPORT_UPLOADS_ON_LINUX}" == "1" ]]; then
    queue_dynamic_upload_for_linux() {
      local local_path="$1"
      local remote_basename="$2"
      local upload_path="${local_path}"
      [[ -s "${local_path}" ]] || return 0
      echo "[dynamic] Linux portable mode: queueing $(basename "${local_path}") for upload to SAS ODA home as ${remote_basename}..."
      if [[ "$(basename "${local_path}")" != "${remote_basename}" ]]; then
        mkdir -p "${ODA_UPLOAD_ALIAS_DIR}"
        upload_path="${ODA_UPLOAD_ALIAS_DIR}/${remote_basename}"
        cp -f "${local_path}" "${upload_path}"
        dynamic_alias_paths+=("${upload_path}")
      fi
      dynamic_bulk_upload_args+=(--upload-file "${upload_path}")
      dynamic_uploads_performed=1
    }

    if [[ -s "${CSV_OUT}" && -n "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME:-}" ]]; then
      queue_dynamic_upload_for_linux "${CSV_OUT}" "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}"
    fi
    if [[ -s "${GET_GTF_MACRO_UPLOAD}" ]]; then
      queue_dynamic_upload_for_linux "${GET_GTF_MACRO_UPLOAD}" "${GET_GTF_MACRO_BASENAME}"
    fi
    if [[ -s "${LOCAL_GTF_SUBSET_GZ}" ]]; then
      queue_dynamic_upload_for_linux "${LOCAL_GTF_SUBSET_GZ}" "${REMOTE_GTF_BASENAME}"
    fi

    if [[ "${dynamic_uploads_performed}" -eq 1 ]]; then
      if [[ "${support_uploads_performed}" -eq 0 ]]; then
        echo "[1-2c/5] Uploading local-top-hit GTF support files to SAS ODA..."
      fi
      run_oda_helper "${dynamic_bulk_upload_args[@]}" --output-prefix "upload_local_hits_with_gtf_support_${stamp}"
      support_uploads_performed=1
      if [[ "${#dynamic_alias_paths[@]}" -gt 0 ]]; then
        rm -f "${dynamic_alias_paths[@]}"
      fi
    fi
    return 0
  fi

  if [[ -s "${CSV_OUT}" && -n "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME:-}" ]]; then
    upload_support_file_if_needed "${CSV_OUT}" "${LOCAL_TOP_HITS_INPUT_CSV_BASENAME}" "[dynamic]" && dynamic_uploads_performed=1 || true
  fi

  if [[ -s "${GET_GTF_MACRO_UPLOAD}" ]]; then
    upload_support_file_if_needed "${GET_GTF_MACRO_UPLOAD}" "${GET_GTF_MACRO_BASENAME}" "[dynamic]" && dynamic_uploads_performed=1 || true
  fi

  if [[ -s "${LOCAL_GTF_SUBSET_GZ}" ]]; then
    upload_support_file_if_needed "${LOCAL_GTF_SUBSET_GZ}" "${REMOTE_GTF_BASENAME}" "[dynamic]" && dynamic_uploads_performed=1 || true
  fi

  return 0
}

if [[ "${ASSUME_REMOTE_GTF_SUPPORT_READY}" == "1" ]]; then
  echo "[1-2c/5] Assuming static local-top-hit GTF support macros are already present in SAS ODA home."
else
  if [[ -f "${SNP_LOCAL_MACRO_SAS}" ]]; then
    upload_support_file_if_needed "${SNP_LOCAL_MACRO_SAS}" "$(basename "${SNP_LOCAL_MACRO_SAS}")" "[bulk]" || true
  else
    echo "WARNING: Local SNP_Local_Manhattan_With_GTF macro not found: ${SNP_LOCAL_MACRO_SAS}" >&2
  fi
  if [[ -f "${MAP_GRP_ASSOC_MACRO_SAS}" ]]; then
    upload_support_file_if_needed "${MAP_GRP_ASSOC_MACRO_SAS}" "$(basename "${MAP_GRP_ASSOC_MACRO_SAS}")" "[bulk]" || true
  fi
  if [[ -f "${MULT_GSCATTER_GENE_MACRO_SAS}" ]]; then
    upload_support_file_if_needed "${MULT_GSCATTER_GENE_MACRO_SAS}" "$(basename "${MULT_GSCATTER_GENE_MACRO_SAS}")" "[bulk]" || true
  fi
  if [[ -f "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}" ]]; then
    upload_support_file_if_needed "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}" "$(basename "${ADJ_CLOSE_GENE_GRP_MACRO_SAS}")" "[bulk]" || true
  fi
  upload_support_file_if_needed "${PATCHED_LATTICE_MACRO_SAS}" "$(basename "${PATCHED_LATTICE_MACRO_SAS}")" "[bulk]" || true
  upload_support_file_if_needed "${TOP_HIT_DIST_MACRO_SAS}" "$(basename "${TOP_HIT_DIST_MACRO_SAS}")" "[bulk]" || true
  upload_support_file_if_needed "${TOP_HIT_LD_MACRO_SAS}" "$(basename "${TOP_HIT_LD_MACRO_SAS}")" "[bulk]" || true
  upload_support_file_if_needed "${HAPLOREG_LD_QUERY_MACRO_SAS}" "$(basename "${HAPLOREG_LD_QUERY_MACRO_SAS}")" "[bulk]" || true
  if [[ -n "${TOP_HIT_LD_CACHE_TSV}" ]]; then
    upload_support_file_if_needed "${TOP_HIT_LD_CACHE_TSV}" "${TOP_HIT_LD_CACHE_BASENAME}" "[bulk]" || true
  fi
  if [[ "${support_uploads_performed}" -eq 0 ]]; then
    echo "[1-2c/5] Reusing all local-top-hit GTF support files already present in SAS ODA home."
  fi
fi

upload_dynamic_local_gtf_inputs_if_needed

if [[ "${SKIP_DATA_UPLOAD}" == "1" ]]; then
  echo "[3/5] Reusing already-uploaded gzipped local-top-hit subset in SAS ODA: ${REMOTE_DATA_BASENAME}"
elif [[ "${KEEP_REMOTE_PLOT_DATA}" == "1" ]] && remote_data_matches_local_size; then
  echo "[3/5] Keeping and reusing existing remote local-top-hit subset in SAS ODA: ${REMOTE_DATA_BASENAME}"
else
  echo "[3/5] Uploading gzipped local-top-hit subset to SAS ODA..."
  if remote_data_known_to_oda && ! remote_data_matches_local_size; then
    echo "[repair] Existing remote file has the wrong size and will be replaced."
    delete_partial_remote_data
  fi
  # Large GWAS subset uploads are more reliable through a one-shot ODA
  # connection than through the persistent session server.
  upload_data_with_integrity_check
fi

fi

GTF_SUBMIT_MAX_ATTEMPTS="${GTF_SUBMIT_MAX_ATTEMPTS:-5}"
GTF_SUBMIT_RETRY_SLEEP_SECONDS="${GTF_SUBMIT_RETRY_SLEEP_SECONDS:-10}"
BATCH_SIZE="${LOCAL_MAX_HITS_PER_FIG:-4}"
if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" \
    && -z "${TARGET_SNP_LIST}" && ! -s "${TOP_HIT_LD_LEADS_TSV}" ]]; then
  echo "[prep] Running LD clumping before local-GTF batching."
  if [[ ( "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "heatmap" || "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "both" ) \
      && "${LOCAL_SAS_DEBUG_ONLY}" != "1" \
      && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" ]]; then
    # The earlier CSV contains candidates. Require the prep pass to replace it
    # with LD-pruned leads before spawning one signed-LD plot per locus.
    rm -f "${CSV_OUT}"
    generate_top_hits_csv_for_batching
    [[ -s "${CSV_OUT}" ]] || { echo "ERROR: SAS LD clumping produced no selected-hit CSV." >&2; exit 1; }
  else
    generate_top_hits_csv_for_batching || true
  fi
elif [[ ! -s "${CSV_OUT}" ]]; then
  generate_top_hits_csv_for_batching || true
fi
if [[ -z "${TARGET_SNP_LIST}" \
    && ( "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "heatmap" || "${GTF_LD_DISPLAY_MODE_NORMALIZED}" == "both" ) \
    && "${LOCAL_SAS_DEBUG_ONLY}" != "1" \
    && "${ODA_TRANSFER_MANIFEST_ONLY:-0}" != "1" ]]; then
  dispatch_selected_signed_ld_gtf
  exit 0
fi
if [[ -f "${CSV_OUT}" && -s "${CSV_OUT}" ]]; then
  total_hits="$(($(wc -l < "${CSV_OUT}") - 1))"
  if [[ "${total_hits}" -gt "${BATCH_SIZE}" ]]; then
    echo "[batch] Detected ${total_hits} local-top-hit rows in ${CSV_OUT}. Splitting into batches of ${BATCH_SIZE} hits..."
    header_line="$(head -n1 "${CSV_OUT}")"
    mkdir -p "${RUN_LOG_DIR}"
    rm -f "${RUN_LOG_DIR}"/hits_part_*
    if [[ -n "${TARGET_SNP_LIST}" ]]; then
      echo "[batch] Packing explicit targets by overlapping locus; a locus will not be split across figures."
      perl -e '
        use strict;
        use warnings;
        my ($csv, $prefix, $batch_size, $window_bp) = @ARGV;
        $batch_size = int($batch_size || 1);
        $batch_size = 1 if $batch_size < 1;
        $window_bp = 0 + ($window_bp || 0);
        open my $fh, q{<}, $csv or die "Cannot open $csv: $!\n";
        my $header = <$fh>;
        defined $header or exit 0;
        chomp $header;
        $header =~ s/\r$//;
        my @h = split /,/, $header, -1;
        my %idx = map { $h[$_] => $_ } 0 .. $#h;
        die "Target CSV is missing CHR/BP columns\n" unless exists $idx{CHR} && exists $idx{BP};
        my @rows;
        my $input_order = 0;
        while (my $line = <$fh>) {
          chomp $line;
          $line =~ s/\r$//;
          next unless length $line;
          my @f = split /,/, $line, -1;
          next unless defined($f[$idx{CHR}]) && defined($f[$idx{BP}]);
          next unless length($f[$idx{CHR}]) && $f[$idx{BP}] =~ /^\d+(?:\.\d+)?$/;
          push @rows, {
            line => $line,
            chr => $f[$idx{CHR}],
            bp => 0 + $f[$idx{BP}],
            input_order => $input_order++,
          };
        }
        close $fh;
        exit 0 unless @rows;
        my @sorted = sort {
          my $chr_cmp = ($a->{chr} =~ /^\d+$/ && $b->{chr} =~ /^\d+$/)
            ? ($a->{chr} <=> $b->{chr})
            : ($a->{chr} cmp $b->{chr});
          $chr_cmp || $a->{bp} <=> $b->{bp} || $a->{input_order} <=> $b->{input_order}
        } @rows;
        my @loci;
        for my $row (@sorted) {
          if (!@loci
              || $loci[-1]{chr} ne $row->{chr}
              || ($row->{bp} - $window_bp) > $loci[-1]{window_end}) {
            push @loci, {
              chr => $row->{chr},
              window_end => $row->{bp} + $window_bp,
              first_order => $row->{input_order},
              rows => [],
            };
          }
          push @{ $loci[-1]{rows} }, $row;
          my $row_end = $row->{bp} + $window_bp;
          $loci[-1]{window_end} = $row_end if $row_end > $loci[-1]{window_end};
          $loci[-1]{first_order} = $row->{input_order}
            if $row->{input_order} < $loci[-1]{first_order};
        }
        @loci = sort { $a->{first_order} <=> $b->{first_order} } @loci;
        my (@batches, @current);
        for my $locus (@loci) {
          my @locus_rows = sort { $a->{input_order} <=> $b->{input_order} } @{ $locus->{rows} };
          if (@current && @current + @locus_rows > $batch_size) {
            push @batches, [@current];
            @current = ();
          }
          push @current, @locus_rows;
        }
        push @batches, [@current] if @current;
        for my $i (0 .. $#batches) {
          my $path = $prefix . sprintf(q{%04d}, $i + 1);
          open my $out, q{>}, $path or die "Cannot write $path: $!\n";
          print {$out} $_->{line}, "\n" for @{ $batches[$i] };
          close $out;
        }
      ' "${CSV_OUT}" "${RUN_LOG_DIR}/hits_part_" "${BATCH_SIZE}" "${LOCAL_GTF_WINDOW_BP}"
    else
      tail -n +2 "${CSV_OUT}" | split -l "${BATCH_SIZE}" - "${RUN_LOG_DIR}/hits_part_"
    fi

    batch_upload_args=()
    part=1
    for partfile in "${RUN_LOG_DIR}"/hits_part_*; do
      [[ -f "${partfile}" ]] || continue
      batch_remote_csv="${LOCAL_TOP_HITS_CSV_BASENAME%.csv}_part${part}.csv"
      batch_csv="${WORKDIR}/${batch_remote_csv}"
      printf '%s\n' "${header_line}" > "${batch_csv}"
      cat "${partfile}" >> "${batch_csv}"
      batch_upload_args+=(--upload-file "${batch_csv}")
      part=$((part + 1))
    done
    if [[ "${#batch_upload_args[@]}" -gt 0 ]]; then
      batch_upload_count="${#batch_upload_args[@]}"
      batch_upload_count=$((batch_upload_count / 2))
      echo "[batch manifest] Uploading/reusing ${batch_upload_count} batch CSV file(s) in one SASPy connection..."
      oda_upload_many "upload_top_hits_batches_${stamp}" "${batch_upload_args[@]}"
    fi

    part=1
    for partfile in "${RUN_LOG_DIR}"/hits_part_*; do
      [[ -f "${partfile}" ]] || continue
      batch_remote_csv="${LOCAL_TOP_HITS_CSV_BASENAME%.csv}_part${part}.csv"
      batch_csv="${WORKDIR}/${batch_remote_csv}"
      batch_output_html_basename="${OUTPUT_HTML_BASENAME%.html}_part${part}.html"
      batch_output_html="${WORKDIR}/${batch_output_html_basename}"
      batch_raw_html="${batch_output_html%.html}.sasraw.html"
      batch_png="${batch_output_html%.html}.png"
      batch_run_sas_rendered="${WORKDIR}/run_sas_oda_local_top_hits_with_gtf.${stamp}.part${part}.sas"
      batch_run_prefix="${RUN_PREFIX}_part${part}"
      batch_run_log_dir="${WORKDIR}/${batch_run_prefix}"
      batch_run_log_file="${batch_run_log_dir}/output.html.info.txt"
      batch_submit_attempt=1
      batch_include_preflight_enabled="${BATCH_INCLUDE_PREFLIGHT_ENABLED}"
      batch_include_preflight_refresh_remote="${BATCH_INCLUDE_PREFLIGHT_REFRESH_REMOTE}"
      if [[ "${part}" -eq 1 ]]; then
        batch_include_preflight_enabled="${BATCH1_INCLUDE_PREFLIGHT_ENABLED}"
        batch_include_preflight_refresh_remote="${BATCH1_INCLUDE_PREFLIGHT_REFRESH_REMOTE}"
      fi

      printf '%s\n' "${header_line}" > "${batch_csv}"
      cat "${partfile}" >> "${batch_csv}"

      echo "[batch ${part}] Batch CSV was included in the precomputed bulk upload manifest: ${batch_remote_csv}"

      render_gtf_runner \
        "${batch_run_sas_rendered}" \
        "${batch_output_html_basename}" \
        "${batch_remote_csv}" \
        "${batch_remote_csv}" \
        "0"

      while :; do
        rm -f "${batch_run_log_file}"
        batch_submit_rc=0
        if run_gtf_submit_for_file "${batch_run_sas_rendered}" "${batch_run_prefix}" "${batch_include_preflight_enabled}" "${batch_include_preflight_refresh_remote}"; then
          batch_submit_rc=0
        else
          batch_submit_rc=$?
          echo "[batch ${part}] GTF SAS submit attempt ${batch_submit_attempt} exited with status ${batch_submit_rc}."
        fi
        if sas_oda_report_space_exhaustion "${batch_run_log_file}" "local-GTF batch ${part} submit attempt ${batch_submit_attempt}"; then
          exit "${SAS_ODA_SPACE_EXHAUSTION_EXIT_CODE:-73}"
        fi
        if sas_oda_report_native_abort "${batch_submit_rc}" "${batch_run_log_dir}/output.run.status.json" "local-GTF batch ${part} submit attempt ${batch_submit_attempt}"; then
          exit 134
        fi
        if sas_oda_report_remote_termination "${batch_run_log_file}" "${batch_run_log_dir}/output.run.status.json" "local-GTF batch ${part} submit attempt ${batch_submit_attempt}" "${batch_submit_rc}"; then
          if recover_remote_html_after_session_termination \
            "${batch_output_html_basename}" \
            "${batch_output_html}" \
            "${batch_png}" \
            "recover_local_gtf_after_termination_${stamp}_part${part}"; then
            batch_submit_rc=0
            break
          fi
          exit "${SAS_ODA_REMOTE_TERMINATION_EXIT_CODE:-74}"
        fi
        if gtf_log_has_terminal_failure "${batch_run_log_file}"; then
          echo "ERROR: Batch ${part} SAS log contains a deterministic terminal error; preserving the log and not retrying: ${batch_run_log_file}" >&2
          exit 1
        fi
        if [[ "${batch_submit_rc}" -eq 0 ]] && ! gtf_submit_needs_retry_for_log "${batch_run_log_file}"; then
          break
        fi
        if [[ "${batch_submit_attempt}" -ge "${GTF_SUBMIT_MAX_ATTEMPTS}" ]]; then
          if [[ "${batch_submit_rc}" -ne 0 ]]; then
            echo "ERROR: Batch ${part} GTF SAS submit failed with status ${batch_submit_rc} after ${batch_submit_attempt} attempt(s)." >&2
          else
            echo "ERROR: Batch ${part} GTF SAS submit log still looks incomplete after ${batch_submit_attempt} attempt(s): ${batch_run_log_file}" >&2
          fi
          exit 1
        fi
        if [[ "${batch_submit_rc}" -ne 0 ]]; then
          echo "[batch ${part}] GTF SAS submit attempt ${batch_submit_attempt} failed or timed out; retrying attempt $((batch_submit_attempt + 1))/${GTF_SUBMIT_MAX_ATTEMPTS} after ${GTF_SUBMIT_RETRY_SLEEP_SECONDS}s..."
        else
          echo "[batch ${part}] GTF SAS submit attempt ${batch_submit_attempt} looked incomplete; retrying attempt $((batch_submit_attempt + 1))/${GTF_SUBMIT_MAX_ATTEMPTS} after ${GTF_SUBMIT_RETRY_SLEEP_SECONDS}s..."
        fi
        sleep "${GTF_SUBMIT_RETRY_SLEEP_SECONDS}"
        batch_submit_attempt=$((batch_submit_attempt + 1))
      done

      if gtf_log_has_terminal_failure "${batch_run_log_file}"; then
        echo "ERROR: Batch ${part} SAS log shows a terminal failure before HTML download: ${batch_run_log_file}" >&2
        exit 1
      fi

      recover_html_from_submit_artifacts_for_logdir "${batch_run_log_dir}" "${batch_output_html}" || true
      batch_remote_png_path="$(extract_remote_png_path_from_log_file "${batch_run_log_file}" || true)"
      batch_download_args=()
      if [[ ! -s "${batch_output_html}" ]]; then
        batch_download_args+=(--download-file "~/${batch_output_html_basename}" --download-local-path "${batch_output_html}")
      fi
      if [[ -n "${batch_remote_png_path}" ]]; then
        batch_download_args+=(--download-file "${batch_remote_png_path}" --download-local-path "${batch_png}")
      fi
      if [[ "${#batch_download_args[@]}" -gt 0 ]]; then
        oda_download_many_with_timeout \
          "${ODA_RESULT_DOWNLOAD_TIMEOUT_SECONDS}" \
          "${ODA_RESULT_DOWNLOAD_TIMEOUT_GRACE_SECONDS}" \
          "download_local_hits_with_gtf_results_${stamp}_part${part}" \
          "${batch_download_args[@]}" || true
      fi

      recover_html_from_submit_artifacts_for_logdir "${batch_run_log_dir}" "${batch_output_html}" || true
      if [[ ! -s "${batch_png}" ]]; then
        download_remote_png_to_path_if_reported \
          "${batch_remote_png_path}" \
          "${batch_png}" \
          "download_local_hits_with_gtf_png_${stamp}_part${part}" || true
      fi
      build_completed_html_from_png_assets_if_available \
        "${batch_output_html}" \
        "${batch_png}" \
        "${batch_raw_html}" \
        "${batch_csv}" \
        "${LOCAL_GTF_HTML_TITLE} (Part ${part})" \
        "Local top-hit GTF plot (Part ${part})" || true

      if [[ ! -s "${batch_png}" ]]; then
        echo "ERROR: Batch ${part} SAS completed without a downloadable or embedded PNG: ${batch_run_log_file}" >&2
        exit 1
      fi

      if [[ ! -s "${batch_output_html}" ]]; then
        echo "ERROR: Batch ${part} expected downloaded HTML was not created or is empty: ${batch_output_html}" >&2
        echo "ERROR: Check the saved batch log: ${batch_run_log_file}" >&2
        exit 1
      fi

      echo "[batch ${part}] Wrote batch HTML: ${batch_output_html}"

      if [[ "${CLEAN_ODA_INPUT}" == "1" ]]; then
        queue_oda_delete "${batch_remote_csv}"
      fi

      part=$((part+1))
    done

    completed_parts=$((part-1))
    write_batched_html_index "${completed_parts}"

    if [[ "${KEEP_REMOTE_PLOT_DATA}" == "1" ]]; then
      echo "[cleanup] Keeping uploaded gz input in SAS ODA because KEEP_REMOTE_PLOT_DATA=${KEEP_REMOTE_PLOT_DATA}."
    elif [[ "${CLEAN_ODA_INPUT}" == "1" ]]; then
      echo "[cleanup] Queueing uploaded gz input for SAS ODA cleanup..."
      queue_oda_delete "${REMOTE_DATA_BASENAME}"
    else
      echo "[cleanup] Keeping uploaded gz input in SAS ODA because CLEAN_ODA_INPUT=${CLEAN_ODA_INPUT}."
    fi

    cleanup_remote_generated_outputs
    cleanup_remote_local_gtf_subset
    flush_oda_delete_manifest
    echo "Done."
    echo "Downloaded HTML index: ${HTML_OUT}"
    if [[ "${OPEN_RESULT}" == "1" ]]; then
      open_html_result "${HTML_OUT}" || true
    else
      echo "Not opening result because OPEN_RESULT=${OPEN_RESULT}."
    fi
    exit 0
  fi
fi

echo "[4/5] Running SAS local top-hits gene-track plot..."
clear_stale_remote_expected_outputs
gtf_submit_attempt=1
while :; do
  rm -f "${RUN_LOG_FILE}"
  gtf_submit_rc=0
  if run_gtf_submit; then
    gtf_submit_rc=0
  else
    gtf_submit_rc=$?
    echo "[4b/5] GTF SAS submit attempt ${gtf_submit_attempt} exited with status ${gtf_submit_rc}."
  fi
  if sas_oda_report_space_exhaustion "${RUN_LOG_FILE}" "local-GTF SAS submit attempt ${gtf_submit_attempt}"; then
    exit "${SAS_ODA_SPACE_EXHAUSTION_EXIT_CODE:-73}"
  fi
  if sas_oda_report_native_abort "${gtf_submit_rc}" "${RUN_LOG_DIR}/output.run.status.json" "local-GTF SAS submit attempt ${gtf_submit_attempt}"; then
    exit 134
  fi
  if sas_oda_report_remote_termination "${RUN_LOG_FILE}" "${RUN_LOG_DIR}/output.run.status.json" "local-GTF SAS submit attempt ${gtf_submit_attempt}" "${gtf_submit_rc}"; then
    if recover_remote_html_after_session_termination \
      "${OUTPUT_HTML_BASENAME}" \
      "${HTML_OUT}" \
      "${PNG_OUT}" \
      "recover_local_gtf_after_termination_${stamp}"; then
      gtf_submit_rc=0
      break
    fi
    exit "${SAS_ODA_REMOTE_TERMINATION_EXIT_CODE:-74}"
  fi
  if gtf_log_has_terminal_failure "${RUN_LOG_FILE}"; then
    echo "ERROR: SAS log contains a deterministic terminal error; preserving the log and not retrying: ${RUN_LOG_FILE}" >&2
    exit 1
  fi
  if [[ "${gtf_submit_rc}" -eq 0 ]] && ! gtf_submit_needs_retry; then
    break
  fi
  if [[ "${gtf_submit_attempt}" -ge "${GTF_SUBMIT_MAX_ATTEMPTS}" ]]; then
    if [[ "${gtf_submit_rc}" -ne 0 ]]; then
      echo "ERROR: GTF SAS submit failed with status ${gtf_submit_rc} after ${gtf_submit_attempt} attempt(s)." >&2
    else
      echo "ERROR: GTF SAS submit log still looks incomplete after ${gtf_submit_attempt} attempts: ${RUN_LOG_FILE}" >&2
    fi
    exit 1
  fi
  if [[ "${gtf_submit_rc}" -ne 0 ]]; then
    echo "[4b/5] GTF SAS submit attempt ${gtf_submit_attempt} failed or timed out; retrying attempt $((gtf_submit_attempt + 1))/${GTF_SUBMIT_MAX_ATTEMPTS} after ${GTF_SUBMIT_RETRY_SLEEP_SECONDS}s..."
  else
    echo "[4b/5] GTF SAS submit attempt ${gtf_submit_attempt} looked incomplete; retrying attempt $((gtf_submit_attempt + 1))/${GTF_SUBMIT_MAX_ATTEMPTS} after ${GTF_SUBMIT_RETRY_SLEEP_SECONDS}s..."
  fi
  sleep "${GTF_SUBMIT_RETRY_SLEEP_SECONDS}"
  gtf_submit_attempt=$((gtf_submit_attempt + 1))
done

if gtf_log_has_terminal_failure "${RUN_LOG_FILE}"; then
  echo "ERROR: GTF SAS log shows a terminal failure before HTML download: ${RUN_LOG_FILE}" >&2
  exit 1
fi

echo "[5/5] Downloading self-contained HTML result..."
rm -f "${RAW_HTML_OUT}"
recover_html_from_submit_artifacts || true
if [[ -s "${HTML_OUT}" ]]; then
  echo "[recover] Using the local SAS HTML artifact saved by the submit helper; remote HTML download will be skipped unless another file is still missing."
  if [[ ! -s "${RAW_HTML_OUT}" ]]; then
    build_completed_html_from_png_if_available || true
  fi
fi
recover_csv_from_existing_local_copy || true
download_outputs_args=()
remote_png_path="$(extract_remote_png_path_from_run_log || true)"
if [[ ! -s "${HTML_OUT}" ]]; then
  download_outputs_args+=(--download-file "~/${OUTPUT_HTML_BASENAME}" --download-local-path "${HTML_OUT}")
fi
if [[ ! -s "${CSV_OUT}" ]]; then
  download_outputs_args+=(--download-file "~/${LOCAL_TOP_HITS_CSV_BASENAME}" --download-local-path "${CSV_OUT}")
fi
if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" && ! -s "${LD_AUDIT_OUT}" ]]; then
  download_outputs_args+=(--download-file "~/${TOP_HIT_LD_AUDIT_BASENAME}" --download-local-path "${LD_AUDIT_OUT}")
fi
if [[ -n "${remote_png_path}" && ! -s "${PNG_OUT}" ]]; then
  download_outputs_args+=(--download-file "${remote_png_path}" --download-local-path "${PNG_OUT}")
fi
if [[ ${#download_outputs_args[@]} -gt 0 ]]; then
  echo "[manifest] Downloading $(( ${#download_outputs_args[@]} / 4 )) file(s) in one SASPy connection."
  oda_download_many_with_timeout \
    "${ODA_RESULT_DOWNLOAD_TIMEOUT_SECONDS}" \
    "${ODA_RESULT_DOWNLOAD_TIMEOUT_GRACE_SECONDS}" \
    "download_local_hits_with_gtf_outputs_${stamp}" \
    "${download_outputs_args[@]}" || true
fi

recover_html_from_submit_artifacts || true
if [[ -s "${HTML_OUT}" && ! -s "${RAW_HTML_OUT}" ]]; then
  build_completed_html_from_png_if_available || true
fi
recover_csv_from_existing_local_copy || true
if delivered_gtf_artifact_ready; then
  echo "[recover] Final delivered local-GTF artifact is already available locally; skipping remote PNG recovery."
else
  # This is only a path-fallback retry. The normal absolute PNG path was
  # already included in the combined download manifest above.
  download_remote_png_if_reported "${remote_png_path}" || true
  build_completed_html_from_png_if_available || true
fi

if [[ ! -s "${HTML_OUT}" ]]; then
  echo "ERROR: Expected downloaded HTML was not created or is empty: ${HTML_OUT}" >&2
  exit 1
fi

if ! delivered_gtf_artifact_ready; then
  echo "ERROR: Downloaded HTML exists but contains no rendered plot content: ${HTML_OUT}" >&2
  echo "ERROR: The SAS job likely failed before producing the final figure. Check the SAS log saved under ${RUN_LOG_DIR}." >&2
  exit 1
fi

echo "Verified HTML: ${HTML_OUT} ($(wc -c < "${HTML_OUT}") bytes)"
if [[ "$(printf '%s' "${TOP_HIT_SELECTION_METHOD}" | tr '[:lower:]' '[:upper:]')" == "LD" && -s "${LD_AUDIT_OUT}" ]]; then
  echo "Verified LD audit: ${LD_AUDIT_OUT} ($(wc -c < "${LD_AUDIT_OUT}") bytes)"
fi

cleanup_remote_generated_outputs

if [[ "${KEEP_REMOTE_PLOT_DATA}" == "1" ]]; then
  echo "[cleanup] Keeping uploaded gz input in SAS ODA because KEEP_REMOTE_PLOT_DATA=${KEEP_REMOTE_PLOT_DATA}."
elif [[ "${CLEAN_ODA_INPUT}" == "1" ]]; then
  echo "[cleanup] Queueing uploaded gz input for SAS ODA cleanup..."
  queue_oda_delete "${REMOTE_DATA_BASENAME}"
else
  echo "[cleanup] Keeping uploaded gz input in SAS ODA because CLEAN_ODA_INPUT=${CLEAN_ODA_INPUT}."
fi

cleanup_remote_local_gtf_subset
flush_oda_delete_manifest

echo "Done."
echo "Downloaded HTML: ${HTML_OUT}"

if [[ "${OPEN_RESULT}" == "1" ]]; then
  open_html_result "${HTML_OUT}" || true
else
  echo "Not opening result because OPEN_RESULT=${OPEN_RESULT}."
fi
