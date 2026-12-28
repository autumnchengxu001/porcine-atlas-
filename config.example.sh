#!/usr/bin/env bash
# =====================================================
# pySCENIC 流程配置文件模板
# 使用方法：
#   cp config.example.sh config.sh
#   修改 config.sh 中的路径、样本名与数据库文件
# =====================================================

# Conda 环境（若已手动激活环境，可留空 CONDA_SH）
CONDA_SH="${CONDA_SH:-$HOME/miniconda3/etc/profile.d/conda.sh}"
CONDA_ENV="${CONDA_ENV:-pyscenic}"

# 项目根目录（默认取脚本所在目录的上一级）
SCRIPT_DIR="${SCRIPT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
BASE_DIR="${BASE_DIR:-$(cd "$SCRIPT_DIR/.." && pwd)}"

# 数据与输出目录
DB_DIR="${DB_DIR:-${BASE_DIR}/scenic_data}"
IN_DIR="${IN_DIR:-${BASE_DIR}/pyscenic_input}"
OUT_DIR="${OUT_DIR:-${BASE_DIR}/pyscenic_output}"
LOG_DIR="${LOG_DIR:-${BASE_DIR}/logs}"

# 样本列表（空格分隔，按需修改）
SAMPLES_STR="${SAMPLES_STR:-Sample1 Sample2 Sample3 Sample4}"

# 并行线程数与随机种子
NUM_WORKERS="${NUM_WORKERS:-4}"
SEED="${SEED:-777}"

# 参考数据库文件（请根据实际物种/基因组版本替换）
TF_LIST="${TF_LIST:-${DB_DIR}/allTFs_hg38.txt}"
MOTIF_RANKINGS_500BP="${MOTIF_RANKINGS_500BP:-${DB_DIR}/hg19-500bp-upstream-7species.mc9nr.genes_vs_motifs.rankings.feather}"
MOTIF_RANKINGS_10KB="${MOTIF_RANKINGS_10KB:-${DB_DIR}/hg19-tss-centered-10kb-7species.mc9nr.genes_vs_motifs.rankings.feather}"
MOTIF_ANNOTATIONS="${MOTIF_ANNOTATIONS:-${DB_DIR}/motifs-v9-nr.hgnc-m0.001-o0.0.tbl}"