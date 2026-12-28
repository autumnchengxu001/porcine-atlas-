#!/usr/bin/env bash
# =====================================================
# Step 2: cisTarget motif 富集 (ctx)
# =====================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${CONFIG_FILE:-${SCRIPT_DIR}/config.sh}"

if [ ! -f "$CONFIG_FILE" ]; then
  echo "[错误] 未找到配置文件：$CONFIG_FILE"
  exit 1
fi

# shellcheck source=/dev/null
source "$CONFIG_FILE"

if [ -n "${CONDA_SH:-}" ] && [ -f "$CONDA_SH" ]; then
  # shellcheck source=/dev/null
  source "$CONDA_SH"
  if [ -n "${CONDA_ENV:-}" ]; then
    conda activate "$CONDA_ENV"
  fi
fi

cd "$BASE_DIR" || exit 1
mkdir -p "$OUT_DIR"

# 检查数据库文件
for db_file in "$MOTIF_RANKINGS_500BP" "$MOTIF_RANKINGS_10KB" "$MOTIF_ANNOTATIONS"; do
  if [ ! -s "$db_file" ]; then
    echo "[错误] 找不到数据库文件：$db_file"
    exit 1
  fi
done

for f in $SAMPLES_STR; do
  if [ -s "$OUT_DIR/$f.ctx.csv" ]; then
    echo "[跳过] $f.ctx.csv 已存在，大小：$(du -h "$OUT_DIR/$f.ctx.csv" | cut -f1)"
    continue
  fi

  if [ ! -s "$OUT_DIR/$f.grn.tsv" ]; then
    echo "[警告] $f.grn.tsv 不存在，请先运行 01_run_grn.sh"
    continue
  fi

  if [ ! -s "$IN_DIR/$f.loom" ]; then
    echo "[警告] 输入 loom 文件不存在或为空：$IN_DIR/$f.loom，跳过 $f"
    continue
  fi

  echo "======================================================="
  echo "开始 ctx：$f    $(date '+%F %T')"
  echo "======================================================="

  pyscenic ctx \
    "$OUT_DIR/$f.grn.tsv" \
    "$MOTIF_RANKINGS_500BP" \
    "$MOTIF_RANKINGS_10KB" \
    --annotations_fname "$MOTIF_ANNOTATIONS" \
    --expression_mtx_fname "$IN_DIR/$f.loom" \
    --output "$OUT_DIR/$f.ctx.csv" \
    --num_workers "$NUM_WORKERS" \
    --mask_dropouts

  if [ $? -eq 0 ]; then
    echo "完成 ctx：$f    $(date '+%F %T')"
  else
    echo "[错误] ctx 运行失败：$f"
  fi
  echo
done

echo "===== ctx 全部完成 ====="