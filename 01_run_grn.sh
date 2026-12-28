#!/usr/bin/env bash
# =====================================================
# Step 1: GRN 推断 (grnboost2)
# =====================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${CONFIG_FILE:-${SCRIPT_DIR}/config.sh}"

if [ ! -f "$CONFIG_FILE" ]; then
  echo "[错误] 未找到配置文件：$CONFIG_FILE"
  echo "请先执行：cp ${SCRIPT_DIR}/config.example.sh ${SCRIPT_DIR}/config.sh 并修改配置。"
  exit 1
fi

# shellcheck source=/dev/null
source "$CONFIG_FILE"

# 激活 Conda 环境（可选）
if [ -n "${CONDA_SH:-}" ] && [ -f "$CONDA_SH" ]; then
  # shellcheck source=/dev/null
  source "$CONDA_SH"
  if [ -n "${CONDA_ENV:-}" ]; then
    conda activate "$CONDA_ENV"
  fi
fi

cd "$BASE_DIR" || exit 1
mkdir -p "$OUT_DIR"

if [ ! -s "$TF_LIST" ]; then
  echo "[错误] 找不到 TF 列表文件：$TF_LIST"
  exit 1
fi

for f in $SAMPLES_STR; do
  if [ -s "$OUT_DIR/$f.grn.tsv" ]; then
    echo "[跳过] $f.grn.tsv 已存在，大小：$(du -h "$OUT_DIR/$f.grn.tsv" | cut -f1)"
    continue
  fi

  if [ ! -s "$IN_DIR/$f.loom" ]; then
    echo "[警告] 输入 loom 文件不存在或为空：$IN_DIR/$f.loom，跳过 $f"
    continue
  fi

  echo "======================================================="
  echo "开始 GRN：$f    $(date '+%F %T')"
  echo "======================================================="

  python -m pyscenic.cli.arboreto_with_multiprocessing \
    "$IN_DIR/$f.loom" \
    "$TF_LIST" \
    -o "$OUT_DIR/$f.grn.tsv" \
    --num_workers "$NUM_WORKERS" \
    --method grnboost2 \
    --seed "$SEED"

  if [ $? -eq 0 ]; then
    echo "完成 GRN：$f    $(date '+%F %T')"
  else
    echo "[错误] GRN 运行失败：$f"
  fi
  echo
done

echo "===== GRN 全部完成 ====="