#!/usr/bin/env bash
# =====================================================
# Step 3: AUCell regulon 活性评分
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

for f in $SAMPLES_STR; do
  if [ -s "$OUT_DIR/$f.aucell.csv" ]; then
    echo "[跳过] $f.aucell.csv 已存在，大小：$(du -h "$OUT_DIR/$f.aucell.csv" | cut -f1)"
    continue
  fi

  if [ ! -s "$OUT_DIR/$f.ctx.csv" ]; then
    echo "[警告] $f.ctx.csv 不存在，请先运行 02_run_ctx.sh"
    continue
  fi

  if [ ! -s "$IN_DIR/$f.loom" ]; then
    echo "[警告] 输入 loom 文件不存在或为空：$IN_DIR/$f.loom，跳过 $f"
    continue
  fi

  echo "======================================================="
  echo "开始 aucell：$f    $(date '+%F %T')"
  echo "======================================================="

  pyscenic aucell \
    "$IN_DIR/$f.loom" \
    "$OUT_DIR/$f.ctx.csv" \
    -o "$OUT_DIR/$f.aucell.csv" \
    --num_workers "$NUM_WORKERS"

  if [ $? -eq 0 ]; then
    echo "完成 aucell：$f    $(date '+%F %T')"
  else
    echo "[错误] aucell 运行失败：$f"
  fi
  echo
done

echo "===== aucell 全部完成 ====="