#!/usr/bin/env bash
# =====================================================
# pySCENIC 全流程一键运行脚本
# 顺序：GRN → ctx → AUCell
# 已完成步骤自动跳过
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

mkdir -p "$LOG_DIR"

START_TIME=$(date '+%F %T')
echo "=============================================="
echo "pySCENIC 全流程开始：$START_TIME"
echo "=============================================="

# ---------- 第 1 步：GRN ----------
echo ""
echo ">>>>>>>>>> [1/3] GRN 推断 <<<<<<<<<<"
bash "$SCRIPT_DIR/01_run_grn.sh" 2>&1 | tee "$LOG_DIR/01_grn.log"
echo "GRN 步骤结束：$(date '+%F %T')"

# ---------- 第 2 步：ctx ----------
echo ""
echo ">>>>>>>>>> [2/3] Motif 富集 (ctx) <<<<<<<<<<"
bash "$SCRIPT_DIR/02_run_ctx.sh" 2>&1 | tee "$LOG_DIR/02_ctx.log"
echo "ctx 步骤结束：$(date '+%F %T')"

# ---------- 第 3 步：AUCell ----------
echo ""
echo ">>>>>>>>>> [3/3] AUCell 活性评分 <<<<<<<<<<"
bash "$SCRIPT_DIR/03_run_aucell.sh" 2>&1 | tee "$LOG_DIR/03_aucell.log"
echo "AUCell 步骤结束：$(date '+%F %T')"

END_TIME=$(date '+%F %T')
echo ""
echo "=============================================="
echo "pySCENIC 全流程完成"
echo "开始：$START_TIME"
echo "结束：$END_TIME"
echo "=============================================="

# ---------- 最终结果检查 ----------
echo ""
echo "===== 结果文件检查 ====="
for f in $SAMPLES_STR; do
  echo ""
  echo "--- $f ---"
  for step in grn.tsv ctx.csv aucell.csv; do
    file="$OUT_DIR/$f.$step"
    if [ -s "$file" ]; then
      size=$(du -h "$file" | cut -f1)
      echo "  ✅ $f.$step  $size"
    else
      echo "  ❌ $f.$step  缺失或为空"
    fi
  done
done

echo ""
echo "全部检查完成。日志目录：$LOG_DIR"