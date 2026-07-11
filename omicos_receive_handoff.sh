#!/usr/bin/env bash
# =============================================================================
# OmicOS Handoff Receiver
# 
# 用法（在当前服务器上运行）:
#   bash omicos_receive_handoff.sh <handoff_dir>
#
# 示例:
#   bash omicos_receive_handoff.sh \
#     /home/h2048/docs/experiments/airway_claude_md_handoff_20260623_article_full_manuscript_assembly_proofread
#
# 这个脚本会:
#   1. 读取 MANIFEST.md
#   2. 收集所有 incoming/ 文件内容
#   3. 拼接成一个完整的指令
#   4. 输出到 stdout（你可以复制到 OmicOS 对话中）
#   5. 同时保存到 handoff_dir/omicos_prompt_assembled.md
# =============================================================================

set -euo pipefail

HANDOFF_DIR="${1:-}"
if [ -z "$HANDOFF_DIR" ] || [ ! -d "$HANDOFF_DIR" ]; then
  echo "Usage: bash $0 <handoff_dir>"
  echo "Example: bash $0 /home/h2048/docs/experiments/airway_claude_md_handoff_20260623_xxx"
  exit 1
fi

MANIFEST="${HANDOFF_DIR}/MANIFEST.md"
INCOMING="${HANDOFF_DIR}/incoming"
OUTPUT_FILE="${HANDOFF_DIR}/omicos_prompt_assembled.md"

if [ ! -f "$MANIFEST" ]; then
  echo "ERROR: MANIFEST.md not found in $HANDOFF_DIR"
  exit 2
fi

echo "=== OmicOS Handoff Receiver ==="
echo "Handoff dir: $HANDOFF_DIR"
echo ""

# Extract key info from MANIFEST
PURPOSE=$(grep -A1 "^\- Purpose:" "$MANIFEST" | tail -1 | sed 's/^  - //')
DIRECT_PROMPT=$(grep "direct_prompt" "$MANIFEST" | head -1 | sed 's/.*`\(.*\)`.*/\1/')
PRIMARY=$(grep "Primary instruction:" "$MANIFEST" | head -1 | sed 's/.*`\(.*\)`.*/\1/')

echo "Purpose: $PURPOSE"
echo "Direct prompt: $DIRECT_PROMPT"
echo "Primary: $PRIMARY"
echo ""

# Assemble the OmicOS prompt
{
  echo "# OmicOS Handoff Task"
  echo ""
  echo "## Context (from MANIFEST.md)"
  echo ""
  cat "$MANIFEST"
  echo ""
  echo "---"
  echo ""
  echo "## Instructions"
  echo ""

  # Read direct_prompt first
  DP="${INCOMING}/${DIRECT_PROMPT}"
  if [ -f "$DP" ]; then
    echo "### Direct Prompt"
    echo ""
    cat "$DP"
    echo ""
  fi

  # Read primary instruction if different
  if [ -n "$PRIMARY" ] && [ "$PRIMARY" != "$DIRECT_PROMPT" ]; then
    PF="${INCOMING}/${PRIMARY}"
    if [ -f "$PF" ]; then
      echo "### Primary Task Description"
      echo ""
      cat "$PF"
      echo ""
    fi
  fi

  # Read all other incoming files
  echo "### Reference Files"
  echo ""
  for f in "$INCOMING"/*.md "$INCOMING"/*.tsv; do
    if [ -f "$f" ]; then
      fname=$(basename "$f")
      # Skip direct prompt and primary (already included)
      if [ "$fname" != "$DIRECT_PROMPT" ] && [ "$fname" != "$PRIMARY" ]; then
        echo "#### $fname"
        echo '```'
        head -c 4096 "$f"
        echo ""
        echo '```'
        echo ""
      fi
    fi
  done

  # Final instruction
  echo "---"
  echo ""
  echo "**OmicOS action required:**"
  echo "1. Read all the above context carefully"
  echo "2. Execute the task according to the Direct Prompt and Hard Rules"
  echo "3. Write a session note to: ${HANDOFF_DIR}/session_notes/"
  echo "4. Return status: COMPLETED / PARTIAL / FAILED in the session note"
  echo ""
} > "$OUTPUT_FILE"

echo "Assembled prompt saved to: $OUTPUT_FILE"
echo ""
echo "=== To trigger OmicOS, copy-paste this into the OmicOS chat: ==="
echo ""
echo " Read and execute the assembled handoff prompt at:"
echo "   $OUTPUT_FILE"
echo ""
echo " The handoff directory is:"
echo "   $HANDOFF_DIR"
echo ""
echo " After reading the assembled prompt, execute the task and write"
echo " a session note back to ${HANDOFF_DIR}/session_notes/"
