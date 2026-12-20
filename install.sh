#!/usr/bin/env bash
# Sator Tensor Engine — Multi-AI Skill Installer (macOS / Linux)
set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TARGETS=(
  "$HOME/.agents/skills/sator-tensor-engine"
  "$HOME/.claude/skills/sator-tensor-engine"
  "$HOME/.codex/skills/sator-tensor-engine"
  "$HOME/.cursor/skills/sator-tensor-engine"
  "$HOME/.gemini/skills/sator-tensor-engine"
  "$HOME/.cline/skills/sator-tensor-engine"
)

echo "=== Sator Tensor Engine — Multi-AI Installer ==="
COUNT=0
for TARGET in "${TARGETS[@]}"; do
  ROOT_DIR="$(dirname "$(dirname "$TARGET")")"
  if [ -d "$ROOT_DIR" ]; then
    mkdir -p "$TARGET/scripts"
    cp "$SCRIPT_DIR/SKILL.md" "$TARGET/SKILL.md"
    cp "$SCRIPT_DIR/scripts/sator_engine_pro.py" "$TARGET/scripts/sator_engine_pro.py"
    echo "[OK] Installed at: $TARGET"
    COUNT=$((COUNT + 1))
  fi
done

echo "Done! Installed in $COUNT AI ecosystem(s)."
