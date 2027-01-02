#!/usr/bin/env bash
# Sator & OmniFp Tensor Engine v3.1 — Multi-AI Skill Installer (macOS / Linux)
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

echo "=== Sator & OmniFp Tensor Engine v3.1 — Multi-AI Installer ==="
COUNT=0
for TARGET in "${TARGETS[@]}"; do
  ROOT_DIR="$(dirname "$(dirname "$TARGET")")"
  if [ -d "$ROOT_DIR" ]; then
    mkdir -p "$TARGET/scripts" "$TARGET/lean"
    cp "$SCRIPT_DIR/SKILL.md" "$TARGET/SKILL.md"
    cp "$SCRIPT_DIR/scripts/sator_engine_pro.py" "$TARGET/scripts/sator_engine_pro.py"
    cp "$SCRIPT_DIR/scripts/omni_f23_engine.py" "$TARGET/scripts/omni_f23_engine.py"
    cp "$SCRIPT_DIR/scripts/fea_truss_benchmark.py" "$TARGET/scripts/fea_truss_benchmark.py"
    cp "$SCRIPT_DIR/scripts/calculix_timoshenko_audit.py" "$TARGET/scripts/calculix_timoshenko_audit.py"
    cp "$SCRIPT_DIR/scripts/cfd_lbm_porous_audit.py" "$TARGET/scripts/cfd_lbm_porous_audit.py"
    cp "$SCRIPT_DIR/scripts/atomistic_ase_emt_audit.py" "$TARGET/scripts/atomistic_ase_emt_audit.py"
    cp "$SCRIPT_DIR/scripts/export_heavy_sim_bundle.py" "$TARGET/scripts/export_heavy_sim_bundle.py"
    cp "$SCRIPT_DIR/lean/SatorF23.lean" "$TARGET/lean/SatorF23.lean"
    cp "$SCRIPT_DIR/lean/OmniF23Proofs.lean" "$TARGET/lean/OmniF23Proofs.lean"
    cp "$SCRIPT_DIR/lean/OmniFpGeneral.lean" "$TARGET/lean/OmniFpGeneral.lean"
    echo "[OK] Installed v3.1 at: $TARGET"
    COUNT=$((COUNT + 1))
  fi
done

echo "Done! Installed in $COUNT AI ecosystem(s)."
