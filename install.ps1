# Sator & OmniFp Tensor Engine v3.1 — Instalador Multi-IA (Windows PowerShell)
# Instala a skill sator-tensor-engine v3.1 em Antigravity, Claude Code, Codex, Cursor, Gemini CLI e Cline.

$ErrorActionPreference = "Stop"
$scriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$homeDir = $env:USERPROFILE

$targets = @(
    @{ Name = "Antigravity / Agents"; Path = Join-Path $homeDir ".agents\skills\sator-tensor-engine" },
    @{ Name = "Claude Code";          Path = Join-Path $homeDir ".claude\skills\sator-tensor-engine" },
    @{ Name = "OpenAI Codex";         Path = Join-Path $homeDir ".codex\skills\sator-tensor-engine" },
    @{ Name = "Cursor";               Path = Join-Path $homeDir ".cursor\skills\sator-tensor-engine" },
    @{ Name = "Gemini CLI";           Path = Join-Path $homeDir ".gemini\skills\sator-tensor-engine" },
    @{ Name = "Cline";                Path = Join-Path $homeDir ".cline\skills\sator-tensor-engine" }
)

Write-Host "=== Sator & OmniFp Tensor Engine v3.1 — Instalador Multi-IA ===" -ForegroundColor Cyan
$count = 0

foreach ($t in $targets) {
    $parentRoot = Split-Path -Parent (Split-Path -Parent $t.Path)
    if (Test-Path $parentRoot) {
        New-Item -ItemType Directory -Force -Path (Join-Path $t.Path "scripts") | Out-Null
        New-Item -ItemType Directory -Force -Path (Join-Path $t.Path "lean") | Out-Null
        Copy-Item (Join-Path $scriptDir "SKILL.md") (Join-Path $t.Path "SKILL.md") -Force
        Copy-Item (Join-Path $scriptDir "scripts\sator_engine_pro.py") (Join-Path $t.Path "scripts\sator_engine_pro.py") -Force
        Copy-Item (Join-Path $scriptDir "scripts\omni_f23_engine.py") (Join-Path $t.Path "scripts\omni_f23_engine.py") -Force
        Copy-Item (Join-Path $scriptDir "scripts\fea_truss_benchmark.py") (Join-Path $t.Path "scripts\fea_truss_benchmark.py") -Force
        Copy-Item (Join-Path $scriptDir "scripts\calculix_timoshenko_audit.py") (Join-Path $t.Path "scripts\calculix_timoshenko_audit.py") -Force
        Copy-Item (Join-Path $scriptDir "scripts\cfd_lbm_porous_audit.py") (Join-Path $t.Path "scripts\cfd_lbm_porous_audit.py") -Force
        Copy-Item (Join-Path $scriptDir "scripts\atomistic_ase_emt_audit.py") (Join-Path $t.Path "scripts\atomistic_ase_emt_audit.py") -Force
        Copy-Item (Join-Path $scriptDir "scripts\export_heavy_sim_bundle.py") (Join-Path $t.Path "scripts\export_heavy_sim_bundle.py") -Force
        Copy-Item (Join-Path $scriptDir "lean\SatorF23.lean") (Join-Path $t.Path "lean\SatorF23.lean") -Force
        Copy-Item (Join-Path $scriptDir "lean\OmniF23Proofs.lean") (Join-Path $t.Path "lean\OmniF23Proofs.lean") -Force
        Copy-Item (Join-Path $scriptDir "lean\OmniFpGeneral.lean") (Join-Path $t.Path "lean\OmniFpGeneral.lean") -Force
        Write-Host "[OK] Instalado v3.1 em $($t.Name): $($t.Path)" -ForegroundColor Green
        $count++
    }
}

Write-Host "`nConcluido! Skill v3.1 instalada em $count ecossistema(s) de IA." -ForegroundColor Cyan
