# Sator Tensor Engine — Instalador Multi-IA (Windows PowerShell)
# Instala a skill sator-tensor-engine em Antigravity, Claude Code, Codex, Cursor, Gemini CLI e Cline.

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

Write-Host "=== Sator Tensor Engine — Instalador Multi-IA ===" -ForegroundColor Cyan
$count = 0

foreach ($t in $targets) {
    $parentRoot = Split-Path -Parent (Split-Path -Parent $t.Path)
    if (Test-Path $parentRoot) {
        New-Item -ItemType Directory -Force -Path (Join-Path $t.Path "scripts") | Out-Null
        Copy-Item (Join-Path $scriptDir "SKILL.md") (Join-Path $t.Path "SKILL.md") -Force
        Copy-Item (Join-Path $scriptDir "scripts\sator_engine_pro.py") (Join-Path $t.Path "scripts\sator_engine_pro.py") -Force
        Write-Host "[OK] Instalado em $($t.Name): $($t.Path)" -ForegroundColor Green
        $count++
    }
}

Write-Host "`nConcluido! Skill instalada em $count ecossistema(s) de IA." -ForegroundColor Cyan
