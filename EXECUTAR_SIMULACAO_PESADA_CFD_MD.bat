@echo off
chcp 65001 >nul
title Sator & OmniFp v3.0 — Gerador de Pacote CFD (OpenFOAM) e Dinamica Molecular (MACE/LAMMPS)
echo ============================================================================
echo   Sator ^& OmniFp v3.0 — Gerador de Simulacoes Pesadas (CFD + MACE/LAMMPS)
echo ============================================================================
echo.
echo [AVISO] Este script roda 100%% OFFLINE no seu PC (ZERO tokens de IA).
echo [AVISO] O pacote de entrada gerado e leve (~2-15 MB), mas EXECUTAR o
echo         OpenFOAM (CFD) ou MACE/LAMMPS externamente pode gerar de 2 GB a
echo         20 GB de dados em disco e exigir 8-16 GB de RAM.
echo.
cd /d "%~dp0"
python scripts\export_heavy_sim_bundle.py --shape fib_cylinder --out-dir heavy_sim_bundle
echo.
pause
