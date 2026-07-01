# MARRVEL Variant Analyzer

A web app for analyzing human genetic variants using **Streamlit** + **Pydantic AI** + **MARRVEL API**.

## Quick Start

1. Double-click `start.bat` (Windows)
2. Open http://localhost:8501 in your browser
3. Enter a variant (e.g., `NM_133625.6:c.143C>A`) and click "Analyze Variant"

## Features

- Parse HGVS cDNA, genomic coordinates, or free-text variant descriptions
- Query dbNSFP, ClinVar, gnomAD, and OMIM via MARRVEL API
- Pydantic AI-powered structured variant analysis with ACMG criteria
- Visual metrics and data tables

## Data Sources

All data is fetched from [MARRVEL.org](https://marrvel.org) — the same API used by the 
MARRVEL MCP server (`marrvel-mcp`).

## Architecture

```
Streamlit UI → MARRVEL API (GraphQL + REST) → dbNSFP / ClinVar / gnomAD / OMIM
     ↓
Pydantic AI Agent (DeepSeek Chat) → Structured Variant Report
```

## MCP Integration

The local MARRVEL MCP server (`marrvel-mcp`) runs via WSL:
```
wsl.exe -d Ubuntu -e /home/administrator/MARRVEL_MCP/.venv/bin/python
       /home/administrator/MARRVEL_MCP/marrvel_mcp/server.py
```

This web app queries the same MARRVEL API directly for reliability.
