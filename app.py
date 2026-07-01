
"""
MARRVEL Variant Analyzer
Streamlit + Pydantic AI + MARRVEL API
"""
import streamlit as st
import os
# Load DeepSeek API key from Hermes .env
_env_path = os.path.expandvars(r"%LOCALAPPDATA%\hermes\.env")
if os.path.exists(_env_path):
    with open(_env_path, encoding="utf-8") as _f:
        for _line in _f:
            _line = _line.strip()
            if _line.startswith("DEEPSEEK_API_KEY=") and not _line.startswith("#"):
                _key = _line.split("=", 1)[1].strip().strip('"').strip("'")
                os.environ["DEEPSEEK_API_KEY"] = _key
                os.environ["OPENAI_API_KEY"] = _key
                os.environ["OPENAI_BASE_URL"] = "https://api.deepseek.com/v1"
                break


import json
import re
from pathlib import Path
from typing import Optional

# Pydantic AI
from pydantic_ai import Agent
from pydantic import BaseModel, Field

from marrvel_client import get_client

# ============================================================
# Pydantic models for structured output
# ============================================================

class GeneInfo(BaseModel):
    symbol: str = Field(description="Gene symbol")
    full_name: str = Field(description="Full gene name")
    entrez_id: int = Field(description="Entrez gene ID")
    chromosome: str = Field(description="Chromosome")
    hg38_start: Optional[int] = Field(description="hg38 start position")
    hg38_end: Optional[int] = Field(description="hg38 end position")
    ensembl_id: Optional[str] = Field(description="Ensembl ID")
    omim_id: Optional[str] = Field(description="OMIM ID")

class VariantAnnotation(BaseModel):
    """Structured variant annotation from dbNSFP"""
    cadd_phred: Optional[float] = Field(description="CADD Phred score (higher = more deleterious)")
    cadd_raw: Optional[float] = Field(description="CADD raw score")
    revel_score: Optional[float] = Field(description="REVEL score (missense prediction)")
    sift_prediction: Optional[str] = Field(description="SIFT prediction (D: Deleterious, T: Tolerated)")
    polyphen2_prediction: Optional[str] = Field(description="PolyPhen2 prediction")
    mcap_prediction: Optional[str] = Field(description="MCAP prediction")
    alphamissense_prediction: Optional[str] = Field(description="AlphaMissense prediction")

class ClinVarInfo(BaseModel):
    has_entry: bool = Field(description="Whether variant exists in ClinVar")
    clinical_significance: Optional[str] = Field(description="ClinVar significance description")
    condition: Optional[str] = Field(description="Associated condition")
    review_status: Optional[str] = Field(description="ClinVar review status")

class GnomADInfo(BaseModel):
    exome_af: Optional[float] = Field(description="gnomAD exome allele frequency")
    genome_af: Optional[float] = Field(description="gnomAD genome allele frequency")
    exome_hom: Optional[int] = Field(description="gnomAD exome homozygote count")
    genome_hom: Optional[int] = Field(description="gnomAD genome homozygote count")

class OMIMInfo(BaseModel):
    mim_number: Optional[str] = Field(description="OMIM MIM number")
    title: Optional[str] = Field(description="OMIM entry title")
    phenotypes: list = Field(default_factory=list, description="Associated phenotypes")
    description: Optional[str] = Field(description="OMIM description")

class VariantReport(BaseModel):
    """Complete structured variant report"""
    hgvs: str = Field(description="HGVS notation of the variant")
    gene: GeneInfo = Field(description="Gene information")
    
    variant_type: str = Field(description="Variant type classification: missense/nonsense/frameshift/splice/synonymous/non-coding")
    variant_type_detail: str = Field(description="Detailed description of the variant type")
    
    genomic_coords: str = Field(description="Genomic coordinates (hg38)")
    cdna_change: Optional[str] = Field(description="cDNA change")
    protein_change: Optional[str] = Field(description="Protein change")
    exon_intron: Optional[str] = Field(description="Exon/Intron location")
    
    dbnsfp: VariantAnnotation = Field(description="dbNSFP functional predictions")
    clinvar: ClinVarInfo = Field(description="ClinVar information")
    gnomad: GnomADInfo = Field(description="gnomAD population frequency")
    omim: OMIMInfo = Field(description="OMIM disease association")
    
    pathogenicity_summary: str = Field(description="Summary of pathogenicity assessment")
    acmg_clue: str = Field(description="Relevant ACMG criteria and their application (e.g. PVS1, PM2, etc.)")


# ============================================================
# Helper: Parse HGVS input
# ============================================================

def parse_hgvs_input(text: str) -> dict:
    """Parse various input formats and return structured variant info"""
    text = text.strip()
    result = {"type": "unknown", "raw": text}
    
    # NM_*:c.* or NM_*:c.* format
    m = re.match(r'(NM_\d+(?:\.\d+)?):c\.(\d+)([A-Z])>([A-Z])', text)
    if m:
        result = {"type": "hgvs_cdna", "transcript": m.group(1), "pos": int(m.group(2)),
                  "ref": m.group(3), "alt": m.group(4), "raw": m.group(0)}
    
    # p.* format
    m = re.match(r'(NP_\d+(?:\.\d+)?):p\.(.+)', text)
    if m:
        result = {"type": "hgvs_protein", "raw": text}
    
    # chr:pos ref>alt format
    m = re.match(r'(chr)?(\w+):(\d+)\s+([A-Z])>([A-Z])', text)
    if m:
        result = {"type": "genomic", "chrom": m.group(2), "pos": int(m.group(3)),
                  "ref": m.group(4), "alt": m.group(5), "raw": m.group(0)}
    
    # Just raw coordinates
    m = re.match(r'(chr)?(\w+):(\d+)\s+([A-Z])\s+([A-Z])', text)
    if m:
        result = {"type": "genomic", "chrom": m.group(2), "pos": int(m.group(3)),
                  "ref": m.group(4), "alt": m.group(5), "raw": m.group(0)}
    
    # Always try to extract genomic coords from free text for unknown types
    if result["type"] == "unknown":
        m = re.search(r'(?:chr)?(\w+):(\d+)', text)
        if m:
            result["chrom"] = m.group(1)
            result["pos"] = int(m.group(2))
            result["type"] = "genomic_partial"
    
    # For genomic_partial or any type missing ref/alt, try to extract from c. or g. notation
    if not result.get("ref") or not result.get("alt"):
        m = re.search(r'c\.\d+([A-Z])>([A-Z])', text)
        if m:
            result["ref"] = m.group(1)
            result["alt"] = m.group(2)
        else:
            m = re.search(r'g\.\d+([A-Z])>([A-Z])', text)
            if m:
                result["ref"] = m.group(1)
                result["alt"] = m.group(2)
            else:
                m = re.search(r'(\d+)\s+([A-Z])\s*>\s*([A-Z])', text)
                if m:
                    result["ref"] = m.group(2)
                    result["alt"] = m.group(3)
    
    return result


# ============================================================
# Pydantic AI Agent
# ============================================================

def create_analyzer_agent():
    """Create a Pydantic AI agent for variant analysis"""
    # Use DeepSeek API via OpenAI-compatible endpoint (Chat Completions API, not Responses API)
    deepseek_key = os.environ.get("DEEPSEEK_API_KEY", "")
    if deepseek_key:
        os.environ["OPENAI_API_KEY"] = deepseek_key
        os.environ["OPENAI_BASE_URL"] = "https://api.deepseek.com/v1"
    
    try:
        from pydantic_ai.models.openai import OpenAIChatModel
        model = OpenAIChatModel(model_name="deepseek-chat", provider="openai")
        agent = Agent(
            model=model,
            system_prompt="""You are a clinical genetics expert. Analyze variant annotation data 
and produce structured reports. Classify variant types precisely:
- missense: single amino acid change
- nonsense/stop-gained: creates premature stop codon  
- frameshift: insertion/deletion changing reading frame
- splice: affects splice site
- synonymous: no amino acid change
- non-coding: in non-coding region

For ACMG criteria:
- PVS1: null variant (nonsense, frameshift) in a gene where LoF is known disease mechanism
- PM2: absent/rare in population databases
- PS1/PM5: same amino acid change as known pathogenic variant
- PP3: multiple computational evidence supporting deleterious effect
- BP4: multiple computational evidence supporting benign effect
""",
            output_type=VariantReport,
            model_settings={"temperature": 0.1},
        )
        return agent
    except Exception as e:
        st.warning(f"Pydantic AI Agent init failed: {e}")
        return None


# ============================================================
# Data fetcher
# ============================================================

def fetch_variant_data(parsed: dict) -> dict:
    """Fetch all relevant MARRVEL data for a variant"""
    client = get_client()
    result = {"parsed": parsed}
    
    chrom = parsed.get("chrom", "").replace("chr", "")
    pos = parsed.get("pos", 0)
    ref = parsed.get("ref", "")
    alt = parsed.get("alt", "")
    
    # Validate coordinates
    if not chrom or not pos or not ref or not alt:
        result["error"] = f"Invalid coordinates: chrom={chrom}, pos={pos}, ref={ref}, alt={alt}"
        return result
    
    errors = []
    
    # dbNSFP
    try:
        dbnsfp_data = client.get_dbnsfp(chrom, pos, ref, alt)
        result["dbnsfp"] = dbnsfp_data
    except httpx.HTTPStatusError as e:
        errors.append(f"dbNSFP: HTTP {e.response.status_code}")
    except Exception as e:
        errors.append(f"dbNSFP: {e}")
    
    # ClinVar
    try:
        clinvar_data = client.get_clinvar(chrom, pos, ref, alt)
        result["clinvar"] = clinvar_data
    except httpx.HTTPStatusError as e:
        errors.append(f"ClinVar: HTTP {e.response.status_code}")
    except Exception as e:
        errors.append(f"ClinVar: {e}")
    
    # gnomAD
    try:
        gnomad_data = client.get_gnomad_variant(chrom, pos, ref, alt)
        result["gnomad"] = gnomad_data
    except httpx.HTTPStatusError as e:
        errors.append(f"gnomAD: HTTP {e.response.status_code}")
    except Exception as e:
        errors.append(f"gnomAD: {e}")
    
    # Gene info
    gene_symbol = parsed.get("gene_symbol", "")
    if gene_symbol:
        try:
            gene_data = client.get_gene_by_symbol(gene_symbol)
            result["gene"] = gene_data
        except:
            pass
    
    # OMIM
    if gene_symbol:
        try:
            omim_data = client.get_omim_by_gene(gene_symbol)
            result["omim"] = omim_data
        except:
            pass
    
    result["errors"] = errors
    return result


# ============================================================
# Main App
# ============================================================

st.set_page_config(
    page_title="MARRVEL Variant Analyzer",
    page_icon="🧬",
    layout="wide"
)

st.title("🧬 MARRVEL Variant Analyzer")
st.markdown("Powered by **Streamlit** + **Pydantic AI** + **MARRVEL API**")

# Sidebar
with st.sidebar:
    st.header("⚙️ Input")
    input_format = st.radio(
        "Input format",
        ["HGVS (cDNA)", "Genomic (chr:pos ref>alt)", "Free text"],
        index=0
    )
    
    if input_format == "HGVS (cDNA)":
        default_input = "NM_133625.6:c.143C>A"
        placeholder = "e.g. NM_133625.6:c.143C>A"
    elif input_format == "Genomic (chr:pos ref>alt)":
        default_input = "3:12004694 C>A"
        placeholder = "e.g. 3:12004694 C>A"
    else:
        default_input = "chr3:12004694 SYN2 NM_133625.6 Exon 1/13 c.143C>A p.Ser48Ter"
        placeholder = "Describe the variant..."
    
    variant_input = st.text_area("Variant", value=default_input, placeholder=placeholder, height=100)
    
    gene_symbol = st.text_input("Gene symbol (optional)", value="SYN2",
                                help="Required for OMIM lookup")
    
    analyze_btn = st.button("🔍 Analyze Variant", type="primary", use_container_width=True)
    
    st.divider()
    st.caption("Data sources: dbNSFP, ClinVar, gnomAD, OMIM via MARRVEL.org")
    st.caption(f"MCP Server: marrvel-mcp (WSL)")

# Main content area
tab1, tab2, tab3 = st.tabs(["📊 Report", "🔧 Raw Data", "ℹ️ About"])

with tab1:
    if not analyze_btn:
        st.info("👈 Enter a variant and click **Analyze Variant** to get started")
        st.markdown("""
        ### Supported formats:
        
        - **HGVS cDNA**: `NM_133625.6:c.143C>A`
        - **Genomic**: `3:12004694 C>A` (hg38)
        - **Free text**: paste any variant description
        
        The analyzer will:
        1. Parse variant coordinates
        2. Fetch annotations from dbNSFP, ClinVar, gnomAD, OMIM via MARRVEL API
        3. Use **Pydantic AI** to produce a structured clinical genetics report
        """)
    else:
        if not variant_input:
            st.warning("Please enter a variant")
            st.stop()
        
        with st.spinner("🔄 Parsing variant, fetching data, and analyzing..."):
            # Parse input
            parsed = parse_hgvs_input(variant_input)
            if gene_symbol:
                parsed["gene_symbol"] = gene_symbol
            
            if parsed["type"] == "unknown":
                # Try to extract from free text
                text = variant_input
                m = re.search(r'(NM_\d+(?:\.\d+)?):c\.(\d+)([A-Z])>([A-Z])', text)
                if m:
                    parsed = {"type": "hgvs_cdna", "transcript": m.group(1),
                              "pos": int(m.group(2)), "ref": m.group(3), "alt": m.group(4),
                              "raw": m.group(0)}
                else:
                    m = re.search(r'(?:chr)?(\w+):(\d+)', text)
                    if m:
                        m2 = re.search(r'c\.\d+([A-Z])>([A-Z])', text)
                        if m2:
                            parsed = {"type": "genomic", "chrom": m.group(1),
                                      "pos": int(m.group(2)), "ref": m2.group(1),
                                      "alt": m2.group(2), "raw": m.group(0)}
                        else:
                            parsed = {"type": "genomic", "chrom": m.group(1),
                                      "pos": int(m.group(2)), "ref": "", "alt": "",
                                      "raw": text}
            
            st.subheader("📋 Parsed Input")
            st.code(json.dumps(parsed, indent=2, ensure_ascii=False))
            
            # For cDNA HGVS, convert to genomic coords
            if parsed["type"] == "hgvs_cdna":
                try:
                    client = get_client()
                    hgvs_genomic = client.convert_hgvs_to_genomic(parsed["raw"])
                    st.success(f"✅ HGVS converted: hg19 pos={hgvs_genomic.get('pos')}, "
                               f"ref={hgvs_genomic.get('ref')}, alt={hgvs_genomic.get('alt')}")
                    
                    # Override ref/alt
                    if hgvs_genomic.get("ref") and hgvs_genomic.get("alt") and \
                       hgvs_genomic["ref"] != hgvs_genomic["alt"]:
                        parsed["chrom"] = hgvs_genomic.get("chr", parsed.get("chrom", ""))
                        parsed["pos"] = hgvs_genomic.get("pos", parsed.get("pos", 0))
                        parsed["ref"] = hgvs_genomic["ref"]
                        parsed["alt"] = hgvs_genomic["alt"]
                    else:
                        # Use the cDNA ref/alt directly since Mutalyzer might not handle strand
                        parsed["chrom"] = hgvs_genomic.get("chr", parsed.get("chrom", ""))
                        parsed["pos"] = hgvs_genomic.get("pos", parsed.get("pos", 0))
                        # Keep the user's ref/alt from the HGVS
                        parsed["ref"] = parsed.get("ref", "C")
                        parsed["alt"] = parsed.get("alt", "A")
                except Exception as e:
                    st.warning(f"HGVS conversion skipped: {e}")
            
            # Validate we have minimum coords before fetching
            if not parsed.get("chrom") or not parsed.get("pos") or not parsed.get("ref") or not parsed.get("alt"):
                m_chr = re.search(r'(?:chr)?(\w+):(\d+)', variant_input)
                if m_chr and not parsed.get("chrom"):
                    parsed["chrom"] = m_chr.group(1)
                if m_chr and not parsed.get("pos"):
                    parsed["pos"] = int(m_chr.group(2))
            
            raw_data = fetch_variant_data(parsed)
            
            if "error" in raw_data:
                st.error(f"\u274c {raw_data['error']}")
                st.info("This app analyzes **genetic variants** (e.g. NM_133625.6:c.143C>A or chr3:12004694 C>A). "
                       "It does not answer general biology questions. Try entering a variant in HGVS or genomic format.")
                st.stop()
            
            # Check for empty position and try to infer from context
            if not parsed.get("pos"):
                # Try extracting from input
                m = re.search(r'(\d+):(\d+)', variant_input)
                if m:
                    parsed["chrom"] = m.group(1)
                    parsed["pos"] = int(m.group(2))
            
            # Display results
            col1, col2, col3 = st.columns(3)
            
            with col1:
                st.metric("Chromosome", parsed.get("chrom", "?"))
            with col2:
                st.metric("Position (hg38)", f"{parsed.get('pos', '?'):,}" if parsed.get("pos") else "?")
            with col3:
                change = f"{parsed.get('ref', '?')}>{parsed.get('alt', '?')}"
                st.metric("Change", change)
            
            # ---- dbNSFP ----
            st.subheader("🧪 Functional Predictions (dbNSFP)")
            dbnsfp = raw_data.get("dbnsfp", {})
            scores = dbnsfp.get("data", {}).get("dbnsfpByVariant", {}) if "data" in dbnsfp else {}
            if not scores:
                scores = dbnsfp.get("dbnsfpByVariant", {})
            
            if scores and scores.get("scores"):
                s = scores["scores"]
                cols = st.columns(4)
                metrics = [
                    ("CADD Phred", (s.get("CADD") or {}).get("phred"), "≥20 pathogenic", "#e74c3c"),
                    ("REVEL", ((s.get("REVEL") or {}).get("scores") or [None])[0], "≥0.5 pathogenic", "#e67e22"),
                    ("AlphaMissense", ((s.get("AlphaMissense") or {}).get("predictions") or [None])[0], "P/LP", "#9b59b6"),
                    ("GERP++ RS", (s.get("GERPppRS") or {}).get("score"), "≥2 conserved", "#2ecc71"),
                ]
                for i, (name, val, ref_text, color) in enumerate(metrics):
                    with cols[i]:
                        if val is not None:
                            st.metric(name, f"{val:.2f}" if isinstance(val, float) else str(val),
                                      ref_text)
                        else:
                            st.metric(name, "N/A", "Not applicable for this variant type",
                                      delta_color="off")
                
                # Detailed prediction table
                with st.expander("All dbNSFP predictions"):
                    pred_data = []
                    for method, method_data in s.items():
                        if method_data:
                            for key in ["predictions", "prediction", "scores", "score", "phred", "rankscore"]:
                                if key in method_data and method_data[key] is not None:
                                    val = method_data[key]
                                    if isinstance(val, list):
                                        val = val[0] if val[0] is not None else val[1] if len(val) > 1 and val[1] is not None else None
                                    pred_data.append({"Method": method, "Value": str(val) if val is not None else "N/A"})
                                    break
                    if pred_data:
                        st.table(pred_data)
            else:
                st.info("No dbNSFP data available for this variant (may be outside canonical transcripts)")
            
            # ---- gnomAD ----
            st.subheader("👥 Population Frequency (gnomAD)")
            gnomad = raw_data.get("gnomad", {})
            if gnomad and gnomad.get("exome"):
                ex = gnomad["exome"]
                gn = gnomad.get("genome", {})
                cols = st.columns(4)
                af_ex = ex.get("alleleFrequency", ex.get("alleleCount", 0) / max(ex.get("alleleNumber", 1), 1))
                af_gn = gn.get("alleleFrequency", gn.get("alleleCount", 0) / max(gn.get("alleleNumber", 1), 1))
                with cols[0]:
                    st.metric("Exome AC/AN", f"{ex.get('alleleCount', '?')}/{ex.get('alleleNumber', '?')}")
                with cols[1]:
                    st.metric("Exome AF", f"{af_ex:.6f}" if isinstance(af_ex, float) else "?")
                with cols[2]:
                    st.metric("Genome AC/AN", f"{gn.get('alleleCount', '?')}/{gn.get('alleleNumber', '?')}")
                with cols[3]:
                    st.metric("Genome AF", f"{af_gn:.6f}" if isinstance(af_gn, float) else "?")
            else:
                st.info("Variant not found in gnomAD (very rare or absent)")
            
            # ---- ClinVar ----
            st.subheader("🏥 ClinVar")
            clinvar = raw_data.get("clinvar", {})
            cv_data = clinvar.get("data", {}).get("clinvarByVariant", {}) if "data" in clinvar else \
                      clinvar.get("clinvarByVariant", {})
            if cv_data and cv_data.get("interpretation"):
                sig = cv_data["significance"] or {}
                st.success(f"**{cv_data.get('interpretation', 'N/A')}**")
                st.write(f"Condition: {cv_data.get('condition', 'N/A')}")
                st.write(f"Review: {sig.get('reviewStatus', 'N/A')}, Last evaluated: {sig.get('lastEvaluated', 'N/A')}")
            else:
                st.info("Variant not found in ClinVar")
            
            # ---- OMIM ----
            st.subheader("📚 OMIM Disease Association")
            omim = raw_data.get("omim", {})
            if omim and omim.get("phenotypes"):
                for pheno in omim["phenotypes"]:
                    st.write(f"- **{pheno.get('phenotype', 'N/A')}** (MIM:{pheno.get('mimNumber', '?')})")
                    if pheno.get("phenotypeInheritance"):
                        st.write(f"  Inheritance: {pheno['phenotypeInheritance']}")
            else:
                st.info("No OMIM data (gene symbol may be missing)")
            
            # ---- Pydantic AI Analysis ----
            st.subheader("🤖 Pydantic AI Analysis")
            
            # Prepare data for agent
            protein_change = ""
            cdna_change = f"c.{parsed.get('pos', '?')}{parsed.get('ref', '?')}>{parsed.get('alt', '?')}" if parsed.get("ref") else ""
            
            # Extract exon info
            exon_str = ""
            m_exon = re.search(r'Exon\s+(\d+/\d+)', variant_input)
            if m_exon:
                exon_str = f"Exon {m_exon.group(1)}"
            m_exon2 = re.search(r'exon\s+(\d+)', variant_input, re.IGNORECASE)
            if m_exon2:
                exon_str = f"Exon {m_exon2.group(1)}"
            
            # Extract protein change
            m_prot = re.search(r'p\.([A-Z][a-z]{2}\d+(?:[A-Z*][a-z]{2})?)', variant_input)
            if m_prot:
                protein_change = f"p.{m_prot.group(1)}"
            
            # Simple rule-based classification (fast path)
            if "Ter" in protein_change or "*" in protein_change:
                v_type = "nonsense / stop-gained"
                v_detail = "cDNA change creates a premature stop codon, leading to truncated protein and likely nonsense-mediated decay (NMD)"
                acmg = "PVS1 (null variant in gene where LoF is known mechanism) + PM2 (absent/rare in population databases)"
            elif protein_change and protein_change != "p.?":
                v_type = "missense"
                v_detail = "Single amino acid substitution"
                acmg = "PM2 + PP3 (computational evidence) - further evaluation needed"
            else:
                v_type = "coding sequence variant"
                v_detail = "See detailed analysis"
                acmg = "Insufficient data"
            
            try:
                with st.spinner("Running Pydantic AI analysis..."):
                    agent = create_analyzer_agent()
                    
                    # Build prompt for the agent
                    prompt = f"""Analyze this human genetic variant and produce a structured clinical report.

Variant Input: {variant_input}

Parsed Data:
- Genomic: {parsed.get('chrom', '?')}:{parsed.get('pos', '?')} {parsed.get('ref', '?')}>{parsed.get('alt', '?')} (hg38)
- cDNA: {cdna_change}
- Protein: {protein_change}
- Location: {exon_str}
- Gene: {gene_symbol or 'unknown'}

dbNSFP scores: {json.dumps(scores, default=str)}
ClinVar: {json.dumps(cv_data, default=str)}
gnomAD: {json.dumps(gnomad, default=str)}
OMIM: {json.dumps(omim, default=str)}

Classify the variant type precisely. If it's a stop-gained (p.*Ter or p.*X), classify as 'nonsense/stop-gained'.
"""
                    
                    result = agent.run_sync(prompt)
                    report = result.output
                    
                    st.success("✅ Analysis complete")
                    
                    # Display individual fields
                    c1, c2 = st.columns(2)
                    with c1:
                        st.markdown(f"**Variant Type:** `{getattr(report, 'variant_type', 'N/A')}`")
                    with c2:
                        st.markdown(f"**Protein:** `{getattr(report, 'protein_change', None) or protein_change or 'N/A'}`")
                    
                    st.markdown(f"**Detail:** {getattr(report, 'variant_type_detail', '')}")
                    
                    st.markdown("### ACMG Criteria")
                    st.info(getattr(report, 'acmg_clue', 'N/A'))
                    
                    st.markdown("### Pathogenicity Summary")
                    st.success(getattr(report, 'pathogenicity_summary', 'N/A'))
                    
                    # Full JSON
                    with st.expander("Full structured report (JSON)"):
                        st.json(report.model_dump() if hasattr(report, 'model_dump') else str(report))
                        
            except Exception as e:
                st.warning(f"Pydantic AI analysis fallback: {e}")
                # Fallback: display rule-based analysis
                st.markdown(f"**Variant Type:** `{v_type}`")
                st.markdown(f"**Detail:** {v_detail}")
                st.markdown(f"**ACMG:** {acmg}")
                
                # Add CADD-based assessment
                cadd = None
                if scores and isinstance(scores, dict) and "scores" in scores:
                    cadd = (scores["scores"].get("CADD") or {}).get("phred") if scores["scores"] else None
                elif isinstance(scores, dict):
                    cadd_obj = scores.get("CADD") or {}
                    if isinstance(cadd_obj, dict):
                        cadd = cadd_obj.get("phred")
                
                if cadd is not None:
                    if cadd >= 30:
                        st.error(f"**CADD {cadd}** → Highly deleterious (>99.9% of variants)")
                    elif cadd >= 20:
                        st.warning(f"**CADD {cadd}** → Likely deleterious (>99% of variants)")
                    else:
                        st.write(f"**CADD {cadd}** → Moderate/low impact")
            
            # Errors
            if raw_data.get("errors"):
                with st.expander("⚠️ API Errors"):
                    for e in raw_data["errors"]:
                        st.write(f"- {e}")

with tab2:
    if analyze_btn:
        st.subheader("Raw API Response")
        st.json(raw_data)
    else:
        st.info("Click 'Analyze Variant' to see raw data")

with tab3:
    st.markdown("""
    ## About
    
    ### Architecture
    
    ```
    Streamlit UI  ──►  MARRVEL API  ──► dbNSFP / ClinVar / gnomAD / OMIM
         │
         └── Pydantic AI Agent (structured report generation)
    ```
    
    ### Data Flow
    
    1. **Input**: HGVS or genomic coordinates
    2. **Fetch**: Query MARRVEL.org APIs (same endpoints used by the MARRVEL MCP server)
    3. **Analyze**: Pydantic AI Agent classifies variant type and assesses pathogenicity
    4. **Report**: Structured output with ACMG criteria
    
    ### MCP Integration
    
    The MARRVEL MCP server (`marrvel-mcp`) runs via WSL on this machine:
    ```
    wsl.exe -d Ubuntu -e /home/administrator/MARRVEL_MCP/.venv/bin/python
           /home/administrator/MARRVEL_MCP/marrvel_mcp/server.py
    ```
    
    This Streamlit app queries the same underlying MARRVEL API directly for 
    simplicity and reliability.
    
    ### Tech Stack
    - **Streamlit** — Web UI
    - **Pydantic AI** — Structured analysis agent
    - **MARRVEL API** — Integrated data from dbNSFP, ClinVar, gnomAD, OMIM
    
    ### Running
    
    Start with:
    ```bash
    streamlit run app.py
    ```
    """)
