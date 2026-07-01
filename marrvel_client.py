"""
MARRVEL API Client - Wraps MARRVEL GraphQL + REST APIs
"""
import httpx
import json
from urllib.parse import quote
from typing import Optional

GRAPHQL_URL = "https://marrvel.org/graphql"
REST_BASE = "https://marrvel.org/data"
TIMEOUT = 15.0


class MarrvelClient:
    def __init__(self):
        self._http = httpx.Client(timeout=TIMEOUT, verify=False)

    def query(self, query_str: str) -> dict:
        resp = self._http.post(GRAPHQL_URL, json={"query": query_str})
        resp.raise_for_status()
        return resp.json()

    def get_gene_by_symbol(self, symbol: str) -> dict:
        q = f"""
        query MyQuery {{
            geneBySymbol(symbol: "{symbol}", taxonId: 9606) {{
                alias, chr, entrezId, hg19Start, hg19Stop, hg38Start, hg38Stop,
                hgncId, uniprotKBId, symbol, name, locusType
                xref {{ ensemblId, omimId }}
            }}
        }}
        """
        return self.query(q)

    def get_dbnsfp(self, chrom: str, pos: int, ref: str, alt: str, build: str = "hg38") -> dict:
        q = f"""
        query MyQuery {{
            dbnsfpByVariant(chr: "{chrom}", pos: {pos}, alt: "{alt}", ref: "{ref}", build: "{build}") {{
                scores {{
                    CADD {{ phred, rawScore }}
                    REVEL {{ scores, rankscore }}
                    SIFT {{ predictions, scores }}
                    Polyphen2HDIV {{ predictions, scores }}
                    Polyphen2HVAR {{ predictions, scores }}
                    MutationAssessor {{ predictions, scores }}
                    MutationTaster {{ predictions, scores }}
                    MCAP {{ prediction, score }}
                    AlphaMissense {{ predictions, scores }}
                    GERPppRS {{ score, rankscore }}
                    phyloP100way_vertebrate {{ score, rankscore }}
                }}
            }}
        }}
        """
        return self.query(q)

    def get_clinvar(self, chrom: str, pos: int, ref: str, alt: str, build: str = "hg38") -> dict:
        variant = f"{chrom}:{pos} {ref}>{alt}"
        q = f"""
        query MyQuery {{
            clinvarByVariant(variant: "{variant}", build: "{build}") {{
                uid, band, condition, interpretation
                significance {{ description, lastEvaluated, reviewStatus }}
            }}
        }}
        """
        return self.query(q)

    def get_gnomad_variant(self, chrom: str, pos: int, ref: str, alt: str) -> dict:
        variant = f"{chrom}:{pos} {ref}>{alt}"
        encoded = quote(variant, safe="")
        resp = self._http.get(f"{REST_BASE}/gnomAD/variant/{encoded}")
        resp.raise_for_status()
        return resp.json()

    def get_omim_by_gene(self, gene_symbol: str) -> dict:
        resp = self._http.get(f"{REST_BASE}/omim/gene/symbol/{gene_symbol}")
        resp.raise_for_status()
        return resp.json()

    def convert_hgvs_to_genomic(self, hgvs: str) -> dict:
        encoded = quote(hgvs, safe="")
        resp = self._http.get(f"{REST_BASE}/mutalyzer/hgvs/{encoded}")
        resp.raise_for_status()
        return resp.json()


_client: Optional[MarrvelClient] = None


def get_client() -> MarrvelClient:
    global _client
    if _client is None:
        _client = MarrvelClient()
    return _client
