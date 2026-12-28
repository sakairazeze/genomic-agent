# Type annotation best practices
# Use `from __future__ import annotations` to enable postponed evaluation of annotations
# This allows using forward references and avoids issues with circular imports
from __future__ import annotations

import os
from dotenv import load_dotenv
from pathlib import Path
import time
from typing import Any
import httpx
from pydantic import BaseModel, Field
from schemas import PopulationFrequency, ClinicalSignificance, PubMedResult


load_dotenv(dotenv_path=Path(__file__).parent / ".env")
#---------------------------------------------------------------------------------
# Errors
#---------------------------------------------------------------------------------

class ToolError(Exception):
    """Raised when a tool cannot return a usable result"""

#---------------------------------------------------------------------------------
# Object class for returning ClinVar results, useful for different variants  
#---------------------------------------------------------------------------------

class ClinVarLookup(BaseModel):
    query_rsid: str
    records: list[ClinicalSignificance] = Field(default_factory=list)
    n_records: int = 0

#---------------------------------------------------------------------------------
# HTTP helpers
#---------------------------------------------------------------------------------

GNOMAD_URL = "https://gnomad.broadinstitute.org/api"
NCBI_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# From .env file for requests to NCBI APIs
_NCBI_API_KEY = os.getenv("NCBI_API_KEY")  
_NCBI_EMAIL = os.getenv("NCBI_EMAIL")     

def _ncbi_params(**params: Any) -> dict[str, Any]:
    """Return a dictionary of common NCBI API parameters, including API key and email if available."""
    out = {"retmode": "json", **params}
    if _NCBI_API_KEY:
        out["api_key"] = _NCBI_API_KEY
    if _NCBI_EMAIL:
        out["email"] = _NCBI_EMAIL
    return out

def _ncbi_get(endpoint: str, params: dict[str, Any]) -> dict[str, Any]:
    """Perform a GET request to the specified NCBI API endpoint with the given parameters."""
    url = f"{NCBI_BASE}/{endpoint}"
    try:
        response = httpx.get(url, params=_ncbi_params(**params), timeout=30.0)
        response.raise_for_status()
    except httpx.HTTPError as exc:
        raise ToolError(f"NCBI request failed: {exc}") from exc
    time.sleep(0.34)  # NCBI recommends no more than 3 requests per second
    return response.json()

def lookup_clinvar(rsid: str) -> ClinVarLookup:
    """ 
    
    Use this before making any clinical-significance claim. It performs an
    E-utilities esearch for the rsID in ClinVar and then an esummary for the
    best matching variation.

    Args:
        rsid: dbSNP rsID, e.g. "rs113993960".

    Returns:
        ClinicalSignificance object with the ClinVar significance, review status,
        last-reviewed date, and gene/condition if present.

    Raises:
        ToolError: If the NCBI request fails or returns an unexpected result.
    """
    # Concatenates the parameter list to feed the http request for ClinVar search, 
    # and retrieves the search results as a JSON object.
    search = _ncbi_get(
        "esearch.fcgi",
        {"db": "clinvar", "term": rsid, "retmax": 5},
    )
    print(search)
    id_list = (search.get("esearchresult") or {}).get("idlist") or []
    if not id_list:
        ## Try search with corresponding gnomAD ID if available
        gnomad_id = resolve_gnomad_rsid(rsid)
        if gnomad_id:
            search = _ncbi_get(
                "esearch.fcgi",
                {"db": "clinvar", "term": gnomad_id, "retmax": 5},
            )
            id_list = (search.get("esearchresult") or {}).get("idlist") or []
        if not id_list:
            raise ToolError(f"Clinvar returned no variation for rsID: {rsid}")

    summary = _ncbi_get("esummary.fcgi", {"db": "clinvar", "id": ",".join(id_list)})
    result = summary.get("result") or {}

    records: list[ClinicalSignificance] = []
    seen: set[str] = set()
    for uid in id_list:
        # Data structure check
        entry = result.get(uid)
        if not isinstance(entry, dict):
            continue
        
        # If the same variation appears under two IDs, skip.
        # If it hasn't been seen yet, add it to the seen set.
        key = entry.get("variation_id") or uid
        if key in seen:
            continue
        seen.add(key)

        germline = entry.get("germline_classification") or {}
        legacy = entry.get("clinical_significance") or {}
        genes = entry.get("genes") or []
        gene = genes[0].get("symbol") if genes and isinstance(genes[0], dict) else None

        records.append(
            ClinicalSignificance(
                variant_id=key,
                significance=(
                    germline.get("description")
                    or legacy.get("description")
                    or entry.get("clinical_significance")
                ),
                review_status=(
                    germline.get("review_status")
                    or legacy.get("review_status")
                    or entry.get("review_status")
                ),
                last_reviewed=entry.get("last_reviewed")
                or germline.get("last_evaluated"),
                gene=gene,
                condition=entry.get("title"),
                title=entry.get("title"),
                obj_type=entry.get("obj_type"),
            )
        )
    
    return ClinVarLookup(query_rsid=rsid, records=records, n_records=len(records))

def pubmed_search(query: str, max_results: int = 5) -> list[PubMedResult]:
    """Search PubMed and return article metadata.

    Use this to ground a claim in the literature. It returns titles and PMIDs
    only; fetch abstracts separately if you need the full text.

    Args:
        query: PubMed search string, e.g. "CFTR p.Phe508del".
        max_results: maximum number of results to return (default 5).

    Returns:
        A list of PubMedResult. An empty list means no hits, not an error.
    """
    search = _ncbi_get(
        "esearch.fcgi",
        {
            "db": "pubmed",
            "term": query,
            "retmax": max_results,
            "sort": "relevance",
        },
    )
    id_list = (search.get("esearchresult") or {}).get("idlist") or []
    if not id_list:
        return []

    summary = _ncbi_get(
        "esummary.fcgi",
        {"db": "pubmed", "id": ",".join(id_list), 'rettype': 'abstract'},
    )
    result = summary.get("result") or {}
    out: list[PubMedResult] = []
    for uid in id_list:
        entry = result.get(uid) or {}
        out.append(  ## Find a way to append abstract too
            PubMedResult(
                pmid=uid,
                title=entry.get("title"),
                pubdate=entry.get("pubdate"),
                source=entry.get("source"),
            )
        )
    return out

    ## Add and understand Gnomad lookup functions

#---------------------------------------------------------------------------------
# GnomAD helpers
#---------------------------------------------------------------------------------

def _gnomad_query(query: str, variables: dict[str, Any]) -> dict[str, Any]:
    """POST a GraphQL query to gnomAD and return the `data` block."""
    try:
        response = httpx.post(
            GNOMAD_URL,
            json = {"query": query, "variables": variables},
            timeout = 30.0,
        )
        response.raise_for_status()
    except httpx.HTTPError as e:
        raise ToolError(f"gnomAD request failed: {e}") from e
    payload = response.json()
    if payload.get("errors"):
        raise ToolError(f"gnomAD returned errors: {payload['errors']}")
    return payload.get("data")

### QUERY STRING

_GNOMAD_VARIANT_QUERY = """
query Variant($variantId: String!, $dataset: DatasetId!) { 
  variant(variantId: $variantId, dataset: $dataset) {
    variant_id
    rsids
    exome {
      ac
      an
      af
      populations { id ac an }
    }
    genome {
      ac
      an
      af
      populations { id ac an }
    }
  }
}
"""

### RSID SEARCH QUERY, used to find gnomAD variant IDs via rsID
_GNOMAD_RSID_SEARCH_QUERY = """
query SearchRsid($query: String!, $dataset: DatasetId!) {
  variant_search(query: $query, dataset: $dataset) {
    variant_id
  }
}
"""


## Optimization ask: Input should be flexible to accept either rsID or gnomAD variant ID
## formats, modularize this.

def resolve_gnomad_rsid(rsID: str, dataset: str = "gnomad_r4") -> str:
    """Resolve an rsID to a gnomAD variant ID."""
    data = _gnomad_query(
        _GNOMAD_RSID_SEARCH_QUERY,
        {"query": rsID, "dataset": dataset},
    )
    variant_list = [v["variant_id"] for v in (data.get("variant_search") or [])]
    if not variant_list:
        raise ToolError(f"gnomAD returned no variant for rsID {rsID!r}")
    return variant_list[0]

## Avoid using rsID for lookup, not supported by gnomAD searcg API's anymore
def lookup_gnomad(rsID: str, dataset: str = "gnomad_r4") -> PopulationFrequency:
    """Return population allele frequencies for a variant from gnomAD"""
    variantID = resolve_gnomad_rsid(rsID, dataset)
    data = _gnomad_query(
        _GNOMAD_VARIANT_QUERY,
        {"variantId": variantID, "dataset": dataset},
    )
    variant = data.get("variant")
    if variant is None:
        raise ToolError(f"gnomAD returned no variant for {variantID!r}")

    def _population_afs(seq: dict[str, Any] | None) -> dict[str, float]:
        """Logic to calculate exome and genome allele frequencies downstream"""
    
        out: dict[str, float] = {}
        if not seq:
            return out
        for pop in seq.get("populations") or []:
            an = pop.get("an")
            ac = pop.get("ac")
            if an and ac is not None and an  > 0:
                out[pop["id"]] = ac / an
        return out

    exome = variant.get("exome") or {}
    genome = variant.get("genome") or {}

    return PopulationFrequency(
        variant_id=variant.get("variant_id", variantID),
        rsids=variant.get("rsids") or [],
        exome_ac=exome.get("ac"),
        exome_an=exome.get("an"),
        exome_af=exome.get("af"),
        genome_ac=genome.get("ac"),
        genome_an=genome.get("an"),
        genome_af=genome.get("af"),
        populations={**_population_afs(exome), **_population_afs(genome)},
    )