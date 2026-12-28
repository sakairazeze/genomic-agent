from typing import Literal
from pydantic import BaseModel, Field

class Variant(BaseModel):
    rsid: str = Field(pattern=r"^rs\d+$")
    chromosome: str
    position: int = Field(gt=0)
    gene: str

class EvidenceItem(BaseModel):
    source: Literal["clinvar", "gnomad", "pubmed", "hpo", "trial"]
    claim: str
    value: str | float | bool
    provenance_url: str | None = None

class VariantReport(BaseModel):
    variant: Variant
    consequence: Literal["missense", "nonsense", "synonymous", "intronic"]
    evidence: list[EvidenceItem]
    provisional_classification: Literal["pathogenic", "likely_pathogenic", "VUS", "likely_benign", "benign"]
    confidence: float = Field(ge=0.0, le=1.0)
    reasoning_trace: list[str]
    requires_human_review: bool = True

class PopulationFrequency(BaseModel):
    variant_id: str
    rsids: list[str] = Field(default_factory=list)
    exome_af: float | None = None
    exome_ac: int | None = None
    exome_an: int | None = None
    genome_af: float | None = None
    genome_ac: int | None = None
    genome_an: int | None = None
    populations: dict[str, float] = Field(default_factory=dict)

class ClinicalSignificance(BaseModel):
    variant_id: str
    significance: str | None = None
    review_status: str | None = None
    last_reviewed: str | None = None
    gene: str | None = None
    condition: str | None = None
    title: str | None = None

class PubMedResult(BaseModel):
    pmid: str
    title: str | None = None
    pubdate: str | None = None
    source: str | None = None

class Critique(BaseModel):
    unsupported_claims: list[str]
    suggested_corrections: list[str]