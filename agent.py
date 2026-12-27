from __future__ import annotations

from pathlib import Path

from dotenv import load_dotenv
import logfire
from pydantic_ai import Agent, UsageLimits
from pydantic_ai.messages import BaseToolReturnPart, ERROR_OUTCOMES

from schemas import VariantReport
from tools import lookup_gnomad, lookup_clinvar, pubmed_search

load_dotenv(dotenv_path=Path(__file__).parent / ".env")
logfire.configure()
logfire.instrument_pydantic_ai()

INSTRUCTIONS = """
You are a variant interpretation assistant. Your only job is to produce a
VariantReport for one variant, grounded in tool results.

Hard rules:
- Never invent an rsID, genomic coordinate, gene symbol, population frequency,
  ClinVar significance, or citation. If a tool did not return it, it is unknown.
- Always call lookup_gnomad before making any frequency claim.
- Always call lookup_clinvar before making any clinical-significance claim.
- If a tool returns no record, set the relevant field to its explicit
  "not_found" / "insufficient_evidence" value and explain why in reasoning_trace.
  Do not guess and do not silently drop the field.
- Every EvidenceItem must name the source that produced it.
- requires_human_review must be true.
- If you cannot support a classification, use the insufficient_evidence
  classification rather than a low-confidence guess.
"""

agent = Agent(
    "openai:gpt-5.6-terra",
    output_type=VariantReport,
    instructions=INSTRUCTIONS,
    tools=[lookup_gnomad, lookup_clinvar, pubmed_search],
    retries={"output": 2},
    name="variant_drafter",
)


def count_retries(result) -> int:
    return sum(
        1
        for message in result.new_messages()
        for part in getattr(message, "parts", [])
        if isinstance(part, BaseToolReturnPart) and part.outcome in ERROR_OUTCOMES
    )


if __name__ == "__main__":
    result = agent.run_sync(
        "Produce a VariantReport for rs113993960. Do not call any tools yet; "
        "mark anything you cannot support as insufficient evidence, and put "
        "what you would look up in reasoning_trace.",
        usage_limits=UsageLimits(request_limit=4, cost_limit=0.25),
    )
    print(result.output.model_dump_json(indent=2))
    print("usage:", result.usage)
    print("retries:", count_retries(result))