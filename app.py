"""app.py — minimal Gradio UI for the VariantReport agent."""
from __future__ import annotations

import gradio as gr
from pydantic_ai import UsageLimits

from agent import agent
from schemas import VariantReport

USAGE_LIMITS = UsageLimits(request_limit=4, cost_limit=0.25)


class GenomicAgent:
    def __init__(self, system_prompt="Enter an rsID or gnomAD variant ID"):
        self.system_prompt = system_prompt

    def chat(self, user_input: str) -> str:

        try:
            result = agent.run_sync(user_input, usage_limits=USAGE_LIMITS)
        except Exception as e:
            return f"[error calling model: {e}]"
        return result.output.model_dump_json(indent=2), _render_markdown(result.output)

def _render_markdown(report: VariantReport) -> str:
    lines = [
        f"### {report.variant}",
        f"**Requires human review:** {report.requires_human_review}",
        f"**Provisional classification:** {report.provisional_classification}",
        f"**Confidence:** {report.confidence:.2f}",
        "",
        f"**Reasoning:** {report.reasoning_trace}",
    ]
    if report.evidence:
        lines += ["", "**Evidence:**"]
        for e in report.evidence:
            lines.append(f"- `{e.source}` — {e.claim}")
    return "\n".join(lines)

genomic_agent = GenomicAgent()


# ── 5. Gradio UI ────────────────────────────────────────────────────────────

with gr.Blocks(title="Genomic Agent") as demo:
    gr.Markdown("# Variant report generator")
    variant = gr.Textbox(
        label="Variant (rsID or gnomAD variant ID)",
        placeholder="e.g. rs113993960 or 7-117559590-ATCT-A",
    )
    run_btn = gr.Button("Generate report", variant="primary")

    with gr.Tab("Report"):
        md = gr.Markdown()
    with gr.Tab("Raw JSON"):
        raw = gr.Code(language="json")

    run_btn.click(
        genomic_agent.chat,
        inputs=[variant],
        outputs=[raw, md],
    )

if __name__ == "__main__":
    demo.launch()

