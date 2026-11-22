"""UK AISI Inspect AI task for MyelofibrosisBench v2.0 (6-choice default split).

Run:
    inspect eval harness/inspect_ai/myelofibrosis_bench_task.py --model openai/gpt-4o
"""

from __future__ import annotations

from typing import Any

from inspect_ai import Task, task
from inspect_ai.dataset import Sample, hf_dataset
from inspect_ai.scorer import choice
from inspect_ai.solver import multiple_choice, system_message

SYSTEM_PROMPT = (
    "You are an expert hematopathologist, structural pharmacologist, clinical-trial "
    "methodologist, and orphan-drug venture analyst specializing in Primary Myelofibrosis "
    "(ORPHA:824), Autoimmune Myelofibrosis (AIMF), VEXAS syndrome, and iMCD-TAFRO. "
    "Select the single best answer (A, B, C, D, E, or F)."
)


def record_to_sample(record: dict[str, Any]) -> Sample:
    choices_dict: dict[str, str] = record["choices"]
    ordered_choices = [
        choices_dict["A"],
        choices_dict["B"],
        choices_dict["C"],
        choices_dict["D"],
        choices_dict["E"],
        choices_dict["F"],
    ]
    return Sample(
        id=record["id"],
        input=record["question"],
        choices=ordered_choices,
        target=record["correct_choice"],
        metadata={
            "category": record["category"],
            "difficulty": record["difficulty"],
            "critical_harm": record.get("critical_harm", False),
            "required_reasoning_keywords": record["required_reasoning_keywords"],
            "primary_citations": record["primary_citations"],
        },
    )


@task
def myelofibrosis_bench(split: str = "test") -> Task:
    """Evaluate an LLM or biomedical agent on MyelofibrosisBench v2.0."""
    dataset = hf_dataset(
        path="rare-disease-atlas/MyelofibrosisBench",
        name="default",
        split=split,
        sample_fields=record_to_sample,
    )
    return Task(
        dataset=dataset,
        solver=[
            system_message(SYSTEM_PROMPT),
            multiple_choice(),
        ],
        scorer=choice(),
    )
