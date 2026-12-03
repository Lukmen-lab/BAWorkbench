"""Background generation job shared across Workbench workspaces."""

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from threading import Event

import streamlit as st

from ba_conjugate_generator.exports import check_empty_run_directory
from ba_conjugate_generator.selected_generation import generate_approved, write_selected_run

from .generation_controls import run_generation


@st.cache_resource
def _executor():
    return ThreadPoolExecutor(max_workers=2, thread_name_prefix="workbench-generation")


@dataclass
class GenerationJob:
    total: int | None
    output: Path
    completed: int = 0
    cancel: Event = field(default_factory=Event)
    future: object = None


def start_generation(approvals, output, *, overwrite=False):
    if not overwrite:
        check_empty_run_directory(output)
    job = GenerationJob(len(approvals), output)

    def progress(completed):
        job.completed = completed

    def generate():
        candidates, outcomes = generate_approved(approvals, cancel=job.cancel, progress=progress)
        if overwrite and job.cancel.is_set():
            return candidates, outcomes, "The existing output was preserved after cancellation."
        try:
            write_selected_run(output, candidates, outcomes, overwrite=overwrite)
        except (OSError, ValueError) as exc:
            return candidates, outcomes, str(exc)
        return candidates, outcomes, None

    job.future = _executor().submit(generate)
    st.session_state.generation_job = job


def start_batch_generation(request):
    output = Path(request.output)
    check_empty_run_directory(output)
    job = GenerationJob(None, output)
    job.future = _executor().submit(run_generation, request)
    st.session_state.generation_job = job


@st.fragment(run_every=0.5)
def show_generation_progress():
    job = st.session_state.get("generation_job")
    if job is None:
        return
    if not job.future.done():
        if job.total is None:
            st.info("Generating the predefined candidate library…")
            return
        st.progress(job.completed / job.total, text=f"Ran {job.completed:,} of {job.total:,} approved opportunities")
        if st.button("Cancel generation", disabled=job.cancel.is_set()):
            job.cancel.set()
        return
    st.session_state.pop("generation_job")
    try:
        result = job.future.result()
    except Exception as exc:
        st.session_state["generation_error"] = f"Generation stopped: {exc}"
        st.rerun()
    if job.total is None:
        message = (f"Generated {result['candidate_count']:,} candidates, including "
                   f"{result['unmodified_ba_count']} unmodified bile acids.")
        if result["candidate_count"] > 1000:
            message += " The predefined run includes the first 1,000 ligand YAML files. Export more from Export."
        st.session_state["generation_message"] = message
        st.session_state["pending_run_folder"] = str(job.output)
        st.session_state["pending_workspace"] = "Inspection"
        st.rerun()
    candidates, outcomes, write_error = result
    summary = f"{len(candidates):,} unique products from {len(outcomes):,} completed opportunities."
    if len(outcomes) < job.total:
        summary += f" Cancelled with {job.total - len(outcomes):,} opportunities remaining."
    invalid = sum(item["status"] not in {"generated", "duplicate_product"} for item in outcomes)
    summary += f" {invalid:,} failed validation or execution."
    st.session_state["generation_message"] = summary
    st.session_state["generation_outcomes"] = outcomes
    st.session_state["pending_workspace"] = "Inspection"
    if write_error:
        st.session_state["generation_error"] = f"Could not write {job.output}. Results are available for inspection in this session. {write_error}"
        st.session_state["temporary_products"] = candidates
        st.session_state["pending_product_selection_reset"] = True
    else:
        st.session_state["pending_run_folder"] = str(job.output)
    st.rerun()
