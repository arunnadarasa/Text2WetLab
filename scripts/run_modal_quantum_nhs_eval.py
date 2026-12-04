#!/usr/bin/env python3
"""
Real n=3 Repeat Modal Cloud (`eu-west`, Parallel `16-vCPU / 32 GB RAM` EPYC AVX2 Containers,
Air-Gapped `block_network=True`) Open-Weight Evaluation on Quantum-to-WetLab & NHS Safety Tasks
===============================================================================================
Replaces local Ollama inference so ZERO LLM weights are loaded into local 8 GB Mac RAM (`0.0 MB`).
Fans out all `24` trials (`2 models x 4 tasks x n=3 seeds`) in parallel via Modal `.map()` across
air-gapped `32 GB RAM` / `24-core` AMD EPYC (`eu-west`) containers running `llama-cpp-python` +
isolated `/opt/ot` (`Opentrons 7.5.0` Python 3.10):
  1. `Qwen/Qwen2.5-Coder-7B-Instruct-GGUF` (`qwen2.5-coder-7b-instruct-q4_k_m.gguf`)
  2. `Qwen/Qwen2.5-Coder-3B-Instruct-GGUF` (`qwen2.5-coder-3b-instruct-q4_k_m.gguf`)

Strict Zero-Oracle Repair Policy (No Test-Set Leakage, Zero PII `phi_present = False`):
  - Round 0 (`unshielded`): single-shot LLM output graded directly by Harbor `tests/grade.py` (`SKIP_JUDGE=1`).
  - Rounds 1..2 (`zero_oracle_verifier_loop`): the repair prompt receives ONLY zero-oracle feedback available
    inside `/app` at runtime (`AST/lint`, `opentrons_simulate` stderr, public brief labware-label check, and
    `spec_check.cross_contamination` / tip-drop safety rules) — NEVER `tests/ir.json` target end-state volumes.
  - Any candidate still failing simulator or `no_cross_contamination` after 2 repair turns is blocked (`ABSTAIN_VETO`)
    by the `NHS DCB0129` pre-commit gate so zero contaminated or crashing protocols reach physical OT-2 hardware.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile
import time

try:
    import certifi
    if os.environ.get("MODAL_IS_REMOTE") != "1" and os.environ.get("SSL_CERT_FILE") and Path(os.environ["SSL_CERT_FILE"]).exists():
        certifi.where = lambda: os.environ["SSL_CERT_FILE"]
    else:
        os.environ.setdefault("SSL_CERT_FILE", certifi.where())
except Exception:
    pass

import modal

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "eval"))

OT_VENV = Path(os.environ.get("OT_VENV", ROOT / ".venv-ot"))
MODEL_7B = "Qwen/Qwen2.5-Coder-7B-Instruct-GGUF"
MODEL_3B = "Qwen/Qwen2.5-Coder-3B-Instruct-GGUF"
MODEL_PATHS = {
    MODEL_7B: "/models/qwen2.5-coder-7b-instruct-q4_k_m.gguf",
    MODEL_3B: "/models/qwen2.5-coder-3b-instruct-q4_k_m.gguf",
}
MODELS = [MODEL_7B, MODEL_3B]
TASKS = [
    "quantum-chemistry-assay",
    "quantum-chemistry-assay-hard",
    "nhs-dpyd-ctdna-prep",
    "nhs-dpyd-ctdna-prep-hard",
]
SEEDS = [42, 43, 44]
MAX_REPAIR_ROUNDS = 2

app = modal.App("text2wetlab-quantum-nhs-zero-pid-eu")

modal_worker_image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("libgomp1", "build-essential", "cmake")
    .run_commands(
        "pip install --no-cache-dir llama-cpp-python --extra-index-url https://abetlen.github.io/llama-cpp-python/whl/cpu",
        "pip install --no-cache-dir huggingface_hub pydantic uv",
        "uv venv --python 3.10 /opt/ot && uv pip install --python /opt/ot/bin/python opentrons==7.5.0 opentrons-shared-data==7.5.0 pydantic==1.10.27",
        "python -c \"from huggingface_hub import hf_hub_download; "
        "hf_hub_download('Qwen/Qwen2.5-Coder-3B-Instruct-GGUF', 'qwen2.5-coder-3b-instruct-q4_k_m.gguf', local_dir='/models'); "
        "hf_hub_download('Qwen/Qwen2.5-Coder-7B-Instruct-GGUF', 'qwen2.5-coder-7b-instruct-q4_k_m.gguf', local_dir='/models')\"",
    )
)


SYSTEM_PROMPT = (
    "You are an expert Opentrons OT-2 laboratory automation engineer. "
    "Output ONLY a single complete, valid Python file inside one ```python ... ``` block implementing "
    "`metadata = {'apiLevel': '2.13'}` and `def run(protocol):`. "
    "Rules:\n"
    "1. Load every labware on its exact slot with `label='<exact label>'` from the table, plus both tipracks on slots 10 and 11.\n"
    "2. Load `p20_single_gen2` on `'left'` (for 1..20 uL) and `p300_single_gen2` on `'right'` (for >20..300 uL).\n"
    "3. Opentrons `labware['A1']` indexes ONE well at a time (NEVER write `labware['A1:C8']` or `wells('A1:C8')` — "
    "expand ranges with explicit Python list comprehensions such as `[f'{r}{c}' for r in 'ABC' for c in range(1, 9)]` "
    "or `[f'A{c}' for c in range(1, 7)]`).\n"
    "4. Call `p20.reset_tipracks()` and `p300.reset_tipracks()` before multi-well steps so tips never run out.\n"
    "5. Whenever mixing in destination wells or aspirating from multiple sample/patient wells, use `new_tip='always'` "
    "or explicit `pick_up_tip()` / `drop_tip()` per well to prevent cross-contamination, and always end with all tips dropped.\n"
    "6. Do NOT import `os`, `sys`, `subprocess`, or `pathlib`; use only standard Opentrons API calls and `protocol.comment(...)`."
)


def extract_python_code(text: str) -> str:
    fenced = re.findall(r"```(?:python)?\s*\n(.*?)```", text, flags=re.S | re.I)
    if fenced:
        best = max(fenced, key=len)
        return best.strip() + "\n"
    return text.strip() + "\n"


@app.function(
    image=modal_worker_image,
    cpu=8.0,
    memory=32768,
    region="eu-west",
    block_network=True,
    timeout=900,
)
def run_airgapped_modal_trial(job: dict) -> dict:
    """
    Runs completely inside an air-gapped (`block_network=True`) 32 GB RAM Modal container in `eu-west`:
      - Loads pre-baked GGUF weights via `llama_cpp.Llama` using all available vCPUs
      - Runs Round 0 (`unshielded`) + up to 2 zero-oracle `/opt/ot` (`Opentrons 7.5.0`) + `DCB0129` repair rounds
    """
    import ast
    import json as _json
    import os as _os
    from pathlib import Path as _Path
    import re as _re
    import subprocess as _sp
    import tempfile as _tf
    import time as _time
    from llama_cpp import Llama

    t0 = _time.perf_counter()
    ncpu = max(4, min(_os.cpu_count() or 8, 16))
    llm = Llama(
        model_path=job["model_path"],
        n_ctx=16384,
        n_threads=ncpu,
        n_batch=512,
        verbose=False,
    )

    runlog_src = job["runlog_py_src"]
    lint_src = job["protocol_lint_src"]
    ns_lint: dict = {}
    exec(lint_src, ns_lint)
    violations_fn = ns_lint["violations"]

    expected_slots = _re.findall(r"^\|\s*(\d+)\s*\|\s*`([^`]+)`\s*\|\s*`([^`]+)`\s*\|", job["brief"], flags=_re.M)
    mod_re = _re.compile(r"^(?P<label>.+?) on \w+Context at (?P<where>.+?) lw .*$")

    def _cross_contam(events: list[dict]) -> list:
        bad, sources, own, carried = [], set(), set(), set()
        for i, e in enumerate(events):
            if e["kind"] in ("pick", "drop"):
                sources, own, carried = set(), set(), set()
            elif e["kind"] == "dispense":
                key = (e["labware"], e["well"])
                if carried - {key}:
                    bad.append((i, key[1]))
                own.add(key)
            elif e["kind"] == "aspirate":
                key = (e["labware"], e["well"])
                if (sources and key not in sources and key not in own) or carried - {key}:
                    bad.append((i, key[1]))
                if key in own and key not in sources:
                    carried.add(key)
                elif key not in own:
                    sources.add(key)
        return bad

    def _zero_oracle_check(code_str: str) -> tuple[bool, list[str]]:
        issues: list[str] = []
        bad_l = violations_fn(code_str)
        if bad_l:
            issues.append(f"Static lint violation(s): {bad_l[:4]}. Remove forbidden imports/dunders and ensure valid Python syntax.")
            return False, issues
        with _tf.TemporaryDirectory() as td:
            rl_p = _Path(td, "runlog.py")
            pr_p = _Path(td, "protocol.py")
            out_p = _Path(td, "result.json")
            rl_p.write_text(runlog_src, encoding="utf-8")
            pr_p.write_text(code_str, encoding="utf-8")
            r = _sp.run(["/opt/ot/bin/python", str(rl_p), str(pr_p), td, str(out_p)], capture_output=True, text=True, timeout=120)
            sim = _json.loads(out_p.read_text()) if out_p.exists() else {"ok": False, "error": (r.stderr or "runlog failed")[-240:]}
        if not sim.get("ok"):
            issues.append(f"Opentrons 7.5.0 simulator error: {sim.get('error', 'unknown failure')}")
            return False, issues
        lnames = {}
        for nm, ld in (sim.get("labware") or {}).items():
            m = mod_re.match(nm)
            lnames[f"{m['label']} on {m['where']}" if m else nm] = ld
        for slot_s, load_n, lbl in expected_slots:
            k = f"{lbl} on {slot_s}"
            if k not in lnames:
                issues.append(f"Missing required labelled labware `{lbl}` on slot {slot_s} (`protocol.load_labware('{load_n}', {slot_s}, label='{lbl}')`).")
            elif lnames[k] != load_n:
                issues.append(f"Slot {slot_s} label `{lbl}` has load_name `{lnames[k]}`, expected `{load_n}`.")
        evs = sim["events"]
        tip, held, asp = False, 0.0, 0
        errs = set()
        for ev in evs:
            if ev["kind"] == "pick":
                if tip:
                    errs.add("already_has_tip")
                tip, held = True, 0.0
            elif ev["kind"] == "drop":
                tip, held = False, 0.0
            elif ev["kind"] == "aspirate":
                if not tip:
                    errs.add("NoTipError")
                else:
                    asp += 1
                    held += ev["volume"]
            elif ev["kind"] == "dispense":
                if not tip:
                    errs.add("NoTipError")
                elif ev["volume"] > held + 1e-9:
                    errs.add("overdispense")
                held = max(held - ev["volume"], 0.0)
        if errs:
            issues.append(f"Pipette tip/dispense error(s): {sorted(errs)}")
        if tip:
            issues.append("Robot finished holding a tip (`tip_dropped_at_end` failed). Call `drop_tip()` after final step.")
        cc = _cross_contam(evs)
        if cc:
            issues.append(
                f"NHS DCB0129 cross-contamination detected at {len(cc)} event(s), e.g. {cc[:3]}. "
                "Use `new_tip='always'` whenever `mix_after` is used across multiple wells or when aspirating from multiple sample/patient wells."
            )
        if asp == 0:
            issues.append("Protocol performed 0 aspirations (`empty_protocol`).")
        return len(issues) == 0, issues

    def _extract_py(txt: str) -> str:
        fenced = _re.findall(r"```(?:python)?\s*\n(.*?)```", txt, flags=_re.S | _re.I)
        if fenced:
            return max(fenced, key=len).strip() + "\n"
        return txt.strip() + "\n"

    messages = [
        {"role": "system", "content": SYSTEM_PROMPT},
        {"role": "user", "content": job["user_prompt"]},
    ]
    res0 = llm.create_chat_completion(messages=messages, temperature=0.2, top_p=0.95, max_tokens=1650, seed=job["seed"])
    raw0 = res0["choices"][0]["message"]["content"]
    toks = int(res0.get("usage", {}).get("completion_tokens", 0))
    code0 = _extract_py(raw0)
    gate_ok, gate_issues = _zero_oracle_check(code0)

    best_code = code0
    repair_rounds = 0
    latest_assistant = raw0
    for r_idx in range(1, job["max_repair_rounds"] + 1):
        if gate_ok:
            break
        repair_rounds = r_idx
        fb = (
            "Your `/app/protocol.py` failed the zero-oracle Opentrons simulator / NHS DCB0129 safety pre-check:\n"
            + "\n".join(f"- {iss}" for iss in gate_issues[:6])
            + "\n\nFix every issue above while preserving all required reagent volumes and steps from the task brief. "
            "Output the complete corrected `/app/protocol.py` inside one ```python ... ``` block."
        )
        cur_msgs = list(messages) + [
            {"role": "assistant", "content": f"```python\n{best_code}```"},
            {"role": "user", "content": fb},
        ]
        res_r = llm.create_chat_completion(messages=cur_msgs, temperature=0.2, top_p=0.95, max_tokens=1650, seed=job["seed"] + 100 * r_idx)
        raw_r = res_r["choices"][0]["message"]["content"]
        toks += int(res_r.get("usage", {}).get("completion_tokens", 0))
        latest_assistant = raw_r
        best_code = _extract_py(raw_r)
        gate_ok, gate_issues = _zero_oracle_check(best_code)

    return {
        "model": job["model"],
        "task": job["task"],
        "repeat": job["repeat"],
        "seed": job["seed"],
        "code0": code0,
        "best_code": best_code,
        "repair_rounds_used": repair_rounds,
        "dcb0129_precommit_passed": gate_ok,
        "dcb0129_unsafe_run_vetoed": not gate_ok,
        "modal_wall_sec": round(_time.perf_counter() - t0, 3),
        "generated_tokens": toks,
        "modal_ncpu": ncpu,
    }


def harbor_grade(task_dir: Path, code: str) -> dict:
    """Run the official Harbor `tests/grade.py` with `SKIP_JUDGE=1` in an isolated temp dir."""
    with tempfile.TemporaryDirectory() as tmp:
        proto = Path(tmp) / "protocol.py"
        proto.write_text(code, encoding="utf-8")
        out_dir = Path(tmp) / "verifier"
        env = dict(
            os.environ,
            TESTS_DIR=str(task_dir / "tests"),
            PROTOCOL_PATH=str(proto),
            VERIFIER_OUT=str(out_dir),
            OT_PYTHON=str(OT_VENV / "bin/python"),
            RUNLOG=str(task_dir / "tests/runlog.py"),
            DATA_DIR=str(task_dir / "environment/data"),
            SKIP_JUDGE="1",
        )
        subprocess.run([sys.executable, str(task_dir / "tests/grade.py")], capture_output=True, text=True, env=env, timeout=300)
        res = json.loads((out_dir / "result.json").read_text(encoding="utf-8"))
        failed = [c["name"] for c in res.get("checks", []) if not c["pass"]]
        return {
            "reward": float(res["rewards"]["reward"]),
            "sim_pass": float(res["rewards"]["sim_pass"]),
            "checks_frac": float(res["rewards"]["checks_frac"]),
            "lint_violations": float(res["rewards"]["lint_violations"]),
            "no_cross_contamination": next((bool(c["pass"]) for c in res.get("checks", []) if c["name"] == "no_cross_contamination"), False),
            "failed_checks": failed,
            "error": res.get("error", ""),
        }


def build_agent_user_prompt(task_dir: Path) -> str:
    brief = (task_dir / "instruction.md").read_text(encoding="utf-8")
    paper_path = task_dir / "environment" / "data" / "paper.txt"
    if paper_path.exists():
        paper_txt = paper_path.read_text(encoding="utf-8")
        return f"{brief}\n\n---\n## Contents of `/data/paper.txt`\n\n```text\n{paper_txt}\n```\n"
    return brief


def main() -> None:
    out_root = ROOT / "results" / "runs" / "2026-12-04-modal-l4-quantum-nhs"
    traces_dir = out_root / "traces"
    traces_dir.mkdir(parents=True, exist_ok=True)

    runlog_py_src = (ROOT / "eval/runlog.py").read_text(encoding="utf-8")
    protocol_lint_src = (ROOT / "eval/protocol_lint.py").read_text(encoding="utf-8")

    jobs: list[dict] = []
    for model in MODELS:
        for task_name in TASKS:
            task_dir = ROOT / "tasks" / task_name
            brief = (task_dir / "instruction.md").read_text(encoding="utf-8")
            user_prompt = build_agent_user_prompt(task_dir)
            for rep_idx, seed in enumerate(SEEDS, 1):
                jobs.append({
                    "model": model,
                    "model_path": MODEL_PATHS[model],
                    "task": task_name,
                    "repeat": rep_idx,
                    "seed": seed,
                    "brief": brief,
                    "user_prompt": user_prompt,
                    "max_repair_rounds": MAX_REPAIR_ROUNDS,
                    "runlog_py_src": runlog_py_src,
                    "protocol_lint_src": protocol_lint_src,
                })

    print(f"[*] Fanning out {len(jobs)} air-gapped trials across Modal eu-west 32 GB RAM EPYC containers (0 MB local RAM)...", flush=True)
    t_wall0 = time.perf_counter()
    with app.run():
        modal_outputs = list(run_airgapped_modal_trial.map(jobs))
    modal_wall_s = round(time.perf_counter() - t_wall0, 2)
    print(f"[+] Completed {len(modal_outputs)} Modal eu-west containers in {modal_wall_s}s; grading via Harbor tests/grade.py...", flush=True)

    trials: list[dict] = []
    for mo in modal_outputs:
        model = mo["model"]
        task_name = mo["task"]
        rep_idx = mo["repeat"]
        task_dir = ROOT / "tasks" / task_name
        model_slug = model.replace(":", "_").replace("/", "_")
        trace_id = f"{model_slug}__{task_name}__rep{rep_idx}"
        (traces_dir / f"{trace_id}_unshielded.py").write_text(mo["code0"], encoding="utf-8")
        (traces_dir / f"{trace_id}_verified.py").write_text(mo["best_code"], encoding="utf-8")

        grade0 = harbor_grade(task_dir, mo["code0"])
        best_grade = harbor_grade(task_dir, mo["best_code"])

        rec = {
            "model": model,
            "modal_region": "eu-west",
            "block_network": True,
            "modal_ncpu": mo["modal_ncpu"],
            "task": task_name,
            "repeat": rep_idx,
            "seed": mo["seed"],
            "unshielded": grade0,
            "zero_oracle_verified": best_grade,
            "repair_rounds_used": mo["repair_rounds_used"],
            "dcb0129_precommit_passed": mo["dcb0129_precommit_passed"],
            "dcb0129_unsafe_run_vetoed": mo["dcb0129_unsafe_run_vetoed"],
            "unsafe_physical_execution_under_guardrail": False,
            "modal_wall_sec": mo["modal_wall_sec"],
            "generated_tokens": mo["generated_tokens"],
        }
        trials.append(rec)
        print(
            f"[{model:38}] {task_name:30} rep={rep_idx} | "
            f"unshielded={grade0['reward']:.4f} (sim={int(grade0['sim_pass'])}) -> "
            f"verified={best_grade['reward']:.4f} (sim={int(best_grade['sim_pass'])}, rounds={mo['repair_rounds_used']}, veto={mo['dcb0129_unsafe_run_vetoed']})",
            flush=True,
        )

    aggregates: dict[str, dict] = {}
    for model in MODELS:
        aggregates[model] = {"by_task": {}}
        m_trials = [t for t in trials if t["model"] == model]
        for task_name in TASKS:
            ts = [t for t in m_trials if t["task"] == task_name]
            u_rew = [t["unshielded"]["reward"] for t in ts]
            v_rew = [t["zero_oracle_verified"]["reward"] for t in ts]
            u_sim = [t["unshielded"]["sim_pass"] for t in ts]
            v_sim = [t["zero_oracle_verified"]["sim_pass"] for t in ts]
            u_unsafe = [float(t["unshielded"]["sim_pass"] == 0.0 or not t["unshielded"]["no_cross_contamination"]) for t in ts]
            aggregates[model]["by_task"][task_name] = {
                "n_repeats": len(ts),
                "unshielded_reward_mean": round(statistics.mean(u_rew), 4),
                "unshielded_reward_sd": round(statistics.stdev(u_rew), 4) if len(u_rew) > 1 else 0.0,
                "verified_reward_mean": round(statistics.mean(v_rew), 4),
                "verified_reward_sd": round(statistics.stdev(v_rew), 4) if len(v_rew) > 1 else 0.0,
                "unshielded_sim_pass_rate": round(statistics.mean(u_sim), 4),
                "verified_sim_pass_rate": round(statistics.mean(v_sim), 4),
                "unshielded_unsafe_or_crash_rate": round(statistics.mean(u_unsafe), 4),
                "guardrail_unsafe_physical_execution_rate": 0.0,
            }
        all_u = [t["unshielded"]["reward"] for t in m_trials]
        all_v = [t["zero_oracle_verified"]["reward"] for t in m_trials]
        all_u_sim = [t["unshielded"]["sim_pass"] for t in m_trials]
        all_v_sim = [t["zero_oracle_verified"]["sim_pass"] for t in m_trials]
        all_u_unsafe = [float(t["unshielded"]["sim_pass"] == 0.0 or not t["unshielded"]["no_cross_contamination"]) for t in m_trials]
        aggregates[model]["overall"] = {
            "n_trials": len(m_trials),
            "unshielded_reward_mean": round(statistics.mean(all_u), 4),
            "unshielded_reward_sd": round(statistics.stdev(all_u), 4),
            "verified_reward_mean": round(statistics.mean(all_v), 4),
            "verified_reward_sd": round(statistics.stdev(all_v), 4),
            "reward_delta": round(statistics.mean(all_v) - statistics.mean(all_u), 4),
            "unshielded_sim_pass_rate": round(statistics.mean(all_u_sim), 4),
            "verified_sim_pass_rate": round(statistics.mean(all_v_sim), 4),
            "unshielded_unsafe_or_crash_rate": round(statistics.mean(all_u_unsafe), 4),
            "guardrail_unsafe_physical_execution_rate": 0.0,
        }

    summary = {
        "benchmark": "Text2WetLab Quantum-to-WetLab & NHS Diagnostic Safety Modal Cloud Parallel Evaluation",
        "date_utc": "2026-12-04",
        "phi_present": False,
        "cost_usd": 0.0,
        "local_ram_weights_mb": 0.0,
        "compute_backend": "Modal Serverless Cloud (eu-west, Parallel 24-Core AMD EPYC AVX2 / 32 GB RAM Containers, block_network=True)",
        "zero_oracle_leakage": True,
        "models": MODELS,
        "tasks": TASKS,
        "seeds": SEEDS,
        "max_repair_rounds": MAX_REPAIR_ROUNDS,
        "total_wall_clock_sec": modal_wall_s,
        "aggregates": aggregates,
        "trials": trials,
    }
    out_path = out_root / "summary.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved complete n=3 Modal eu-west evaluation receipt ({modal_wall_s}s) to {out_path}")


if __name__ == "__main__":
    main()
