#!/usr/bin/env python3
"""SSB Mechanics MCP server — mock backend (scaffold, demo only).

This server exposes the 14 tools described in the "SSE/ASSB 材料研发助手"
agent profile as an MCP stdio server for OpenCode.

IMPORTANT
---------
Every number returned by this scaffold comes from a SYNTHETIC mock fixture
(`data/materials.json`) or from deterministic pseudo-random mock formulas.
Nothing here is a real DFT / MD / database result. All responses carry
`"mock": true` so the agent can (and must) tell the user.
Replace the functions in this file with real backends one by one; keep the
input/output contract so the agent prompt does not need to change.
"""

import hashlib
import json
import os
import re
import time
import uuid
from pathlib import Path
from typing import Any

from mcp.server.fastmcp import FastMCP

ROOT = Path(__file__).resolve().parent

# ---------------------------------------------------------------------------
# Paths / configuration
# ---------------------------------------------------------------------------

def _dir_from_env(env_name: str, default: Path) -> Path:
    raw = os.environ.get(env_name)
    if not raw:
        return default
    path = Path(raw).expanduser()
    if not path.is_absolute():
        path = Path.cwd() / path
    return path


DATA_DIR = _dir_from_env("SSB_DATA_DIR", ROOT / "data")
STATE_DIR = _dir_from_env("SSB_STATE_DIR", ROOT / ".state")
STATE_FILE = STATE_DIR / "state.json"

# Monroe-Newman style screening constants (mock; exposed in output so they can
# be audited / replaced with the real literature values).
G_LI_GPA = 3.4
MN_REQUIRED_RATIO = 2.0
G_CRIT_GPA = G_LI_GPA * MN_REQUIRED_RATIO

MOCK_SOURCE = "synthetic_mock_fixture"
MOCK_NOTE = (
    "当前为 mock 演示数据（非文献值、非真实计算/数据库结果），"
    "仅用于验证 Agent 与工具链路，不能用于科研结论。"
)
MN_CAVEAT = (
    "Monroe-Newman 判据是必要非充分条件：只能排除“明显太软”的体系，"
    "不能断言能抗枝晶（未考虑晶界、孔隙、电流密度、界面形貌等因素）。"
)
SCAN_CAVEAT = (
    "掺杂/空位为简单随机建模（未做电荷平衡 / SQS），仅用于快速筛选。"
)


def _mock_job_seconds() -> float:
    try:
        return max(0.0, float(os.environ.get("SSB_MOCK_JOB_SECONDS", "3.0")))
    except ValueError:
        return 3.0


def _mock_scan_seconds() -> float:
    try:
        return max(0.0, float(os.environ.get("SSB_MOCK_SCAN_SECONDS", "2.0")))
    except ValueError:
        return 2.0


# ---------------------------------------------------------------------------
# Fixture database
# ---------------------------------------------------------------------------

def _load_db() -> dict[str, Any]:
    with (DATA_DIR / "materials.json").open(encoding="utf-8") as fh:
        return json.load(fh)


def _normalize(name: str) -> str:
    return re.sub(r"[\s_\-()]+", "", (name or "").strip().lower())


def _build_index(entries: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    index: dict[str, dict[str, Any]] = {}
    for entry in entries:
        for name in [entry["name"], entry["formula"], *entry.get("aliases", [])]:
            index[_normalize(name)] = entry
    return index


_DB = _load_db()
MATERIALS: list[dict[str, Any]] = _DB["materials"]
CATHODES: list[dict[str, Any]] = _DB["cathodes"]
_MATERIAL_INDEX = _build_index(MATERIALS)
_CATHODE_INDEX = _build_index(CATHODES)


def _find_material(name: str) -> dict[str, Any] | None:
    return _MATERIAL_INDEX.get(_normalize(name))


def _find_cathode(name: str) -> dict[str, Any] | None:
    return _CATHODE_INDEX.get(_normalize(name))


def _available_materials() -> list[str]:
    return [m["name"] for m in MATERIALS]


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _unit(*parts: str) -> float:
    """Deterministic pseudo-random float in [0, 1] from the given parts."""
    digest = hashlib.sha256("|".join(parts).encode("utf-8")).hexdigest()
    return int(digest[:12], 16) / float(0xFFFFFFFFFFFF)


def _meta(tool: str) -> dict[str, Any]:
    return {
        "tool": tool,
        "mock": True,
        "data_source": MOCK_SOURCE,
        "mock_note": MOCK_NOTE,
    }


def _unknown(tool: str, name: str, kind: str = "material") -> dict[str, Any]:
    if kind == "cathode":
        available = [c["name"] for c in CATHODES]
    else:
        available = _available_materials()
    return {
        "ok": False,
        **_meta(tool),
        "error": f"unknown_{kind}",
        "message": f"'{name}' 不在当前 mock 数据库中，无法给出数值；请更换材料或接入真实数据库。",
        "available": available,
    }


def _load_state() -> dict[str, Any]:
    if not STATE_FILE.exists():
        return {"structures": {}, "md_jobs": {}, "scan_jobs": {}}
    try:
        with STATE_FILE.open(encoding="utf-8") as fh:
            state = json.load(fh)
    except (json.JSONDecodeError, OSError):
        return {"structures": {}, "md_jobs": {}, "scan_jobs": {}}
    for key in ("structures", "md_jobs", "scan_jobs"):
        state.setdefault(key, {})
    return state


def _save_state(state: dict[str, Any]) -> None:
    STATE_DIR.mkdir(parents=True, exist_ok=True)
    tmp = STATE_FILE.with_suffix(".tmp")
    tmp.write_text(json.dumps(state, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(STATE_FILE)


def _record_error(tool: str, job_id: str, message: str, kind: str = "job") -> dict[str, Any]:
    return {
        "ok": False,
        **_meta(tool),
        "error": f"unknown_{kind}",
        "message": message,
        "id": job_id,
    }


# ---------------------------------------------------------------------------
# MCP server
# ---------------------------------------------------------------------------

mcp = FastMCP(
    "ssb",
    instructions=(
        "SSB Mechanics tools for all-solid-state battery (ASSB) electrolyte screening. "
        "All tools in this build are MOCK/DEMO backends: every result has mock=true and "
        "must be reported to the user as demo data, never as real calculation. "
        "MD / scan jobs are asynchronous: submit one at a time (never concurrently), "
        "then poll check_* until completed before requesting the report."
    ),
)


# ---------------------------------------------------------------------------
# 1. Interface & thermodynamics (instant lookup in real backend)
# ---------------------------------------------------------------------------

def _interface_delta_g(rec: dict[str, Any], electrode: str) -> float:
    u = _unit("interface", rec["key"], _normalize(electrode))
    return round(-0.65 + 1.15 * u, 3)  # eV per atom, mock


@mcp.tool()
def interface_reaction(electrolyte: str, electrode: str = "Li", temperature_k: float = 298.15) -> dict[str, Any]:
    """Calculate the interface reaction driving force (ΔG) and product phases between an electrolyte and an electrode.

    Args:
        electrolyte: Electrolyte name/formula, e.g. "LLZO", "Li3InCl6".
        electrode: Electrode name, e.g. "Li" (lithium metal) or a cathode such as "NMC811".
        temperature_k: Temperature in Kelvin (default 298.15).
    """
    tool = "interface_reaction"
    rec = _find_material(electrolyte)
    if rec is None:
        return _unknown(tool, electrolyte)
    if temperature_k <= 0:
        return {"ok": False, **_meta(tool), "error": "invalid_temperature", "message": "temperature_k 必须为正数。"}

    dg_ev = _interface_delta_g(rec, electrode)
    is_li = _normalize(electrode) in {"li", "lithium", "锂", "limetal"}
    products = list(rec["reduction_products"] if is_li else rec["oxidation_products"])
    return {
        "ok": True,
        **_meta(tool),
        "electrolyte": rec["name"],
        "electrolyte_formula": rec["formula"],
        "electrode": electrode,
        "temperature_k": temperature_k,
        "delta_g_ev_per_atom": dg_ev,
        "delta_g_kj_per_mol_atom": round(dg_ev * 96.485, 2),
        "is_thermodynamically_favorable": dg_ev < 0,
        "reaction_products": products,
        "reaction_equation": f"{rec['formula']} + {electrode} -> " + " + ".join(products),
        "note": "ΔG 与产物相为 mock 演示值；真实实现中应来自相图/第一性原理计算。",
    }


@mcp.tool()
def classify_interface(electrolyte: str, electrode: str = "Li") -> dict[str, Any]:
    """Classify an electrolyte/electrode interface as benign / coatable / malignant / uncertain.

    Thresholds (mock): dG <= -0.10 eV/atom -> malignant; -0.10 < dG < 0.10 -> coatable;
    dG >= 0.10 -> benign.

    Args:
        electrolyte: Electrolyte name/formula, e.g. "LLZO".
        electrode: Electrode name, e.g. "Li".
    """
    tool = "classify_interface"
    rec = _find_material(electrolyte)
    if rec is None:
        return _unknown(tool, electrolyte)

    dg_ev = _interface_delta_g(rec, electrode)
    if dg_ev <= -0.10:
        category, category_zh, reason = "malignant", "恶性", "界面反应驱动力明显为负，易持续反应。"
    elif dg_ev >= 0.10:
        category, category_zh, reason = "benign", "良性", "界面反应驱动力明显为正，热力学上相对稳定。"
    else:
        category, category_zh, reason = "coatable", "可涂层", "界面反应驱动力接近零，可能需要/适合涂层缓冲层。"
    return {
        "ok": True,
        **_meta(tool),
        "electrolyte": rec["name"],
        "electrode": electrode,
        "category": category,
        "category_zh": category_zh,
        "reason": reason,
        "delta_g_ev_per_atom": dg_ev,
        "confidence": "mock",
        "note": "分类阈值为 mock 演示规则；真实分类规则需由领域专家确认。",
    }


@mcp.tool()
def material_summary(material: str) -> dict[str, Any]:
    """Look up summary properties of an electrolyte material (band gap, conductivity, moduli, stability window, ...).

    Args:
        material: Electrolyte name/formula, e.g. "LLZO", "Li6PS5Cl".
    """
    tool = "material_summary"
    rec = _find_material(material)
    if rec is None:
        return _unknown(tool, material)
    return {
        "ok": True,
        **_meta(tool),
        "material": rec["name"],
        "formula": rec["formula"],
        "band_gap_ev": rec["band_gap_ev"],
        "ionic_conductivity_ms_cm": rec["ionic_conductivity_ms_cm"],
        "shear_modulus_gpa": rec["shear_modulus_gpa"],
        "bulk_modulus_gpa": rec["bulk_modulus_gpa"],
        "reduction_voltage_v_vs_li": rec["reduction_voltage_v"],
        "oxidation_voltage_v_vs_li": rec["oxidation_voltage_v"],
        "band_gap_note": "band gap 是判断钝化层/电子绝缘性的关键指标。",
    }


@mcp.tool()
def electrochemical_window_vs_Li(material: str) -> dict[str, Any]:
    """Return the electrochemical stability window of an electrolyte vs Li/Li+ (reduction/oxidation limits and phases).

    Args:
        material: Electrolyte name/formula, e.g. "Li3InCl6".
    """
    tool = "electrochemical_window_vs_Li"
    rec = _find_material(material)
    if rec is None:
        return _unknown(tool, material)
    return {
        "ok": True,
        **_meta(tool),
        "material": rec["name"],
        "formula": rec["formula"],
        "reduction_voltage_v_vs_li": rec["reduction_voltage_v"],
        "oxidation_voltage_v_vs_li": rec["oxidation_voltage_v"],
        "window_v_vs_li": [rec["reduction_voltage_v"], rec["oxidation_voltage_v"]],
        "reduction_phases": rec["reduction_products"],
        "oxidation_phases": rec["oxidation_products"],
        "note": "电压与相变为 mock 演示值；真实实现需用 grand-potential 相图计算。",
    }


@mcp.tool()
def ionic_conductivity(material: str) -> dict[str, Any]:
    """Look up room-temperature ionic conductivity (mS/cm) of an electrolyte.

    Args:
        material: Electrolyte name/formula, e.g. "LLZO".
    """
    tool = "ionic_conductivity"
    rec = _find_material(material)
    if rec is None:
        return _unknown(tool, material)
    return {
        "ok": True,
        **_meta(tool),
        "material": rec["name"],
        "formula": rec["formula"],
        "ionic_conductivity_ms_cm": rec["ionic_conductivity_ms_cm"],
        "temperature_c": 25.0,
        "note": "室温实测电导为 mock 演示值；真实实现需标注文献/数据库来源与温度。",
    }


@mcp.tool()
def mechanical_check(material: str) -> dict[str, Any]:
    """Quick mechanical screening: shear modulus plus Monroe-Newman dendrite-suppression criterion.

    Args:
        material: Electrolyte name/formula, e.g. "LLZO".
    """
    tool = "mechanical_check"
    rec = _find_material(material)
    if rec is None:
        return _unknown(tool, material)

    shear = rec["shear_modulus_gpa"]
    bulk = rec["bulk_modulus_gpa"]
    passes = shear >= G_CRIT_GPA
    return {
        "ok": True,
        **_meta(tool),
        "material": rec["name"],
        "formula": rec["formula"],
        "shear_modulus_gpa": shear,
        "bulk_modulus_gpa": bulk,
        "shear_to_bulk_ratio": round(shear / bulk, 3),
        "monroe_newman": {
            "g_li_gpa": G_LI_GPA,
            "required_ratio_g_over_g_li": MN_REQUIRED_RATIO,
            "required_shear_modulus_gpa": G_CRIT_GPA,
            "measured_to_required_ratio": round(shear / G_CRIT_GPA, 3),
            "passes_screening": passes,
        },
        "verdict": "passes_screening" if passes else "fails_screening",
        "caveat": MN_CAVEAT,
        "note": "模量来自 mock 查表值，并非 MLIP-MD 真算；需要真算请走 prepare/submit/check/mechanical_check_from_md 流程。",
    }


@mcp.tool()
def cathode_energy_density(cathode: str) -> dict[str, Any]:
    """Theoretical energy density of a cathode active material (Wh/kg, average voltage, specific capacity).

    Args:
        cathode: Cathode name/formula, e.g. "NMC811", "LFP".
    """
    tool = "cathode_energy_density"
    rec = _find_cathode(cathode)
    if rec is None:
        return _unknown(tool, cathode, kind="cathode")

    energy = rec["average_voltage_v"] * rec["specific_capacity_mah_g"]
    return {
        "ok": True,
        **_meta(tool),
        "cathode": rec["name"],
        "formula": rec["formula"],
        "average_voltage_v": rec["average_voltage_v"],
        "specific_capacity_mah_g": rec["specific_capacity_mah_g"],
        "theoretical_energy_density_wh_kg": round(energy, 1),
        "basis": "cathode active material only (excludes anode / electrolyte / packaging)",
        "note": "mock 演示值，非真实材料数据。",
    }


# ---------------------------------------------------------------------------
# 2. MLIP-MD mechanical "true calculation" workflow
# ---------------------------------------------------------------------------

def _composition_atom_count(formula: str) -> int:
    total = 0.0
    for symbol, count in re.findall(r"([A-Z][a-z]?)([0-9]*\.?[0-9]*)", formula):
        if symbol:
            total += float(count) if count else 1.0
    return max(1, int(round(total)))


@mcp.tool()
def prepare_md_structure(
    material: str,
    dopant: str | None = None,
    dopant_fraction: float = 0.0,
    vacancy: str | None = None,
    vacancy_fraction: float = 0.0,
    supercell: list[int] | None = None,
) -> dict[str, Any]:
    """Build an MD-ready structure (supports doping, vacancies, supercell). Step 1 of the MLIP-MD workflow.

    Args:
        material: Base electrolyte name/formula, e.g. "LLZO".
        dopant: Dopant element symbol, e.g. "Ta". Required when dopant_fraction > 0.
        dopant_fraction: Fraction of doped sites, 0.0-1.0 (e.g. 0.25 for 25%).
        vacancy: Vacancy element symbol, e.g. "O". Required when vacancy_fraction > 0.
        vacancy_fraction: Fraction of vacancies, 0.0-1.0.
        supercell: Supercell repeat along a,b,c, e.g. [3, 3, 3]. Default [3, 3, 3].
    """
    tool = "prepare_md_structure"
    rec = _find_material(material)
    if rec is None:
        return _unknown(tool, material)

    supercell = supercell or [3, 3, 3]
    if len(supercell) != 3 or any((not isinstance(n, int)) or n < 1 or n > 6 for n in supercell):
        return {"ok": False, **_meta(tool), "error": "invalid_supercell",
                "message": "supercell 需为 3 个 1-6 的整数，例如 [3, 3, 3]。"}
    if not 0.0 <= dopant_fraction <= 1.0 or not 0.0 <= vacancy_fraction <= 1.0:
        return {"ok": False, **_meta(tool), "error": "invalid_fraction",
                "message": "掺杂/空位分数必须在 0-1 之间。"}
    if dopant_fraction > 0 and (not dopant or not re.fullmatch(r"[A-Z][a-z]?", dopant)):
        return {"ok": False, **_meta(tool), "error": "invalid_dopant",
                "message": "dopant_fraction > 0 时必须提供合法元素符号（如 'Ta'）。"}
    if vacancy_fraction > 0 and (not vacancy or not re.fullmatch(r"[A-Z][a-z]?", vacancy)):
        return {"ok": False, **_meta(tool), "error": "invalid_vacancy",
                "message": "vacancy_fraction > 0 时必须提供合法元素符号（如 'O'）。"}

    key = json.dumps(
        [rec["key"], dopant, round(dopant_fraction, 4), vacancy, round(vacancy_fraction, 4), supercell],
        ensure_ascii=False,
    )
    structure_id = "struct-" + hashlib.sha256(key.encode("utf-8")).hexdigest()[:12]

    state = _load_state()
    existing = state["structures"].get(structure_id)
    if existing:
        return {"ok": True, **_meta(tool), "structure_id": structure_id, "structure": existing,
                "reused": True, "next_step": "submit_md_job(structure_id)"}

    atoms = _composition_atom_count(rec["formula"]) * supercell[0] * supercell[1] * supercell[2]
    record = {
        "structure_id": structure_id,
        "material": rec["name"],
        "formula": rec["formula"],
        "dopant": dopant,
        "dopant_fraction": dopant_fraction,
        "vacancy": vacancy,
        "vacancy_fraction": vacancy_fraction,
        "supercell": supercell,
        "estimated_atoms": atoms,
        "model": "random_substitution_mock",
        "created_at": time.time(),
        "mock": True,
    }
    state["structures"][structure_id] = record
    _save_state(state)
    return {
        "ok": True,
        **_meta(tool),
        "structure_id": structure_id,
        "structure": record,
        "reused": False,
        "assumptions": ["掺杂/空位为简单随机建模（未做电荷平衡 / SQS），仅用于快速筛选。"],
        "next_step": "submit_md_job(structure_id)",
    }


def _md_progress(job: dict[str, Any]) -> dict[str, Any]:
    total = _mock_job_seconds()
    elapsed = max(0.0, time.time() - job["submitted_at"])
    if elapsed >= total:
        completed = 6
        status = "completed"
    else:
        completed = min(5, int(6 * elapsed / total)) if total > 0 else 0
        status = "queued" if elapsed < 0.15 else "running"
    return {
        "status": status,
        "modes_completed": completed,
        "modes_total": 6,
        "percent": round(100.0 * completed / 6.0, 1),
        "elapsed_s": round(elapsed, 2),
        "status_zh": {"queued": "排队中", "running": "计算中", "completed": "已完成"}[status],
    }


@mcp.tool()
def submit_md_job(structure_id: str) -> dict[str, Any]:
    """Submit an MLIP-MD job for a prepared structure. Step 2 of the workflow.

    Submit ONE job at a time; never submit MD jobs concurrently.

    Args:
        structure_id: Structure ID returned by prepare_md_structure.
    """
    tool = "submit_md_job"
    state = _load_state()
    structure = state["structures"].get(structure_id)
    if structure is None:
        return _record_error(tool, structure_id, "未知 structure_id；请先调用 prepare_md_structure。", kind="structure")

    job_id = "md-" + uuid.uuid4().hex[:10]
    job = {
        "job_id": job_id,
        "structure_id": structure_id,
        "material": structure["material"],
        "dopant": structure["dopant"],
        "dopant_fraction": structure["dopant_fraction"],
        "vacancy": structure["vacancy"],
        "vacancy_fraction": structure["vacancy_fraction"],
        "submitted_at": time.time(),
        "status": "queued",
        "strain_modes": 6,
        "mock": True,
    }
    state["md_jobs"][job_id] = job
    _save_state(state)
    progress = _md_progress(job)
    return {
        "ok": True,
        **_meta(tool),
        "job_id": job_id,
        "structure_id": structure_id,
        "status": progress["status"],
        "status_zh": progress["status_zh"],
        "strain_modes": 6,
        "serial_policy": "一次只提交一个 MD 任务；下一次提交前必须等当前任务完成。",
        "next_step": f"check_md_job('{job_id}')",
    }


@mcp.tool()
def check_md_job(job_id: str) -> dict[str, Any]:
    """Check progress of a submitted MLIP-MD job. Step 3 of the workflow.

    Args:
        job_id: Job ID returned by submit_md_job.
    """
    tool = "check_md_job"
    state = _load_state()
    job = state["md_jobs"].get(job_id)
    if job is None:
        return _record_error(tool, job_id, "未知 job_id；请确认是否已通过 submit_md_job 提交。")

    progress = _md_progress(job)
    job["status"] = progress["status"]
    if progress["status"] == "completed":
        job.setdefault("completed_at", time.time())
    _save_state(state)

    result: dict[str, Any] = {
        "ok": True,
        **_meta(tool),
        "job_id": job_id,
        "structure_id": job["structure_id"],
        **progress,
        "ready": progress["status"] == "completed",
    }
    if progress["status"] == "completed":
        result["next_step"] = f"mechanical_check_from_md('{job_id}')"
    else:
        result["next_step"] = "稍后再次调用 check_md_job（不要并发提交新任务）。"
    return result


def _md_report(job: dict[str, Any], state: dict[str, Any]) -> dict[str, Any]:
    material = _find_material(job["material"])
    base_shear = material["shear_modulus_gpa"]
    base_bulk = material["bulk_modulus_gpa"]

    seed_key = f"{job['structure_id']}|{job['dopant']}|{job['dopant_fraction']}|{job['vacancy']}|{job['vacancy_fraction']}"
    factor = 0.80 + 0.40 * _unit("md-factor", seed_key)
    shear_md = round(base_shear * factor, 2)
    bulk_md = round(base_bulk * (0.90 + 0.20 * _unit("md-bulk", seed_key)), 2)
    ci = round(shear_md * (0.03 + 0.06 * _unit("md-ci", seed_key)), 2)
    low, high = round(shear_md - ci, 2), round(shear_md + ci, 2)

    if low >= G_CRIT_GPA:
        verdict = "passes_screening"
    elif high < G_CRIT_GPA:
        verdict = "fails_screening"
    else:
        verdict = "inconclusive"

    return {
        "report_id": "rep-" + uuid.uuid4().hex[:10],
        "job_id": job["job_id"],
        "structure_id": job["structure_id"],
        "material": job["material"],
        "dopant": job["dopant"],
        "dopant_fraction": job["dopant_fraction"],
        "vacancy": job["vacancy"],
        "vacancy_fraction": job["vacancy_fraction"],
        "method": "MLIP-MD (mock)",
        "strain_modes": 6,
        "shear_modulus_gpa": shear_md,
        "shear_modulus_ci95_gpa": ci,
        "shear_modulus_interval_gpa": [low, high],
        "bulk_modulus_gpa": bulk_md,
        "monroe_newman": {
            "g_li_gpa": G_LI_GPA,
            "required_ratio_g_over_g_li": MN_REQUIRED_RATIO,
            "required_shear_modulus_gpa": G_CRIT_GPA,
            "conservative_ratio": round(low / G_CRIT_GPA, 3),
            "passes_screening": verdict == "passes_screening",
        },
        "verdict": verdict,
        "caveat": MN_CAVEAT,
        "model_notes": ["掺杂/空位为简单随机建模（未做电荷平衡 / SQS），仅用于快速筛选。"],
        "mock": True,
    }


@mcp.tool()
def mechanical_check_from_md(job_id: str) -> dict[str, Any]:
    """Produce the mechanical / dendrite-resistance report from a completed MLIP-MD job. Step 4.

    Args:
        job_id: Job ID returned by submit_md_job.
    """
    tool = "mechanical_check_from_md"
    state = _load_state()
    job = state["md_jobs"].get(job_id)
    if job is None:
        return _record_error(tool, job_id, "未知 job_id；请确认是否已通过 submit_md_job 提交。")

    progress = _md_progress(job)
    if progress["status"] != "completed":
        return {
            "ok": False,
            **_meta(tool),
            "error": "job_not_complete",
            "message": "MD 任务尚未完成，无法生成报告；请用 check_md_job 轮询到 completed。",
            "job_id": job_id,
            **progress,
        }

    report = job.get("report")
    if report is None:
        report = _md_report(job, state)
        job["report"] = report
        job["status"] = "completed"
        job.setdefault("completed_at", time.time())
        _save_state(state)

    return {"ok": True, **_meta(tool), "job_id": job_id, "status": "completed", "report": report}


# ---------------------------------------------------------------------------
# 3. Recipe inverse design / substitution scans
# ---------------------------------------------------------------------------

def _scan_metrics(rec: dict[str, Any], axis: str, dopant: str, fraction: float) -> dict[str, float]:
    seed = _unit("scan-g", rec["key"], _normalize(axis), _normalize(dopant))
    seed2 = _unit("scan-b", rec["key"], _normalize(axis), _normalize(dopant))
    base_g = rec["shear_modulus_gpa"]
    base_bg = rec["band_gap_ev"]
    shear = base_g * (1.0 + 0.15 * (seed - 0.5)) * (1.0 - 0.25 * fraction) + 10.0 * (seed - 0.3) * fraction
    band_gap = max(0.1, base_bg + (seed2 - 0.35) * 4.0 * fraction)
    return {"shear_modulus_gpa": round(shear, 2), "band_gap_ev": round(band_gap, 2)}


def _scan_analysis(
    rec: dict[str, Any],
    axis: str,
    dopant: str,
    max_fraction: float,
    grid_points: int,
    min_shear: float,
    min_band_gap: float,
) -> dict[str, Any]:
    grid_points = max(2, min(201, grid_points))
    points = []
    feasible: list[float] = []
    for i in range(grid_points):
        f = max_fraction * i / (grid_points - 1)
        m = _scan_metrics(rec, axis, dopant, f)
        ok = m["shear_modulus_gpa"] >= min_shear and m["band_gap_ev"] >= min_band_gap
        points.append({
            "dopant_fraction": round(f, 4),
            "dopant_percent": round(f * 100.0, 2),
            **m,
            "feasible": ok,
        })
        if ok:
            feasible.append(f)

    if feasible:
        lo, hi = min(feasible), max(feasible)
        window = {
            "feasible": True,
            "fraction_range": [round(lo, 4), round(hi, 4)],
            "dopant_percent_range": [round(lo * 100.0, 2), round(hi * 100.0, 2)],
        }
    else:
        window = {"feasible": False, "fraction_range": None, "dopant_percent_range": None}
    return {
        "material": rec["name"],
        "formula": rec["formula"],
        "axis": axis,
        "dopant": dopant,
        "constraints": {
            "max_fraction": max_fraction,
            "min_shear_modulus_gpa": min_shear,
            "min_band_gap_ev": min_band_gap,
        },
        "window": window,
        "points": points,
    }


@mcp.tool()
def scan_substitution_window(
    material: str,
    axis: str,
    dopant: str,
    max_fraction: float = 0.5,
    min_shear_modulus_gpa: float = G_CRIT_GPA,
    min_band_gap_ev: float = 2.0,
) -> dict[str, Any]:
    """Invert the doping axis to find the composition window satisfying the given constraints (instant result).

    Args:
        material: Base electrolyte, e.g. "Li3InCl6".
        axis: Doping axis, e.g. "Cl-Br" or "Zr-Ta".
        dopant: Dopant element symbol, e.g. "Br" or "Ta".
        max_fraction: Maximum fraction scanned, 0-1 (default 0.5).
        min_shear_modulus_gpa: Minimum allowed shear modulus (default = Monroe-Newman screening threshold 6.8 GPa).
        min_band_gap_ev: Minimum allowed band gap in eV (default 2.0).
    """
    tool = "scan_substitution_window"
    rec = _find_material(material)
    if rec is None:
        return _unknown(tool, material)
    if not (0.0 < max_fraction <= 1.0):
        return {"ok": False, **_meta(tool), "error": "invalid_max_fraction", "message": "max_fraction 需在 (0, 1] 之间。"}
    if not dopant or not re.fullmatch(r"[A-Z][a-z]?", dopant):
        return {"ok": False, **_meta(tool), "error": "invalid_dopant", "message": "dopant 需为合法元素符号，例如 'Br'。"}

    analysis = _scan_analysis(rec, axis, dopant, max_fraction, 41, min_shear_modulus_gpa, min_band_gap_ev)
    sample = [p for i, p in enumerate(analysis["points"]) if i % 8 == 0 or i == len(analysis["points"]) - 1]
    return {
        "ok": True,
        **_meta(tool),
        "material": analysis["material"],
        "formula": analysis["formula"],
        "axis": axis,
        "dopant": dopant,
        "constraints": analysis["constraints"],
        "window": analysis["window"],
        "sample_points": sample,
        "assumptions": [SCAN_CAVEAT],
    }


@mcp.tool()
def submit_scan_job(
    material: str,
    axis: str,
    dopant: str,
    max_fraction: float = 0.5,
    grid_points: int = 21,
    min_shear_modulus_gpa: float = G_CRIT_GPA,
    min_band_gap_ev: float = 2.0,
) -> dict[str, Any]:
    """Submit a dense asynchronous substitution scan job.

    Args:
        material: Base electrolyte, e.g. "Li3InCl6".
        axis: Doping axis, e.g. "Cl-Br".
        dopant: Dopant element symbol, e.g. "Br".
        max_fraction: Maximum fraction scanned, 0-1 (default 0.5).
        grid_points: Number of scan points, 2-201 (default 21).
        min_shear_modulus_gpa: Minimum allowed shear modulus (default 6.8 GPa).
        min_band_gap_ev: Minimum allowed band gap in eV (default 2.0).
    """
    tool = "submit_scan_job"
    rec = _find_material(material)
    if rec is None:
        return _unknown(tool, material)
    if not (0.0 < max_fraction <= 1.0):
        return {"ok": False, **_meta(tool), "error": "invalid_max_fraction", "message": "max_fraction 需在 (0, 1] 之间。"}
    if not (2 <= grid_points <= 201):
        return {"ok": False, **_meta(tool), "error": "invalid_grid_points", "message": "grid_points 需在 2-201 之间。"}
    if not dopant or not re.fullmatch(r"[A-Z][a-z]?", dopant):
        return {"ok": False, **_meta(tool), "error": "invalid_dopant", "message": "dopant 需为合法元素符号，例如 'Br'。"}

    scan_id = "scan-" + uuid.uuid4().hex[:10]
    state = _load_state()
    state["scan_jobs"][scan_id] = {
        "scan_job_id": scan_id,
        "material": rec["key"],
        "material_name": rec["name"],
        "axis": axis,
        "dopant": dopant,
        "max_fraction": max_fraction,
        "grid_points": grid_points,
        "min_shear_modulus_gpa": min_shear_modulus_gpa,
        "min_band_gap_ev": min_band_gap_ev,
        "submitted_at": time.time(),
        "status": "queued",
        "mock": True,
    }
    _save_state(state)
    return {
        "ok": True,
        **_meta(tool),
        "scan_job_id": scan_id,
        "status": "queued",
        "status_zh": "排队中",
        "grid_points": grid_points,
        "next_step": f"check_scan_job('{scan_id}')",
    }


@mcp.tool()
def check_scan_job(scan_job_id: str) -> dict[str, Any]:
    """Check a substitution scan job; when completed returns scan points and the feasible composition window.

    Args:
        scan_job_id: ID returned by submit_scan_job.
    """
    tool = "check_scan_job"
    state = _load_state()
    job = state["scan_jobs"].get(scan_job_id)
    if job is None:
        return _record_error(tool, scan_job_id, "未知 scan_job_id；请先调用 submit_scan_job。")

    total = _mock_scan_seconds()
    elapsed = max(0.0, time.time() - job["submitted_at"])
    if elapsed < total:
        percent = round(100.0 * elapsed / total, 1) if total > 0 else 0.0
        status = "queued" if elapsed < 0.15 else "running"
        job["status"] = status
        _save_state(state)
        return {
            "ok": True,
            **_meta(tool),
            "scan_job_id": scan_job_id,
            "status": status,
            "status_zh": "排队中" if status == "queued" else "扫描中",
            "percent": percent,
            "ready": False,
            "next_step": f"稍后再次调用 check_scan_job('{scan_job_id}')",
        }

    if "result" not in job:
        rec = _find_material(job["material_name"])
        job["result"] = _scan_analysis(
            rec,
            job["axis"],
            job["dopant"],
            job["max_fraction"],
            job["grid_points"],
            job["min_shear_modulus_gpa"],
            job["min_band_gap_ev"],
        )
        job["status"] = "completed"
        job["completed_at"] = time.time()
        _save_state(state)

    return {
        "ok": True,
        **_meta(tool),
        "scan_job_id": scan_job_id,
        "status": "completed",
        "status_zh": "已完成",
        "percent": 100.0,
        "ready": True,
        "result": job["result"],
        "assumptions": [SCAN_CAVEAT],
    }


if __name__ == "__main__":
    mcp.run(transport="stdio")
