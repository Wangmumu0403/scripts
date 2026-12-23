#!/usr/bin/env python3
"""Smoke tests for the mock SSB MCP server (no network, runs in ~1s).

Run:
    python tests/smoke_test.py
"""

import asyncio
import os
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

os.environ.setdefault("SSB_MOCK_JOB_SECONDS", "0.2")
os.environ.setdefault("SSB_MOCK_SCAN_SECONDS", "0.2")
os.environ.setdefault("SSB_STATE_DIR", tempfile.mkdtemp(prefix="ssb-state-"))

import server as s  # noqa: E402


def test_tool_registration() -> None:
    tools = asyncio.run(s.mcp.list_tools())
    names = {t.name for t in tools}
    expected = {
        "interface_reaction", "classify_interface", "material_summary",
        "electrochemical_window_vs_Li", "ionic_conductivity", "mechanical_check",
        "cathode_energy_density", "prepare_md_structure", "submit_md_job",
        "check_md_job", "mechanical_check_from_md", "scan_substitution_window",
        "submit_scan_job", "check_scan_job",
    }
    assert names == expected, f"tool mismatch: missing={expected - names}, extra={names - expected}"


def test_instant_tools() -> None:
    summary = s.material_summary("LLZO")
    assert summary["ok"] and summary["mock"] is True
    assert summary["formula"] == "Li7La3Zr2O12"

    assert s.material_summary("Unobtainium")["ok"] is False

    rxn = s.interface_reaction("LLZO", "Li")
    assert rxn["ok"] and -0.65 <= rxn["delta_g_ev_per_atom"] <= 0.50
    assert rxn["reaction_products"]

    cls = s.classify_interface("Li3InCl6", "Li")
    assert cls["category"] in {"benign", "coatable", "malignant", "uncertain"}

    window = s.electrochemical_window_vs_Li("Li6PS5Cl")
    assert window["window_v_vs_li"][0] < window["window_v_vs_li"][1]

    cond = s.ionic_conductivity("LLZO")
    assert cond["ionic_conductivity_ms_cm"] == 0.50

    mech = s.mechanical_check("LLZO")
    assert mech["verdict"] == "passes_screening"
    assert s.mechanical_check("PEO-LiTFSI")["verdict"] == "fails_screening"

    cath = s.cathode_energy_density("NMC811")
    assert cath["theoretical_energy_density_wh_kg"] == 740.0
    assert s.cathode_energy_density("Unobtainium")["ok"] is False


def test_md_workflow() -> None:
    bad = s.prepare_md_structure("LLZO", dopant_fraction=0.25)
    assert bad["ok"] is False and bad["error"] == "invalid_dopant"

    prep = s.prepare_md_structure("LLZO", dopant="Ta", dopant_fraction=0.25, supercell=[2, 2, 2])
    assert prep["ok"] and prep["structure_id"].startswith("struct-")
    sid = prep["structure_id"]

    sub = s.submit_md_job(sid)
    assert sub["ok"] and sub["job_id"].startswith("md-")
    jid = sub["job_id"]

    first = s.check_md_job(jid)
    assert first["ok"] and first["modes_total"] == 6
    report_early = s.mechanical_check_from_md(jid)
    assert report_early["ok"] is False

    time.sleep(0.3)
    done = s.check_md_job(jid)
    assert done["ready"] is True and done["status"] == "completed"

    report = s.mechanical_check_from_md(jid)
    assert report["ok"] and report["report"]["verdict"] in {
        "passes_screening", "fails_screening", "inconclusive",
    }
    assert report["report"]["shear_modulus_ci95_gpa"] > 0


def test_scan_workflow() -> None:
    window = s.scan_substitution_window("Li3InCl6", "Cl-Br", "Br")
    assert window["ok"] and "window" in window

    sub = s.submit_scan_job("Li3InCl6", "Cl-Br", "Br", grid_points=11)
    assert sub["ok"] and sub["scan_job_id"].startswith("scan-")
    sid = sub["scan_job_id"]

    time.sleep(0.3)
    done = s.check_scan_job(sid)
    assert done["ready"] is True and done["status"] == "completed"
    assert len(done["result"]["points"]) == 11
    assert "window" in done["result"]


if __name__ == "__main__":
    tests = [
        test_tool_registration,
        test_instant_tools,
        test_md_workflow,
        test_scan_workflow,
    ]
    for fn in tests:
        fn()
        print(f"PASS {fn.__name__}")
    print(f"All {len(tests)} smoke tests passed.")
