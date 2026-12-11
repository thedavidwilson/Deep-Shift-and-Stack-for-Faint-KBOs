"""Offline regression tests for MPC ADES PSV export."""

from __future__ import annotations

from pathlib import Path

from src.export_ades import AdesObservation, build_ades_psv, export_kbo0001_ades, export_kbo0002_ades, export_kbo0003_ades


def test_build_ades_psv_structure_and_fields() -> None:
    obs = [
        AdesObservation(
            trk_sub="KBO0001",
            obs_time_mjd_mid=59726.053657,
            ra_deg=214.868638,
            dec_deg=-12.445213,
            rms_ra_arcsec=0.20,
            rms_dec_arcsec=0.20,
            mag=25.92,
            rms_mag=0.15,
        )
    ]
    psv = build_ades_psv(obs)
    assert "# version=2022" in psv
    assert "! mpcCode W84" in psv
    assert "|CCD |W84|2022-05-27T01:17:15.96Z|" in psv
    assert "| 214.868638| -12.445213|" in psv
    assert "@" not in psv  # no personal contact emails


def test_export_kbo0001_ades_writes_7_rows(tmp_path: Path) -> None:
    out = export_kbo0001_ades(tmp_path / "KBO0001_W84.psv")
    text = out.read_text(encoding="utf-8")
    data_rows = [ln for ln in text.splitlines() if "|CCD |" in ln]
    assert len(data_rows) == 7
    for ln in text.splitlines():
        if ln.startswith("! line "):
            assert len(ln[len("! line ") :]) <= 100


def test_export_kbo0003_ades_writes_7_rows(tmp_path: Path) -> None:
    out = export_kbo0003_ades(tmp_path / "KBO0003_W84.psv")
    text = out.read_text(encoding="utf-8")
    data_rows = [ln for ln in text.splitlines() if "|CCD |" in ln and "|KBO0003 " in ln]
    assert len(data_rows) == 7
    for ln in text.splitlines():
        if ln.startswith("! line "):
            assert len(ln[len("! line ") :]) <= 100


def test_export_kbo0002_ades_writes_7_rows(tmp_path: Path) -> None:
    out = export_kbo0002_ades(tmp_path / "KBO0002_W84.psv")
    text = out.read_text(encoding="utf-8")
    data_rows = [ln for ln in text.splitlines() if "|CCD |" in ln and "|KBO0002 " in ln]
    assert len(data_rows) == 7
    for ln in text.splitlines():
        if ln.startswith("! line "):
            assert len(ln[len("! line ") :]) <= 100


def test_export_kbo0003_ades_writes_7_rows(tmp_path: Path) -> None:
    out = export_kbo0003_ades(tmp_path / "KBO0003_W84.psv")
    text = out.read_text(encoding="utf-8")
    data_rows = [ln for ln in text.splitlines() if "|CCD |" in ln and "|KBO0003 " in ln]
    assert len(data_rows) == 7
    for ln in text.splitlines():
        if ln.startswith("! line "):
            assert len(ln[len("! line ") :]) <= 100
