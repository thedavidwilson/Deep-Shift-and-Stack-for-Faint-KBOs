"""Generate an interactive zoomable sky map (docs/sky_map.html) and static overview (figures/sky_coverage_map.png)."""

from __future__ import annotations

import glob
import json
from pathlib import Path
import warnings

import astropy.units as u
from astropy.coordinates import GeocentricTrueEcliptic, SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPolygon
import numpy as np
import pandas as pd


EXCLUDED_MAY26 = {3, 31, 34, 35, 40, 41}
EXCLUDED_AUG23 = {16, 31, 33}


def _ccd_polygon_from_fits(fits_path: Path) -> list[tuple[float, float]] | None:
    if not fits_path.exists():
        return None
    with fits.open(fits_path) as hdul:
        hdu = hdul[1] if len(hdul) > 1 and hdul[1].data is not None else hdul[0]
        w = WCS(hdu.header)
        ny, nx = hdu.data.shape
        ccd_name = str(hdu.header.get("EXTNAME", hdu.header.get("DETPOS", "")))
    corners = np.array([[0, 0], [nx - 1, 0], [nx - 1, ny - 1], [0, ny - 1], [0, 0]], dtype=float)
    sc = w.pixel_to_world(corners[:, 0], corners[:, 1])
    ras = [float(r) for r in sc.ra.deg]
    decs = [float(d) for d in sc.dec.deg]
    return list(zip(ras, decs)), ccd_name


def _parse_psv_first_epoch(psv_path: Path) -> list[dict]:
    rows = []
    seen = set()
    for line in psv_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("!") or line.startswith("permID"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) < 12:
            continue
        trk = parts[2]
        if trk in seen:
            continue
        seen.add(trk)
        rows.append(
            {
                "id": trk,
                "obsTime": parts[5],
                "ra_deg": float(parts[6]),
                "dec_deg": float(parts[7]),
                "mag": float(parts[11]),
            }
        )
    return rows


def collect_footprints() -> list[dict]:
    polys: list[dict] = []

    # 1. DECam 2022-05-26/27 (61 CCDs)
    for hdu in range(1, 62):
        p = Path(f"data/photometric_manifest_hdu{hdu}_71f.csv")
        if not p.exists():
            p = Path(f"data/photometric_manifest_hdu{hdu}.csv")
        if not p.exists():
            continue
        df = pd.read_csv(p)
        res = _ccd_polygon_from_fits(Path(str(df["sci_path"].iloc[0])))
        if res is None:
            continue
        pts, ccd = res
        ccd_name = str(df["ccd_name"].iloc[0]) if "ccd_name" in df.columns else ccd
        polys.append(
            {
                "campaign": "DECam 2022-05-26 (Excluded)" if hdu in EXCLUDED_MAY26 else "DECam 2022-05-26 (61 CCDs)",
                "label": f"May 2022 HDU {hdu} ({ccd_name})" + (" [EXCLUDED]" if hdu in EXCLUDED_MAY26 else f" · {len(df)}f"),
                "pts": pts,
                "excluded": hdu in EXCLUDED_MAY26,
            }
        )

    # 2. DECam 2022-05-25 overlap
    for p_str in sorted(glob.glob("data/recovery_20220525_*_manifest.csv")):
        df = pd.read_csv(p_str)
        res = _ccd_polygon_from_fits(Path(str(df["sci_path"].iloc[0])))
        if res is None:
            continue
        pts, ccd = res
        ccd_name = str(df["ccd_name"].iloc[0]) if "ccd_name" in df.columns else ccd
        polys.append(
            {
                "campaign": "DECam 2022-05-25 (Overlap)",
                "label": f"May 25 Overlap ({ccd_name}) · {len(df)}f",
                "pts": pts,
                "excluded": False,
            }
        )

    # 3. DECam 2021-05-16 linking
    for p_str in sorted(glob.glob("data/linking_20210516_*_manifest.csv")):
        df = pd.read_csv(p_str)
        res = _ccd_polygon_from_fits(Path(str(df["sci_path"].iloc[0])))
        if res is None:
            continue
        pts, ccd = res
        ccd_name = str(df["ccd_name"].iloc[0]) if "ccd_name" in df.columns else ccd
        polys.append(
            {
                "campaign": "DECam 2021-05-16 (Linking)",
                "label": f"May 2021 Linking ({ccd_name}) · {len(df)}f",
                "pts": pts,
                "excluded": False,
            }
        )

    # 4. DECam 2022-08-23/24
    for p_str in sorted(glob.glob("data/aug23_ra357_manifest_hdu*_115f.csv")):
        df = pd.read_csv(p_str)
        hdu = int(Path(p_str).stem.split("_hdu")[1].split("_")[0])
        res = _ccd_polygon_from_fits(Path(str(df["sci_path"].iloc[0])))
        if res is None:
            continue
        pts, ccd = res
        ccd_name = str(df["ccd_name"].iloc[0]) if "ccd_name" in df.columns else ccd
        polys.append(
            {
                "campaign": "DECam 2022-08-23 (Excluded)" if hdu in EXCLUDED_AUG23 else "DECam 2022-08-23 (115f Opposition)",
                "label": f"Aug 2022 HDU {hdu} ({ccd_name})" + (" [EXCLUDED]" if hdu in EXCLUDED_AUG23 else " · 115f"),
                "pts": pts,
                "excluded": hdu in EXCLUDED_AUG23,
            }
        )

    # 5. JWST NIRCam fields
    for p_str in sorted(glob.glob("data/jwst_*_manifest.csv")):
        df = pd.read_csv(p_str)
        name = Path(p_str).stem.replace("_manifest", "")
        ra0 = float(df["ra_deg"].median())
        dec0 = float(df["dec_deg"].median())
        cosd = max(np.cos(np.deg2rad(dec0)), 0.1)
        half_d = 1.1 / 60.0  # ~2.2 arcmin NIRCam SW detector
        half_r = half_d / cosd
        pts = [
            (ra0 - half_r, dec0 - half_d),
            (ra0 + half_r, dec0 - half_d),
            (ra0 + half_r, dec0 + half_d),
            (ra0 - half_r, dec0 + half_d),
            (ra0 - half_r, dec0 - half_d),
        ]
        polys.append(
            {
                "campaign": "JWST NIRCam Pilots",
                "label": f"{name} · {len(df)}f",
                "pts": pts,
                "excluded": False,
            }
        )

    return polys


def collect_detections() -> pd.DataFrame:
    rows: list[dict] = []

    kbo_psvs = [
        "data/KBO0001_W84.psv",
        "data/KBO0003_W84.psv",
        "data/KBO0004_2night_W84.psv",
        "data/KBO0005_W84.psv",
        "data/KBO0006_W84.psv",
        "data/KBO0007_0009_W84.psv",
        "data/KBO0010_0011_W84.psv",
        "data/KBO0012_0018_W84.psv",
    ]
    for p in kbo_psvs:
        if Path(p).exists():
            for r in _parse_psv_first_epoch(Path(p)):
                rows.append({**r, "category": "Verified KBO (17)", "detail": f"{r['id']} · VR={r['mag']:.2f} · {r['obsTime']}"})

    if Path("data/KBO0002_W84.psv").exists():
        for r in _parse_psv_first_epoch(Path("data/KBO0002_W84.psv")):
            rows.append({**r, "category": "Sub-5σ Candidate", "detail": f"{r['id']} · VR={r['mag']:.2f} (Z_cal=4.09)"})

    mba_psvs = [
        "data/MBA_S29_W84.psv",
        "data/MBA_S30_S28_W84.psv",
        "data/MBA_HDU4_10_W84.psv",
        "data/MBA_HDU11_14_W84.psv",
        "data/MBA_HDU16_18_W84.psv",
        "data/MBA_HDU19_22_W84.psv",
        "data/MBA_HDU24_30_W84.psv",
        "data/MBA_HDU32_38_W84.psv",
        "data/MBA_HDU39_61_W84.psv",
        "data/MBA_AUG23_HDU1_5_W84.psv",
    ]
    for p in mba_psvs:
        if Path(p).exists():
            for r in _parse_psv_first_epoch(Path(p)):
                rows.append({**r, "category": "Verified MBA (May+Aug)", "detail": f"{r['id']} · VR={r['mag']:.2f} · {r['obsTime']}"})

    # Add Aug 23 cleared objects from HDU 6-45
    for p_str in sorted(glob.glob("data/aug23_ra357_hdu*_gate_ab_cleared.csv")):
        if "hdu1_4" in p_str or "hdu5" in p_str:
            continue
        df = pd.read_csv(p_str)
        for _, r in df.iterrows():
            jpl = str(r.get("jpl_status", ""))
            if r["kind"] == "KBO" and jpl == "KNOWN_MATCH":
                rows.append(
                    {
                        "id": f"{r['ccd_name']}_{r['candidate_id']}",
                        "ra_deg": float(r["ra_deg"]),
                        "dec_deg": float(r["dec_deg"]),
                        "mag": float(r["mag_est"]),
                        "category": "Known-TNO Validation (Aug 2022)",
                        "detail": f"{r['nearest_jpl_name']} ({r['nearest_jpl_sep_arcsec']}\" sep) · Z_cal={r['z_cal']:.2f}",
                    }
                )
            elif r["kind"] == "MBA" and jpl == "NEW_CLEAR":
                rows.append(
                    {
                        "id": f"Aug23_HDU{r['hdu']}_{r['candidate_id']}",
                        "ra_deg": float(r["ra_deg"]),
                        "dec_deg": float(r["dec_deg"]),
                        "mag": float(r["mag_est"]),
                        "category": "Verified MBA (May+Aug)",
                        "detail": f"Aug23 {r['ccd_name']} {r['candidate_id']} · Z_cal={r['z_cal']:.2f} · {r['rate_as_hr']:.2f}\"/hr",
                    }
                )

    return pd.DataFrame(rows)


def build_html(polys: list[dict], dets: pd.DataFrame, out_html: Path) -> None:
    # Ecliptic plane curve (beta = 0)
    lons = np.linspace(0, 360, 361)
    ecl = SkyCoord(lon=lons * u.deg, lat=np.zeros_like(lons) * u.deg, frame=GeocentricTrueEcliptic())
    icrs = ecl.transform_to("icrs")
    order = np.argsort(icrs.ra.deg)
    ecl_ra = [round(float(x), 3) for x in icrs.ra.deg[order]]
    ecl_dec = [round(float(x), 3) for x in icrs.dec.deg[order]]

    styles = {
        "DECam 2022-05-26 (61 CCDs)": ("#38bdf8", "rgba(56, 189, 248, 0.22)"),
        "DECam 2022-05-26 (Excluded)": ("#64748b", "rgba(100, 116, 139, 0.14)"),
        "DECam 2022-05-25 (Overlap)": ("#a855f7", "rgba(168, 85, 247, 0.18)"),
        "DECam 2021-05-16 (Linking)": ("#f59e0b", "rgba(245, 158, 11, 0.20)"),
        "DECam 2022-08-23 (115f Opposition)": ("#10b981", "rgba(16, 185, 129, 0.24)"),
        "DECam 2022-08-23 (Excluded)": ("#64748b", "rgba(100, 116, 139, 0.14)"),
        "JWST NIRCam Pilots": ("#ec4899", "rgba(236, 72, 153, 0.35)"),
    }

    traces = [
        {
            "type": "scatter",
            "mode": "lines",
            "name": "Ecliptic Plane (β = 0°)",
            "x": ecl_ra,
            "y": ecl_dec,
            "line": {"color": "rgba(250, 204, 21, 0.45)", "width": 1.5, "dash": "dot"},
            "hoverinfo": "name",
        }
    ]

    for camp, (line_col, fill_col) in styles.items():
        sub = [p for p in polys if p["campaign"] == camp]
        if not sub:
            continue
        xs, ys, texts = [], [], []
        for p in sub:
            for ra, dec in p["pts"]:
                xs.append(round(ra, 5))
                ys.append(round(dec, 5))
                texts.append(p["label"])
            xs.append(None)
            ys.append(None)
            texts.append(None)
        traces.append(
            {
                "type": "scatter",
                "mode": "lines",
                "name": f"{camp} ({len(sub)})",
                "x": xs,
                "y": ys,
                "text": texts,
                "hoverinfo": "text+x+y",
                "fill": "toself",
                "fillcolor": fill_col,
                "line": {"color": line_col, "width": 1.2},
            }
        )

    det_styles = {
        "Verified KBO (17)": ("#f43f5e", "star", 11),
        "Known-TNO Validation (Aug 2022)": ("#facc15", "diamond", 10),
        "Sub-5σ Candidate": ("#fb923c", "triangle-up", 9),
        "Verified MBA (May+Aug)": ("#a3e635", "circle", 6),
    }
    for cat, (col, sym, sz) in det_styles.items():
        sub = dets[dets["category"] == cat]
        if sub.empty:
            continue
        traces.append(
            {
                "type": "scatter",
                "mode": "markers",
                "name": f"{cat} ({len(sub)})",
                "x": [round(float(v), 5) for v in sub["ra_deg"]],
                "y": [round(float(v), 5) for v in sub["dec_deg"]],
                "text": sub["detail"].tolist(),
                "hovertemplate": "<b>%{text}</b><br>RA: %{x:.5f}°<br>Dec: %{y:.5f}°<extra></extra>",
                "marker": {"color": col, "symbol": sym, "size": sz, "line": {"color": "#0f172a", "width": 0.8}},
            }
        )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1" />
  <title>Sky Coverage Map — Deep Shift-and-Stack for Faint KBOs</title>
  <script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
  <style>
    body {{ margin: 0; font-family: system-ui, -apple-system, sans-serif; background: #0b1120; color: #e2e8f0; }}
    header {{ padding: 14px 20px; border-bottom: 1px solid #1e293b; display: flex; flex-wrap: wrap; align-items: center; justify-content: space-between; gap: 12px; }}
    h1 {{ font-size: 1.05rem; margin: 0; font-weight: 600; }}
    .sub {{ font-size: 0.82rem; color: #94a3b8; margin-top: 2px; }}
    .btns {{ display: flex; flex-wrap: wrap; gap: 6px; }}
    button {{ background: #1e293b; color: #e2e8f0; border: 1px solid #334155; border-radius: 6px; padding: 6px 10px; font-size: 0.8rem; cursor: pointer; }}
    button:hover {{ background: #334155; border-color: #38bdf8; }}
    #map {{ width: 100vw; height: calc(100vh - 70px); }}
  </style>
</head>
<body>
  <header>
    <div>
      <h1>Processed Sky Coverage &amp; Verified Moving-Object Detections</h1>
      <div class="sub">Scroll to zoom, drag to pan, double-click to reset, click legend items to toggle layers. East is left (RA reversed).</div>
    </div>
    <div class="btns">
      <button onclick="zoomTo([360, 0], [-40, 35])">All-Sky Ecliptic</button>
      <button onclick="zoomTo([216.2, 213.3], [-14.7, -11.5])">DECam 2022-05-26/25 (RA 215°)</button>
      <button onclick="zoomTo([358.8, 356.2], [-3.7, -1.5])">DECam 2022-08-23 (RA 357.5°)</button>
      <button onclick="zoomTo([3.7, 3.48], [-30.5, -30.28])">JWST UNCOVER</button>
      <button onclick="zoomTo([80.12, 79.88], [22.7, 22.92])">JWST Ecliptic-RA80</button>
      <button onclick="zoomTo([157.7, 157.5], [5.32, 5.52])">JWST J1030+0524</button>
      <button id="skyBtn" onclick="toggleSkyPhoto()">Sky Photo: ON</button>
    </div>
  </header>
  <div id="map"></div>
  <script>
    const traces = {json.dumps(traces)};
    const skyImages = [
      {{
        source: 'assets/sky_mellinger_allsky.jpg',
        xref: 'x', yref: 'y',
        x: 360.0, y: 90.0,
        sizex: -360.0, sizey: 180.0,
        xanchor: 'left', yanchor: 'top',
        sizing: 'stretch', opacity: 0.85, layer: 'below'
      }},
      {{
        source: 'assets/sky_dss2_may2022.jpg',
        xref: 'x', yref: 'y',
        x: 216.5054, y: -11.3425,
        sizex: -3.4902, sizey: 3.4000,
        xanchor: 'left', yanchor: 'top',
        sizing: 'stretch', opacity: 0.90, layer: 'below'
      }},
      {{
        source: 'assets/sky_dss2_aug2022.jpg',
        xref: 'x', yref: 'y',
        x: 359.0015, y: -1.1000,
        sizex: -3.0031, sizey: 3.0000,
        xanchor: 'left', yanchor: 'top',
        sizing: 'stretch', opacity: 0.90, layer: 'below'
      }}
    ];
    let skyPhotoOn = true;
    const layout = {{
      paper_bgcolor: '#0b1120',
      plot_bgcolor: '#070b14',
      font: {{ color: '#e2e8f0' }},
      margin: {{ l: 55, r: 20, t: 15, b: 50 }},
      xaxis: {{ title: 'Right Ascension (deg, ICRS)', range: [365, -5], gridcolor: 'rgba(148, 163, 184, 0.16)', zeroline: false }},
      yaxis: {{ title: 'Declination (deg, ICRS)', range: [-40, 35], gridcolor: 'rgba(148, 163, 184, 0.16)', zeroline: false }},
      legend: {{ bgcolor: 'rgba(15, 23, 42, 0.85)', bordercolor: '#334155', borderwidth: 1 }},
      images: skyImages,
      hovermode: 'closest',
      dragmode: 'pan'
    }};
    Plotly.newPlot('map', traces, layout, {{ responsive: true, scrollZoom: true }});
    function zoomTo(raRange, decRange) {{
      Plotly.relayout('map', {{ 'xaxis.range': raRange, 'yaxis.range': decRange }});
    }}
    function toggleSkyPhoto() {{
      skyPhotoOn = !skyPhotoOn;
      Plotly.relayout('map', {{ 'images': skyPhotoOn ? skyImages : [] }});
      document.getElementById('skyBtn').textContent = skyPhotoOn ? 'Sky Photo: ON' : 'Sky Photo: OFF';
    }}
  </script>
</body>
</html>
"""
    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(html, encoding="utf-8")


def build_static_png(polys: list[dict], dets: pd.DataFrame, out_png: Path) -> None:
    fig = plt.figure(figsize=(14, 7.2), facecolor="#0b1120")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1.0], hspace=0.30, wspace=0.22)
    ax_all = fig.add_subplot(gs[0, :])
    ax_may = fig.add_subplot(gs[1, 0])
    ax_aug = fig.add_subplot(gs[1, 1])

    lons = np.linspace(0, 360, 361)
    ecl = SkyCoord(lon=lons * u.deg, lat=np.zeros_like(lons) * u.deg, frame=GeocentricTrueEcliptic()).transform_to("icrs")
    order = np.argsort(ecl.ra.deg)

    for ax in (ax_all, ax_may, ax_aug):
        ax.set_facecolor("#070b14")
        ax.tick_params(colors="#cbd5e1", labelsize=9)
        for sp in ax.spines.values():
            sp.set_color("#334155")
        ax.grid(color="#94a3b8", alpha=0.18, linewidth=0.6)
        ax.plot(ecl.ra.deg[order], ecl.dec.deg[order], ":", color="#facc15", alpha=0.65, lw=1.2, label="Ecliptic β=0°", zorder=3)

    mellinger_path = Path("docs/assets/sky_mellinger_allsky.jpg")
    if mellinger_path.exists():
        ax_all.imshow(mpimg.imread(mellinger_path), extent=[360.0, 0.0, -90.0, 90.0], aspect="auto", origin="upper", alpha=0.88, zorder=0)
    dss_may_path = Path("docs/assets/sky_dss2_may2022.jpg")
    if dss_may_path.exists():
        ax_may.imshow(mpimg.imread(dss_may_path), extent=[216.5054, 213.0152, -14.7425, -11.3425], aspect="auto", origin="upper", alpha=0.90, zorder=0)
    dss_aug_path = Path("docs/assets/sky_dss2_aug2022.jpg")
    if dss_aug_path.exists():
        ax_aug.imshow(mpimg.imread(dss_aug_path), extent=[359.0015, 355.9985, -4.1000, -1.1000], aspect="auto", origin="upper", alpha=0.90, zorder=0)

    camp_col = {
        "DECam 2022-05-26 (61 CCDs)": "#38bdf8",
        "DECam 2022-05-26 (Excluded)": "#64748b",
        "DECam 2022-05-25 (Overlap)": "#a855f7",
        "DECam 2021-05-16 (Linking)": "#f59e0b",
        "DECam 2022-08-23 (115f Opposition)": "#10b981",
        "DECam 2022-08-23 (Excluded)": "#64748b",
        "JWST NIRCam Pilots": "#ec4899",
    }

    for p in polys:
        col = camp_col.get(p["campaign"], "#94a3b8")
        arr = np.array(p["pts"][:-1])
        for ax in (ax_all, ax_may, ax_aug):
            ax.add_patch(MplPolygon(arr, closed=True, facecolor=col, edgecolor=col, alpha=0.28, lw=0.8))

    # Plot detections
    kbo = dets[dets["category"] == "Verified KBO (17)"]
    mba = dets[dets["category"] == "Verified MBA (May+Aug)"]
    known = dets[dets["category"] == "Known-TNO Validation (Aug 2022)"]
    for ax in (ax_all, ax_may, ax_aug):
        if not mba.empty:
            ax.scatter(mba["ra_deg"], mba["dec_deg"], s=14, c="#a3e635", edgecolors="#0f172a", lw=0.4, zorder=4, label="Verified MBAs")
        if not kbo.empty:
            ax.scatter(kbo["ra_deg"], kbo["dec_deg"], s=65, marker="*", c="#f43f5e", edgecolors="#0f172a", lw=0.4, zorder=5, label="Verified KBOs")
        if not known.empty:
            ax.scatter(known["ra_deg"], known["dec_deg"], s=36, marker="D", c="#facc15", edgecolors="#0f172a", lw=0.4, zorder=5, label="Known-TNO Validation")

    ax_all.set_xlim(362, -2)
    ax_all.set_ylim(-38, 32)
    ax_all.set_title("All-Sky Processed Footprints (DECam DEEP + JWST NIRCam)", color="#f8fafc", fontsize=11)
    ax_all.set_xlabel("RA (deg)", color="#cbd5e1", fontsize=9)
    ax_all.set_ylabel("Dec (deg)", color="#cbd5e1", fontsize=9)
    ax_all.legend(loc="upper left", fontsize=8, facecolor="#0f172a", edgecolor="#334155", labelcolor="#e2e8f0", ncol=4)

    ax_may.set_xlim(216.2, 213.3)
    ax_may.set_ylim(-14.6, -11.5)
    ax_may.set_title("DECam 2022-05-26/25 (61 CCDs, 17 KBOs + 83 MBAs)", color="#f8fafc", fontsize=10)
    ax_may.set_xlabel("RA (deg)", color="#cbd5e1", fontsize=9)
    ax_may.set_ylabel("Dec (deg)", color="#cbd5e1", fontsize=9)

    ax_aug.set_xlim(358.8, 356.2)
    ax_aug.set_ylim(-3.7, -1.5)
    ax_aug.set_title("DECam 2022-08-23 (115f Opposition, In Progress)", color="#f8fafc", fontsize=10)
    ax_aug.set_xlabel("RA (deg)", color="#cbd5e1", fontsize=9)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=180, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    warnings.filterwarnings("ignore")
    polys = collect_footprints()
    dets = collect_detections()
    build_html(polys, dets, Path("docs/sky_map.html"))
    build_static_png(polys, dets, Path("figures/sky_coverage_map.png"))
    print(f"Built docs/sky_map.html and figures/sky_coverage_map.png ({len(polys)} CCD/detector footprints, {len(dets)} detections)")


if __name__ == "__main__":
    main()
