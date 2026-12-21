#!/usr/bin/env python3
"""Step 04: Render side-by-side scATAC UMAP and ST spatial maps for MAGIC-imputed enhancers.

Each enhancer page pairs the balanced scATAC reference UMAP (left) with the
CCA-projected spatial transcriptomics section (right) on a shared per-feature
continuous color scale capped at the 99.5th pooled percentile for display.
"""

import argparse
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Plot side-by-side scATAC UMAP and ST spatial maps for MAGIC-imputed "
            "called-peak enhancer accessibility."
        )
    )
    parser.add_argument(
        "--projection",
        required=True,
        help="Merged ST projection TSV/TSV.gz from 03_transfer_enhancers_to_st.R.",
    )
    parser.add_argument(
        "--magic_reference_umap",
        required=True,
        help="TSV/TSV.gz with reference UMAP coordinates, lineage, and enh__* columns from Step 02.",
    )
    parser.add_argument(
        "--reference_qc",
        required=True,
        help="QC summary TSV from Step 02 (called_peak_magic_reference_qc.tsv).",
    )
    parser.add_argument(
        "--lineage_predictions",
        required=True,
        help="CSV of scATAC-to-ST lineage predictions (columns: barcode, pred_lineage, score_lineage).",
    )
    parser.add_argument(
        "--lineage_palette",
        required=True,
        help="CSV mapping lineage labels to hex colors (columns: label, color).",
    )
    parser.add_argument(
        "--outdir",
        required=True,
        help="Output directory for the PDF report and display-scale summary TSV.",
    )
    parser.add_argument(
        "--sample",
        default="CTRL_2",
        help="ST section/sample label used in output filenames and panel titles [default: %(default)s].",
    )
    parser.add_argument(
        "--max_st_points",
        type=int,
        default=300000,
        help="Maximum number of ST spots plotted (deterministic sample if exceeded) [default: %(default)s].",
    )
    parser.add_argument(
        "--font-dir",
        "--font_dir",
        dest="font_dir",
        default=None,
        help=(
            "Optional directory containing Arial TTF/OTF font files (or path to a font file). "
            "Falls back to system Arial or sans-serif fonts if omitted."
        ),
    )
    return parser.parse_args()


def _strip_prefix(text: str, prefix: str) -> str:
    return text[len(prefix):] if text.startswith(prefix) else text


def configure_fonts(mpl, font_manager, font_dir=None):
    """Register optional Arial fonts from --font-dir and fall back cleanly to system fonts."""
    if font_dir:
        font_root = Path(font_dir)
        candidates = []
        if font_root.is_file():
            candidates.append(font_root)
        elif font_root.is_dir():
            candidates.extend([
                font_root / "Arial.ttf",
                font_root / "arial.ttf",
                font_root / "Arial" / "Arial.ttf",
            ])
            candidates.extend(sorted(font_root.glob("*[Aa]rial*.ttf")))
            candidates.extend(sorted(font_root.glob("*[Aa]rial*.otf")))
        seen = set()
        for path in candidates:
            resolved = str(path)
            if resolved not in seen and path.is_file():
                font_manager.fontManager.addfont(resolved)
                seen.add(resolved)

    available = {f.name for f in font_manager.fontManager.ttflist}
    preferred = ["Arial", "Liberation Sans", "DejaVu Sans"]
    selected = next((name for name in preferred if name in available), "DejaVu Sans")
    fallback_order = [selected] + [name for name in preferred if name != selected]

    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": fallback_order,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.unicode_minus": False,
    })


def resolve_coords(df):
    for xcol, ycol in [
        ("x_plotting", "y_plotting"),
        ("x_image", "y_image"),
        ("x_scaled_image", "y_scaled_image"),
    ]:
        if xcol in df.columns and ycol in df.columns:
            return xcol, ycol
    raise ValueError("No recognized spatial coordinate columns found in projection table")


def style_axis(ax, title):
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(title, fontsize=10)
    for spine in ax.spines.values():
        spine.set_visible(False)


def main():
    args = parse_args()

    # Import heavy numerical/plotting dependencies after CLI parsing so --help
    # runs instantaneously even in minimal environments.
    import numpy as np
    import pandas as pd
    import matplotlib as mpl

    mpl.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.lines import Line2D

    configure_fonts(mpl, font_manager, font_dir=args.font_dir)

    # Near-zero signal renders as a pale tissue silhouette rather than dark
    # background noise. All spots remain plotted on a continuous color scale
    # without lineage gating or binary thresholding.
    enhancer_cmap = LinearSegmentedColormap.from_list(
        "enhancer_magic",
        ["#F1F1F1", "#D9D3EA", "#756BB1", "#3F007D", "#F6E85B", "#F59E0B"],
    )

    def continuous_panel(ax, x, y, values, title, vmax, point_size):
        order = np.argsort(np.nan_to_num(values, nan=-np.inf))
        sc = ax.scatter(
            np.asarray(x)[order],
            np.asarray(y)[order],
            c=np.asarray(values)[order],
            s=point_size,
            marker=".",
            linewidths=0,
            cmap=enhancer_cmap,
            vmin=0,
            vmax=vmax,
            rasterized=True,
        )
        style_axis(ax, title)
        return sc

    def categorical_panel(ax, x, y, labels, palette, title, point_size, legend=False):
        colors = pd.Series(labels, dtype="object").map(palette).fillna("#D9D9D9").to_numpy()
        ax.scatter(x, y, c=colors, s=point_size, marker=".", linewidths=0, rasterized=True)
        style_axis(ax, title)
        if legend:
            label_series = pd.Series(labels)
            shown = [lab for lab in palette if label_series.eq(lab).any()]
            handles = [
                Line2D(
                    [0], [0],
                    marker="o",
                    linestyle="",
                    markersize=5,
                    markerfacecolor=palette[lab],
                    markeredgecolor="none",
                    label=lab,
                )
                for lab in shown
            ]
            ax.legend(
                handles=handles,
                loc="center left",
                bbox_to_anchor=(1.01, 0.5),
                frameon=False,
                fontsize=6.5,
                title="scATAC lineage",
                title_fontsize=7,
            )

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    spatial = pd.read_csv(args.projection, sep="\t")
    umap = pd.read_csv(args.magic_reference_umap, sep="\t")
    qc = pd.read_csv(args.reference_qc, sep="\t")
    pred = pd.read_csv(
        args.lineage_predictions,
        usecols=["barcode", "pred_lineage", "score_lineage"],
    )
    palette_df = pd.read_csv(args.lineage_palette)
    palette = dict(zip(palette_df["label"], palette_df["color"]))

    spatial = spatial.merge(pred, on="barcode", how="left", validate="one_to_one")
    xcol, ycol = resolve_coords(spatial)
    if len(spatial) > args.max_st_points:
        plot_spatial = spatial.sample(args.max_st_points, random_state=101)
    else:
        plot_spatial = spatial

    enh_cols = [c for c in spatial.columns if c.startswith("enh__")]
    if not enh_cols:
        raise ValueError("Projection table contains no enhancer columns named enh__*")
    qc_features = set(qc["feature"])
    missing = [
        _strip_prefix(c, "enh__")
        for c in enh_cols
        if _strip_prefix(c, "enh__") not in qc_features
    ]
    if missing:
        raise ValueError("Enhancer(s) missing from reference QC: " + ", ".join(missing))

    report = outdir / f"{args.sample}_MAGIC_called_peak_enhancer_ST_projection.pdf"
    summary_rows = []
    with PdfPages(report) as pdf:
        # Context page only: categorical lineage assignments are never used to mask enhancer signal.
        fig, axes = plt.subplots(1, 2, figsize=(13.5, 7))
        categorical_panel(
            axes[0],
            umap["UMAP_1"],
            umap["UMAP_2"],
            umap["lineage"],
            palette,
            "Balanced scATAC reference: lineage",
            0.45,
            legend=True,
        )
        categorical_panel(
            axes[1],
            plot_spatial[xcol],
            plot_spatial[ycol],
            plot_spatial["pred_lineage"],
            palette,
            f"{args.sample}: transferred scATAC lineage",
            0.85,
        )
        fig.suptitle("Lineage context for MAGIC-imputed enhancer display", fontsize=14)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        pdf.savefig(fig, dpi=300, bbox_inches="tight")
        plt.close(fig)

        for ecol in enh_cols:
            feature = _strip_prefix(ecol, "enh__")
            qrow = qc.loc[qc["feature"] == feature].iloc[0]
            ref_col = f"enh__{feature}"
            if ref_col not in umap.columns:
                raise ValueError(f"Reference UMAP file lacks column {ref_col}")

            # Shared per-feature upper scale (99.5th pooled percentile) aligns UMAP
            # and spatial color ranges; values above q99.5 are clipped for display only.
            pooled = np.concatenate([
                umap[ref_col].to_numpy(dtype=float),
                spatial[ecol].to_numpy(dtype=float),
            ])
            vmax = float(np.nanquantile(pooled, 0.995))
            if not np.isfinite(vmax) or vmax <= 0:
                vmax = 1.0

            fig, axes = plt.subplots(1, 2, figsize=(13.5, 7))
            sc = continuous_panel(
                axes[0],
                umap["UMAP_1"],
                umap["UMAP_2"],
                umap[ref_col],
                "scATAC: MAGIC-imputed enhancer",
                vmax,
                0.45,
            )
            continuous_panel(
                axes[1],
                plot_spatial[xcol],
                plot_spatial[ycol],
                plot_spatial[ecol],
                f"{args.sample}: CCA-projected imputed enhancer",
                vmax,
                0.85,
            )
            fig.colorbar(
                sc,
                ax=axes,
                fraction=0.028,
                pad=0.02,
                label="MAGIC-imputed enhancer accessibility (feature-specific scale)",
            )
            status = (
                "raw-reference QC pass"
                if bool(qrow.get("reference_pass", False))
                else "raw-reference QC fail"
            )
            fig.suptitle(
                f"{feature} | gene(s): {qrow['genes']} | expected lineage: {qrow['expected_celltype']}\n"
                f"{status}; called peaks={int(qrow['n_overlapping_peaks'])}; "
                f"overlap={qrow['overlap_fraction']:.1%}",
                fontsize=11,
            )
            fig.subplots_adjust(left=0.03, right=0.90, bottom=0.04, top=0.87, wspace=0.05)
            pdf.savefig(fig, dpi=325, bbox_inches="tight")
            plt.close(fig)

            summary_rows.append({
                "feature": feature,
                "genes": qrow["genes"],
                "expected_celltype": qrow["expected_celltype"],
                "reference_pass": qrow.get("reference_pass", np.nan),
                "display_vmax_q995": vmax,
            })

    scales_path = outdir / f"{args.sample}_MAGIC_called_peak_display_scales.tsv"
    pd.DataFrame(summary_rows).to_csv(scales_path, sep="\t", index=False)
    print(f"Saved {report}")


if __name__ == "__main__":
    main()
