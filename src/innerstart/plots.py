"""Embeddable SVG and PNG panels; underlying numeric tables are always written."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import logomaker


def panels(candidate, summary, base_rows, codon_rows, backgrounds, out):
    fig, axes = plt.subplots(4, 1, figsize=(11, 11), gridspec_kw={"height_ratios": [1.2, 1, 1, 1.2]})
    valid = [r for r in base_rows if r["unit"] == "species"]
    frame = pd.DataFrame([{b: r[f"frequency_{b}"] or 0 for b in "ACGT"} for r in valid])
    frame.index = range(-21, 24)
    logomaker.Logo(frame, ax=axes[0], color_scheme="classic")
    axes[0].axvspan(-.5, 2.5, color="grey", alpha=.15)
    axes[0].set(xlabel="Nucleotide relative to internal start (0)", ylabel="Frequency", title="45 bp reference-anchored logo (equal species weight)", ylim=(0, 1.02))
    counts = json.loads(summary["codon_counts_json"])
    total = sum(counts.values())
    axes[1].bar(list(counts), [n/total for n in counts.values()] if total else [])
    axes[1].set(ylabel="Codon fraction", ylim=(0, 1.05), title="Internal codon (equal species weight)")
    if backgrounds:
        values = [r["conditional_start_conservation"] for r in backgrounds]
        axes[2].hist(values, bins=np.linspace(0, 1, 21), color=".7")
    if summary["conditional_start_conservation"] is not None:
        axes[2].axvline(summary["conditional_start_conservation"], color="firebrick", label="Inner peak")
        axes[2].legend(frameon=False)
    else:
        axes[2].text(.03, .7, "ATG: conditional codon comparison is not informative", transform=axes[2].transAxes)
    axes[2].set(xlabel="Exact start-codon fraction conditional on same amino acid", ylabel="Matched sites", xlim=(-.02, 1.02), title=f"Matched same-CDS background (n={len(backgrounds)})")
    axes[3].plot([r["relative_nt"] for r in valid], [r["reference_base_conservation"] for r in valid], label="Nucleotide", marker=".")
    cod = [r for r in codon_rows if r["unit"] == "species"]
    axes[3].plot([r["relative_codon"]*3+1 for r in cod], [r["amino_acid_conservation"] for r in cod], label="Amino acid", marker="o", markersize=3)
    axes[3].plot([r["relative_codon"]*3+1 for r in cod], [r["start_codon_conservation"] for r in cod], label="Exact codon", linestyle="--")
    axes[3].axvspan(-.5, 2.5, color="grey", alpha=.15)
    axes[3].set(xlabel="Nucleotide relative to internal start", ylabel="Conservation", ylim=(0, 1.05))
    axes[3].legend(frameon=False, ncol=3)
    fig.suptitle(f"{candidate['peak_id']} | {candidate['locus_tag']} | {candidate['start_codon']}\nIndirect comparative evidence; no proof of translation", fontsize=12)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "comparison.svg")
    fig.savefig(out / "comparison.png", dpi=160)
    plt.close(fig)
