"""Render four print-width figures directly from the deposited audit tables."""
from pathlib import Path
from io import BytesIO

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
BLUE, RED = "#215d7a", "#b04c2b"
WIDTH = 6.7
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.titleweight": "bold",
                    "axes.spines.right": False, "axes.spines.top": False,
                    "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})


def table(name):
    return pd.read_csv(ROOT / name)


def finish(fig, filename):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / filename, dpi=300, facecolor="white")
    plt.close(fig)


def main():
    sasa = table("craf_1433_sasa_summary.csv")
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.85), layout="constrained")
    for ax, column, title, xlabel in zip(
        axes, ["bsa_glue_peptide_A2", "bsa_glue_pep_marginal_A2"],
        ["A   Peptide alone", "B   Peptide added to scaffold"],
        ["Ligand area occluded (Å²)", "Additional ligand area occluded (Å²)"],
    ):
        for sign, (glue, color) in enumerate([("WPN", BLUE), ("WQN", RED)]):
            d = sasa[(sasa.group == "CRAF_series") & (sasa.glue == glue)]
            y = [int(s.split("mer")[0]) for s in d.construct]
            ax.scatter(d[column], np.array(y) + (sign-.5)*.32, color=color, marker=["o","s"][sign], label=glue)
        ax.set(yticks=[9,11,12,13,14], ylabel="Construct length (residues)", xlabel=xlabel, xlim=(0,None))
        ax.set_title(title, loc="left")
        ax.legend(loc="lower right", frameon=False)
    finish(fig, "Figure1_1433_CRAF_Cooperativity_SASA_Series.png")

    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.05), layout="constrained")
    d = sasa[sasa.group.eq("Cross_client") | sasa.pdb_id.isin(["31US","31UT"])]
    axes[0].barh(np.arange(len(d)), d.bsa_glue_pep_marginal_A2, color=[BLUE if g=="WPN" else RED for g in d.glue])
    axes[0].set(yticks=np.arange(len(d)), yticklabels=[c.split(" pS")[0].replace("ARHG2", "ARHGEF2")+" · "+p for c,p in zip(d.client,d.pdb_id)],
                xlabel="Additional ligand area occluded (Å²)")
    axes[0].invert_yaxis()
    axes[0].set_title("A   Client peptides",loc="left")
    v = table("craf_1433_rasopathy_3d.csv").dropna(subset=["dist_to_WPN_31US_A"]).drop_duplicates("raf1_pos")
    for idx, (col, color, label) in enumerate([("dist_to_WPN_31US_A",BLUE,"WPN"),("dist_to_WQN_31UT_A",RED,"WQN")]):
        axes[1].scatter(v[col], v.raf1_pos+(idx-.5)*.45, c=color, marker=["o","s"][idx], label=label)
    axes[1].set(yticks=v.raf1_pos, xlabel="Nearest ligand atom (Å)", ylabel="Native C-RAF position", xlim=(0,19))
    axes[1].invert_yaxis()
    axes[1].set_title("B   Positions with RAF1 variants",loc="left")
    axes[1].legend(frameon=False, loc="lower right")
    finish(fig, "Figure2_CrossClient_Selectivity_and_RASopathy_3D.png")

    fig, axes = plt.subplots(1,2,figsize=(WIDTH,2.85),layout="constrained")
    r = table("faers_raf_results.csv")
    r = r[r.stratum.eq("Melanoma_Background_Referenced") & r.endpoint.eq("cSCC_KA_Malignant_Strict")]
    d = table("faers_raf_ddi_audit.csv")
    d = d[d.comparison_id.str.startswith("Any_")]
    for ax, data, column, labels, title, color in [
        (axes[0],r,"ROR",r.drug.str.title(),"A   Three-term SCC/KA",BLUE),
        (axes[1],d,"OR_doublet_vs_mono",["Broad skin","SCC/KA","Fever/chills","Cardiac/QT","Ocular","Photo/skin"],"B   BRAF + MEK co-report",RED)]:
        y=np.arange(len(data))
        ax.axvline(1,color="#777777",ls=":",lw=.9,zorder=0)
        ax.errorbar(data[column], y, xerr=np.array([data[column]-data.CI95_lo,data.CI95_hi-data[column]]),
                    fmt="o", color=color, ms=4, capsize=2)
        ax.set(xscale="log",yticks=y,yticklabels=labels,xlabel="Reporting odds ratio (95% CI)")
        ax.invert_yaxis()
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}"))
        ax.set_title(title,loc="left")
    finish(fig,"Figure3_Melanoma_FAERS_Paradoxical_cSCC_and_MEK_Suppression.png")

    d = table("craf_1433_analogs_rdkit.csv").sort_values(["analog_id"],key=lambda x:x.str[-1]+x.str[-2])
    fig, axes = plt.subplots(4,2,figsize=(WIDTH,5.5),layout="constrained")
    for ax, row in zip(axes.flat, d.itertuples()):
        draw=rdMolDraw2D.MolDraw2DCairo(820,225)
        draw.drawOptions().fixedFontSize=31
        draw.drawOptions().useBWAtomPalette()
        draw.drawOptions().padding=.055
        draw.DrawMolecule(Chem.MolFromSmiles(row.canonical_smiles))
        draw.FinishDrawing()
        ax.imshow(Image.open(BytesIO(draw.GetDrawingText())))
        ax.set_title(f"{row.analog_id[-2:]}   ·   C-RAF {row.craf_clashes_lt2p5A}   /   other clients {row.offtarget_total_clashes_lt2p5A}",loc="left",fontsize=8)
        ax.axis("off")
    finish(fig,"Figure4_1433_CRAF_Glues_2D_RDKit_and_Selectivity.png")


if __name__ == "__main__":
    main()
