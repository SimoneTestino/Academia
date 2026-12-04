"""Render the withheld-hour errors in the same Latin Modern type as the technical notebook."""
import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
source=next(root/"Publications" for root in HERE.parents if (root/"Publications/plot_typography.py").is_file())
sys.path.insert(0,str(source))
from plot_typography import apply


def render(comparison, out):
    apply()
    plt.rcParams["svg.hashsalt"]="Dego held-out hourly speed"
    out.mkdir(parents=True,exist_ok=True)
    scores=comparison["scores"]
    for language in ("it","en"):
        it=language=="it"
        fmt=lambda x: (f"{x:.2f}").replace(".",",") if it else f"{x:.2f}"
        models=("pass","climatology","transfer")
        labels=(("Colle invariato","Climatologia locale","Stima dal Colle") if it
                else ("Pass speed","Local climatology","Pass-based fit"))
        fig,axes=plt.subplots(2,1,figsize=(5.4,4.0),sharex=True)
        fig.subplots_adjust(left=.30,right=.95,top=.89,bottom=.15,hspace=.74)
        for ax,phase,title in zip(axes,("year_2025","nov_2026"),
                ("2025","Novembre 2026" if it else "November 2026")):
            row=scores[phase]["all"]
            n=row["pass"]["n"]
            for idx,model in enumerate(models):
                mae=row[model]["mae"]
                ax.hlines(idx,0,mae,color="#ab9379",lw=1.5)
                ax.plot(mae,idx,"o",color="#50392a",ms=5)
                ax.text(mae+.09,idx,fmt(mae),fontsize=10,va="center")
            ax.set(yticks=[0,1,2],yticklabels=labels,ylim=(2.45,-.45),xlim=(0,4.9),xticks=[0,1,2,3,4])
            ax.set_title(f"{title} · {n:,} hours".replace(","," ") if not it else
                         f"{title} · {n:,} ore".replace(","," "),loc="left",fontsize=13)
            ax.grid(axis="x",lw=.4,color="#b7a995",alpha=.7)
            ax.set_axisbelow(True)
            ax.tick_params(axis="both",length=0,labelsize=10)
            ax.spines[:].set_visible(False)
        axes[-1].set_xlabel("Errore assoluto medio (m/s)" if it else "Mean absolute error (m/s)",fontsize=12)
        fig.savefig(out/f"dego-holdout-{language}.svg",transparent=True,metadata={"Date":None})
        plt.close(fig)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("comparison",type=Path)
    cli.add_argument("out",type=Path)
    args=cli.parse_args()
    render(json.loads(args.comparison.read_bytes()),args.out)
