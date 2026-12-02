import matplotlib
matplotlib.use("Agg")


def save(fig, out):
    import matplotlib.pyplot as plt
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["svg.hashsalt"] = "portfolio"
    fig.savefig(out / "overview.svg", metadata={"Date": None})
    plt.close(fig)

from multiomics import matched_program_scores
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt
rng=np.random.default_rng(42);n=600
ids=[f"cell_{i:04d}" for i in range(n)]; genes=[f"feature_{i:02d}" for i in range(8)]
pt=pd.Series(rng.uniform(0,1,n),index=ids)
rna=pd.DataFrame(rng.normal(size=(n,8)),index=ids,columns=genes);atac=pd.DataFrame(rng.normal(size=(n,8)),index=ids,columns=genes)
rna.loc[:,genes[:4]]+=2*pt.to_numpy()[:,None];atac.loc[:,genes[:4]]+=1.4*pt.to_numpy()[:,None]
scores,qc=matched_program_scores(rna,atac,pt,{"Program 1":genes[:4]})
out=Path("examples/output");out.mkdir(parents=True,exist_ok=True);qc.to_csv(out/"coverage.csv",index=False)
scores["bin"]=pd.cut(scores.pseudotime,np.linspace(0,1,11),labels=False,include_lowest=True)
summary=scores.groupby(["modality","bin"],observed=True).score.agg(["mean","count"]).reset_index();summary.to_csv(out/"matched_scores.csv",index=False)
fig,ax=plt.subplots(figsize=(8,4.2),layout="constrained")
for m,d in summary.groupby("modality"):
 ax.plot((d.bin+.5)/10,d["mean"],marker="o",label=m)
ax.legend(frameon=False);ax.set(title="Synthetic matched-modality trajectories",xlabel="Relative pseudotime",ylabel="Mean standardized score")
save(fig,out)
