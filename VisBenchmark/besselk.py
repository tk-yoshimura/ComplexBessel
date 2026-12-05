import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

methods = ["amos_besselk"]
colors = ["red"]

for nu in [0, 1.52587890625E-05, 3.0517578125E-05, 0.125, 0.25, 0.5]:
    plt.clf()

    fig = plt.figure(figsize=(6, 6))
    ax = fig.add_subplot(1, 1, 1)

    ax.set_xlabel("Re z")
    ax.set_ylabel("Im z")

    ax.set_xlim([0, 8])
    ax.set_ylim([0, 8])

    if nu == int(nu):
        nu = int(nu)

    for method, color in zip(methods, colors):
        filename = f"besselk_nu{nu}_{method}_convergence"

        data = pd.read_csv(f"../results/{filename}.csv")

        r, i, relerr = data["r"].to_numpy(), data["i"].to_numpy(), data["relerr"].to_numpy()

        r = np.concatenate([[0], r]).reshape((65, 65))
        i = np.concatenate([[0], i]).reshape((65, 65))
        relerr = np.concatenate([[1], relerr]).reshape((65, 65))

        logrelerr = np.log10(relerr)

        ax.contour(r, i, logrelerr, levels=[-38.5], colors=color, linestyles="-")
        ax.contour(r, i, logrelerr, levels=[-37.5], colors=color, linestyles="dashed")

    plt.legend([Line2D([], [], color=c) for c in colors], methods)
    plt.savefig(f"../results/besselk_nu{nu}_convergence.png")