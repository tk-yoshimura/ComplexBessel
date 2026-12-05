import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

methods = ["hankel", "millerbackward", "powerseries"]
colors = ["red", "green", "blue"]

for nu in np.arange(-64, 64 + 1) / 4:
    plt.clf()

    fig = plt.figure(figsize=(6, 6))
    ax = fig.add_subplot(1, 1, 1)

    ax.set_xlabel("Re z")
    ax.set_ylabel("Im z")

    ax.set_xlim([0, 42])
    ax.set_ylim([0, 42])

    if nu == int(nu):
        nu = int(nu)

    for method, color in zip(methods, colors):
        filename = f"bessely_nu{nu}_{method}_convergence"

        data = pd.read_csv(f"../results_ddouble/{filename}.csv")

        r, i, relerr = data["r"].to_numpy(), data["i"].to_numpy(), data["relerr"].replace("∞", 1).to_numpy(dtype=np.float64)

        r = np.concatenate([[0], r]).reshape((85, 85))
        i = np.concatenate([[0], i]).reshape((85, 85))
        relerr = np.concatenate([[1], relerr]).reshape((85, 85))

        logrelerr = np.log10(relerr)

        ax.contour(r, i, logrelerr, levels=[-29.5], colors=color, linestyles="-")
        ax.contour(r, i, logrelerr, levels=[-24.5], colors=color, linestyles="dashed")

    plt.legend([Line2D([], [], color=c) for c in colors], methods)
    plt.savefig(f"../results_ddouble/bessely_nu{nu}_convergence.png")