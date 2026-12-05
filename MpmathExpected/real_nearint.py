import os, itertools
import numpy as np
import mpmath as mpf
import tqdm

mpf.mp.dps = 128

fs = {"bessely": mpf.bessely, "besselk": mpf.besselk}
nus = np.arange(-256, 256+1, 1) / 16
xs = [1/64, 1/32, 1/16, 1/8, 1/4, 1/2, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 64]

for fname in fs.keys():
    dirpath = f"../mpmath_expected/{fname}_real_nearint/"
    os.makedirs(dirpath, exist_ok=True)

    func = fs[fname]

    f_com = open(f"{dirpath}/{fname}_real.txt", "w")

    for x in tqdm.tqdm(xs, f"Processing... {fname}", total=len(xs)):

        x_str = str(x).replace(".", "p")

        f_com.write(f"ddouble[] x{x_str}_expecteds = {{\n")

        f = open(f"{dirpath}/{fname}_real_x{x}.csv", "w")

        for nu in nus:
            if fname == "besselk" and nu < 0:
                continue
            if np.abs(np.round(nu) - nu) > 0.125 or np.round(nu) == nu:
                continue

            y = func(nu, x)
            f.write(f"{mpf.nstr(y, 40, strip_zeros=False, min_fixed=2, max_fixed=1)}\n")
            f_com.write(f"    \"{mpf.nstr(y, 40, strip_zeros=False, min_fixed=2, max_fixed=1)}\",\n")

        f_com.write("};\n")

        f.close()

    f_com.close()