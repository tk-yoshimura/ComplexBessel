import os, itertools
import numpy as np
import mpmath as mpf
import tqdm

mpf.mp.dps = 256

fs = {"shi": mpf.shi, "chi": mpf.}
# xs = [0, 1/8, 1/4, 1/2, 1, 2, 3.875, 4, 4.125, 8, 15.875, 16, 16.125, 32, 64, 89.875, 90, 90.125, 128, 
#       -1/8, -1/4, -1/2, -1, -2, -3.875, -4, -4.125, -8, -15.875, -16, -16.125, -32, -64, -89.875, -90, -90.125, -128]

xs = [0, 1/8, 1/4, 1/2, 1, 2, 3.875, 4, 4.125, 8, 16, 32, 64, 128, 
      -1/8, -1/4, -1/2, -1, -2, -3.875, -4, -4.125, -8, -16, -32, -64, -128]

for fname in fs.keys():
    dirpath = f"../mpmath_expected/{fname}/"
    os.makedirs(dirpath, exist_ok=True)

    func = fs[fname]

    f = open(f"{dirpath}/{fname}.csv", "w")

    f.write("r,i,z\n")

    try:
        for r, i in itertools.product(xs, xs):                    
            c = r + i * 1j

            y = func(c)

            s = mpf.nstr(y, 40, strip_zeros=False, min_fixed=2, max_fixed=1)
            s = s.replace(" ", "").replace("j", "i").replace("(", "").replace(")", "")

            f.write(f"\"{s}\",\n")
    except:
        pass

    f.close()