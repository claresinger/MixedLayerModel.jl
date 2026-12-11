import xarray as xr
import numpy as np
import matplotlib.pyplot as plt

dsdata = xr.open_dataset("../data/ds_CF_D.nc")

CFmax = 0.8
CFmin = 0.1
m = 8
dcrit = 1
def CFd(x): return CFmax - (CFmax - CFmin) / (1 + (1/9)*np.exp(-m*(x-dcrit)))

plt.rcParams.update({"font.size":12})
fig, ax = plt.subplots(1,1,figsize=(6,4))
ax.scatter(dsdata.LHF / dsdata.dF * 0.4, dsdata.allsc, color="grey", label="ERA5/MODIS/CASSCAD")
x = np.linspace(0,10,1000)
ax.plot(x, CFd(x), "r-", label="CF$_{d}$, Eq. 8")
ax.set_xlim(0.1,1.5)
ax.set_ylim(-0.05,0.9)
ax.set_ylabel("Cloud fraction")
ax.set_xlabel("$\mathscr{D}$, decoupling parameter")
ax.legend()
ax.grid()
plt.rcParams.update({"font.size":12})

plt.savefig("D_vs_CF.pdf", facecolor="w", bbox_inches="tight", dpi=200)
plt.show()