import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

co2 = np.array([200,300,400,800,1000,1200,1300,1400,1600,200,300,400,800,1000,1200,1300,1400])
cf = np.array([1.00,1.00,1.00,1.00,1.00,0.99,0.25,0.22,0.19,1.00,0.46,0.42,0.32,0.30,0.26,0.24,0.22])
Tct = np.array([283.0,285.3,287.1,290.9,292.2,293.5,303.7,305.4,308.2,283.0,291.4,293.6,298.6,300.3,302.7,303.9,305.8])
Teff = np.array([256.7,260.5,263.4,270.3,272.9,275.2,289.0,292.2,297.2,256.9,267.5,271.0,279.5,282.7,287.1,289.5,293.0])
zi = np.array([1442,1349,1266,1078,1011,972,834,781,703,1416,1340,1230,1013,949,866,826,766])

updown = 9
co2 = np.concatenate((co2[:updown],np.flip(co2[updown:])))
cf = np.concatenate((cf[:updown],np.flip(cf[updown:])))
Tct = np.concatenate((Tct[:updown],np.flip(Tct[updown:])))
Teff = np.concatenate((Teff[:updown],np.flip(Teff[updown:])))
zi = np.concatenate((zi[:updown], np.flip(zi[updown:])))
dT = Teff - Tct

def qsat(z, T):
    e0 = 611.0
    L0 = 2.5e6
    Rv = 461.0
    T0 = 273.15
    Rd = 287.0
    psurf = 1e5
    g = 9.8

    psat = e0 * np.exp(-L0/Rv * (1 / T - 1/T0))
    pres = psurf * np.exp((-g * z) / (Rd * T))
    qs = Rd/Rv * psat / (pres - psat)
    return qs

qFT = qsat(zi, Tct)*0.2

# curve fit
maxi = 17
inp = np.stack((co2[:maxi], qFT[:maxi]))

def func(x, a, b, c):
    return a + b*np.log(x[0,:]) + c*np.log(x[1,:])

result = curve_fit(func, inp, dT[:maxi], p0=[1,10,10])
a, b, c = result[0][:]
print(a,b,c)

# make plot
fig, axes = plt.subplots(1, 2, figsize=(16,6), sharey=True)
fig.set_facecolor("w")
plt.rcParams.update({"font.size":15})

ax = axes[0]
ax.plot(inp[0,:updown], dT[:updown], "k^", label="Schneider et al. (2019)")
ax.plot(inp[0,updown:], dT[updown:], "kv", label="")

ax.plot(inp[0,:],func(inp,a,b,c),'r-', label="$\Delta T$, Eq. 6")
ax.set_xlabel("CO$_2$ [ppmv]")
ax.set_ylabel("$\Delta T_{em}$ [K]")
ax.grid()

ax = axes[1]
ax.plot(inp[1,:updown]*1e3, dT[:updown], "k^", label="Schneider et al. (2019)")
ax.plot(inp[1,updown:]*1e3, dT[updown:], "kv", label="")
ax.plot(inp[1,:]*1e3,func(inp,a,b,c),'r-', label="$\Delta T_{em}$, Eq. 9")
ax.set_xlabel("$q_{\,t,\!\!\!+}$ [g kg$^{-1}$]")
ax.legend(loc=4)
ax.grid()

plt.rcParams.update({"font.size":15})
plt.savefig("dT_co2_h2o.pdf",dpi=200,bbox_inches="tight")
plt.show()