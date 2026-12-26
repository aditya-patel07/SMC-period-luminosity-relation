import matplotlib.pyplot as plt
import numpy as np
import os
from scipy.optimize import curve_fit
from astropy import units as u
from astropy.coordinates import SkyCoord, Distance
from astropy.table import QTable
from astroquery.gaia import Gaia

query = '''
SELECT TOP 15000 a.pf, a.pf_error, a.int_average_g, a.int_average_g_error, b.ra, b.dec, b.parallax, b.parallax_error, a.type_best_classification, a.mode_best_classification
FROM gaiadr3.vari_cepheid AS a
JOIN gaiadr3.gaia_source AS b
ON a.source_id = b.source_id
'''

if os.path.exists("SMC_cepheid_data.ecsv"):
  SMC_data = QTable.read("SMC_cepheid_data.ecsv")
else:
  SMC_data = Gaia.launch_job(query).get_results()
  SMC_data.write("SMC_cepheid_data.ecsv", overwrite=True)
  SMC_data = QTable.read("SMC_cepheid_data.ecsv")
print("Starting Total: ", len(SMC_data))


SMC_centre = SkyCoord(13.1867 * u.deg, -72.8286 * u.deg)
star_coords = SkyCoord(ra=SMC_data["ra"], dec=SMC_data["dec"])
separation = SMC_centre.separation(star_coords)
SMC_list = SMC_data[separation <= 1.5 * u.deg]
print("Total in SMC after cone search: ", len(SMC_list))


SMC_ratio = SMC_list["parallax"]/SMC_list["parallax_error"]
ratio_values = np.asarray(SMC_ratio)
SMC_newlist = SMC_list[abs(SMC_ratio) < 2.5]
print("Total after removing foreground stars: ", len(SMC_newlist))


SMC_ratio1 = SMC_newlist["pf_error"]/SMC_newlist["pf"]
ratio_values1 = np.asarray(SMC_ratio1)
SMC_newlist1 = SMC_newlist[SMC_ratio1 < 0.0001]
print("Total after removing high period error stars: ", len(SMC_newlist1))


SMC_ratio2 = SMC_newlist1["int_average_g_error"]/SMC_newlist1["int_average_g"]
ratio_values2 = np.asarray(SMC_ratio2)
SMC_newlist2 = SMC_newlist1[SMC_ratio2 < 0.004]
print("Total after removing high magnitude error stars: ", len(SMC_newlist2))


intermed=[]
for i in range(len(SMC_newlist2)):
    if SMC_newlist2["mode_best_classification"][i] == "FUNDAMENTAL":
        intermed.append(SMC_newlist2[i])


final=[]
for i in range(len(intermed)):
    if "DCEP" in intermed[i]:
        final.append(intermed[i])
print("Final total after filtering for FUNDAMENTAL & DCEP only stars: ", len(final))
        

ra_values = np.array([row["ra"].to_value(u.deg) for row in final])
dec_values = np.array([row["dec"].to_value(u.deg) for row in final])
pf_values = np.array([row["pf"].to_value(u.d) for row in final])
log_pf_values = np.log10(pf_values)
mag_values = np.array([row["int_average_g"].to_value(u.mag) for row in final])


def func(x,m,c):
    return m*x + c

popt,pcov = curve_fit(func,log_pf_values,mag_values)
perr = np.sqrt(np.diag(pcov))
print('m =', round(popt[0],3), '+/-', round(perr[0],3))
print('c =', round(popt[1],3), '+/-', round(perr[1],3))


fig, ax = plt.subplot_mosaic([["A","B"],["C","D"],["E","E"]], figsize=(10,8))

ax["A"].scatter(SMC_list["ra"], SMC_list["dec"], s=2, color='k')
ax["A"].set_xlabel("Right Ascension / Deg")
ax["A"].set_ylabel("Declination / Deg")
ax["A"].set_title("SMC Cone Search (1.5 deg radius)")


ax["B"].hist(ratio_values1, bins=100, range=(0,0.0003), color='k')
ax["B"].set_xlabel("Period_error/Period")
ax["B"].set_ylabel("Count")
ax["B"].set_title("Fractional Error in Period")


ax["C"].hist(ratio_values2, bins=200, color='k')
ax["C"].set_xlabel("Mag_error/Mag")
ax["C"].set_ylabel("Count")
ax["C"].set_title("Fractional Error in Apparent Magnitude")

ax["D"].hist(ratio_values, bins=300, color='k')
ax["D"].set_xlabel("Parallax/Parallax_error")
ax["D"].set_ylabel("Count")
ax["D"].set_title("Parallax Signal/Noise")

ax["E"].scatter(log_pf_values, mag_values, s=2, color='k')
ax["E"].plot(log_pf_values,func(log_pf_values,*popt),'-',label=f"y = {popt[0]:.3f}+/-{perr[0]:.3f} x + {popt[1]:.3f}+/-{perr[1]:.3f}", color='red')
ax["E"].set_xlabel("log10(Period / Days)", fontsize=12)
ax["E"].set_ylabel("Mean Apparent Magnitude", fontsize=12)
ax["E"].set_title("Period-Luminosity Relation for DCEP Fundamental Cepheid Variables in the Small Magellanic Cloud")
ax["E"].invert_yaxis()
ax["E"].legend()

plt.tight_layout()
plt.savefig("period_luminosity_relation.png", dpi=600, bbox_inches="tight")
plt.show()
