import xml.etree.ElementTree as ET
import numpy as np
from scipy.special import spherical_jn,spherical_yn
import matplotlib.pyplot as plt
import csv
c=3e8
pi=np.pi
tree=ET.parse("task_rcs_01.xml")
root=tree.getroot()
variants=root.findall("variant")
variant=variants[2]
D=float(variant.get("D"))
fmin=float(variant.get("fmin"))
fmax=float(variant.get("fmax"))
r=D/2
frequencies=np.linspace(fmin,fmax,200)
sigma_values=[]
with open("result.csv","w",newline="",encoding="utf-8") as file:
    writer=csv.writer(file)
    writer.writerow(["number","frequency_Hz","sigma_m2"])
    i=1
    for f in frequencies:
        lam=c/f
        k=2*pi/lam
        kr=k*r
        N=int(kr)+10
        S=0.0+0.0j
        for n in range(1,N+1):
            jn=spherical_jn(n,kr)
            jn_1=spherical_jn(n-1,kr)
            yn=spherical_yn(n,kr)
            yn_1=spherical_yn(n-1,kr)
            hn=jn+1j*yn
            hn_1=jn_1+1j*yn_1
            an=jn/hn
            bn=(kr*jn_1-n*jn)/(kr*hn_1-n*hn)
            S+=(-1)**n*(n+0.5)*(bn-an)
        sigma=(lam**2/pi)*abs(S)**2
        sigma_values.append(sigma)
        writer.writerow([i  ,f  ,sigma])
        i+=1
plt.figure()
plt.plot(frequencies,sigma_values)
plt.xlabel("Частота, Гц")
plt.ylabel("ЭПР, м²")
plt.title("Зависимость ЭПР идеально проводящей сферы от частоты")
plt.grid(True)
plt.show()
