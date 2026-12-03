import csv
import json
import os
import sys

import numpy as np
import masala1 as m1

os.makedirs("natijalar/json", exist_ok=True)
os.makedirs("natijalar/csv", exist_ok=True)

src = open(os.path.join(os.path.dirname(__file__), "t5_geterogen.py")).read().split("\nnat, R = {}, {}")[0]
t5={}
exec(compile(src,"t5","exec"),t5)
g,maydonlar,hd,quduq_joy,nx,ny=t5["g"],t5["maydonlar"],t5["hd"],t5["quduq_joy"],t5["nx"],t5["ny"]
Kv0=[1e-4,5e-5]
bq=[15.0,20.0]
Ss=[4e-4,4e-4]
K,Kv=maydonlar(True)
Kv=[Kv[0]/1e-3*Kv0[0],Kv[1]/5e-4*Kv0[1]]


def hisob(sigimli):
    base=dict(N=3,K=K,b=[0.0,15.0,25.0],S=[0.10,3e-4,4e-4],
              bosimsiz=True,z_tub=0.0,z_yer=20.0,E0=1.5e-3,
              Delta=3.0,nE=1.5,W=6e-4,Kv=Kv,bq=bq,
              Ss=Ss if sigimli else [0.0,0.0],
              M=[16,16] if sigimli else [0,0],hD=hd)
    quduqlar=[m1.Quduq(*q) for q in quduq_joy]
    model0=m1.Model(g,**base)
    ys=m1.Yechuvchi(model0)
    H0=ys.statsionar([np.full(g.nc,17.0),np.full(g.nc,16.5),np.full(g.nc,16.0)])
    model=m1.Model(g,quduqlar=quduqlar,**base)
    y=m1.Yechuvchi(model)
    y._ajratuvchi_boshlang(H0)
    kuz=[(1,20,30),(1,20,40),(0,20,40),(2,28,40)]
    H,tl,obs,bals=y.hisob(H0,365.0,0.02,1.12,tau_max=2.0,kuzat=kuz)
    rows=[]
    cum_abs=0.0
    cum_Q=0.0
    for b in bals:
        absx,rel=y.balans_xatosi(b)
        absx=abs(absx)
        cum_abs += absx
        cum_Q += abs(b["Q"])
        denominator=max(abs(b["W"])+abs(b["E"])+abs(b["Q"])+abs(b["chegara"]),1e-300)
        rows.append({"t_sut":b["t"],"W_m3":b["W"],"E_m3":b["E"],
                     "quduqlar_Q_m3":b["Q"],"B_D_m3":b["chegara"],
                     "suqli_qatlamlar_zaxira_m3":b["dV_qatlam"],
                     "ajratuvchilar_zaxira_m3":b["dV_ajratuvchi"],
                     "absolyut_qoldiq_m3":absx,"nisbiy_qoldiq":rel,
                     "nisbiy_maxraj":denominator,
                     "nisbiy_maxrajga_yakin_nol":denominator<1e-12,
                     "yigilgan_absolyut_qoldiq_m3":cum_abs,
                     "yigilgan_jami_quduq_sarfi_m3":cum_Q,
                     "yigilgan_qoldiq_quduq_nisbati":cum_abs/cum_Q if cum_Q else None})
    total_abs=sum(r["absolyut_qoldiq_m3"] for r in rows)
    total_Q=sum(r["quduqlar_Q_m3"] for r in rows)
    max_rel=max(abs(r["nisbiy_qoldiq"]) for r in rows)
    near_zero=[r["t_sut"] for r in rows if r["nisbiy_maxrajga_yakin_nol"]]
    s1=H0[0]-H[0]
    return {"t":tl,"H0":H0,"H":H,"obs":obs,"bals":bals,"rows":rows,
            "total_abs":total_abs,"total_Q":total_Q,
            "ratio":total_abs/total_Q if total_Q else None,
            "max_rel":max_rel,"near_zero":near_zero,
            "paket_balans_nisbiy_max":max(abs(y.balans_xatosi(b)[1]) for b in bals),
            "pasayish_365_m":float(s1.reshape(ny,nx).max())}


nat={}
csv_by={}
for sigimli,nom in [(True,"ajratuvchi_zaxirasi_bilan"),(False,"ajratuvchi_zaxirasi_siz")]:
    r=hisob(sigimli)
    nat[nom]={"qadamlar":r["rows"],
              "365_sutdan_keyingi_paket_pasayishi_m":r["pasayish_365_m"],
              "jami_absolyut_qoldiq_m3":r["total_abs"],
              "jami_quduq_sarfi_m3":r["total_Q"],
              "jami_qoldiqning_quduq_sarfi_nisbati":r["ratio"],
              "nisbiy_qoldiq_max":r["max_rel"],
              "maksraj_nolga_yaqin_qadamlar":r["near_zero"],
              "paket_balans_nisbiy_max":r["paket_balans_nisbiy_max"]}
    print(nom,json.dumps(nat[nom],ensure_ascii=False,indent=1))
    csv_by[nom]=r["rows"]

with open("natijalar/json/t18_balans.json","w",encoding="utf-8") as f:
    json.dump(nat,f,ensure_ascii=False,indent=1)
for nom,rows in csv_by.items():
    fn="t18_balans_sigimli.csv" if nom.startswith("ajratuvchi_zaxirasi_bilan") else "t18_balans_sigimsiz.csv"
    with open(os.path.join("natijalar/csv",fn),"w",newline="",encoding="utf-8-sig") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0].keys()))
        w.writeheader();w.writerows(rows)
