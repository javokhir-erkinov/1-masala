import csv
import json
import os
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import masala1 as m1
import masala1.yechuvchi as y_modul
from masala1.model import qiymat


os.makedirs("natijalar/json", exist_ok=True)
os.makedirs("natijalar/csv", exist_ok=True)

ny, nx, M = 8, 12, 6
g = m1.Tor(np.full(nx, 100.0), np.full(ny, 100.0))
X, Y = np.meshgrid(g.xc, g.yc)

K_birjinsli = [8.0*np.ones((ny,nx)), 12.0*np.ones((ny,nx)), 20.0*np.ones((ny,nx))]
Kv_birjinsli = [1e-3*np.ones((ny,nx)), 5e-4*np.ones((ny,nx))]
K_geterogen = [
    8.0*(1.0+0.25*np.sin(2*np.pi*X/1200.0)*np.cos(np.pi*Y/800.0)),
    12.0*(1.0+0.20*np.cos(2*np.pi*X/1200.0)),
    20.0*(1.0+0.10*np.sin(np.pi*(X+Y)/1200.0)),
]
Kv_geterogen = [
    1e-3*(1.0+0.5*np.cos(2*np.pi*X/1200.0)*np.sin(np.pi*Y/800.0)),
    5e-4*(1.0+0.5*np.sin(2*np.pi*X/1200.0)),
]

quduqlar = [m1.Quduq(1, 4, 6, 120.0)]


def chegaralar_chegarasiz():
    return [np.full((ny,nx), np.nan) for _ in range(3)]


def chegaralar_nazorat():
    hD = []
    for qiymat in (18.0, 17.0, 16.5):
        h = np.full((ny,nx), np.nan)
        h[:,0] = qiymat
        h[:,-1] = qiymat-0.5
        h[0,:] = qiymat
        h[-1,:] = qiymat-0.5
        hD.append(h)
    return hD


def qadam_paketini_ushla(y, Hprev, t, tau):
    asli = y_modul.spla.spsolve
    ushlangan = {}

    def sarflovchi(A, b):
        ushlangan["A"] = A.toarray() if sp.issparse(A) else np.array(A)
        ushlangan["b"] = np.array(b).copy()
        if sp.issparse(A):
            return asli(A.tocsc(), b)
        return asli(A, b)

    y_modul.spla.spsolve = sarflovchi
    try:
        Hn, bal = y.qadam(Hprev, t, tau, maxit=50, tol=1e-10)
    finally:
        y_modul.spla.spsolve = asli
    return Hn, bal, ushlangan


def noldir_ajratuvchi(y, aj, k):
    nc = y.nc
    d = {
        "tt": np.zeros(nc), "tb": np.zeros(nc),
        "bt": np.zeros(nc), "bb": np.zeros(nc),
        "rt": np.zeros(nc), "rb": np.zeros(nc),
    }
    return d


def toliq_shur(y, model, Hprev, u_prev, tau, Hlin=None):
    nc = y.nc
    na = y.N*nc
    fixed = np.concatenate([~np.isnan(h.ravel()) for h in model.hD])
    fixed_idx = np.flatnonzero(fixed)
    fixed_vals = np.concatenate([h.ravel() for h in model.hD])[fixed_idx]
    erkin = np.setdiff1d(np.arange(na), fixed_idx)

    if Hlin is None:
        Hlin = [h.copy() for h in Hprev]
    A, r = y._operator([h.copy() for h in Hlin], [
        noldir_ajratuvchi(y, None, k) for k in range(y.N-1)
    ])

    Sv = np.concatenate([model.S[k].ravel() for k in range(y.N)])
    AN = np.tile(y.A, y.N)
    diag = Sv*AN/tau
    Hprev0 = Hprev[0]
    Hlin0 = Hlin[0]
    E, dE = model.buglanish(Hlin0.reshape(g.ny,g.nx))
    E, dE = E.ravel(), dE.ravel()
    diag[:nc] += dE*y.A
    A = A + sp.diags(diag)

    # The package uses the condensed vertical block A_p.
    # The direct coupling of the full block with the aquitard
    # enters the upper and lower aquifer with the coefficient ce*A.
    raw_vertical = sp.lil_matrix(A.shape, dtype=float)
    for k in range(y.N-1):
        msk = y.qmask[k]
        Kv = model.Kv[k].ravel()
        dl = model.bq[k].ravel()/M
        ce = 2*Kv/dl
        for c in range(nc):
            if not msk[c]:
                continue
            top=k*nc+c
            bot=(k+1)*nc+c
            raw_vertical[top,top] += ce[c]*y.A[c]
            raw_vertical[bot,bot] += ce[c]*y.A[c]
    A = A + raw_vertical.tocsr()

    W = model.infiltratsiya(tau).ravel()
    b = Sv*AN/tau*np.concatenate(Hprev)
    b[:nc] += (W-E+dE*Hlin0)*y.A
    Qv = np.zeros(na)
    for w in model.quduqlar:
        Qv[w.qatlam*nc+w.j*nx+w.i] += qiymat(w.Q, tau)
    b -= Qv

    bfree = b[erkin].copy()
    if fixed_idx.size:
        bfree -= A[erkin][:,fixed_idx]@fixed_vals
    Aqq = A[erkin][:,erkin].tocsr()

    sub_togri = []
    for k in range(y.N-1):
        msk = y.qmask[k]
        Kv = model.Kv[k].ravel()
        dl = model.bq[k].ravel()/M
        ci = Kv/dl
        ce = 2*Kv/dl
        st = model.Ss[k].ravel()*dl/tau
        sub = sp.lil_matrix((M*nc, M*nc), dtype=float)
        ids = np.arange(M*nc).reshape(M,nc)
        bu = np.zeros(M*nc)

        for r0 in range(M):
            for c in range(nc):
                if not msk[c]:
                    sub[r0*nc+c,r0*nc+c] = 1.0
                    continue
                row = r0*nc+c
                sub[row,row] += st[c]
                bu[row] += st[c]*u_prev[k][r0,c]
                if r0 == 0:
                    sub[row,row] += ce[c]+ci[c]
                    sub[row, (r0+1)*nc+c] -= ci[c]
                elif r0 == M-1:
                    sub[row,row] += ce[c]+ci[c]
                    sub[row, (r0-1)*nc+c] -= ci[c]
                else:
                    sub[row,row] += 2*ci[c]
                    sub[row,(r0-1)*nc+c] -= ci[c]
                    sub[row,(r0+1)*nc+c] -= ci[c]

                top_id=k*nc+c
                bot_id=(k+1)*nc+c
                if r0 == 0:
                    if top_id in erkin:
                        pass
                    else:
                        bu[row] += ce[c]*fixed_vals[np.where(fixed_idx==top_id)[0][0]]
                if r0 == M-1:
                    if bot_id in erkin:
                        pass
                    else:
                        bu[row] += ce[c]*fixed_vals[np.where(fixed_idx==bot_id)[0][0]]

        sub_togri.append((k, sub.tocsr(), bu, ci, ce, msk))

    nu = sum(d[1].shape[0] for d in sub_togri)
    nq = len(erkin)
    A_qq = Aqq
    A_qu = sp.lil_matrix((nq, nu), dtype=float)
    A_uq = sp.lil_matrix((nu, nq), dtype=float)
    bu = np.zeros(nu)
    us = 0

    for k, sub, sub_rhs, ci, ce, msk in sub_togri:
        ns=sub.shape[0]
        bu[us:us+ns]=sub_rhs
        ids=np.arange(ns).reshape(M,nc)
        erkin_set=set(erkin.tolist())
        for c in range(nc):
            if not msk[c]:
                continue
            top=k*nc+c
            bot=(k+1)*nc+c
            if top in erkin_set:
                iq=int(np.where(erkin==top)[0][0])
                A_qu[iq,us+c] -= ce[c]*y.A[c]
                A_uq[us+c,iq] -= ce[c]
            if bot in erkin_set:
                iq=int(np.where(erkin==bot)[0][0])
                A_qu[iq,us+ns-nc+c] -= ce[c]*y.A[c]
                A_uq[us+ns-nc+c,iq] -= ce[c]
        us += ns

    A_uu = sp.block_diag([d[1] for d in sub_togri], format="csr")
    A_qu = A_qu.tocsr()
    A_uq = A_uq.tocsr()

    AuuLU = spla.factorized(A_uu.tocsc())
    S = A_qq - A_qu @ spla.spsolve(A_uu.tocsc(), A_uq.toarray())
    bS = bfree - A_qu @ spla.spsolve(A_uu.tocsc(), bu)
    return (S.tocsr() if sp.issparse(S) else sp.csr_matrix(S),
            np.asarray(bS).ravel(), A_uu, bu, A_uq, erkin)


def model_yigish(bosimli, chegara, quduq, geterogen, buglanish):
    K = K_geterogen if geterogen else K_birjinsli
    Kv = Kv_geterogen if geterogen else Kv_birjinsli
    hD = chegaralar_nazorat() if chegara else chegaralar_chegarasiz()
    wells = quduqlar if quduq else []
    base = dict(
        N=3, K=K, b=[15.0,15.0,25.0] if bosimli else [0.0,15.0,25.0],
        S=[0.10,3e-4,4e-4], bosimsiz=not bosimli,
        z_tub=0.0, z_yer=20.0,
        E0=1.5e-3 if buglanish else 0.0, Delta=3.0, nE=1.5,
        W=4e-4 if buglanish else 0.0,
        Kv=Kv, bq=[12.0,15.0], Ss=[4e-4,3e-4],
        M=[M,M], hD=hD, quduqlar=wells,
    )
    model = m1.Model(g, **base)
    y = m1.Yechuvchi(model)
    H0 = y.statsionar([
        np.full(g.nc,17.0), np.full(g.nc,16.5), np.full(g.nc,16.0)
    ])
    y._ajratuvchi_boshlang(H0)
    return y, model, H0


def format_joy(y, er):
    q = np.unravel_index(er, (y.N, g.ny, g.nx))
    k, j, i = [int(v) for v in q]
    if k in (0,1,2):
        if k < y.N:
            if i == 0 or i == nx-1 or j == 0 or j == ny-1:
                joy="chegara"
            elif k==1 and j==4 and i==6:
                joy="quduq"
            else:
                joy="ichki"
    return {"qatlam":k, "j":j, "i":i, "joy":joy}


stages = [
    ("a quduqsiz, chegarasiz, birjinsli, bosimli",
     True, False, False, False, False),
    ("b chegara qo‘shildi",
     True, True, False, False, False),
    ("c quduq qo‘shildi",
     True, True, True, False, False),
    ("d K(x,y)",
     True, True, True, True, False),
    ("e bosimsiz va bug‘lanish",
     False, True, True, True, True),
]

jadval = []
for nom,bosimli,chegara,quduq,geterogen,buglanish in stages:
    y, model, Hprev = model_yigish(bosimli,chegara,quduq,geterogen,buglanish)
    u_prev=[x.copy() for x in y.u]
    Hn, bal, paket = qadam_paketini_ushla(y, [h.copy() for h in Hprev], 0.0, 1.0)
    S, bS, *_extra = toliq_shur(y, model, Hprev, u_prev, 1.0)
    Ap = paket["A"]
    bp = paket["b"]
    erkin=np.setdiff1d(np.arange(y.N*g.nc), np.flatnonzero(np.concatenate([~np.isnan(h.ravel()) for h in model.hD])))
    Sdiff=np.asarray(S.toarray()-Ap)
    maxS=float(np.max(np.abs(Sdiff)))
    maxb=float(np.max(np.abs(bS-bp)))
    if np.abs(Sdiff).size:
        where=np.unravel_index(np.argmax(np.abs(Sdiff)), Sdiff.shape)
    else:
        where=(0,0)
    rows={
        "bosqich":nom,
        "max_S_minus_Ap":maxS,
        "max_bS_minus_bp":maxb,
        "eng_katta_S_joyi":format_joy(y, int(where[0])),
        "eng_katta_S_ustun_joyi":format_joy(y, int(where[1])) if where[1]<y.N*g.nc else {},
    }
    jadval.append(rows)
    print(json.dumps(rows, ensure_ascii=False))

def toliq_qadam_pikar(y, model, Hprev, u_prev, tau):
    fixed=np.concatenate([~np.isnan(h.ravel()) for h in model.hD])
    fixed_idx=np.flatnonzero(fixed)
    fixed_vals=np.concatenate([h.ravel() for h in model.hD])[fixed_idx]
    erkin=np.setdiff1d(np.arange(y.N*y.nc),fixed_idx)
    Hlin=[h.copy() for h in Hprev]
    ulin=[u.copy() for u in u_prev]
    for it in range(50):
        S,bS,Auu,bu,Auq,erkin_full=toliq_shur(
            y, model, Hprev, u_prev, tau, Hlin=Hlin)
        hfree=spla.spsolve(S.tocsc(),bS)
        hflat=np.zeros(y.N*y.nc)
        hflat[fixed_idx]=fixed_vals
        hflat[erkin]=hfree
        dmax=float(np.max(np.abs(hflat-np.concatenate(Hlin))))
        if dmax<1e-10:
            Hlin=[hflat[k*y.nc:(k+1)*y.nc].copy() for k in range(y.N)]
            break
        Hlin=[hflat[k*y.nc:(k+1)*y.nc].copy() for k in range(y.N)]
    rhsu=bu-Auq@hfree
    uflat=spla.spsolve(Auu.tocsc(),rhsu)
    return Hlin, uflat, it+1


def mustaqil_toliq_qadam(y, model, Hprev, u_prev, t, tau):
    nc=y.nc
    na=y.N*nc
    fixed=np.concatenate([~np.isnan(h.ravel()) for h in model.hD])
    fixed_idx=np.flatnonzero(fixed)
    fixed_vals=np.concatenate([h.ravel() for h in model.hD])[fixed_idx]
    h_free=np.setdiff1d(np.arange(na),fixed_idx)

    u_ids=[]
    pos=na
    for k in range(y.N-1):
        ids=np.arange(pos,pos+M*nc).reshape(M,nc)
        u_ids.append(ids)
        pos += M*nc
    total=pos

    Hlin=[h.copy() for h in Hprev]
    ulin=[u.copy() for u in u_prev]
    for it in range(50):
        mat=sp.lil_matrix((total,total),dtype=float)
        rhs=np.zeros(total)

        L,r=y._operator(Hlin,[noldir_ajratuvchi(y,None,k) for k in range(y.N-1)])
        mat[:na,:na] += L.tocsr()

        Sv=np.concatenate([model.S[k].ravel() for k in range(y.N)])
        AN=np.tile(y.A,y.N)
        rhs[:na] += Sv*AN/tau*np.concatenate(Hprev)
        mat[:na,:na] += sp.diags(Sv*AN/tau).tolil()

        Hlin0=Hlin[0]
        E,dE=model.buglanish(Hlin0.reshape(g.ny,g.nx))
        E,dE=E.ravel(),dE.ravel()
        W=model.infiltratsiya(t+tau).ravel()
        rhs[:nc] += (W-E+dE*Hlin0)*y.A
        for c in range(nc):
            mat[c,c] += dE[c]*y.A[c]
        Qv=np.zeros(na)
        for w in model.quduqlar:
            Qv[w.qatlam*nc+w.j*nx+w.i] += qiymat(w.Q,t+tau)
        rhs[:na] -= Qv

        for k in range(y.N-1):
            ids=u_ids[k]
            msk=y.qmask[k]
            Kv=model.Kv[k].ravel()
            dl=model.bq[k].ravel()/M
            ci=Kv/dl
            ce=2*Kv/dl
            st=model.Ss[k].ravel()*dl/tau
            for m in range(M):
                for c in range(nc):
                    row=int(ids[m,c])
                    if not msk[c]:
                        mat[row,row]=1.0
                        rhs[row]=u_prev[k][m,c]
                        continue
                    mat[row,row] += st[c]
                    rhs[row] += st[c]*u_prev[k][m,c]
                    top=k*nc+c
                    bot=(k+1)*nc+c
                    if m==0:
                        mat[row,row] += ce[c]+ci[c]
                        mat[row,int(ids[m+1,c])] -= ci[c]
                        mat[row,top] -= ce[c]
                        mat[top,row] -= ce[c]*y.A[c]
                        mat[top,top] += ce[c]*y.A[c]
                    elif m==M-1:
                        mat[row,row] += ce[c]+ci[c]
                        mat[row,int(ids[m-1,c])] -= ci[c]
                        mat[row,bot] -= ce[c]
                        mat[bot,row] -= ce[c]*y.A[c]
                        mat[bot,bot] += ce[c]*y.A[c]
                    else:
                        mat[row,row] += 2*ci[c]
                        mat[row,int(ids[m-1,c])] -= ci[c]
                        mat[row,int(ids[m+1,c])] -= ci[c]

        mat=mat.tocsr()
        unknown=np.r_[h_free,np.arange(na,total)]
        fixed_elimination=mat[:,fixed_idx]@fixed_vals
        rhs_free=rhs[unknown]-fixed_elimination[unknown]
        sol=np.zeros(total)
        sol[fixed_idx]=fixed_vals
        sol[unknown]=spla.spsolve(mat[unknown][:,unknown].tocsc(),rhs_free)

        Hnew=[sol[k*nc:(k+1)*nc].copy() for k in range(y.N)]
        un=[]
        pos=na
        for k in range(y.N-1):
            un.append(sol[pos:pos+M*nc].reshape(M,nc))
            pos+=M*nc
        dh=float(np.max(np.abs(np.concatenate(Hnew)-np.concatenate(Hlin))))
        du=float(np.max(np.abs(np.concatenate([un[k].ravel()-ulin[k].ravel() for k in range(y.N-1)]))))
        dmax=max(dh,du)
        Hlin=Hnew
        ulin=un
        if dmax<1e-10:
            break

    un=[]
    pos=na
    for k in range(y.N-1):
        un.append(sol[pos:pos+M*nc].reshape(M,nc))
        pos+=M*nc
    return Hlin,un,it+1


nat_alohida={}
for nom_alohida,bosimli_alohida,buglanish_alohida in (
    ("bosimli",True,False),
    ("bosimsiz_buglanish",False,True),
):
    y_paket,model_alohida,H_boshlang=model_yigish(
        bosimli_alohida,True,True,True,buglanish_alohida)
    H_paket=[h.copy() for h in H_boshlang]
    H_toliq=[h.copy() for h in H_boshlang]
    u_paket=[u.copy() for u in y_paket.u]
    u_toliq=[u.copy() for u in y_paket.u]
    birinchi_u_farqi=float(max(
        np.max(np.abs(u_paket[k]-u_toliq[k])) for k in range(y_paket.N-1)
    ))
    rows=[]
    max_h=0.0
    max_u=0.0
    for step in range(20):
        H_paket_bajar,bal_paket,_paket=qadam_paketini_ushla(
            y_paket,[h.copy() for h in H_paket],float(step),1.0)
        u_paket=[u.copy() for u in y_paket.u]
        H_toliq_bajar,u_toliq_bajar,it_full=mustaqil_toliq_qadam(
            y_paket,model_alohida,H_toliq,u_toliq,float(step),1.0)
        hfarq=max(float(np.max(np.abs(H_toliq_bajar[k]-H_paket_bajar[k])))
                  for k in range(y_paket.N))
        ufarq=max(float(np.max(np.abs(u_toliq_bajar[k]-u_paket[k])))
                  for k in range(y_paket.N-1))
        max_h=max(max_h,hfarq)
        max_u=max(max_u,ufarq)
        rows.append({"qadam":step+1,"eng_katta_suvli_napor_farqi_m":hfarq,
                     "eng_katta_ajratuvchi_tuguni_farqi_m":ufarq,
                     "tola_pikar_iteratsiya":it_full})
        H_paket=[h.copy() for h in H_paket_bajar]
        H_toliq=[h.copy() for h in H_toliq_bajar]
        u_toliq=[u.copy() for u in u_toliq_bajar]
    nat_alohida[nom_alohida]={
        "birinchi_qadam_boshlangich_u_farqi_m":birinchi_u_farqi,
        "qadamlar":rows,
        "20_qadam_eng_katta_suvli_napor_farqi_m":max_h,
        "20_qadam_eng_katta_ajratuvchi_tuguni_farqi_m":max_u,
    }


nat20={}
for nom,bosimli,buglanish in (
    ("bosimli",True,False),
    ("bosimsiz_buglanish",False,True),
):
    y,model,Hp=model_yigish(
        bosimli,True,True,True,buglanish)
    Hp_full=[h.copy() for h in Hp]
    u_p=[x.copy() for x in y.u]
    rows=[]
    maxfarq=0.0
    for step in range(20):
        u_prev=[x.copy() for x in u_p]
        H_paket,bal,paket=qadam_paketini_ushla(
            y,[h.copy() for h in Hp_full],step*1.0,1.0)
        u_paket=[x.copy() for x in y.u]
        H_tola,u_tola,it=toliq_qadam_pikar(
            y,model,Hp_full,u_prev,1.0)
        farqlar=[float(np.max(np.abs(H_tola[k]-H_paket[k]))) for k in range(y.N)]
        farq=max(farqlar)
        maxfarq=max(maxfarq,farq)
        rows.append({"qadam":step+1,"eng_katta_napor_farqi":farq,
                     "tola_pikar_iteratsiya":it})
        Hp_full=[h.copy() for h in H_paket]
        u_p=[x.copy() for x in u_paket]
    nat20[nom]={"qadamlar":rows,"20_qadam_eng_katta_napor_farqi":maxfarq}

nat={
    "bitta_qadam_bosqichlari":jadval,
    "maksimumlar":[r["max_S_minus_Ap"] for r in jadval],
    "20_qadam":nat20,
    "20_qadam_alohida":nat_alohida
}

print(json.dumps(nat, ensure_ascii=False, indent=1))
with open("natijalar/json/t17_tola_tizim.json","w",encoding="utf-8") as f:
    json.dump(nat,f,ensure_ascii=False,indent=1)
with open("natijalar/csv/t17_tola_tizim.csv","w",newline="",encoding="utf-8-sig") as f:
    w=csv.DictWriter(f, fieldnames=["bosqich","max_S_minus_Ap","max_bS_minus_bp"])
    w.writeheader()
    for r in jadval:
        w.writerow({k:r[k] for k in ("bosqich","max_S_minus_Ap","max_bS_minus_bp")})
