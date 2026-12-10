#!/usr/bin/env python3
from pathlib import Path
import argparse, numpy as np, pandas as pd
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, davies_bouldin_score, calinski_harabasz_score

SEED=42; D0=2.8; TAU_CHI=0.5; EDGE_DISTANCE=3.2; NEIGHBOR_DISTANCE=2.8
W_COOP,W_CAP,W_SIZE=0.45,0.45,0.10
ELEMENTS={"Al":{"Z":13,"chi":1.61},"Ga":{"Z":31,"chi":1.81},
          "In":{"Z":49,"chi":1.78},"O":{"Z":8,"chi":3.44}}

def read_geometry_xyz(path):
    atoms=[]
    for line in Path(path).read_text(encoding="utf-8",errors="ignore").splitlines():
        s=line.strip().split()
        if not s: continue
        try:
            if s[0].lower() in {"atom","atom_frac"} and len(s)>=5:
                atoms.append([s[4],float(s[1]),float(s[2]),float(s[3])])
            elif len(s)>=4 and s[0] in ELEMENTS:
                atoms.append([s[0],float(s[1]),float(s[2]),float(s[3])])
        except ValueError: pass
    if not atoms: raise ValueError(f"No atomic coordinates recognized in {path}")
    return pd.DataFrame(atoms,columns=["element","x","y","z"])

def choose_best_k(X,kmin=2,kmax=8):
    rows=[]; labels={}
    for k in range(max(2,kmin),min(kmax,len(X)-1)+1):
        lab=KMeans(n_clusters=k,random_state=SEED,n_init=20).fit_predict(X); labels[k]=lab
        rows.append([k,silhouette_score(X,lab),davies_bouldin_score(X,lab),
                     calinski_harabasz_score(X,lab)])
    m=pd.DataFrame(rows,columns=["K","Silhouette","Davies_Bouldin","Calinski_Harabasz"])
    if m.empty: raise ValueError("Not enough atoms for K=2")
    return int(m.loc[m.Silhouette.idxmax(),"K"]),m

def analyze(row,root,kmin,kmax):
    mid=int(row["id"]); geom=Path(root)/str(mid)/"geometry.xyz"
    if not geom.exists(): raise FileNotFoundError(str(geom))
    a=read_geometry_xyz(geom)
    a["Z"]=a.element.map(lambda e:ELEMENTS.get(e,{}).get("Z",np.nan))
    a["chi"]=a.element.map(lambda e:ELEMENTS.get(e,{}).get("chi",np.nan))
    if a[["Z","chi"]].isna().any().any(): raise ValueError("Unknown element")
    xyz=a[["x","y","z"]].to_numpy(float)
    d=np.linalg.norm(xyz[:,None,:]-xyz[None,:,:],axis=2)
    a["CN"]=np.sum((d<NEIGHBOR_DISTANCE)&(d>0),axis=1)
    chi=a.chi.to_numpy(float); dchi=np.abs(chi[:,None]-chi[None,:])
    MU=np.exp(-(d/D0)**2)*np.exp(-dchi/TAU_CHI); np.fill_diagonal(MU,0)
    A=np.where(d<=EDGE_DISTANCE,MU,0.0); np.fill_diagonal(A,0)
    mm=lambda x:(x-x.min())/(np.ptp(x)+1e-12)
    cap=.50*mm(a.CN.to_numpy(float))+.25*mm(a.Z.to_numpy(float))+.25*mm(a.chi.to_numpy(float))
    X=StandardScaler().fit_transform(a[["Z","chi","CN"]])
    deg=A.sum(axis=1); H=X+np.diag(1/(deg+1e-8))@A@X
    bk,m=choose_best_k(H,kmin,kmax)
    lab=KMeans(n_clusters=bk,random_state=SEED,n_init=30).fit_predict(H)
    cs=[]; n=len(a)
    for cid in range(bk):
        idx=np.where(lab==cid)[0]
        if len(idx)<2: mu=0.; mc=float(np.mean(cap[idx])) if len(idx) else np.nan; q=-np.inf
        else:
            sub=MU[np.ix_(idx,idx)]; mu=float(sub[~np.eye(len(idx),dtype=bool)].mean())
            mc=float(np.mean(cap[idx])); q=float(W_COOP*mu+W_CAP*mc-W_SIZE*len(idx)/n)
        cs.append([cid,len(idx),q,mu,mc])
    c=pd.DataFrame(cs,columns=["coalition","size","quality","mean_cooperation","mean_capability"]).sort_values("quality",ascending=False).reset_index(drop=True)
    b=c.iloc[0]; q2=float(c.iloc[1].quality) if len(c)>1 else np.nan
    bm=m[m.K==bk].iloc[0]; nc=pd.to_numeric(pd.Series([row.get("number_of_total_atoms",np.nan)]),errors="coerce").iloc[0]
    return {"material_id":mid,"n_atoms_geometry":n,"n_atoms_csv":nc,
      "atom_count_match":bool(np.isfinite(nc) and int(nc)==n),"best_k":bk,
      "best_silhouette":float(bm.Silhouette),"best_davies_bouldin":float(bm.Davies_Bouldin),
      "best_calinski_harabasz":float(bm.Calinski_Harabasz),"best_coalition":int(b.coalition),
      "coalition_size":int(b["size"]),"coalition_fraction":float(b["size"]/n),
      "quality":float(b.quality),"mean_cooperation":float(b.mean_cooperation),
      "mean_capability":float(b.mean_capability),"second_best_quality":q2,
      "quality_gap":float(b.quality-q2) if np.isfinite(q2) else np.nan,
      "formation_energy_ev_natom":row.get("formation_energy_ev_natom",np.nan),
      "bandgap_energy_ev":row.get("bandgap_energy_ev",np.nan),
      "percent_atom_al":row.get("percent_atom_al",np.nan),"percent_atom_ga":row.get("percent_atom_ga",np.nan),
      "percent_atom_in":row.get("percent_atom_in",np.nan),"spacegroup":row.get("spacegroup",np.nan)}

def corr_table(df):
    metrics=["best_k","coalition_size","coalition_fraction","quality","mean_cooperation",
             "mean_capability","quality_gap","best_silhouette"]
    targets=["formation_energy_ev_natom","bandgap_energy_ev"]; out=[]
    for x in metrics:
      for y in targets:
        z=df[[x,y]].apply(pd.to_numeric,errors="coerce").dropna()
        for meth in ["pearson","spearman"]:
          r=z[x].corr(z[y],method=meth) if len(z)>=3 and z[x].nunique()>1 and z[y].nunique()>1 else np.nan
          out.append([x,y,meth,len(z),r])
    return pd.DataFrame(out,columns=["metric","target","method","n","correlation"])

def outputs(df,out):
    nums=["n_atoms_geometry","best_k","best_silhouette","coalition_size","coalition_fraction",
          "quality","mean_cooperation","mean_capability","quality_gap",
          "formation_energy_ev_natom","bandgap_energy_ev"]
    df[nums].describe(percentiles=[.05,.25,.5,.75,.95]).T.to_csv(out/"summary_statistics.csv")
    for col,name in [("best_k","k_distribution.csv"),("coalition_size","coalition_size_distribution.csv")]:
        t=df[col].value_counts().sort_index().rename_axis(col).reset_index(name="count"); t["fraction"]=t["count"]/len(df); t.to_csv(out/name,index=False)
    corr_table(df).to_csv(out/"correlations.csv",index=False)
    for col,title,name in [("best_k","Optimal K","k_distribution.png"),
                           ("coalition_size","Best coalition size","coalition_size_distribution.png"),
                           ("quality","Best coalition quality","quality_distribution.png"),
                           ("mean_cooperation","Mean cooperation","cooperation_distribution.png"),
                           ("mean_capability","Mean capability","capability_distribution.png")]:
        plt.figure(figsize=(8,5))
        if col=="best_k":
            v=df[col].value_counts().sort_index(); plt.bar(v.index.astype(str),v.values)
        else: plt.hist(pd.to_numeric(df[col],errors="coerce").dropna(),bins=30)
        plt.xlabel(title); plt.ylabel("Materials"); plt.title(title); plt.tight_layout(); plt.savefig(out/name,dpi=300); plt.close()
    for x,y,name in [("quality","formation_energy_ev_natom","quality_vs_formation_energy.png"),
                     ("quality","bandgap_energy_ev","quality_vs_bandgap.png"),
                     ("mean_cooperation","formation_energy_ev_natom","cooperation_vs_formation_energy.png"),
                     ("mean_cooperation","bandgap_energy_ev","cooperation_vs_bandgap.png"),
                     ("mean_capability","formation_energy_ev_natom","capability_vs_formation_energy.png"),
                     ("mean_capability","bandgap_energy_ev","capability_vs_bandgap.png")]:
        z=df[[x,y]].apply(pd.to_numeric,errors="coerce").dropna()
        plt.figure(figsize=(7,6)); plt.scatter(z[x],z[y],s=18,alpha=.55)
        plt.xlabel(x); plt.ylabel(y); plt.title(f"{x} vs {y}"); plt.tight_layout(); plt.savefig(out/name,dpi=300); plt.close()

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--train",default="train.csv"); p.add_argument("--geometry-root",required=True)
    g=p.add_mutually_exclusive_group(); g.add_argument("--limit",type=int); g.add_argument("--all",action="store_true")
    p.add_argument("--output",default="nomad_batch_results"); p.add_argument("--k-min",type=int,default=2); p.add_argument("--k-max",type=int,default=8)
    p.add_argument("--checkpoint-every",type=int,default=25); p.add_argument("--resume",action="store_true")
    a=p.parse_args(); np.random.seed(SEED); out=Path(a.output); out.mkdir(parents=True,exist_ok=True)
    tr=pd.read_csv(a.train); work=tr if a.all else tr.head(a.limit or 50)
    rp=out/"all_material_results.csv"; ep=out/"errors.csv"; res=[]; errs=[]; done=set()
    if a.resume and rp.exists():
        old=pd.read_csv(rp); res=old.to_dict("records"); done=set(old.material_id.astype(int))
        if ep.exists(): errs=pd.read_csv(ep).to_dict("records")
    attempted=0
    for pos,(_,row) in enumerate(work.iterrows(),1):
        mid=int(row.id)
        if mid in done: continue
        attempted+=1
        try:
            r=analyze(row,a.geometry_root,a.k_min,a.k_max); res.append(r)
            print(f"[{pos}/{len(work)}] id={mid}: K*={r['best_k']}, |S*|={r['coalition_size']}, Q={r['quality']:.6f}, mu={r['mean_cooperation']:.6f}, C={r['mean_capability']:.6f}")
        except Exception as e:
            errs.append({"material_id":mid,"error_type":type(e).__name__,"error":str(e)})
            print(f"[{pos}/{len(work)}] id={mid}: ERROR {type(e).__name__}: {e}")
        if attempted%max(1,a.checkpoint_every)==0:
            pd.DataFrame(res).to_csv(rp,index=False); pd.DataFrame(errs).to_csv(ep,index=False)
            print(f" checkpoint: {len(res)} successful, {len(errs)} errors")
    df=pd.DataFrame(res).sort_values("material_id").reset_index(drop=True)
    if df.empty: raise RuntimeError("No structures successfully processed")
    df.to_csv(rp,index=False); pd.DataFrame(errs).to_csv(ep,index=False); outputs(df,out)
    print("\nBATCH COMPLETE"); print("Successful:",len(df)," Errors:",len(errs))
    print("Results:",rp.resolve()); print("Correlations:",(out/"correlations.csv").resolve())

if __name__=="__main__": main()
