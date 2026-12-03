# A. Packages and config ----
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"
import sys, gzip, gc, warnings
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc, anndata as an, scipy.io as sio, scipy.sparse as sp

warnings.filterwarnings("ignore")
SEED = 0
QC = dict(min_umi=500, max_pct_mito=5.0, min_cells_per_gene=10)
# GSE178146 samples (GEO accession, donor, group)
SAMPLES = pd.DataFrame([
    ("GSM5380921", "C36", "Control"),
    ("GSM5380922", "C48", "Control"),
    ("GSM5380923", "PD060", "DLB"),
    ("GSM5380924", "PD115", "DLB"),
    ("GSM5380925", "PD163", "DLB"),
    ("GSM5380926", "PD294", "DLB"),
    ("GSM5380927", "PD332", "DLB"),
    ("GSM5380928", "PD341", "PDD"),
    ("GSM5380929", "PD366", "PDD"),
    ("GSM5380930", "PD413", "PD"),
    ("GSM5380931", "PD415", "PDD"),
    ("GSM5380932", "PD416", "PD"),
    ("GSM5380933", "PD501", "PDD"),
    ("GSM5380934", "PD523", "PD"),
    ("GSM5380935", "PD531", "PDD"),
    ("GSM5380936", "PD563", "PDD"),
    ("GSM5380937", "PD566", "DLB"),
    ("GSM5380938", "PD666", "PD"),
    ("GSM5380939", "PD678", "PDD"),
    ("GSM5380940", "PD683", "PD"),
    ("GSM5380941", "PD706", "DLB"),
    ("GSM5380942", "PD732", "PD"),
    ("GSM5380943", "PD747", "PD"),
    ("GSM5380944", "PDC05", "Control"),
    ("GSM5380945", "PDC22", "Control"),
    ("GSM5380946", "PDC34", "Control"),
    ("GSM5380947", "PDC87", "Control"),
    ("GSM5380948", "PDC91", "Control"),
], columns=["gsm", "donor", "group"])
CELLTYPE_MARKERS = {
    "Excitatory neuron": ["SLC17A7", "SATB2", "RORB", "CUX2", "NRGN"],
    "Inhibitory neuron": ["GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP"],
    "Astrocyte": ["AQP4", "GFAP", "SLC1A2", "ALDH1L1"],
    "Oligodendrocyte": ["PLP1", "MBP", "MOG", "MOBP", "ST18"],
    "OPC": ["PDGFRA", "CSPG4", "VCAN", "OLIG1"],
    "Microglia": ["CSF1R", "P2RY12", "CX3CR1", "C1QA", "C1QB", "DOCK8"],
    "Endothelial": ["CLDN5", "FLT1", "PECAM1", "VWF"],
    "Pericyte/VSMC": ["PDGFRB", "DCN", "RGS5", "ACTA2"],
    "T cell": ["CD3E", "CD2", "SKAP1", "THEMIS", "CD8A", "IL7R"],
}
CANON = {
    "Excitatory neuron": ["SLC17A7", "SATB2", "SNAP25", "RBFOX3"],
    "Inhibitory neuron": ["GAD1", "GAD2", "SLC32A1"],
    "Astrocyte": ["AQP4", "SLC1A2", "GFAP"],
    "Oligodendrocyte": ["PLP1", "MBP", "ST18", "MOBP"],
    "OPC": ["PDGFRA", "VCAN", "CSPG4"],
    "Microglia": ["CSF1R", "P2RY12", "C1QA", "C1QB"],
    "Endothelial": ["CLDN5", "FLT1", "PECAM1"],
    "Pericyte/VSMC": ["PDGFRB", "RGS5", "ACTA2"],
    "T cell": ["CD3E", "CD3D", "CD2", "TRAC", "PTPRC"],
}


def read_expected(d):
    X = sio.mmread(str(d / "matrix.mtx.gz")).tocsr().T.tocsr().astype(np.float32)
    g = gzip.open(d / "genes.tsv.gz", "rt").read().split("\n")[:-1]
    b = gzip.open(d / "barcodes.tsv.gz", "rt").read().split("\n")[:-1]
    return an.AnnData(X=X, obs=pd.DataFrame(index=b), var=pd.DataFrame(index=g))


def solo_doublets(ad):
    import torch, scvi
    torch.manual_seed(SEED)
    torch.use_deterministic_algorithms(True, warn_only=True)
    scvi.settings.seed = SEED
    scvi.settings.dl_num_workers = 0
    sub = ad.copy()
    sub.X = sp.csr_matrix(np.rint(sub.X.toarray() if not sp.issparse(sub.X) else sub.X.toarray()).astype(np.float32))
    sc.pp.filter_genes(sub, min_cells=QC["min_cells_per_gene"])
    try:
        sc.pp.highly_variable_genes(sub, n_top_genes=2000, flavor="seurat_v3", subset=True)
    except Exception:
        nrm = sub.copy(); sc.pp.normalize_total(nrm, target_sum=1e4); sc.pp.log1p(nrm)
        sc.pp.highly_variable_genes(nrm, n_top_genes=2000, flavor="seurat")
        sub = sub[:, nrm.var["highly_variable"]].copy()
    scvi.model.SCVI.setup_anndata(sub)
    m = scvi.model.SCVI(sub)
    m.train(max_epochs=50, accelerator="cpu", devices=1, enable_progress_bar=False)
    s = scvi.external.SOLO.from_scvi_model(m)
    s.train(accelerator="cpu", devices=1, enable_progress_bar=False)
    p = s.predict(soft=True)
    return (p["doublet"].reindex(ad.obs_names).fillna(0) > 0.5).values


def stage_sample(worker, nw, soup, out):
    meta = SAMPLES
    (out / "per_sample").mkdir(parents=True, exist_ok=True)
    for k, r in enumerate(meta.itertuples()):
        if k % nw != worker:
            continue
        f = out / "per_sample" / f"{r.gsm}.h5ad"
        if f.exists():
            continue
        ad = read_expected(soup / r.gsm)
        tot = np.asarray(ad.X.sum(1)).ravel()
        mt = ad.var_names.str.startswith("MT-")
        pct = 100 * np.asarray(ad.X[:, mt].sum(1)).ravel() / np.maximum(tot, 1e-9)
        ad = ad[(tot >= QC["min_umi"]) & (pct < QC["max_pct_mito"])].copy()
        dbl = solo_doublets(ad)
        ad = ad[~dbl].copy()
        ad.obs_names = [f"{r.donor}_{b}" for b in ad.obs_names]
        ad.obs["gsm"], ad.obs["donor"], ad.obs["group"] = r.gsm, r.donor, r.group
        ad.write_h5ad(f, compression="gzip")
        print(f"{r.gsm} {r.donor} {r.group}: {ad.n_obs} nuclei kept, {int(dbl.sum())} doublets", flush=True)
        del ad; gc.collect()


def stage_merge(out):
    meta = SAMPLES
    ad = an.concat([sc.read_h5ad(out / "per_sample" / f"{g}.h5ad") for g in meta.gsm], join="outer", fill_value=0)
    ad.X = sp.csr_matrix(ad.X)
    ncell = np.asarray((ad.X >= 0.5).sum(0)).ravel()
    ad = ad[:, ncell >= QC["min_cells_per_gene"]].copy()
    ad.obs["total_counts"] = np.asarray(ad.X.sum(1)).ravel()
    ad.layers["counts"] = ad.X.copy()
    sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, batch_key="donor")
    sc.pp.pca(ad, n_comps=50, mask_var="highly_variable", random_state=SEED)
    import harmonypy
    Z = np.asarray(harmonypy.run_harmony(ad.obsm["X_pca"], ad.obs, ["donor"], max_iter_harmony=20,
                                         random_state=SEED, verbose=False).Z_corr)
    ad.obsm["X_pca_harmony"] = Z if Z.shape[0] == ad.n_obs else Z.T
    sc.pp.neighbors(ad, n_neighbors=15, use_rep="X_pca_harmony", random_state=SEED)
    sc.tl.leiden(ad, resolution=1.0, flavor="igraph", n_iterations=2, random_state=SEED)
    scores = {}
    for ct, gs in CELLTYPE_MARKERS.items():
        p = [g for g in gs if g in ad.var_names]
        sc.tl.score_genes(ad, p, score_name=f"_s_{ct}", random_state=SEED)
        scores[ct] = f"_s_{ct}"
    tbl = ad.obs.groupby("leiden", observed=True)[list(scores.values())].mean()
    tbl.columns = list(scores)
    ad.obs.drop(columns=list(scores.values()), inplace=True)
    rows, mapping = [], {}
    for clu in tbl.index:
        cand = tbl.loc[clu].sort_values(ascending=False)
        m = (ad.obs.leiden == clu).values
        assigned, why = "Unassigned", ""
        for labl in cand.index[:3]:
            cg = [g for g in CANON.get(labl, []) if g in ad.var_names]
            pct = {g: float((ad.layers["counts"][m][:, ad.var_names.get_loc(g)].toarray().ravel() >= 0.5).mean()) for g in cg}
            ok = [g for g, v in pct.items() if v >= 0.10]
            if len(ok) >= 2:
                assigned, why = labl, ", ".join(f"{g} {pct[g]*100:.0f}%" for g in ok[:3]); break
        mapping[clu] = assigned
        rows.append(dict(leiden=clu, n=int(m.sum()), top_score=cand.index[0], assigned=assigned, evidence=why))
    pd.DataFrame(rows).sort_values("n", ascending=False).to_csv(out / "annotation_qc.tsv", sep="\t", index=False)
    ad.obs["celltype"] = ad.obs["leiden"].map(mapping).astype("category")
    sc.tl.umap(ad, random_state=SEED)
    ad.uns["provenance"] = {"pipeline": "04a_snrna_preprocess.R + 04a_snrna_preprocess.py (seeded)",
                            "seed": SEED}
    ad.write_h5ad(out / "lbd_deterministic.h5ad", compression="gzip")
    ad.obs[["donor", "group", "leiden", "celltype", "total_counts"]].to_csv(out / "cells.tsv.gz", sep="\t", compression="gzip")
    print(ad.obs.celltype.value_counts().to_string())


def stage_pseudobulk(h5ad, OUT):
    ad = sc.read_h5ad(h5ad)
    OUT.mkdir(parents=True, exist_ok=True)
    C = ad.layers["counts"].tocsr()
    obs = ad.obs.reset_index(drop=True)
    keep = obs.celltype.astype(str) != "Unassigned"
    cols, meta = {}, []
    for (ct, d, g), idx in obs[keep].groupby(["celltype", "donor", "group"], observed=True).groups.items():
        r = np.asarray(idx)
        if len(r) < 20:
            continue
        key = f"{ct}|{d}"
        cols[key] = np.rint(np.asarray(C[r].sum(axis=0)).ravel()).astype(int)
        meta.append(dict(sample=key, celltype=ct, donor=d, group=g, n_cells=len(r),
                         depth=float(obs.loc[r, "total_counts"].mean())))
    pd.DataFrame(cols, index=ad.var_names).to_csv(OUT / "counts_harmony.tsv.gz", sep="\t", compression="gzip")
    md = pd.DataFrame(meta).set_index("sample")
    md.to_csv(OUT / "meta_harmony.tsv", sep="\t")
    print(f"{md.shape[0]} samples x {ad.n_vars} genes; {int(md.n_cells.sum()):,} nuclei")
    print(md.groupby("celltype").n_cells.sum().to_string())


def stage_umap(h5ad, out_file):
    ad = sc.read_h5ad(h5ad)
    ad = ad[ad.obs.celltype.astype(str) != "Unassigned"]
    C = ad.layers["counts"]
    lib = np.asarray(C.sum(1)).ravel()
    score = lambda gs: np.log1p(1e4 * np.asarray(C[:, [ad.var_names.get_loc(g) for g in gs]].sum(1)).ravel() / lib)
    t = ad.obs[["donor", "group", "celltype"]].copy()
    t["IP_score"], t["CP_score"] = score(["PSMB8", "PSMB9", "PSMB10"]), score(["PSMB5", "PSMB6", "PSMB7"])
    U = np.asarray(ad.obsm["X_umap"]); t["UMAP_1"] = U[:, 0]; t["UMAP_2"] = U[:, 1]
    t.to_csv(out_file, sep="\t", compression="gzip")
    print(len(t), "nuclei;", t.groupby("celltype", observed=True).IP_score.apply(lambda x: round(100 * (x > 0).mean(), 1)).to_dict())


if __name__ == "__main__":
    step = sys.argv[1]
    if step == "sample":
        stage_sample(int(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4]), Path(sys.argv[5]))
    elif step == "merge":
        stage_merge(Path(sys.argv[2]))
    elif step == "pseudobulk":
        stage_pseudobulk(sys.argv[2], Path(sys.argv[3]))
    elif step == "umap":
        stage_umap(sys.argv[2], sys.argv[3])
    else:
        sys.exit("step must be one of: sample, merge, pseudobulk, umap")
