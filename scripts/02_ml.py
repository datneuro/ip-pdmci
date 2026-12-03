# A. Packages and config ----
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).parent))
import config as C

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=DeprecationWarning)

C.TAB.mkdir(parents=True, exist_ok=True)

NREP = 20
NPERM_FEATURE = 5
N_JOBS = min(8, os.cpu_count() or 1)

# B. Variable sets ----
MARK = ["GFAP", "NfL", "UCHL1", "Tau", "BDNF"]

CLINICAL = [
    "Age",
    "male",
    "edu",
    "UPDRS_III",
    "HY_stage",
    "Disease_duration_y",
    "LEDD_at_enrol",
]

SETS = {
    "Clinical": CLINICAL,
    "Clinical + plasma": CLINICAL + MARK,
    "Clinical + plasma + IPI": CLINICAL + MARK + ["IPI"],
}


# C. Load data ----
A = pd.read_excel(C.MASTER, sheet_name="ANALYSIS")
A = A.sort_values("key")

PT = A[A.in_primary.eq(1) & A.group.isin(["PD-NC", "PD-MCI"])]
data = PT.dropna(subset=MARK).reset_index(drop=True)
y = data.group.eq("PD-MCI").astype(int).to_numpy()

inner = StratifiedKFold(5, shuffle=True, random_state=11)


# D. Models ----
def imputer():
    return SimpleImputer(strategy="median")


def models():
    logistic = make_pipeline(
        imputer(),
        StandardScaler(),
        LogisticRegression(penalty=None, max_iter=5000),
    )

    elastic_net = GridSearchCV(
        make_pipeline(
            imputer(),
            StandardScaler(),
            LogisticRegression(
                penalty="elasticnet",
                solver="saga",
                max_iter=5000,
                random_state=0,
            ),
        ),
        {
            "logisticregression__C": [0.05, 0.2, 1],
            "logisticregression__l1_ratio": [0.2, 0.8],
        },
        cv=inner,
        scoring="roc_auc",
    )

    random_forest = GridSearchCV(
        make_pipeline(
            imputer(),
            RandomForestClassifier(n_estimators=200, random_state=0),
        ),
        {"randomforestclassifier__min_samples_leaf": [3, 6, 10]},
        cv=inner,
        scoring="roc_auc",
    )

    boosting = GridSearchCV(
        make_pipeline(
            imputer(),
            HistGradientBoostingClassifier(max_iter=150, random_state=0),
        ),
        {
            "histgradientboostingclassifier__max_depth": [2, 3],
            "histgradientboostingclassifier__learning_rate": [0.03, 0.1],
            "histgradientboostingclassifier__min_samples_leaf": [8],
        },
        cv=inner,
        scoring="roc_auc",
    )

    return {
        "Logistic regression": logistic,
        "Elastic net": elastic_net,
        "Random forest": random_forest,
        "Gradient boosting": boosting,
    }


# E. Nested cross-validation ----
def one_repeat(rep):
    outer = StratifiedKFold(5, shuffle=True, random_state=100 + rep)

    auc_rows = []
    importance_rows = []

    for set_name, cols in SETS.items():
        X = data[cols].to_numpy(float)

        for model_name, model in models().items():
            oof = np.zeros(len(y))

            for fold, (train, test) in enumerate(outer.split(X, y)):
                model.fit(X[train], y[train])
                oof[test] = model.predict_proba(X[test])[:, 1]

                if set_name != "Clinical + plasma + IPI":
                    continue

                pi = permutation_importance(
                    model,
                    X[test],
                    y[test],
                    scoring="roc_auc",
                    n_repeats=NPERM_FEATURE,
                    random_state=1000 + 10 * rep + fold,
                )

                for j, feature in enumerate(cols):
                    importance_rows.append(
                        dict(
                            rep=rep,
                            fold=fold,
                            model=model_name,
                            feature=feature,
                            drop=pi.importances_mean[j],
                        )
                    )

            auc_rows.append(
                dict(
                    rep=rep,
                    set=set_name,
                    model=model_name,
                    auc=roc_auc_score(y, oof),
                )
            )

    return auc_rows, importance_rows


# F. AUC and importance ----
def ci_low(x):
    return np.percentile(x, 2.5)


def ci_high(x):
    return np.percentile(x, 97.5)


results = Parallel(n_jobs=N_JOBS)(delayed(one_repeat)(rep) for rep in range(NREP))

ML = pd.DataFrame([r for auc_rows, _ in results for r in auc_rows])
IMP = pd.DataFrame([r for _, importance_rows in results for r in importance_rows])

ML.to_csv(C.TAB / "02_ml_auc_by_repeat.tsv", sep="\t", index=False)
IMP.to_csv(C.TAB / "02_ml_importance_by_fold.tsv", sep="\t", index=False)

summary = (
    ML.groupby(["model", "set"])
    .auc.agg(mean="mean", lo=ci_low, hi=ci_high)
    .reset_index()
)
summary.to_csv(C.TAB / "02_ml_auc_summary.tsv", sep="\t", index=False)

wide = ML.pivot_table(index=["rep", "model"], columns="set", values="auc").reset_index()
wide["gain_IPI"] = wide["Clinical + plasma + IPI"] - wide["Clinical + plasma"]

gain = (
    wide.groupby("model")
    .gain_IPI.agg(
        mean="mean",
        lo=ci_low,
        hi=ci_high,
        frac_pos=lambda x: (x > 0).mean(),
    )
    .reset_index()
)
gain.to_csv(C.TAB / "02_ml_gain_ipi.tsv", sep="\t", index=False)

importance = IMP.groupby(["model", "feature"])["drop"].mean().reset_index()
importance["rank"] = importance.groupby("model")["drop"].rank(ascending=False)
importance.to_csv(C.TAB / "02_ml_importance.tsv", sep="\t", index=False)

pd.DataFrame([dict(n=len(y), n_MCI=int(y.sum()), repeats=NREP)]).to_csv(
    C.TAB / "02_ml_sample.tsv", sep="\t", index=False
)

print(summary.to_string(index=False))
print(gain.to_string(index=False))
