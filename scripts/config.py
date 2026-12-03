# A. Packages ----
from pathlib import Path


# B. Project paths ----
SCRIPTS = Path(__file__).resolve().parent
VERSION = SCRIPTS.parent
PROJECT = VERSION.parent

# Individual-level cohort data (not distributed; available on reasonable request)
DB = PROJECT / "DATABASE_ALL"
MASTER = DB / "IP-Master_v3_2026-11-10.xlsx"

# C. Outputs ----
OUT = VERSION / "output"
TAB = OUT / "tables"
FIG = OUT / "figures"
