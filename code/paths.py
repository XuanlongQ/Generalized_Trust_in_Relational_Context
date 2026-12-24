from pathlib import Path
import os
ROOT = Path(__file__).resolve().parents[1]
DERIVED = ROOT / "data" / "derived"
PRIVATE = Path(os.environ.get("TRUST_DATA_DIR", ROOT / "data" / "private"))
FIGURES = ROOT / "outputs" / "figures"
TABLES = ROOT / "outputs" / "tables"
VALIDATION = ROOT / "outputs" / "validation"
for p in (FIGURES, TABLES, VALIDATION): p.mkdir(parents=True, exist_ok=True)
