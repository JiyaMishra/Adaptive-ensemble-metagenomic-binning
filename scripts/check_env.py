"""Check that the Python environment can run the tests and pipeline; print the exact fix if not.

python scripts/check_env.py
"""
import importlib
import sys

REQUIRED = {"numpy": "numpy", "pandas": "pandas", "scipy": "scipy", "sklearn": "scikit-learn", "shap": "shap",
            "yaml": "PyYAML", "pytest": "pytest"}
missing = []
for mod, pkg in REQUIRED.items():
    try:
        importlib.import_module(mod)
    except Exception as e:
        missing.append(f"{pkg} ({type(e).__name__})")
print(f"python {sys.version.split()[0]} at {sys.executable}")
if missing:
    print("MISSING:", ", ".join(missing))
    print(f"fix:  {sys.executable} -m pip install -r requirements.txt")
    sys.exit(1)
print("environment OK. run:  python -m pytest -q")
