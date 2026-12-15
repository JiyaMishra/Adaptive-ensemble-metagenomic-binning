"""Run the installed `checkm2` CLI with tarfile.is_tarfile disabled.
CheckM2 1.1.0 on Python 3.12 wrongly flags plain FASTA bins as tar archives and skips them (seen in CI: 26 of 28 bins skipped)."""
import runpy, shutil, sys, tarfile
tarfile.is_tarfile = lambda *a, **k: False
exe = shutil.which("checkm2")
sys.argv = [exe] + sys.argv[1:]
runpy.run_path(exe, run_name="__main__")
