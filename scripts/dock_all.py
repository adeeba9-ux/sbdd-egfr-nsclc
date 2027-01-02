# dock_all.py - parallel AutoDock Vina docking (standard published way)
# Many ligands at the same time (one per CPU core), no timeout, resumable.
#
#      >>> EDIT THE FULL PATHS IN THE SETTINGS BLOCK BELOW <<<
#
# After editing, run:   python dock_all.py
#
# Exhaustiveness, num_modes, energy_range etc. are taken from your
# config.txt exactly as written there - the script does not change them.

import os
import re
import glob
import time
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed

# ====================== EDITABLE SETTINGS (FULL PATHS) ======================
RECEPTOR = r"C:\SBDD\Project_01\egfr_receptor.pdbqt"    # receptor PDBQT file
CONFIG   = r"C:\SBDD\Project_01\config.txt"        # box + exhaustiveness + num_modes...
LIGANDS  = r"C:\SBDD\Project_01\egfr_pdbqt_ligands"     # folder with ligand .pdbqt files
RESULTS  = r"C:\SBDD\Project_01\results"           # output folder

WORKERS  = 0                  # ligands docked at once; 0 = one per CPU core
CPU_PER_LIGAND = 1            # CPU cores per ligand
# ============================================================================

FOLDER = os.path.dirname(os.path.abspath(__file__))

def fullpath(p):
    return p if os.path.isabs(p) else os.path.join(FOLDER, p)

RECEPTOR = fullpath(RECEPTOR)
CONFIG   = fullpath(CONFIG)
RESULTS  = fullpath(RESULTS)
LIGPATH  = fullpath(LIGANDS)

if not os.path.isfile(RECEPTOR):
    raise SystemExit("ERROR: receptor not found: %s" % RECEPTOR)
if not os.path.isfile(CONFIG):
    raise SystemExit("ERROR: config not found: %s" % CONFIG)
if os.path.isdir(LIGPATH):
    ligs = sorted(glob.glob(os.path.join(LIGPATH, "*.pdbqt")))
elif os.path.isfile(LIGPATH):
    ligs = [LIGPATH]
else:
    ligs = []
if not ligs:
    raise SystemExit("ERROR: no .pdbqt ligand files found in: %s" % LIGPATH)

os.makedirs(RESULTS, exist_ok=True)
CPUS = os.cpu_count() or 1
WORKERS = WORKERS if WORKERS > 0 else max(1, CPUS // max(1, CPU_PER_LIGAND))

# engine: qvina2.exe if present next to this script (faster, same scores), else vina.exe
engine = None
for name in ("qvina2.exe", "qvina02.exe", "vina.exe", "vina"):
    for base in (os.path.dirname(RECEPTOR), os.getcwd()):
        cand = os.path.join(base, name)
        if os.path.isfile(cand):
            engine = cand
            break
    if engine:
        break
if engine is None:
    engine = shutil.which("vina")
if engine is None:
    raise SystemExit("ERROR: vina.exe not found. Put vina.exe in C:\\test_docking (or edit this script).")

# show which vina version is installed (some 1.2.x builds reject --log, so the
# script never passes --log and writes the log file itself)
try:
    v = subprocess.run([engine, "--version"], capture_output=True, text=True)
    vina_version = (v.stdout or v.stderr).strip().splitlines()[0] if (v.stdout or v.stderr) else engine
except Exception:
    vina_version = engine

# clean config: vina forbids receptor/ligand/out/log/cpu on both config and
# command line. Everything else (exhaustiveness, num_modes, ...) is kept
# exactly as written in your config.txt.
clean = os.path.join(RESULTS, "config_tmp.txt")
with open(CONFIG) as f:
    lines = f.readlines()
cleaned = [l for l in lines if not re.match(r"\s*(receptor|ligand|out|log|cpu)\s*=", l, re.I)]
with open(clean, "w") as f:
    f.writelines(cleaned)

exh = "8 (vina default)"
for l in cleaned:
    if re.match(r"\s*exhaustiveness\s*=", l, re.I):
        exh = l.split("=")[1].strip()
print("Engine : %s (%s)" % (engine, vina_version))
print("Parallel: %d ligands at once, %d core(s) each" % (WORKERS, CPU_PER_LIGAND))
print("Exhaustiveness: %s  (from config.txt)" % exh)
print("Ligands: %d" % len(ligs))
print("-" * 60)


def dock(lig):
    name = os.path.splitext(os.path.basename(lig))[0]
    out = os.path.join(RESULTS, "docked_%s.pdbqt" % name)
    log = os.path.join(RESULTS, "%s.log" % name)
    if os.path.exists(out):
        with open(out) as f:
            if "REMARK VINA RESULT:" in f.read():
                return (name, "skip", 0.0, 0, "")
    with open(lig) as f:
        ntor = sum(1 for l in f if l.startswith("BRANCH"))
    cmd = [engine,
           "--config", clean,
           "--receptor", RECEPTOR,
           "--ligand", lig,
           "--out", out,
           "--cpu", str(CPU_PER_LIGAND)]
    # NOTE: no --log here - some Vina 1.2.x builds reject it. The log is
    # written by this script from vina's console output instead.
    t0 = time.time()
    try:
        run = subprocess.run(cmd, capture_output=True, text=True)  # no timeout
        errtext = (run.stdout or "") + (run.stderr or "")
        ok = run.returncode == 0 and os.path.exists(out)
    except Exception as e:
        errtext = str(e)
        ok = False
    with open(log, "w") as f:   # save vina's console output as the log file
        f.write(errtext)
    if not ok:
        head = "\n".join(errtext.strip().splitlines()[:10])
        return (name, "fail", 0.0, ntor, head)
    # read the binding energy from the output file
    score = ""
    with open(out) as f:
        for l in f:
            if l.startswith("REMARK VINA RESULT:"):
                score = "  score %s kcal/mol" % l.split()[3]
                break
    return (name, "ok", time.time() - t0, ntor, score)


todo = len(ligs)
done = failed = skipped = 0
t_start = time.time()
with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    futures = {pool.submit(dock, lig): lig for lig in ligs}
    for fut in as_completed(futures):
        lig = futures[fut]
        name = os.path.splitext(os.path.basename(lig))[0]
        res = fut.result()
        n = done + failed + skipped + 1
        if res[1] == "skip":
            skipped += 1
            print("[%d/%d] %s  already done, skipping" % (n, todo, name))
        elif res[1] == "ok":
            done += 1
            m, s = divmod(int(res[2]), 60)
            h, m = divmod(m, 60)
            print("[%d/%d] %s  DONE in %d:%02d:%02d  (%d rotatable bonds)%s" % (n, todo, name, h, m, s, res[3], res[4]))
        else:
            failed += 1
            print("[%d/%d] %s  FAILED (%d rotatable bonds)" % (n, todo, name, res[3]))
            print("    vina says:")
            for l in res[4].splitlines():
                print("      " + l)

el = int(time.time() - t_start)
m, s = divmod(el, 60)
h, m = divmod(m, 60)
print("-" * 60)
print("ALL DONE in %d:%02d:%02d: %d docked, %d failed, %d skipped. Results in: %s" % (h, m, s, done, failed, skipped, RESULTS))
