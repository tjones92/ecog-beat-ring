"""Metadata audit of OpenNeuro ds005931 (Asano lab, Speed Match visuomotor game). No EDF downloads."""
import base64, csv, io, json, re, subprocess, sys
from collections import Counter, defaultdict
REPO = "repos/OpenNeuroDatasets/ds005931"
def gh(p):
    o = subprocess.run(["gh", "api", p], capture_output=True, text=True, encoding="utf-8")
    if o.returncode: raise RuntimeError(o.stderr)
    return json.loads(o.stdout)
def blob(sha): return base64.b64decode(gh(f"{REPO}/git/blobs/{sha}")["content"]).decode("utf-8")
def region(x, y, z):
    if abs(x) <= 15 and -25 <= y <= 30 and z >= 40: return "SMA"
    if abs(x) >= 50 and -50 <= y <= 10 and -12 <= z <= 12: return "STG"
    if abs(x) >= 35 and -25 <= y <= 5 and 20 <= z <= 65: return "precentral"
    if abs(x) >= 35 and 5 <= y <= 40 and -5 <= z <= 30: return "IFG"
    return "other"
tree = {t["path"]: t for t in gh(f"{REPO}/git/trees/HEAD?recursive=1")["tree"]}
rows = []
for p, t in sorted(tree.items()):
    if not p.endswith("_ieeg.edf"): continue
    m = re.search(r"-s(\d+)--", blob(t["sha"]))
    d = p.rsplit("/", 1)[0]; sub, ses = p.split("/")[:2]
    el = list(csv.DictReader(io.StringIO(blob(tree[f"{d}/{sub}_{ses}_electrodes.tsv"]["sha"])), delimiter="\t"))
    ch = list(csv.DictReader(io.StringIO(blob(tree[p.replace("_ieeg.edf", "_channels.tsv")]["sha"])), delimiter="\t"))
    js = json.loads(blob(tree[p.replace(".edf", ".json")]["sha"]))
    st = {c["name"]: c.get("status") for c in ch}
    reg = Counter(); regg = Counter()
    for e in el:
        try: r = region(float(e["x"]), float(e["y"]), float(e["z"]))
        except ValueError: continue
        reg[r] += 1
        if st.get(e["name"]) == "good": regg[r] += 1
    rows.append(dict(sub=sub, ses=ses, edf_mb=round(int(m.group(1)) / 1e6, 1) if m else None, n_el=len(el), n_ch=len(ch),
                     types=dict(Counter(c["type"] for c in ch)), status=dict(Counter(c.get("status") for c in ch)),
                     fs=js.get("SamplingFrequency"), all=dict(reg), good=dict(regg), task=js.get("TaskDescription")))
    print(rows[-1])
json.dump(rows, open(sys.argv[1], "w"), indent=1)
