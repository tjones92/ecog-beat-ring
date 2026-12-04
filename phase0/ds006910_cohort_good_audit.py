"""Metadata-only audit of OpenNeuro ds006910 (reads BIDS sidecars via the GitHub API; downloads no EDFs)."""
import base64, csv, io, json, re, subprocess, sys
from collections import Counter, defaultdict

REPO = "repos/OpenNeuroDatasets/ds006910"


def gh(path):
    out = subprocess.run(["gh", "api", path], capture_output=True, text=True, encoding="utf-8")
    if out.returncode:
        raise RuntimeError(out.stderr)
    return json.loads(out.stdout)


tree = gh(f"{REPO}/git/trees/HEAD?recursive=1")["tree"]
paths = {t["path"]: t for t in tree}
edfs = [t for t in tree if t["path"].endswith("_ieeg.edf")]
# annexed EDFs are symlinks whose target embeds the size: ...MD5E-s<bytes>--<md5>.edf
sizes = {}
for t in edfs:
    blob = gh(f"{REPO}/git/blobs/{t['sha']}")
    target = base64.b64decode(blob["content"]).decode()
    m = re.search(r"-s(\d+)--", target)
    sizes[t["path"]] = int(m.group(1)) if m else None

subs = defaultdict(list)
for p in sizes:
    subs[p.split("/")[0]].append(p)

rows = []
for sub in sorted(subs):
    sess = sorted(subs[sub])
    # electrodes/channels identical across sessions in sub-001; read the first session's
    base = sess[0].replace("_task-auditory_ieeg.edf", "")
    sesdir = "/".join(base.split("/")[:-1])
    stem = base.split("/")[-1]
    el = None
    for cand in (f"{sesdir}/{stem}_electrodes.tsv",):
        if cand in paths:
            raw = base64.b64decode(gh(f"{REPO}/git/blobs/{paths[cand]['sha']}")["content"]).decode("utf-8")
            el = list(csv.DictReader(io.StringIO(raw), delimiter="\t"))
    ch = None
    cpath = f"{sesdir}/{stem}_task-auditory_channels.tsv"
    if cpath in paths:
        raw = base64.b64decode(gh(f"{REPO}/git/blobs/{paths[cpath]['sha']}")["content"]).decode("utf-8")
        ch = list(csv.DictReader(io.StringIO(raw), delimiter="\t"))
    status = {c["name"]: c.get("status") for c in (ch or [])}
    xyz = [(float(e["x"]), float(e["y"]), float(e["z"])) for e in (el or []) if status.get(e["name"]) == "good"
           if e["x"] not in ("n/a", "") and e["x"] is not None]
    types = Counter(c["type"] for c in (ch or []))
    good = sum(1 for c in (ch or []) if c.get("status") == "good")
    fs = Counter(c.get("sampling_frequency") for c in (ch or []))

    def n(cond):
        return sum(1 for x, y, z in xyz if cond(x, y, z))

    rows.append(dict(
        sub=sub, sessions=len(sess), edf_mb=round(sum(sizes[p] or 0 for p in sess) / 1e6, 1),
        n_elec=len(xyz), types=dict(types), good=good, fs=dict(fs),
        x_rng=(round(min(x for x, _, _ in xyz)), round(max(x for x, _, _ in xyz))) if xyz else None,
        y_rng=(round(min(y for _, y, _ in xyz)), round(max(y for _, y, _ in xyz))) if xyz else None,
        z_rng=(round(min(z for _, _, z in xyz)), round(max(z for _, _, z in xyz))) if xyz else None,
        # coarse MNI boxes (no atlas): medial SMA/pre-SMA, lateral STG, lateral precentral/IFG band
        sma=n(lambda x, y, z: abs(x) <= 15 and -25 <= y <= 30 and z >= 40),
        medial_any=n(lambda x, y, z: abs(x) <= 15),
        stg=n(lambda x, y, z: abs(x) >= 50 and -50 <= y <= 10 and -12 <= z <= 12),
        precentral=n(lambda x, y, z: abs(x) >= 35 and -25 <= y <= 5 and 20 <= z <= 65),
        ifg=n(lambda x, y, z: abs(x) >= 35 and 5 <= y <= 40 and -5 <= z <= 30),
    ))
    print(sub, rows[-1]["sessions"], rows[-1]["n_elec"], rows[-1]["sma"], file=sys.stderr)

json.dump(rows, open(sys.argv[1], "w"), indent=1)
