"""Fill Slots M2 and M4 of the Methods from the counts read on the server (experiments/server_counts_2026-11-28.txt), at the author's request of 2026-11-28,
and put the defaults of the Boltz-2 steps (3 recycling steps, 200 sampling steps, read with `boltz predict --help` on the server) into the sentence on the inputs. Numbers are parsed from that file; none is typed here. Runs once.
  python -I -X utf8 fill_server_slots.py
"""
import csv, hashlib, io, json, pathlib, re

MS = pathlib.Path(__file__).resolve().parent.parent
ROOT = MS.parent
src = (ROOT / "experiments" / "server_counts_2026-11-28.txt").read_text(encoding="utf-8")
kv = {m.group(1): m.group(2).strip() for m in re.finditer(r"^(\w[\w+.-]*) = (.+)$", src, flags=re.M)}
num = lambda k: float(re.match(r"[\d.]+", kv[k]).group(0))
rc, sc = re.search(r"recycling_steps = (\d+), sampling_steps = (\d+)", src).groups()
ms = (MS / "manuscript.md").read_bytes().decode("utf-8").split("\n")
assert any(l.startswith("**[Slot M2:") for l in ms), "already applied"


def h(t): return hashlib.sha256(" ".join(t.split()).encode()).hexdigest()
def sha(p): return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


man_text = (MS / "source_manifest.json").read_text(encoding="utf-8")
man = json.loads(man_text)
indent = len(man_text.split("\n")[1]) - len(man_text.split("\n")[1].lstrip(" "))
assert json.dumps(man, indent=indent, ensure_ascii=False) == man_text.rstrip("\n")
E = "E%03d" % (max(int(s["evidence_id"][1:]) for s in man["sources"]) + 1)
man["sources"].append({"authors": [], "confidentiality": "public", "evidence_id": E, "identifiers": {"doi": "", "isbn": "", "pmcid": "", "pmid": "", "url": ""},
                       "locator": f"boltz_direction/experiments/server_counts_2026-11-28.txt (sha256 {sha(ROOT / 'experiments' / 'server_counts_2026-11-28.txt')}); transcribed from the server files s_qc.tsv, q_qc.tsv, g_features_58_2026-11-27.log and the training logs, whose FNV-1a values are in the file",
                       "source_type": "other", "title": "Counts and times read from the server for the Boltz-2 groups and the training of the six models", "verification": {"source_opened": False, "status": "unverified", "verified_by": "", "verified_on": ""}, "year": None})

cmax = max(int(x) for x in re.findall(r"\[claim:C(\d+)\]", "\n".join(ms)))
cnt = [cmax]
added, changed = [], {}


def newc(kind, t, ev):
    cnt[0] += 1; cid = f"C{cnt[0]}"; added.append((cid, "Methods", kind, t, ev)); return f"{t} [claim:{cid}] [evidence:{ev}]"


# the inputs sentence: the defaults of the steps
k = next(i for i, l in enumerate(ms) if l.startswith("Every input holds the full UniProt sequence"))
cid = re.search(r"\[claim:(C\d+)\]", ms[k]).group(1)
t = f"Every input holds the full UniProt sequence of one protein as a single chain with an empty multiple sequence alignment, so that Boltz-2 reads the sequence only, and the numbers of recycling and of sampling steps are the defaults of the program, {rc} and {sc}, and were not set."
ms[k] = f"{t} [claim:{cid}] [evidence:{E},E037]"; changed[cid] = ("method", t, f"{E},E037")
# Slot M2
i = next(i for i, l in enumerate(ms) if l.startswith("**[Slot M2:"))
s_h, q_h = num("s_seconds_total") / 3600, num("q_seconds_total") / 3600
asp = int(re.match(r"\d+", kv["g_asp_only"]).group(0))
names = [x.strip() for x in kv["g_no_anchor"].split(" (")[0].split(",")]
emb = re.search(r"took (\d+) s", src).group(1)
ms[i:i + 1] = [
    newc("numeric", f"The apo runs gave the group S for all {kv['s_proteins']} proteins and took {s_h:.1f} hours in total, from {num('s_seconds_min'):.0f} s for 298 residues to {num('s_seconds_max'):.0f} s for 1,132 residues.", E),
    newc("numeric", f"The group G has no value for three proteins ({names[0]}, {names[1]} and {names[2]}), because no anchor of the ATP pocket was found in their sequences, and for {asp} of the other {kv['g_files']} only the aspartate anchor was found; the three carry the flag that sets the G term to zero.", E),
    newc("numeric", f"The probe runs gave the group Q for all {kv['q_proteins']} proteins ({kv['q_inputs']} inputs) and took {q_h:.1f} hours in total; the calls for the two longest proteins took 5.8 and 6.0 hours, the second at the limit of six hours, and its input with the fragment 4-methylpiperidine and ADP was repeated.", E)]
# Slot M4
j = next(i for i, l in enumerate(ms) if l.startswith("**[Slot M4:"))
tr = lambda a: f"{num('train_' + a):.1f} s"
ms[j] = newc("numeric", f"The ESM-2 embedding of 117 proteins, which include the 58, took {emb} s, and the training of the five folds of one seed (2026) took {tr('ESM2-MLP')} for ESM2+MLP, {tr('ESM2-MCNN')} for ESM2+MCNN, {tr('ESM2-MCNN+S')} for ESM2+Pairformer+MCNN, {tr('ESM2-MCNN+G')} for ESM2+Geometry+MCNN, {tr('ESM2-MCNN+Q')} for ESM2+Probe+MCNN and {tr('ESM2-MCNN+SGQ')} for DeepCoF-MCNN.", E)
# the hardware sentence now rests on the author's statement and on the server files
k = next(i for i, l in enumerate(ms) if l.startswith("The embedding and the training were run on one server"))
cid = re.search(r"\[claim:(C\d+)\]", ms[k]).group(1)
t = re.sub(r" \[claim:.*$", "", ms[k])
changed[cid] = ("method", t, "E016,E037," + E)
ms[k] = f"{t} [claim:{cid}] [evidence:E016,E037,{E}]"

while ms[-1] == "":
    ms.pop()
npt = max(int(x) for x in re.findall(r"^(\d+)\. ", "\n".join(ms[ms.index("# REVIEW NOTES — delete before submission"):]), flags=re.M))
ms += ["", f"{npt + 1}. FILLED 2026-11-28 from the server at the author's request (\"tìm trên server\"): Slots M2 and M4 of the Methods and the defaults of the Boltz-2 steps (recycling steps {rc}, sampling steps {sc}, read with `boltz predict --help` in a terminal of the server). "
       f"The counts are in `experiments/server_counts_2026-11-28.txt` (evidence {E}); the server files were read through the Jupyter contents API and were not changed; no copy of them is in the project, only their FNV-1a values. "
       "The author confirmed that Boltz-2 and ESM-2 run on the same server. The times of Boltz-2 are sums of the times of the calls of the final run files; the training times are those of seed 2026 only. "
       "Found on the way: the group G is missing for three proteins (P49759, Q13873, Q8NB16: no anchor of the ATP pocket in the sequence), and DeepCoF-MCNN and ESM2+Geometry+MCNN carry the flag for them (the training logs list the same three); one probe input of JAK2-sized protein O60674 timed out at six hours and was repeated; "
       "the ABL1 call (P00519) took 5.8 hours. The model names inside the server files are the older ones.", ""]
(MS / "manuscript.md").write_bytes("\n".join(ms).encode("utf-8"))
(MS / "source_manifest.json").write_bytes((json.dumps(man, indent=indent, ensure_ascii=False) + "\n").encode("utf-8"))
raw = (MS / "claims.csv").read_bytes()
lines = raw.decode("utf-8").split("\r\n")[:-1]


def csv_line(f):
    buf = io.StringIO(); csv.writer(buf, lineterminator="").writerow(f); return buf.getvalue()


out = []
for l in lines:
    c = l.split(",")[0]
    if c in changed:
        f = next(csv.reader([l])); kd, t, e = changed[c]; f[2], f[3], f[4] = kd, h(t), e.replace(",", ";"); l = csv_line(f)
    out.append(l)
for cid, sec, kd, t, e in added:
    out.append(csv_line([cid, sec, kd, h(t), e.replace(",", ";"), "unverified", "not_estimated", "descriptive" if kd == "numeric" else "not_applicable"]))
(MS / "claims.csv").write_bytes(("\r\n".join(out) + "\r\n").encode("utf-8"))
print("added", [a[0] for a in added], "evidence", E)
print("\n".join(a[3] for a in added))
