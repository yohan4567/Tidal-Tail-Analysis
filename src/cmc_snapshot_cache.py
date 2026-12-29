"""Read-only CMC survey adapter. Store MS component masses, epochs and dynamics for reuse."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import tarfile

import numpy as np

from cmc_calibration import columns, main_sequence
from project_paths import ROOT
from provenance import sha256_file


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def source_digest(path):
    """Git checkouts may use LF or CRLF for the same Python source."""
    return hashlib.sha256(Path(path).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def parser_id():
    return source_digest(__file__) + ":" + source_digest(Path(__file__).with_name("cmc_calibration.py"))


def parser_matches(stored):
    """Only allow reviewed, byte-specific predecessors of the current parser pair."""
    current = parser_id()
    if stored == current:
        return True
    compat = ROOT / "configs/cmc_cache_compatibility.json"
    return compat.is_file() and stored in read_json(compat).get(current, [])


def escapers(stream, time, star):
    """Keep components, event time and CMC specific energy sign (not a tail membership flag)."""
    header = stream.readline()
    t, flag, m, kind, a, b, ka, kb, energy = columns(
        header, "t binflag m startype m0 m1 bin_startype0 bin_startype1 E")
    if b":m0[MSUN]" not in header or b":m1[MSUN]" not in header:
        raise ValueError("Missing binary mass units")
    records = []
    for line in stream:
        if not line.strip() or line.startswith(b"#"):
            continue
        row = line.split(None, max(t, flag, m, kind, a, b, ka, kb, energy)+1)
        epoch = float(row[t])*time
        if epoch < 8000:
            continue
        if row[flag] == b"0":
            parts = [(m, kind, star)]
        elif row[flag] == b"1":
            parts = [(a, ka, 1.), (b, kb, 1.)]
            if not np.isclose(float(row[m])*star, float(row[a])+float(row[b]), rtol=1e-4):
                raise ValueError("Escape component unit mismatch")
        else:
            raise ValueError("Unknown escape binary flag")
        for i, j, scale in parts:
            if int(row[j]) in (0, 1):
                records.append((epoch, float(row[i])*scale, float(row[energy])))
    data = np.asarray(records, dtype=float).reshape(-1, 3)
    if not np.isfinite(data).all() or np.any(data[:, 1] <= 0):
        raise ValueError("Invalid escape data")
    return data


def read_archive(path):
    files, snaps = {}, {}
    with tarfile.open(path, "r|gz") as archive:
        for entry in archive:
            name = Path(entry.name).name
            snap = re.fullmatch(r"initial\.snap\d+\.dat\.gz", name)
            if not entry.isfile() or not (snap or name in {
                    "initial.dyn.dat", "initial.conv.sh", "initial.esc.dat"}):
                continue
            if not 0 < entry.size < 1_500_000_000:
                raise ValueError("Invalid member size")
            data = archive.extractfile(entry).read()
            target = snaps if snap else files
            if name in target and data != target[name]:
                raise ValueError("Conflicting duplicate archive entry")
            target[name] = data
    u = dict(re.findall(rb"^(\w+)=([0-9.eE+-]+)\s*$", files.pop("initial.conv.sh"), re.M))
    time, length, total, star = (float(u[k]) for k in (
        b"timeunitsmyr", b"lengthunitparsec", b"massunitmsun", b"mstarunitmsun"))
    if not np.isfinite([time, length, total, star]).all() or min(time, length, total, star) <= 0:
        raise ValueError("Invalid units")
    dyn = io.BytesIO(files.pop("initial.dyn.dat"))
    dyn.readline()
    idx = columns(dyn.readline(), "t N M r_h")
    history = np.loadtxt(dyn, usecols=idx)*[time, 1, total, length]
    result = dict(history=history, rv_pc=length,
                  esc=escapers(io.BytesIO(files.pop("initial.esc.dat")), time, star))
    epochs = {}
    for name, data in snaps.items():
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as f:
            epoch = float(f.readline().split(b"t=")[1].split()[0])*time
            if not np.isfinite(epoch) or epoch in epochs:
                raise ValueError("Duplicate or invalid snapshot time")
            epochs[epoch] = name
    times = sorted(epochs)
    # Retain one epoch on the left for interpolation at 10 Gyr - 2 Gyr.
    times = times[max(0, np.searchsorted(times, 8000, side="right")-1):]
    result["times"] = np.array(times)
    result["names"] = np.array([epochs[t] for t in times])
    for i, t in enumerate(times):
        with gzip.GzipFile(fileobj=io.BytesIO(snaps.pop(epochs[t]))) as f:
            f.readline()
            result[f"ms{i}"] = np.sort(main_sequence(f))
    return result


def convert(task):
    survey, cache, model = task
    root = survey/"exploratory"
    pin = read_json(root/f"fit_{model}.json")
    if pin["id"] != model:
        raise ValueError("Wrong archive ID")
    if model == 85 and not (root/"85.json").exists():
        path = survey.parent/"mf_catalogs"/"pilot_unverified.tar.gz"
    else:
        meta = read_json(root/f"{model}.json")
        path = root/Path(meta["path"]).name
        if meta["id"] != model or meta["sha256"] != pin["sha256"]:
            raise ValueError("Metadata mismatch")
    dest = cache/f"model_{model}.npz"
    if dest.exists():
        with np.load(dest, allow_pickle=False) as f:
            if (int(f["model"]) != model or str(f["sha"]) != pin["sha256"]
                    or not parser_matches(str(f["parser"]))):
                raise ValueError("Cache changed, choose a fresh directory")
        return "cached"
    if sha256_file(path) != pin["sha256"]:
        raise ValueError("Archive digest mismatch")
    data = read_archive(path)
    tmp = dest.with_suffix(f".{os.getpid()}.tmp")
    with tmp.open("xb") as f:
        np.savez_compressed(f, **data, sha=pin["sha256"], model=model, parser=parser_id(),
                            source_verified=False)
    tmp.replace(dest)
    return f"{len(data['times'])} snapshots, {len(data['esc'])} MS escapers"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--survey", type=Path, default=ROOT/"outputs/cmc_survey")
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--workers", type=int, default=2)
    args = p.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    models = sorted(int(f.stem.split("_")[1]) for f in
                    (args.survey/"exploratory").glob("fit_*.json"))
    if not models:
        p.error("No pinned archives found")
    failures = []
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [(m, pool.submit(convert, (args.survey, args.cache, m))) for m in models]
        for m, job in jobs:
            try:
                print(m, job.result(), flush=True)
            except Exception as exc:
                failures.append(m)
                print(m, repr(exc), flush=True)
    if failures:
        raise SystemExit(f"Failed models: {failures}")


if __name__ == "__main__":
    main()
