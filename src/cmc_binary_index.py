"""Recover binary MS components from the same archives as the CMC snapshot cache."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import io
import os
from pathlib import Path
import re
import tarfile

import numpy as np

from cmc_calibration import columns, main_sequence
from cmc_snapshot_cache import escapers, parser_matches, read_json, source_digest
from project_paths import ROOT
from provenance import sha256_file


class BinaryRows:
    """Pass the original header and binary records through the existing unit/type checks."""

    def __init__(self, stream):
        self.stream = stream

    def readline(self):
        line = self.stream.readline()
        self.flag, = columns(line, "binflag")
        return line

    def __iter__(self):
        for line in self.stream:
            if line.startswith(b"#") or not line.strip():
                continue
            flag = line.split(None, self.flag + 1)[self.flag]
            if flag == b"1":
                yield line
            elif flag not in (b"0", b"-100"):
                raise ValueError("Unexpected binary flag")


def singles(all_ms, binary):
    """Multiset subtraction; identical component masses can occur many times."""
    if not len(binary):
        return all_ms
    unique, counts = np.unique(binary, return_counts=True)
    start = np.searchsorted(all_ms, unique)
    if np.any(np.searchsorted(all_ms, unique, side="right") - start < counts):
        raise ValueError("Binary components absent from snapshot cache")
    idx = np.repeat(start - np.cumsum(counts) + counts, counts) + np.arange(len(binary))
    return np.delete(all_ms, idx)


def check_index(f, b):
    if (not parser_matches(str(f["parser"])) or str(b["index_parser"]) != source_digest(__file__)
            or any(not np.array_equal(f[key], b[key]) for key in
                   ("model", "sha", "parser", "names", "times"))):
        raise ValueError("Binary index does not match the original cache or parser")


def build(task):
    survey, cache, out, model = task
    root = survey/"exploratory"
    pin = read_json(root/f"fit_{model}.json")
    dest = out/f"model_{model}.npz"
    with np.load(cache/dest.name, allow_pickle=False) as f:
        if (model != int(f["model"]) or pin["id"] != model or pin["sha256"] != str(f["sha"])
                or not parser_matches(str(f["parser"]))):
            raise ValueError(f"CMC {model}: mismatched snapshot provenance")
        if dest.exists():
            with np.load(dest, allow_pickle=False) as b:
                check_index(f, b)
            return model, "cached"
        result = {k: f[k] for k in ("model", "sha", "parser", "names", "times")}
    if model == 85 and not (root/"85.json").exists():
        path = survey.parent/"mf_catalogs"/"pilot_unverified.tar.gz"
    else:
        meta = read_json(root/f"{model}.json")
        if meta["id"] != model or meta["sha256"] != pin["sha256"]:
            raise ValueError("Mismatched archive metadata")
        path = root/Path(meta["path"]).name
    if sha256_file(path) != pin["sha256"]:
        raise ValueError(f"CMC {model}: wrong archive digest")
    wanted = {name: i for i, name in enumerate(result["names"]) if result["times"][i] >= 10000}
    # The pinned archive was already checked for conflicting duplicates by read_archive.
    required = set(wanted) | {"initial.conv.sh", "initial.esc.dat"}
    files, epochs = {}, {}
    with gzip.open(path, "rb") as raw, tarfile.open(fileobj=raw, mode="r|", bufsize=1024*1024) as ar:
        for entry in ar:
            name = Path(entry.name).name
            if name not in required or not entry.isfile():
                continue
            if not 0 < entry.size < 1_500_000_000:
                raise ValueError("Invalid member size")
            data = ar.extractfile(entry).read()
            if name in wanted:
                i = wanted[name]
                with gzip.GzipFile(fileobj=io.BytesIO(data)) as stream:
                    epochs[i] = float(stream.readline().split(b"t=")[1].split()[0])
                    result[f"ms{i}"] = np.sort(main_sequence(BinaryRows(stream)))
            else:
                files[name] = data
            required.remove(name)
            if not required:
                break
    if required:
        raise ValueError(f"Missing archive members {required}")
    units = dict(re.findall(rb"^(\w+)=([0-9.eE+-]+)\s*$", files["initial.conv.sh"], re.M))
    time, star = float(units[b"timeunitsmyr"]), float(units[b"mstarunitmsun"])
    if any(t*time != result["times"][i] for i, t in epochs.items()):
        raise ValueError("Snapshot epoch mismatch")
    result["esc"] = escapers(BinaryRows(io.BytesIO(files["initial.esc.dat"])), time, star)
    tmp = dest.with_suffix(f".{os.getpid()}.tmp")
    with tmp.open("xb") as stream:
        np.savez_compressed(stream, **result, index_parser=source_digest(__file__), source_verified=False)
    tmp.replace(dest)
    return model, f"{len(epochs)} snapshots, {len(result['esc'])} escaping binary MS components"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--survey", type=Path, default=ROOT/"outputs/cmc_survey")
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=2)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    models = sorted(int(f.stem.split("_")[1]) for f in a.cache.glob("model_*.npz"))
    if not models or a.out.resolve() == a.cache.resolve():
        p.error("Supply a nonempty snapshot cache and a separate index directory")
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for mid, msg in pool.map(build, [(a.survey, a.cache, a.out, m) for m in models]):
            print(f"CMC {mid}: {msg}", flush=True)
