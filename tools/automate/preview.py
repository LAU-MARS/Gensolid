"""Local XT renderer. Each model and thumbnail originates from the same verified XT member."""
import gzip
import json
import math
import os
from pathlib import Path
import subprocess
import threading

if __package__:
    from . import catalog
else:
    import catalog


HERE = Path(__file__).resolve().parent
EXE = "xt_preview.exe" if os.name == "nt" else "xt_preview"
TARGET = catalog.ROOT / Path(os.environ.get("CARGO_TARGET_DIR", "target"))
BINARY = TARGET / "release" / "examples" / EXE
HIDDEN = getattr(subprocess, "CREATE_NO_WINDOW", 0)
CONVERT = threading.BoundedSemaphore(4)
LOCKS = [threading.Lock() for _ in range(257)]
# Never read cached scenes or format selectors from earlier, mixed-source galleries.
CACHE_VERSION = "native-xt-v13"
KINDS = ("xt-mesh", "xt-display", "xt-partial", "xt-wire")


def compile_tools():
    subprocess.run(["cargo", "build", "--locked", "--release", "-p", "gensolid-viewer",
                    "--example", "xt_preview"], cwd=catalog.ROOT, check=True)


def run_xt(data, *, faces=False, wire=False):
    command = [BINARY]
    if faces:
        command.append("--faces-or-wire" if wire else "--faces")
    elif wire:
        command.append("--wire")
    # Large XT imports can take longer than the interactive budget even
    # when they succeed. Give them the same time as the face/edge retry.
    timeout = 90 if wire or len(data) >= 1024 * 1024 else 20
    proc = subprocess.run(command, input=data, capture_output=True,
                          timeout=timeout, creationflags=HIDDEN)
    if proc.returncode:
        raise ValueError(proc.stderr.decode("utf8", "replace").strip()[:500] or
                         f"XT parser exited with status {proc.returncode}")
    return json.loads(proc.stdout)


def scene(row, *, offline=False):
    with CONVERT:
        data = catalog.source(row, offline=True) if offline else catalog.source(row)
        try:
            return run_xt(data)
        except subprocess.TimeoutExpired:
            # Retry the same bytes with the separate face reader. No attempt
            # to import a solid is needed to display the transmitted trims.
            view = run_xt(data, faces=True, wire=True)
            view["diagnostic"] = "实体预览超时，已直接读取 XT 面和边界。" + view.get("diagnostic", "")
            return view


def validate(view):
    kind = view["kind"]
    if kind not in KINDS or not view.get("schema"):
        raise ValueError("Expected native XT geometry with a schema key")
    coords = view["positions"]
    if not coords or len(coords) % 3 or not all(math.isfinite(x) for x in coords):
        raise ValueError("Invalid XT coordinates")
    for key, width in (("triangles", 3), ("lines", 2)):
        values = view[key]
        if len(values) % width or any(type(i) is not int or not 0 <= i < len(coords)//3 for i in values):
            raise ValueError("Invalid geometry indices")
    if not 0 <= view["meshed_bodies"] <= view["bodies"] or view["missing_edges"] < 0:
        raise ValueError("Invalid XT geometry counts")
    if kind == "xt-wire":
        if not view["lines"] or view["triangles"] or view["meshed_bodies"]:
            raise ValueError("Invalid XT edge preview")
    elif kind == "xt-display":
        meta = view.get("face_mesh", {})
        if (not view["triangles"] or view["missing_edges"]
                or view["meshed_bodies"] != view["bodies"] or not view["bodies"]
                or meta.get("unpaired_edges") != 0 or not meta.get("source_faces")
                or meta["source_faces"] != meta.get("meshed_faces")
                or not 0 <= meta.get("interpolated_faces", -1) <= meta["source_faces"]):
            raise ValueError("Incomplete XT face coverage")
    else:
        if not view["checked"] or not view["triangles"] or not view["meshed_bodies"]:
            raise ValueError("Missing checked XT geometry")
        if (kind == "xt-mesh") != (view["meshed_bodies"] == view["bodies"]):
            raise ValueError("Inconsistent mesh coverage")


def cache_path(row):
    ident = row["id"]
    return (catalog.CACHE / CACHE_VERSION / str(ident // 1000)
            / f"{ident}.{row['xcrc']:08x}.json.gz")


def cached_ids():
    for file in (catalog.CACHE / CACHE_VERSION).glob("*/*.json.gz"):
        label = file.name.partition(".")[0]
        if label.isdecimal():
            yield int(label)


def model(row):
    path = cache_path(row)
    with LOCKS[row["id"] % len(LOCKS)]:
        if path.is_file():
            return path.read_bytes()
        view = scene(row)
        validate(view)
        view["xt_crc32"] = f"{row['xcrc']:08x}"
        data = gzip.compress(json.dumps(view, separators=(",", ":"), allow_nan=False,
                                        ensure_ascii=False).encode(), compresslevel=3, mtime=0)
        catalog.atomic(path, data)
        return data
