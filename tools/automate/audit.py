"""Decode actual XT members independently of the preview cache and report coverage."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import itertools
import json
import math
from pathlib import Path
import sys
import time

if __package__:
    from . import catalog, preview
else:
    import catalog
    import preview


def available():
    """Find complete locally cached XT members. Never fetch a missing ZIP block."""
    folder = catalog.CACHE / "chunks" / "parasolid"
    have = {int(p.stem) for p in folder.glob("*.bin") if p.stem.isdecimal()}
    with closing(catalog.connect()) as db:
        for row in db.execute("select * from parts order by id"):
            start = row["xoff"]
            name = f"parasolid/{row['name']}.x_t".encode()
            end = start + 30 + len(name) + row["xlen"]
            blocks = range(start // catalog.BLOCK, (end - 1) // catalog.BLOCK + 1)
            if all(i in have for i in blocks):
                yield row


def normal_audit(view, cutoff):
    """Compare adjacent triangle normals on a closed preview in source units.

    Sharp XT edges are reported separately. A small dot product alone
    cannot distinguish a designed knife edge from a folded display patch.
    This diagnostic never changes sampling, triangulation or rendering.
    """
    def edge(i, j):
        return (i, j) if i < j else (j, i)

    lines = iter(view["lines"])
    boundary = {edge(i, j) for i, j in zip(lines, lines)}
    positions = view["positions"]
    pending = {}
    paired = set()
    worst = 1.0
    interior = on_trim = 0
    triangles = iter(view["triangles"])
    for a, b, c in zip(triangles, triangles, triangles):
        i, j, k = 3*a, 3*b, 3*c
        x, y, z = (positions[j+d] - positions[i+d] for d in range(3))
        u, v, w = (positions[k+d] - positions[i+d] for d in range(3))
        nx, ny, nz = y*w-z*v, z*u-x*w, x*v-y*u
        length = math.hypot(nx, ny, nz)
        if not length or not math.isfinite(length):
            raise ValueError("Degenerate preview triangle")
        n = (nx/length, ny/length, nz/length)
        for p, q in ((a, b), (b, c), (c, a)):
            key = edge(p, q)
            if key in paired:
                raise ValueError("Non-manifold preview edge")
            other = pending.pop((q, p), None)
            if other is None:
                if (p, q) in pending:
                    raise ValueError("Duplicate directed edge")
                pending[p, q] = n
                continue
            dot = n[0]*other[0] + n[1]*other[1] + n[2]*other[2]
            paired.add(key)
            if key in boundary:
                boundary.remove(key)
                on_trim += dot < cutoff
            else:
                worst = min(worst, dot)
                interior += dot < cutoff
    if pending or boundary:
        raise ValueError("Open mesh or XT outline not indexed by the mesh")
    return dict(interior_flags=interior, trim_flags=on_trim,
                worst_interior_dot=worst, normal_cutoff=cutoff)


def inspect(row, *, offline=True, cutoff=None):
    start = time.monotonic()
    entry = {"id": row["id"], "name": row["name"], "crc": format(row["xcrc"], "08x")}
    try:
        view = preview.scene(row, offline=offline)
        preview.validate(view)
        for key in ("kind", "schema", "checked", "bodies", "meshed_bodies",
                    "missing_edges", "face_mesh", "diagnostic", "warning"):
            if key in view:
                entry[key] = view[key]
        entry["segments"] = len(view["lines"]) // 2
        entry["triangles"] = len(view["triangles"]) // 3
        if cutoff is not None and view["kind"] in ("xt-mesh", "xt-display"):
            entry.update(normal_audit(view, cutoff))
    except Exception as error:
        entry.update(kind="failed", diagnostic=str(error)[:500])
    entry["seconds"] = round(time.monotonic() - start, 3)
    return entry


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=catalog.CACHE / "xt-audit.jsonl")
    parser.add_argument("--no-build", action="store_true")
    parser.add_argument("--normal-cutoff", type=float, metavar="COS",
                        help="check closed mesh adjacency and flag interior normal dots below COS")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--range", type=int, nargs=2, metavar=("FIRST", "LAST"),
                        help="request a specific inclusive range instead of using cached XT blocks")
    source.add_argument("--wire441", dest="cohort", action="store_const", const="wire441",
                        help="replay the 441 original wire previews by ID and CRC, fetching missing XT blocks")
    source.add_argument("--large14", dest="cohort", action="store_const", const="large14",
                        help="require checked imports and complete meshes for the 14 large XT members")
    args = parser.parse_args()
    if args.normal_cutoff is not None and not -1 <= args.normal_cutoff <= 1:
        parser.error("normal cutoff must be a cosine in [-1, 1]")
    if not args.no_build:
        preview.compile_tools()
    if args.range:
        first, last = args.range
        if not 1 <= first <= last <= catalog.COUNTS["parasolid"]:
            parser.error("invalid range")
        catalog.build()
        items = (catalog.item(i) for i in range(first, last + 1))
    elif args.cohort:
        catalog.build()
        items = iter(catalog.cohort(args.cohort))
    else:
        if not catalog.DATABASE.exists():
            parser.error("start the gallery at least once or specify --range")
        items = available()
    counts = Counter()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with (ThreadPoolExecutor(4) as pool, args.output.open("w", encoding="utf8") as log):
        # Keep enough pending work for the other threads while one difficult
        # surface is being triangulated. Results remain in catalogue order.
        while group := list(itertools.islice(items, 2048)):
            offline = not (args.range or args.cohort)
            for result in pool.map(lambda row: inspect(row, offline=offline, cutoff=args.normal_cutoff), group):
                counts["total"] += 1
                counts[result["kind"]] += 1
                counts["checked"] += int(result.get("checked", False))
                counts["missing_edges"] += result.get("missing_edges", 0)
                if args.normal_cutoff is not None:
                    counts["interior_flags"] += result.get("interior_flags", 0)
                    counts["trim_flags"] += result.get("trim_flags", 0)
                print(json.dumps(result, ensure_ascii=False), file=log, flush=True)
                if counts["total"] % 128 == 0:
                    print(json.dumps(counts), flush=True)
        print(json.dumps(counts), flush=True)
    incomplete = args.cohort and counts["xt-mesh"] + counts["xt-display"] != catalog.COHORTS[args.cohort][1]
    unchecked = args.cohort == "large14" and counts["checked"] != counts["total"]
    return int(not counts["total"] or bool(counts["failed"] or counts["missing_edges"]
                                           or counts["interior_flags"] or incomplete or unchecked))


if __name__ == "__main__":
    sys.exit(main())
