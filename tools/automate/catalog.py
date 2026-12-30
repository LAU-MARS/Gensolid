"""Index the original AutoMate Parasolid archive and read verified XT members."""
import concurrent.futures
from contextlib import closing
import csv
import os
import pathlib
import sqlite3
import struct
import threading
import time
import zlib

import requests

ROOT = pathlib.Path(__file__).resolve().parents[2]
CACHE = pathlib.Path(os.environ.get("AUTOMATE_CACHE", ROOT / ".automate-cache" / "7776208")).resolve()
DATABASE = CACHE / "catalog-xt.sqlite3"
RECORD = "https://zenodo.org/api/records/7776208/files"
# Zenodo record 7776208 v1, verified against each ZIP64 end-of-directory record.
SIZES = {"parasolid": 20485270538}
COUNTS = {"parasolid": 451967}
EXTENSIONS = {"parasolid": ".x_t"}
FETCHERS = threading.BoundedSemaphore(5)
CHUNK = 4 * 1024 * 1024
LOCKS = [threading.Lock() for _ in range(127)]
_RETRY = threading.local()


def fetch(archive, start, stop):
    """Get exactly [start, stop), accepting no silent full-file or shifted replies."""
    size = SIZES[archive]
    if not 0 <= start < stop <= size:
        raise ValueError("Invalid ZIP range")
    local = CACHE / f"{archive}.zip"
    if local.exists():
        if local.stat().st_size != size:
            raise ValueError(f"Unexpected size for {local}")
        with local.open("rb") as f:
            f.seek(start)
            block = f.read(stop - start)
            if len(block) != stop - start:
                raise OSError("Incomplete local ZIP")
            return block
    headers = {"Range": f"bytes={start}-{stop-1}", "Accept-Encoding": "identity",
               "User-Agent": "Gensolid-AutoMate-Viewer/1.0"}
    if not hasattr(_RETRY, "session"):
        _RETRY.session = requests.Session()
    for attempt in range(4):
        delay = 2 ** attempt
        try:
            with FETCHERS, _RETRY.session.get(
                f"{RECORD}/{archive}.zip/content", headers=headers, timeout=(10, 50), stream=True
            ) as response:
                if response.status_code == 429:
                    delay = max(delay, int(response.headers.get("Retry-After", 30)))
                response.raise_for_status()
                if (response.status_code != 206 or response.headers.get("Content-Range")
                        != f"bytes {start}-{stop - 1}/{size}"):
                    raise OSError("Server did not honor the requested ZIP range")
                data = response.content
                if len(data) != stop - start:
                    raise OSError("Incomplete download")
                return data
        except (requests.RequestException, OSError):
            if attempt == 3:
                raise
            time.sleep(delay)


def cached(archive, start, stop, path, *, offline=False):
    with LOCKS[hash(path) % len(LOCKS)]:
        if path.exists() and path.stat().st_size == stop - start:
            return path.read_bytes()
        if offline:
            raise FileNotFoundError(f"Missing complete local ZIP block: {path}")
        block = fetch(archive, start, stop)
        atomic(path, block)
        return block


def atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".{os.getpid()}.{threading.get_ident()}.tmp")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def download_directory(archive):
    size = SIZES[archive]
    tail = cached(archive, size - 65536, size, CACHE / (archive + ".tail"))
    pos = tail.rfind(b"PK\x06\x06")
    if pos < 0:
        raise ValueError("ZIP64 end missing")
    _, _, _, _, disk, _, _, count, nbytes, start = struct.unpack_from("<4sQ2H2L4Q", tail, pos)
    if disk or count != COUNTS[archive] + 1 or start + nbytes != size - len(tail) + pos:
        raise ValueError("Unexpected central directory")
    return [(archive, offset, min(start + nbytes, offset + CHUNK),
             CACHE / "directory" / f"{archive}-{offset}.bin")
            for offset in range(start, start + nbytes, CHUNK)]


def entries(archive, chunks):
    data = b"".join(cached(*chunk) for chunk in chunks)
    pos = total = 0
    prefix = archive + "/"
    suffix = EXTENSIONS[archive]
    while pos < len(data):
        sig, _, _, flags, method, _, _, crc, length, raw, nl, el, cl, _, _, _, offset = \
            struct.unpack_from("<4s6H3L5H2L", data, pos)
        if sig != b"PK\x01\x02":
            raise ValueError("Bad central directory signature")
        pos += 46
        name = data[pos:pos+nl].decode("utf8")
        pos += nl
        if offset == 0xffffffff:
            field = pos
            while field + 4 <= pos + el:
                tag, size = struct.unpack_from("<HH", data, field)
                if tag == 1 and size == 8:
                    offset, = struct.unpack_from("<Q", data, field + 4)
                    break
                field += 4 + size
            else:
                raise ValueError("ZIP64 offset missing")
        pos += el + cl
        if name == prefix:
            continue
        if not name.startswith(prefix) or not name.endswith(suffix) or flags & 1 or method != 8:
            raise ValueError(f"Unsupported ZIP member {name}")
        total += 1
        yield name[len(prefix):-len(suffix)], offset, length, raw, crc
    if total != COUNTS[archive] or pos != len(data):
        raise ValueError(f"{archive} catalogue incomplete: {total}")


def build():
    if DATABASE.is_file():
        return
    CACHE.mkdir(parents=True, exist_ok=True)
    chunks = {name: download_directory(name) for name in SIZES}
    queue = [chunk for group in chunks.values() for chunk in group]
    def load(chunk):
        cached(*chunk)
        return chunk[0]
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        jobs = [pool.submit(load, chunk) for chunk in queue]
        for i, job in enumerate(concurrent.futures.as_completed(jobs), 1):
            print(f"{job.result()} ZIP directory {i}/{len(queue)}", flush=True)
    temp = CACHE / f"index-{os.getpid()}.tmp"
    db = sqlite3.connect(temp)
    try:
        db.execute("pragma journal_mode=OFF")
        db.execute("pragma synchronous=OFF")
        db.execute("pragma cache_size=-100000")
        db.execute("""CREATE TABLE parts(
          id INTEGER PRIMARY KEY, name TEXT NOT NULL UNIQUE, xoff INTEGER, xlen INTEGER,
          xsize INTEGER, xcrc INTEGER)""")
        db.executemany("insert into parts(name,xoff,xlen,xsize,xcrc) values (?,?,?,?,?)",
                       entries("parasolid", chunks["parasolid"]))
        db.execute("create index by_size on parts(xsize,id)")
        db.commit()
        totals = db.execute("select count(*),sum(xsize) from parts").fetchone()
        if totals[0] != COUNTS["parasolid"]:
            raise ValueError("Archive member IDs do not match the AutoMate release")
        print("XT files, uncompressed XT bytes:", totals, flush=True)
    finally:
        db.close()
    os.replace(temp, DATABASE)


# A single block usually covers several adjacent CAD parts. This also avoids a
# separate HTTP request per tiny file, without allocating the entire archive.
BLOCK = 512 * 1024
PAGE = 12
COHORTS = {"wire441": ("wire-441.csv", 441), "large14": ("large-14.csv", 14)}


def connect():
    conn = sqlite3.connect(DATABASE.as_uri() + "?mode=ro&immutable=1", uri=True)
    conn.row_factory = sqlite3.Row
    return conn


def item(index):
    if not 1 <= index <= COUNTS["parasolid"]:
        raise ValueError("Invalid part index")
    with closing(connect()) as db:
        return db.execute("select * from parts where id=?", (index,)).fetchone()


def cohort(group):
    """Resolve a fixed regression set by both member position and source CRC."""
    filename, count = COHORTS[group]
    manifest = ROOT / "corpus" / "automate-smoke" / filename
    with manifest.open(encoding="ascii", newline="") as src:
        members = list(csv.DictReader(src))
    expected = {int(r["id"]): int(r["crc32"], 16) for r in members}
    if len(expected) != count or len(members) != count:
        raise ValueError("Incomplete XT regression manifest")
    with closing(connect()) as db:
        keys = ",".join("?" for _ in expected)
        rows = db.execute(f"select * from parts where id in ({keys}) order by id",
                          tuple(expected)).fetchall()
    if {r["id"]: r["xcrc"] for r in rows} != expected:
        raise ValueError(f"The catalogue does not match the original {count} XT members")
    return rows


def wire_cohort():
    return cohort("wire441")


def query(page, text="", group="all", *, cached_ids=None):
    filters, params = [], []
    if group in COHORTS:
        cached_ids = (row["id"] for row in cohort(group))
        filters.append("id in (select id from visited)")
    elif group == "cached" and cached_ids is not None:
        filters.append("id in (select id from visited)")
    elif group == "unpaired":
        # Legacy two-archive indexes recorded a counterpart offset. Every
        # member in a standalone XT index is available independently.
        with closing(connect()) as db:
            if "soff" not in {c["name"] for c in db.execute("pragma table_info(parts)")}:
                raise ValueError("Pair metadata is unavailable in the XT-only catalog")
        filters.append("soff is null")
    elif group != "all":
        raise ValueError("Unknown filter")
    text = text.strip().lower().removesuffix(".x_t")
    if len(text) > 256:
        raise ValueError("Search string is too long")
    if text:
        if text.startswith("#") and text[1:].isdecimal():
            filters.append("id=?")
            number = int(text[1:])
            params.append(number if number <= COUNTS["parasolid"] else 0)
        else:
            filters.append("instr(name,?)>0")
            params.append(text)
    where = " where " + " and ".join(filters) if filters else ""
    with closing(connect()) as db:
        if cached_ids is not None:
            db.execute("create temp table visited(id integer primary key)")
            db.executemany("insert or ignore into visited values (?)", ((i,) for i in cached_ids))
        total = db.execute("select count(*) from parts" + where, params).fetchone()[0]
        pages = max(1, (total + PAGE - 1) // PAGE)
        page = max(1, min(page, pages))
        sql = "select id,name,xsize from parts" + where + " order by id limit ? offset ?"
        rows = db.execute(sql, [*params, PAGE, PAGE * (page-1)])
        return dict(total=total, page=page, pages=pages, pageSize=PAGE,
                    items=[dict(r) for r in rows], all=COUNTS["parasolid"])


def read_at(archive, start, stop, *, offline=False):
    if (CACHE / f"{archive}.zip").is_file():
        return fetch(archive, start, stop)
    parts = []
    for i in range(start // BLOCK, (stop-1) // BLOCK + 1):
        base = i * BLOCK
        end = min(base + BLOCK, SIZES[archive])
        data = cached(archive, base, end, CACHE / "chunks" / archive / f"{i}.bin",
                      offline=offline)
        parts.append(data[max(start-base, 0):min(stop, end)-base])
    return b"".join(parts)


def source(row, archive="parasolid", *, offline=False):
    """Resolve an exact filename, verify size and CRC, never extract ZIP paths."""
    if archive != "parasolid":
        raise ValueError("Expected the original Parasolid archive")
    start, length, raw, crc = [row[field] for field in ("xoff", "xlen", "xsize", "xcrc")]
    name = (archive + "/" + row["name"] + EXTENSIONS[archive]).encode()
    if raw > 512 * 1024 * 1024:
        raise ValueError("Part exceeds the in-memory preview limit")
    begin = start + 30 + len(name)
    member = read_at(archive, start, begin + length, offline=offline)
    sig, _, flags, method, _, _, _, _, _, nl, el = struct.unpack_from("<4s5H3L2H", member)
    if (sig != b"PK\x03\x04" or flags & 1 or method != 8 or nl != len(name)
            or member[30:30+nl] != name):
        raise ValueError("ZIP name/header mismatch")
    if el:
        member += read_at(archive, begin + length, begin + length + el, offline=offline)
    inflater = zlib.decompressobj(-15)
    result = inflater.decompress(member[30+nl+el:], raw+1)
    if not inflater.eof or inflater.unused_data or len(result) != raw or zlib.crc32(result) != crc:
        raise ValueError("ZIP CRC or length mismatch")
    return result


if __name__ == "__main__":
    build()
