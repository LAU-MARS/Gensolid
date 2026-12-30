"""Local AutoMate part browser, random-access downloads and resumable cache."""
import argparse
import concurrent.futures
import gzip
import json
import re
import subprocess
import sys
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlsplit
from urllib.request import urlopen

if __package__:
    from . import catalog, preview
else:
    import catalog
    import preview


WEB = preview.HERE / "web"
ASSETS = {"/": ("index.html", "text/html"), "/style.css": ("style.css", "text/css"),
          "/app.js": ("app.js", "text/javascript"), "/draw.js": ("draw.js", "text/javascript")}
# Real parts from the same catalogue, chosen for visual variety. They retain their original IDs.
SELECTION = [258, 225, 21, 381, 185, 33, 394, 81, 388, 89, 166, 1]


class Handler(BaseHTTPRequestHandler):
    def reply(self, data, mime, status=200, download=None, compressed=False):
        self.send_response(status)
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "private, max-age=3600" if compressed else "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Cross-Origin-Resource-Policy", "same-origin")
        self.send_header("Content-Security-Policy", "default-src 'self'; style-src 'self'; "
                         "script-src 'self'; frame-ancestors 'none'; object-src 'none'; "
                         "base-uri 'none'; img-src 'self' data:")
        if download:
            self.send_header("Content-Disposition", f'attachment; filename="{download}"')
        if compressed:
            self.send_header("Content-Encoding", "gzip")
            self.send_header("Vary", "Accept-Encoding")
        self.end_headers()
        self.wfile.write(data)

    def result(self, obj, status=200):
        self.reply(json.dumps(obj, ensure_ascii=False).encode(), "application/json; charset=utf-8", status)

    def do_GET(self):
        try:
            self.route()
        except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
            pass
        except (ValueError, OSError, OverflowError, subprocess.SubprocessError) as exc:
            self.result({"error": str(exc)[:700]}, 422)
        except Exception as exc:
            self.log_error("%r", exc)
            self.result({"error": "模型加载出错，请重试"}, 500)

    def route(self):
        port = self.server.server_port
        request = urlsplit(self.path)
        if (self.headers.get("Host") not in (f"127.0.0.1:{port}", f"localhost:{port}") or
                self.headers.get("Sec-Fetch-Site") == "cross-site" and request.path != "/"):
            self.result({"error": "Local requests only"}, 403)
            return
        path = request.path
        options = parse_qs(request.query, max_num_fields=6)
        if path in ASSETS:
            name, mime = ASSETS[path]
            self.reply((WEB / name).read_bytes(), mime + "; charset=utf-8")
            return
        if path == "/api/status":
            self.result({"catalog": "gensolid-automate-7776208", "source": "xt",
                         "version": preview.CACHE_VERSION})
            return
        if path == "/api/parts":
            group = options.get("group", ["all"])[0]
            if group == "selection":
                keys = ("id", "name", "xsize")
                items = [{k: row[k] for k in keys} for row in map(catalog.item, SELECTION)]
                self.result(dict(total=len(items), page=1, pages=1, pageSize=catalog.PAGE,
                                 items=items, all=catalog.COUNTS["parasolid"]))
                return
            if group not in ("all", "cached") and group not in catalog.COHORTS:
                raise ValueError("Unknown part group")
            ids = preview.cached_ids() if group == "cached" else None
            self.result(catalog.query(int(options.get("page", [1])[0]), options.get("q", [""])[0],
                                      group, cached_ids=ids))
            return
        match = re.fullmatch(r"/(api/model|api/xt|source)/([0-9]{1,6})(\.x_t)?", path)
        if not match:
            self.result({"error": "Not found"}, 404)
            return
        action, number, ext = match.groups()
        row = catalog.item(int(number))
        if action == "source":
            if not ext:
                raise ValueError("Missing file extension")
            file = re.sub("[^a-zA-Z0-9_-]", "_", row["name"]) + ext
            self.reply(catalog.source(row),
                       "application/octet-stream", download=file)
        else:
            if ext or options.get("mode", ["xt"]) not in (["xt"], ["auto"]):
                raise ValueError("Only original XT previews are available")
            blob = preview.model(row)
            compress = "gzip" in self.headers.get("Accept-Encoding", "")
            self.reply(blob if compress else gzip.decompress(blob), "application/json", compressed=compress)


def batch(first, last):
    if not 1 <= first <= last <= catalog.COUNTS["parasolid"]:
        raise ValueError("Invalid part interval")
    def one(i):
        try:
            preview.model(catalog.item(i))
            return None
        except Exception as exc:
            return {"id": i, "error": str(exc)}
    failed = 0
    with (concurrent.futures.ThreadPoolExecutor(4) as pool,
          (catalog.CACHE / "failures.jsonl").open("a", encoding="utf8") as log):
        for offset in range(first, last+1, 48):
            end = min(offset+48, last+1)
            for issue in pool.map(one, range(offset, end)):
                if issue:
                    failed += 1
                    print(json.dumps(issue, ensure_ascii=False), file=log, flush=True)
            print(f"Through #{end-1} of {last}, {failed} failures", flush=True)
    return int(bool(failed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8787)
    parser.add_argument("--no-build", action="store_true")
    parser.add_argument("--open", action="store_true", help="open the local gallery")
    parser.add_argument("--batch", nargs=2, metavar=("FIRST", "LAST"), type=int,
                        help="generate previews for an inclusive 1-based range, then exit")
    args = parser.parse_args()
    if args.open and not args.batch:
        url = f"http://127.0.0.1:{args.port}/"
        try:
            with urlopen(url + "api/status", timeout=2) as response:
                if json.load(response).get("version") == preview.CACHE_VERSION:
                    webbrowser.open(url)
                    return 0
        except (OSError, ValueError, AttributeError):
            pass
    if not args.no_build:
        preview.compile_tools()
    catalog.build()
    if args.batch:
        return batch(*args.batch)
    with ThreadingHTTPServer(("127.0.0.1", args.port), Handler) as server:
        url = f"http://127.0.0.1:{server.server_port}/"
        print(f"AutoMate gallery  {url}", flush=True)
        if args.open:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
