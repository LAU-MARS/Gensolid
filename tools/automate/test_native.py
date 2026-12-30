"""Offline checks of the gallery contract, independently of any paired data."""
import gzip
import json
import subprocess
import tempfile
import threading
import unittest
import zlib
from http.server import ThreadingHTTPServer
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError
from urllib.request import urlopen

if __package__:
    from . import audit, catalog, preview, serve
else:
    import audit
    import catalog
    import preview
    import serve


class NativeTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.folder = Path(directory.name)
        change = patch.object(catalog, "CACHE", self.folder)
        change.start()
        self.addCleanup(change.stop)
        self.row = {"id": 17, "xcrc": 123}
        self.wire = dict(schema="SCH_3200170_32001_13006", kind="xt-wire",
                         positions=[0,0,0,1,0,0], lines=[0,1], triangles=[],
                         bodies=1, checked=False, meshed_bodies=0, missing_edges=0)

    def test_standalone_index_and_cached_filter(self):
        member = ("original", 50, 80, 100, 123)
        with (patch.object(catalog, "DATABASE", self.folder / "only-xt.db"),
              patch.object(catalog, "COUNTS", {"parasolid":1}),
              patch.object(catalog, "entries", return_value=iter([member])),
              patch.object(catalog, "download_directory", return_value=[]) as directory):
            catalog.build()
            directory.assert_called_once_with("parasolid")
            self.assertEqual(catalog.item(1)["xcrc"], 123)
            self.assertEqual(catalog.query(1, group="cached",cached_ids=[])["total"],0)
            self.assertEqual(catalog.query(1, group="cached",cached_ids=[1])["total"],1)

    def test_original_member_only_and_persistent_cache(self):
        old = self.folder / "previews-v1" / "0"
        old.mkdir(parents=True)
        (old / "17.auto").write_text("step", encoding="ascii")
        (old / "17.step.gz").write_bytes(b"stale")
        with (patch.object(catalog, "source", return_value=b"original") as source,
              patch.object(preview, "run_xt", return_value=self.wire) as parse):
            first = preview.model(self.row)
            second = preview.model(self.row)
            self.assertEqual(first, second)
            source.assert_called_once_with(self.row)
            parse.assert_called_once_with(b"original")
            view = json.loads(gzip.decompress(second))
            self.assertEqual(view["kind"], "xt-wire")
            self.assertEqual(view["xt_crc32"], "0000007b")
            self.assertEqual(list(preview.cached_ids()), [17])
            self.assertNotEqual(preview.cache_path(self.row | {"xcrc":7}), preview.cache_path(self.row))

    def test_large_members_allow_longer_checked_imports(self):
        with patch.object(subprocess, "run") as run:
            run.return_value = subprocess.CompletedProcess([], 0, stdout=b"{}")
            preview.run_xt(b"small")
            preview.run_xt(bytes(1024 * 1024))
            short, long = run.call_args_list
            self.assertEqual(short.args, long.args)
            self.assertEqual(short.kwargs["timeout"], 20)
            self.assertGreater(long.kwargs["timeout"], short.kwargs["timeout"])

    def test_slow_tessellation_reuses_the_same_xt_bytes(self):
        with (patch.object(catalog, "source", return_value=b"original") as source,
              patch.object(preview, "run_xt",
                           side_effect=[subprocess.TimeoutExpired("xt_preview",20), self.wire]) as parse):
            data = preview.scene(self.row)
            self.assertFalse(data["checked"])
            self.assertIn("diagnostic", data)
            self.assertEqual(parse.call_args_list[1].args, (b"original",))
            self.assertTrue(parse.call_args_list[1].kwargs["wire"])
            source.assert_called_once_with(self.row)

    def test_audit_never_reads_an_uncached_block_from_the_network(self):
        with patch.object(catalog, "fetch") as request:
            with self.assertRaises(FileNotFoundError):
                catalog.read_at("parasolid", 0, 20, offline=True)
            request.assert_not_called()

    def test_http_model_and_download_have_identical_provenance(self):
        xt = (catalog.ROOT / "corpus/automate-smoke/351211.x_t").read_bytes()
        row = dict(id=17, name="part", xcrc=zlib.crc32(xt))
        with (ThreadingHTTPServer(("127.0.0.1", 0), serve.Handler) as server,
              patch.object(serve.Handler, "log_message"),
              patch.object(catalog, "item", return_value=row),
              patch.object(catalog, "source", return_value=xt) as source,
              patch.object(preview, "run_xt", return_value=self.wire) as renderer):
            worker = threading.Thread(target=server.serve_forever, daemon=True)
            worker.start()
            url = f"http://127.0.0.1:{server.server_port}"
            try:
                for path in ("/api/xt/17", "/api/model/17?mode=auto"):
                    with urlopen(url+path, timeout=5) as response:
                        view = json.load(response)
                        self.assertEqual(view["kind"], "xt-wire")
                        self.assertEqual(view["xt_crc32"], format(row["xcrc"], "08x"))
                with urlopen(url+"/source/17.x_t", timeout=5) as response:
                    self.assertEqual(response.read(), xt)
                for path, status in (("/api/xt/17?mode=step", 422), ("/source/17.step", 404)):
                    with self.assertRaises(HTTPError) as error:
                        urlopen(url+path, timeout=5)
                    self.assertEqual(error.exception.code, status)
                    error.exception.close()
                renderer.assert_called_once_with(xt)
                self.assertEqual(source.call_count, 2)
                self.assertTrue(all(call.args == (row,) for call in source.call_args_list))
            finally:
                server.shutdown()
                worker.join(timeout=5)

    def test_display_mesh_requires_complete_native_face_coverage(self):
        meta = dict(source_faces=4, meshed_faces=4, unpaired_edges=0, interpolated_faces=1)
        display = self.wire | dict(kind="xt-display", meshed_bodies=1,
                                   positions=[0,0,0,1,0,0,0,1,0,0,0,1],
                                   triangles=[0,1,2,1,0,3,2,1,3,0,2,3])
        preview.validate(display | dict(face_mesh=meta))
        with self.assertRaises(ValueError):
            preview.validate(display)
        for bad in (dict(meshed_faces=3), dict(unpaired_edges=1), dict(interpolated_faces=5)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                preview.validate(display | dict(face_mesh=meta | bad))

    def test_normal_audit_separates_crease_and_interior_adjacency(self):
        mesh = dict(positions=[0,0,0, 1,0,0, 0,1,0, 0,0,1],
                    triangles=[0,1,2, 1,0,3, 2,1,3, 0,2,3], lines=[])
        self.assertEqual(audit.normal_audit(mesh, 0)["interior_flags"], 3)
        counts = audit.normal_audit(mesh | dict(lines=[1,2, 1,3, 2,3]), 0)
        self.assertEqual(counts["interior_flags"], 0)
        self.assertEqual(counts["trim_flags"], 3)
        for bad in (dict(lines=[0,0]), dict(triangles=mesh["triangles"][:-3]),
                    dict(triangles=mesh["triangles"]*2), dict(triangles=[0,1,1])):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                audit.normal_audit(mesh | bad, 0)

    def test_no_other_formats_no_unchecked_mesh(self):
        for bad in ({"kind":"step-mesh"}, {"kind":"xt-mesh", "triangles":[0,1,0]},
                    {"lines":[0,2]}, {"positions":[float("nan"), 0, 0]},
                    {"lines":[]}, {"kind":"xt-mesh","positions":[0,0,0,1,0,0,0,1,0],
                                  "triangles":[0,1,2], "meshed_bodies":1,"bodies":2,"checked":True}):
            with self.subTest(bad=bad), patch.object(preview,"scene",return_value=self.wire|bad):
                with self.assertRaises(ValueError):
                    preview.model(self.row)
        self.assertEqual(list(preview.cached_ids()), [])
        with self.assertRaises(ValueError):
            catalog.source(self.row,"step")


if __name__ == "__main__":
    unittest.main()
