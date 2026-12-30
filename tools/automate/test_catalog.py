"""Offline regression tests for file matching, cache integrity and source selection."""
import csv
import io
import sqlite3
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from automate import catalog


class CatalogueFixture(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name)
        for key, value in (("CACHE", self.path), ("DATABASE", self.path/"test.db"),
                           ("COUNTS", {"parasolid": 13, "step": 12})):
            p = patch.object(catalog, key, value)
            p.start()
            self.addCleanup(p.stop)
        db = sqlite3.connect(catalog.DATABASE)
        db.execute("create table parts(id integer primary key,name text,xsize int,ssize int,soff int)")
        for i in range(1, 14):
            db.execute("insert into parts values (?,?,?,?,?)", (i, f"test_{i}", 20, 40,
                       20 if i < 13 else None))
        db.commit()
        db.close()


class CatalogueTest(CatalogueFixture):
    def test_large_gallery_checks_crc_and_keeps_search_in_group(self):
        path = catalog.ROOT / "corpus" / "automate-smoke" / "large-14.csv"
        with path.open(encoding="ascii", newline="") as src:
            parts = [(int(r["id"]), int(r["crc32"], 16)) for r in csv.DictReader(src)]
        db = sqlite3.connect(catalog.DATABASE)
        self.addCleanup(db.close)
        db.execute("alter table parts add column xcrc integer")
        db.executemany("insert into parts (id,xcrc) values (?,?)", parts)
        db.commit()
        with patch.object(catalog, "COUNTS", {"parasolid": 451967}):
            first = catalog.query(1, group="large14")
            second = catalog.query(2, group="large14")
            self.assertEqual((first["total"], first["pages"]), (14, 2))
            self.assertEqual([r["id"] for r in first["items"] + second["items"]],
                             sorted(i for i, _ in parts))
            self.assertEqual(catalog.query(1, "#220398", "large14")["total"], 1)
            self.assertEqual(catalog.query(1, "#2", "large14")["total"], 0)
        db.execute("update parts set xcrc=0 where id=409577")
        db.commit()
        with self.assertRaises(ValueError):
            catalog.query(1, group="large14")

    def test_index(self):
        self.assertEqual(catalog.query(1)["total"], 13)
        self.assertEqual(catalog.query(2)["items"][0]["id"], 13)
        self.assertEqual(catalog.query(1, "TEST_13.x_t")["total"], 1)
        self.assertEqual(catalog.query(1, "#000013")["total"], 1)
        self.assertEqual(catalog.query(1, group="unpaired")["total"], 1)
        self.assertEqual(catalog.query(1, "#"+"9"*128)["total"], 0)
        self.assertEqual(catalog.query(1, "%")["total"], 0)

    def test_block_read_and_crc(self):
        stream = io.BytesIO()
        original = b"XT sample" * 20
        with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_DEFLATED) as archive:
            archive.writestr("parasolid/mypart.x_t", original)
            info = archive.infolist()[0]
        raw = stream.getvalue()
        row = dict(name="mypart", xoff=0, xlen=info.compress_size,
                   xsize=info.file_size, xcrc=info.CRC)
        with (patch.object(catalog, "BLOCK", 32),
              patch.object(catalog, "SIZES", {"parasolid": len(raw)}),
              patch.object(catalog, "fetch", side_effect=lambda _, a, b: raw[a:b]) as fetch):
            self.assertEqual(catalog.source(row,"parasolid"), original)
            self.assertGreater(fetch.call_count, 1)
            fetch.reset_mock()
            self.assertEqual(catalog.source(row, "parasolid"), original)
            fetch.assert_not_called()
            for changes in ({"name":"poison"}, {"xcrc":0}, {"xsize":1},
                            {"xlen":info.compress_size+1}):
                with self.assertRaises(ValueError):
                    catalog.source(row | changes, "parasolid")

if __name__ == "__main__":
    unittest.main()
