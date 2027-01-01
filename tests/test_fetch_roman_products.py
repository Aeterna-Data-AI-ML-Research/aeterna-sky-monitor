"""The catalog downloader against a fake archive: nothing here touches the network."""
import hashlib
import io
import json
import sys
import tempfile
import unittest
from email.message import Message
from pathlib import Path
from urllib.error import HTTPError

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import fetch_roman_products as fetcher  # noqa: E402
import watch_mast_archive as watch  # noqa: E402

SIGNATURE = "X-Amz-Signature=do-not-print-this"
HOST = "https://bucket.s3.us-east-1.amazonaws.com"
INFO = "https://mast.stsci.edu/search/roman/api/v0.1/get_product_dl_info?product_name="


def headers(**values):
    out = Message()
    for name, value in values.items():
        out[name.replace("_", "-")] = str(value)
    return out


class Reply(io.BytesIO):
    def __init__(self, body, **values):
        super().__init__(body)
        self.headers = headers(**values)


class Archive:
    """Answers like MAST: a redirect to a signed storage link, then the file."""

    def __init__(self, host=HOST):
        self.host, self.files, self.sent, self.fail, self.etag, self.length = host, {}, [], [], {}, {}
        self.digest = {}

    def body(self, product):
        return self.files.setdefault(product, b"PAR1" + product.encode() * 20 + b"PAR1")

    def __call__(self, url, headers_=None, timeout=60):
        if url.startswith(INFO):
            product = url.removeprefix(INFO)
            body = self.body(product)
            digest = self.digest.get(product, {"sha256": hashlib.sha256(body).hexdigest()})
            return Reply(json.dumps(digest).encode())
        if url.startswith(fetcher.RETRIEVE):
            product = url.removeprefix(fetcher.RETRIEVE)
            raise HTTPError(url, 307, "redirect", headers(Location=f"{self.host}/roman/{product}?{SIGNATURE}"), None)
        product = url.split("?")[0].rsplit("/", 1)[-1]
        self.sent.append(product)
        if self.fail:
            code = self.fail.pop(0)
            raise HTTPError(url, code, "failed", headers(), None)
        body = self.body(product)
        return Reply(body, Content_Length=self.length.get(product, len(body)),
                     ETag=self.etag.get(product, f'"{hashlib.md5(body, usedforsecurity=False).hexdigest()}"'))


class FetcherTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.out = self.root / "data"
        real = ROOT / "configs/datasets/1098-f129-wfi09-b.json"
        self.dataset = real
        self.names = [row["obs_id"] + "_cat.parquet" for row in watch.load_dataset(real)["exposures"]]
        self.archive = Archive()

    def fetch(self, pick=3, limit=fetcher.MIB, **options):
        return fetcher.fetch(self.dataset, "cat", pick, limit, self.out, self.archive, sleep=lambda _s: None, **options)

    def folder(self):
        return self.out / "1098-f129-wfi09-b/cat"

    def test_files_are_checked_listed_and_not_fetched_twice(self):
        done = self.fetch()
        manifest = json.loads((self.folder() / "manifest.json").read_text())
        self.assertEqual((done["products"], done["fetched"], len(manifest["files"])), (3, 3, 3))
        self.assertIn(self.names[0], manifest["files"])
        self.assertIn(self.names[-1], manifest["files"])
        for name, row in manifest["files"].items():
            self.assertEqual(hashlib.sha256((self.folder() / name).read_bytes()).hexdigest(), row["sha256"])
        self.assertEqual(self.fetch()["fetched"], 0)
        self.assertEqual(len(self.archive.sent), 3)
        self.archive.digest[self.names[0]] = {"sha256": "0" * 64}
        with self.assertRaises(fetcher.FetchError):
            self.fetch()

    def test_a_damaged_file_is_fetched_again(self):
        self.fetch()
        (self.folder() / self.names[0]).write_bytes(b"PAR1 damaged PAR1")
        self.assertEqual(self.fetch()["fetched"], 1)
        self.assertEqual((self.folder() / self.names[0]).read_bytes(), self.archive.body(self.names[0]))

    def test_the_signature_is_never_stored_or_shown(self):
        self.fetch()
        self.assertNotIn("Signature", (self.folder() / "manifest.json").read_text())
        self.archive.fail = [403] * 50
        with self.assertRaises(fetcher.FetchError) as caught:
            self.fetch(pick=5)
        self.assertNotIn("Signature", str(caught.exception))
        self.assertIn("HTTP 403", str(caught.exception))

    def test_a_short_outage_is_retried(self):
        self.archive.fail = [503, 503]
        self.assertEqual(self.fetch(pick=1)["fetched"], 1)
        self.assertEqual(len(self.archive.sent), 3)

    def test_the_byte_limit_stops_the_run_and_keeps_what_arrived(self):
        size = len(self.archive.body(self.names[0]))
        with self.assertRaisesRegex(fetcher.FetchError, "would pass the limit"):
            self.fetch(pick=6, limit=2 * size + 10)
        manifest = json.loads((self.folder() / "manifest.json").read_text())
        self.assertEqual(len(manifest["files"]), 2)
        self.assertEqual(sorted(p.name for p in self.folder().glob("*.parquet")), sorted(manifest["files"]))
        self.assertEqual(list(self.folder().glob("*.part")), [])

    def test_wrong_content_is_refused(self):
        name = self.names[0]
        for change in (lambda: self.archive.files.update({name: b"<html>error</html>"}),
                       lambda: self.archive.digest.update({name: {"sha256": "0" * 64}}),
                       lambda: self.archive.digest.update({name: {}}),
                       lambda: self.archive.length.update({name: fetcher.FILE_CAP + 1}),
                       lambda: self.archive.length.update({name: 10 ** 4})):
            self.archive = Archive()
            change()
            with self.assertRaises(fetcher.FetchError):
                self.fetch(pick=1)
            self.assertFalse((self.folder() / name).exists())

    def test_a_link_to_another_host_is_refused(self):
        for host in ("https://example.org", "http://bucket.s3.amazonaws.com", "https://amazonaws.com.example.org"):
            self.archive = Archive(host)
            with self.assertRaisesRegex(fetcher.FetchError, "unexpected storage link"):
                self.fetch(pick=1)
            self.assertEqual(self.archive.sent, [])

    def test_picks_are_spread_over_the_list(self):
        self.assertEqual(fetcher.spread(list(range(10)), 4), [0, 3, 6, 9])
        self.assertEqual(fetcher.spread([1, 2], 5), [1, 2])
        self.assertEqual(fetcher.spread([1, 2], 1), [1])

    def test_an_etag_is_not_accepted_as_the_archive_digest(self):
        name = self.names[0]
        body = self.archive.body(name)
        self.archive.etag[name] = '"' + hashlib.md5(body, usedforsecurity=False).hexdigest() + '"'
        self.archive.digest[name] = {}
        with self.assertRaisesRegex(fetcher.FetchError, "no SHA-256 or MD5"):
            self.fetch(pick=1)
        self.assertFalse((self.folder() / name).exists())


if __name__ == "__main__":
    unittest.main()
