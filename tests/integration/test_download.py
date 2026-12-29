"""Download the transcriptome from a local server that cuts every transfer.

Needs curl on the path, or PIPELINE_TEST_USE_CONDA=1.
"""

import gzip
import http.server
import os
import pathlib
import random
import re
import shutil
import subprocess
import sys
import threading

import pytest
import yaml

REPO = pathlib.Path(__file__).resolve().parents[2]
TARGET = "resources/reference/transcriptome.fa.gz"
USE_CONDA = os.environ.get("PIPELINE_TEST_USE_CONDA") == "1"
CONDA_ARGS = []
if USE_CONDA:
    CONDA_ARGS = ["--use-conda", "--conda-prefix",
                  os.environ.get("PIPELINE_TEST_CONDA_PREFIX", str(REPO / ".snakemake/conda"))]

pytestmark = pytest.mark.skipif(not USE_CONDA and shutil.which("curl") is None, reason="curl not found")

CONTENT = gzip.compress(bytes(random.Random(1).choices(b"ACGT", k=400_000)), mtime=0)
PIECE = len(CONTENT) // 3 + 1


@pytest.fixture
def server():
    """Serves CONTENT in pieces: the first two requests break off. Records each Range header."""
    ranges = []

    class Handler(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, *args):
            pass

        def do_GET(self):
            self.close_connection = True
            if self.path != "/tx.fa.gz":
                self.send_error(404)
                return
            asked = self.headers.get("Range")
            ranges.append(asked)
            start = int(re.match(r"bytes=(\d+)-", asked)[1]) if asked else 0
            self.send_response(206 if asked else 200)
            self.send_header("Content-Length", str(len(CONTENT) - start))
            if asked:
                self.send_header("Content-Range", f"bytes {start}-{len(CONTENT) - 1}/{len(CONTENT)}")
            self.end_headers()
            self.wfile.write(CONTENT[start:start + PIECE])

    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{httpd.server_port}", ranges
    httpd.shutdown()
    httpd.server_close()


def download(workdir, url):
    shutil.copytree(REPO / ".test/config", workdir / "config")
    path = workdir / "config/config.yaml"
    config = yaml.safe_load(path.read_text())
    config["reference"]["transcriptome_url"] = url
    path.write_text(yaml.safe_dump(config))
    return subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(REPO / "workflow/Snakefile"),
         "--directory", str(workdir), "--cores", "1", "--retries", "0", *CONDA_ARGS, "--", TARGET],
        capture_output=True, text=True, env={**os.environ, "no_proxy": "127.0.0.1"})


def test_a_broken_download_resumes_where_it_stopped(tmp_path, server):
    address, ranges = server
    done = download(tmp_path, f"{address}/tx.fa.gz")
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    assert (tmp_path / TARGET).read_bytes() == CONTENT
    assert ranges == [None, f"bytes={PIECE}-", f"bytes={2 * PIECE}-"]


def test_a_missing_file_ends_the_download(tmp_path, server):
    address, _ranges = server
    done = download(tmp_path, f"{address}/absent.fa.gz")
    assert done.returncode != 0
    assert not (tmp_path / TARGET).exists()
    assert "404" in (tmp_path / "logs/reference/transcriptome.log").read_text()
