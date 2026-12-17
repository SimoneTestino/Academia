"""Optional small read-ahead buffer on one persistent HTTPS connection per ICON object.

Files are stored through the same range decoder and verified by panel.py.
"""

import argparse
import http.client
import shutil
import threading
import time
from datetime import timedelta
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
from urllib.parse import urlparse

from panel import calendar, install, require, tile, where


class Connection:
    def __init__(self, url):
        u = urlparse(url)
        require(
            u.scheme == "https" and u.hostname == "openmeteo.s3.amazonaws.com",
            "Unexpected origin",
        )
        self.path = u.path
        self.c = http.client.HTTPSConnection(u.hostname, timeout=25)
        self.c.request("HEAD", self.path)
        r = self.c.getresponse()
        r.read()
        require(r.status == 200, "HEAD " + str(r.status))
        self.length = int(r.getheader("Content-Length"))
        self.etag = r.getheader("ETag")
        require(
            bool(self.etag) and r.getheader("Accept-Ranges") == "bytes",
            "No range or object identity",
        )
        self.r = SimpleNamespace(size=self.length, etag=self.etag)
        self.pos = -1
        self.buf = b""
        self.lock = threading.Lock()

    def size(self, path):
        return self.length

    def cat_file(self, path, start=None, end=None):
        with self.lock:
            a = start or 0
            b = end or self.length
            require(0 <= a <= b <= self.length, "Read outside the object")
            if self.pos <= a and b <= self.pos + len(self.buf):
                return self.buf[a - self.pos : b - self.pos]
            z = min(self.length, max(b, a + 1048576))
            self.c.request(
                "GET",
                self.path,
                headers={"Range": f"bytes={a}-{z - 1}", "If-Match": self.etag},
            )
            r = self.c.getresponse()
            require(
                r.status == 206 and r.getheader("ETag") == self.etag,
                "Range identity mismatch",
            )
            require(
                r.getheader("Content-Range") == f"bytes {a}-{z - 1}/{self.length}",
                "Unexpected extent",
            )
            buf = r.read()
            require(len(buf) == z - a, "Truncated response")
            self.pos, self.buf = a, buf
            return buf[: b - a]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("--months", nargs="+", type=int, default=[12, 8, 5, 2])
    args = p.parse_args()
    install(args.project)
    import get_icon as g

    jobs = {
        g.index(t + timedelta(hours=h))
        for t in calendar()
        for h in (0, 1)
        if t.month in args.months
    }
    with patch.object(g, "Range", Connection):
        for num in sorted(jobs, reverse=True):
            for k in g.UPPER + g.LOWER:
                if (where(args.cache, k, num) / f"{k}-{num}.npz").is_file():
                    continue
                require(
                    shutil.disk_usage(args.cache).free > 1700 * 1024**2,
                    "Insufficient space",
                )
                for i in range(4):
                    clients = []

                    def connect(url):
                        clients.append(Connection(url))
                        return clients[-1]

                    try:
                        with patch.object(g, "Range", connect):
                            tile(args.cache, k, num, True)
                        break
                    except Exception as e:
                        if i == 3:
                            raise
                        print(str(e), flush=True)
                        time.sleep(2**i)
                    finally:
                        for client in clients:
                            client.c.close()
