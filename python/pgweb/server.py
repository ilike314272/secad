"""Web server for the grid editor. Standard library only, apart from the protobuf runtime.

    python python/pgweb/server.py                     # http://127.0.0.1:8080
    python python/pgweb/server.py --workers 4 --port 9000

HTTP/1.1 is parsed here, on top of asyncio protocols. Files are served from memory as ready-made responses.
Calculations run in the compiled engine, which releases the GIL, so the server keeps answering meanwhile.

    GET    /                       the editor and its files
    POST   /api/run                Study  -> Result
    POST   /api/fit                FitRequest -> FitResult
    GET    /api/studies            -> StudyList
    GET    /api/studies/<name>     -> Study
    PUT    /api/studies/<name>     Study ->
    DELETE /api/studies/<name>
    GET    /healthz

API bodies are protobuf (proto/study.proto); errors are plain text. There are no user accounts: keep it on
127.0.0.1, or put it behind a proxy that authenticates people.
"""
import argparse
import asyncio
import ctypes
import gzip
import hashlib
import logging
import multiprocessing
import multiprocessing.connection
import os
import re
import signal
import socket
import sys
import tempfile
import threading
import time
import urllib.parse
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from email.utils import formatdate
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from google.protobuf.message import DecodeError  # noqa: E402

from pgweb import engine, fitting, study_pb2 as pb  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
log = logging.getLogger("pgweb")

MAX_HEAD, MAX_BODY = 16 << 10, 8 << 20
IDLE_SECONDS = 60       # between requests
RECEIVE_SECONDS = 20    # for one whole request
MAX_QUEUED_RUNS = 8
PROTOBUF = "application/x-protobuf"
TYPES = {".html": "text/html; charset=utf-8", ".js": "text/javascript; charset=utf-8", ".css": "text/css; charset=utf-8", ".svg": "image/svg+xml", ".pgstudy": PROTOBUF}
REASONS = {200: "OK", 204: "No Content", 304: "Not Modified", 400: "Bad Request", 403: "Forbidden", 404: "Not Found", 405: "Method Not Allowed", 408: "Request Timeout",
           413: "Content Too Large", 415: "Unsupported Media Type", 421: "Misdirected Request", 422: "Unprocessable Content", 431: "Request Header Fields Too Large",
           500: "Internal Server Error", 501: "Not Implemented", 503: "Service Unavailable", 505: "HTTP Version Not Supported"}
SECURITY = ("Content-Security-Policy: default-src 'self'; img-src 'self' data: blob:; object-src 'none'; base-uri 'none'; form-action 'none'; frame-ancestors 'none'\r\n"
            "X-Content-Type-Options: nosniff\r\nReferrer-Policy: no-referrer\r\nCross-Origin-Resource-Policy: same-origin\r\n")
STUDY_NAME = re.compile(r"\w[\w .()-]{0,78}[\w)]|\w")
RESERVED = re.compile(r"(con|prn|aux|nul|com\d|lpt\d)(\..*)?", re.IGNORECASE)  # Windows device names
TOKEN = re.compile(rb"[!#$%&'*+.^_`|~0-9A-Za-z-]+")


class HttpError(Exception):
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def response(status, body=b"", content_type=None, extra="", close=False, head_only=False):
    head = f"HTTP/1.1 {status} {REASONS[status]}\r\n{SECURITY}{extra}"
    if status not in (204, 304):
        head += f"Content-Length: {len(body)}\r\n"
    if content_type:
        head += f"Content-Type: {content_type}\r\n"
    if close:
        head += "Connection: close\r\n"
    return head.encode("latin-1") + b"\r\n" + (b"" if head_only else body)


class Files:
    """Every file of the editor, read once and kept as complete responses."""

    def __init__(self, root, reload=False):
        self.root, self.reload, self.entries = root, reload, {}
        self.load()

    def load(self):
        self.entries = {}
        for path in sorted(self.root.rglob("*")):
            if path.is_file() and path.suffix in TYPES:
                name = "/" + path.relative_to(self.root).as_posix()
                self.entries[name] = self.entry(path.read_bytes(), TYPES[path.suffix])
        if "/index.html" in self.entries:
            self.entries["/"] = self.entries["/index.html"]

    @staticmethod
    def entry(body, content_type):
        tag = f'"{hashlib.sha256(body).hexdigest()[:20]}"'
        extra = f"ETag: {tag}\r\nCache-Control: no-cache\r\nVary: Accept-Encoding\r\n"
        packed = gzip.compress(body, 9, mtime=0)
        out = {"tag": tag, "not_modified": response(304, extra=extra)}
        for name, data, more in (("plain", body, ""), ("gzip", packed, "Content-Encoding: gzip\r\n")):
            out[name] = response(200, data, content_type, extra + more)
            out["head_" + name] = response(200, data, content_type, extra + more, head_only=True)
        return out

    def find(self, path, headers, head_only):
        if self.reload:
            self.load()
        entry = self.entries.get(path)
        if entry is None:
            raise HttpError(404, "Not found")
        if entry["tag"] in [t.strip().removeprefix("W/") for t in headers.get("if-none-match", "").split(",")]:
            return entry["not_modified"]
        kind = "plain"
        for item in headers.get("accept-encoding", "").split(","):
            coding, _, weight = item.strip().partition(";")
            if coding == "gzip" and weight.replace(" ", "") not in ("q=0", "q=0.0"):
                kind = "gzip"
        return entry["head_" + kind if head_only else kind]


class Store:
    """Saved studies, one protobuf file each."""

    def __init__(self, root):
        self.root = root

    def path(self, name):
        if not STUDY_NAME.fullmatch(name) or RESERVED.fullmatch(name):
            raise HttpError(400, "Study names use letters, digits, spaces and . ( ) _ - and are at most 80 characters long")
        return self.root / f"{name}.pgstudy"

    def list(self):
        out = pb.StudyList()
        for path in sorted(self.root.glob("*.pgstudy")):
            try:
                info = path.stat()
            except FileNotFoundError:
                continue
            out.studies.add(name=path.stem, bytes=info.st_size, modified=info.st_mtime)
        return out.SerializeToString()

    def read(self, name):
        try:
            return self.path(name).read_bytes()
        except FileNotFoundError:
            raise HttpError(404, f"There is no study named {name}") from None

    def write(self, name, body):
        path = self.path(name)
        try:
            pb.Study.FromString(body)
        except DecodeError:
            raise HttpError(400, "The body is not a study") from None
        self.root.mkdir(parents=True, exist_ok=True)
        handle, temporary = tempfile.mkstemp(dir=self.root, suffix=".tmp")
        try:
            with os.fdopen(handle, "wb") as f:
                f.write(body)
                f.flush()
                os.fsync(f.fileno())
            os.replace(temporary, path)  # readers see the old or the new study, never half of one
        except BaseException:
            Path(temporary).unlink(missing_ok=True)
            raise

    def delete(self, name):
        try:
            self.path(name).unlink()
        except FileNotFoundError:
            raise HttpError(404, f"There is no study named {name}") from None


class App:
    def __init__(self, options):
        self.files = Files(Path(options.web), options.dev)
        self.store = Store(Path(options.studies))
        self.hosts = {"localhost", "127.0.0.1", "[::1]", *(h.lower() for h in options.allow_host)}
        self.threads = options.engine_threads
        self.dev = options.dev
        self.max_connections = options.max_connections
        self.connections = set()
        self.hot = {}                                     # exact request bytes -> response, for static files
        self.runs = 0
        self.compute = ThreadPoolExecutor(1, "engine")    # one study at a time; each uses many threads
        self.disk = ThreadPoolExecutor(4, "disk")

    async def api(self, method, path, body, cancel):
        """Return a complete response for an /api/ request."""
        loop = asyncio.get_running_loop()
        if path == "/api/run":
            if method != "POST":
                raise HttpError(405, "Use POST")
            if self.runs >= MAX_QUEUED_RUNS:
                raise HttpError(503, "Too many calculations are waiting. Try again soon.")
            self.runs += 1
            try:
                return response(200, await loop.run_in_executor(self.compute, engine.run_bytes, body, self.threads, cancel), PROTOBUF, "Cache-Control: no-store\r\n")
            except engine.EngineError as e:
                raise HttpError({engine.INVALID: 422, engine.CANCELLED: 503}.get(e.code, 500), str(e)) from None
            finally:
                self.runs -= 1
        if path == "/api/fit":
            if method != "POST":
                raise HttpError(405, "Use POST")
            if self.runs >= MAX_QUEUED_RUNS:
                raise HttpError(503, "Too many calculations are waiting. Try again soon.")
            self.runs += 1
            try:
                return response(200, await loop.run_in_executor(self.compute, fitting.run_bytes, body), PROTOBUF, "Cache-Control: no-store\r\n")
            except DecodeError:
                raise HttpError(400, "The body is not a fit request") from None
            except ValueError as e:
                raise HttpError(422, str(e)[:1].upper() + str(e)[1:]) from None
            finally:
                self.runs -= 1
        if path == "/api/studies" and method in ("GET", "HEAD"):
            data = await loop.run_in_executor(self.disk, self.store.list)
            return response(200, data, PROTOBUF, "Cache-Control: no-store\r\n", head_only=method == "HEAD")
        if path.startswith("/api/studies/"):
            name = path[len("/api/studies/"):]
            if method in ("GET", "HEAD"):
                data = await loop.run_in_executor(self.disk, self.store.read, name)
                return response(200, data, PROTOBUF, "Cache-Control: no-store\r\n", head_only=method == "HEAD")
            if method == "PUT":
                await loop.run_in_executor(self.disk, self.store.write, name, body)
                return response(204)
            if method == "DELETE":
                await loop.run_in_executor(self.disk, self.store.delete, name)
                return response(204)
            raise HttpError(405, "Use GET, PUT or DELETE")
        raise HttpError(404, "Not found")

    async def sweep(self):
        """Close connections that are idle, or too slow to send a request."""
        while True:
            await asyncio.sleep(2)
            now = time.monotonic()
            for c in list(self.connections):
                if not c.task and now > c.deadline:
                    c.expire()


class Connection(asyncio.Protocol):
    def __init__(self, app):
        self.app = app
        self.buffer = bytearray()
        self.transport = self.task = self.cancel = None
        self.need = 0          # total bytes of the request being received, once known
        self.writable = True
        self.closing = False
        self.deadline = time.monotonic() + RECEIVE_SECONDS

    def connection_made(self, transport):
        self.transport = transport
        if len(self.app.connections) >= self.app.max_connections:
            transport.write(response(503, b"Too many connections", "text/plain; charset=utf-8", close=True))
            transport.close()
            return
        self.app.connections.add(self)

    def connection_lost(self, exc):
        self.app.connections.discard(self)
        self.closing = True
        if self.cancel is not None:
            self.cancel.value = 1  # nobody is waiting for the answer any more

    def pause_writing(self):
        self.writable = False

    def resume_writing(self):
        self.writable = True
        self.process()

    def expire(self):
        if self.buffer:
            self.fail(HttpError(408, "The request took too long to arrive"))
        else:
            self.closing = True
            self.transport.close()
        if not self.writable:
            self.transport.abort()  # the peer is not reading

    def data_received(self, data):
        if not self.buffer and not self.task and self.writable and not self.closing:
            ready = self.app.hot.get(data)  # a repeated request for a file: one lookup, one write
            if ready is not None:
                self.deadline = time.monotonic() + IDLE_SECONDS
                self.transport.write(ready)
                return
        if not self.buffer:
            self.deadline = time.monotonic() + RECEIVE_SECONDS
        self.buffer += data
        if self.task or not self.writable:
            if len(self.buffer) > MAX_HEAD + MAX_BODY:
                self.transport.pause_reading()
            return
        self.process()

    def process(self):
        """Answer every complete request in the buffer, in order, until one needs to wait."""
        try:
            while self.buffer and not self.task and self.writable and not self.closing:
                if len(self.buffer) < self.need:
                    return
                end = self.buffer.find(b"\r\n\r\n", 0, MAX_HEAD + 4)
                if end < 0:
                    if len(self.buffer) > MAX_HEAD:
                        raise HttpError(431, "The request headers are too large")
                    return
                head = bytes(self.buffer[:end + 4])
                method, target, headers, length = self.parse(head)
                if headers.get("expect", "").lower() == "100-continue" and len(self.buffer) == end + 4 and length and not self.need:
                    self.transport.write(b"HTTP/1.1 100 Continue\r\n\r\n")
                self.need = end + 4 + length
                if len(self.buffer) < self.need:
                    return
                body = bytes(self.buffer[end + 4:self.need])
                del self.buffer[:self.need]
                self.need = 0
                self.deadline = time.monotonic() + (RECEIVE_SECONDS if self.buffer else IDLE_SECONDS)
                self.handle(head, method, target, headers, body)
        except HttpError as e:
            self.fail(e)

    @staticmethod
    def parse(head):
        """Strict: anything two servers could read differently is refused."""
        lines = head[:-4].split(b"\r\n")
        parts = lines[0].split(b" ")
        if len(parts) != 3 or not TOKEN.fullmatch(parts[0]):
            raise HttpError(400, "Malformed request line")
        if parts[2] != b"HTTP/1.1":
            raise HttpError(505, "Only HTTP/1.1 is supported")
        if not parts[1].startswith(b"/") or not parts[1].isascii():
            raise HttpError(400, "Malformed request target")
        headers = {}
        for line in lines[1:]:
            name, colon, value = line.partition(b":")
            if not colon or not TOKEN.fullmatch(name) or b"\n" in value or b"\r" in value or b"\0" in value:
                raise HttpError(400, "Malformed header")
            key, text = name.decode("ascii").lower(), value.strip(b" \t").decode("latin-1")
            if key in headers:
                if key in ("host", "content-length", "transfer-encoding", "content-type", "origin"):
                    raise HttpError(400, f"Repeated {key} header")
                text = f"{headers[key]}, {text}"
            headers[key] = text
        if "transfer-encoding" in headers:
            raise HttpError(501, "Send a Content-Length")
        digits = headers.get("content-length", "0")
        if not (digits.isascii() and digits.isdigit() and len(digits) < 16):
            raise HttpError(400, "Malformed Content-Length")
        if int(digits) > MAX_BODY:
            raise HttpError(413, f"The limit is {MAX_BODY >> 20} MB")
        return parts[0].decode("ascii"), parts[1].decode("ascii"), headers, int(digits)

    def handle(self, head, method, target, headers, body):
        host = headers.get("host", "").lower()
        if re.sub(r":\d+$", "", host) not in self.app.hosts:
            # Stops a hostile web page from reaching this server under its own name (DNS rebinding).
            raise HttpError(421, "Unknown host name. Start the server with --allow-host to accept it.")
        close = "close" in headers.get("connection", "").lower()
        try:
            path = urllib.parse.unquote(target.partition("?")[0], errors="strict")
        except UnicodeDecodeError:
            raise HttpError(400, "Malformed request target") from None
        if path.startswith("/api/"):
            if method not in ("GET", "HEAD"):
                origin = headers.get("origin")
                if origin is not None and urllib.parse.urlsplit(origin).netloc.lower() != host:
                    raise HttpError(403, "Requests from other sites are refused")
                if method != "DELETE" and headers.get("content-type", "").partition(";")[0].strip().lower() != PROTOBUF:
                    raise HttpError(415, f"Send {PROTOBUF}")
            self.cancel = ctypes.c_int32(0)
            self.task = asyncio.get_running_loop().create_task(self.answer(method, path, body, close))
            return
        if method not in ("GET", "HEAD"):
            raise HttpError(405, "Use GET")
        if path == "/healthz":
            ready = response(200, b"ok", "text/plain; charset=utf-8", head_only=method == "HEAD")
        else:
            ready = self.app.files.find(path, headers, method == "HEAD")
        self.transport.write(ready)
        if close:
            self.finish()
        elif not self.app.dev and not body and len(head) <= 2048:
            if len(self.app.hot) >= 1024:
                self.app.hot.clear()
            self.app.hot[head] = ready

    async def answer(self, method, path, body, close):
        try:
            out = await self.app.api(method, path, body, self.cancel)
        except HttpError as e:
            out = response(e.status, str(e).encode(), "text/plain; charset=utf-8", head_only=method == "HEAD")
        except Exception:
            log.exception("%s %s failed", method, path)
            out = response(500, b"The server had an internal error", "text/plain; charset=utf-8", head_only=method == "HEAD")
        self.task = self.cancel = None
        if self.closing:
            return
        self.deadline = time.monotonic() + IDLE_SECONDS
        self.transport.write(out)
        if close:
            return self.finish()
        self.transport.resume_reading()
        self.process()

    def fail(self, error):
        """Answer a request that cannot be trusted to have ended where it says, then close."""
        if not self.closing:
            self.transport.write(response(error.status, str(error).encode(), "text/plain; charset=utf-8", close=True))
            self.finish()

    def finish(self):
        self.closing = True
        self.buffer.clear()
        self.transport.close()


def listener(host, port, reuse_port):
    family = socket.AF_INET6 if ":" in host else socket.AF_INET
    s = socket.socket(family, socket.SOCK_STREAM)
    try:
        if sys.platform == "win32":
            s.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        else:
            s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            if reuse_port:
                s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEPORT, 1)
        s.bind((host, port))
        s.listen(1024)
    except BaseException:
        s.close()
        raise
    s.setblocking(False)
    return s


async def serve(options, sock, ready=None, stop=None):
    """Run until `stop` (an asyncio.Event) is set. `ready` is called with the port."""
    loop = asyncio.get_running_loop()
    app = App(options)
    server = await loop.create_server(lambda: Connection(app), sock=sock)
    sweeper = loop.create_task(app.sweep())
    stop = stop or asyncio.Event()
    if sys.platform != "win32" and threading.current_thread() is threading.main_thread():
        for s in (signal.SIGINT, signal.SIGTERM):
            loop.add_signal_handler(s, stop.set)
    if ready:
        ready(sock.getsockname()[1])
    try:
        await stop.wait()
    finally:
        sweeper.cancel()
        server.close()
        for c in list(app.connections):
            if c.cancel is not None:
                c.cancel.value = 1
            c.transport.close()
        app.compute.shutdown(wait=False, cancel_futures=True)
        app.disk.shutdown()


def worker(options, sock):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    parent = multiprocessing.parent_process()
    if parent:  # do not outlive the main process, however it ends
        threading.Thread(target=lambda: (parent.join(), os._exit(1)), daemon=True).start()
    sock = sock or listener(options.host, options.port, True)
    # Windows can tie a shared listening socket to only one completion port, so several workers use select().
    shared = sys.platform == "win32" and options.workers > 1
    if shared:
        options.max_connections = min(options.max_connections, 450)  # select() is limited to 512 sockets
    try:
        asyncio.run(serve(options, sock), loop_factory=asyncio.SelectorEventLoop if shared else None)
    except KeyboardInterrupt:
        pass


def parse_options(argv=None):
    cores = os.cpu_count() or 1
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0], formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--host", default="127.0.0.1", help="address to listen on")
    p.add_argument("--port", type=int, default=8080)
    p.add_argument("--workers", type=int, default=1, help="server processes")
    p.add_argument("--engine-threads", type=int, default=0, help="threads per calculation; 0 = cores divided by workers")
    p.add_argument("--max-connections", type=int, default=2000, help="per worker")
    p.add_argument("--allow-host", action="append", default=[], metavar="NAME", help="host name browsers use to reach this server; localhost always works")
    p.add_argument("--studies", default=str(ROOT / "data/studies"), help="folder for saved studies")
    p.add_argument("--web", default=str(ROOT / "apps/web"), help="folder with the editor")
    p.add_argument("--dev", action="store_true", help="read the editor's files again on every request")
    o = p.parse_args(argv)
    if o.workers < 1:
        p.error("--workers must be at least 1")
    o.engine_threads = o.engine_threads or max(1, cores // o.workers)
    return o


def main():
    options = parse_options()
    try:
        sock = listener(options.host, options.port, options.workers > 1 and sys.platform != "win32")
    except OSError as e:
        sys.exit(f"Cannot listen on {options.host}:{options.port}: {e.strerror}. Choose another --port.")
    if options.host not in ("127.0.0.1", "::1", "localhost"):
        print("Warning: there is no sign-in. Anyone who can reach this address can run and change studies.", file=sys.stderr)
    print(f"Grid editor: http://{options.host}:{options.port}  (Ctrl+C to stop)", flush=True)
    if options.workers == 1:
        return worker(options, sock)
    context = multiprocessing.get_context("spawn")
    if sys.platform != "win32":
        sock.close()  # each worker listens for itself and the kernel spreads connections between them
        sock = None
    pool = [context.Process(target=worker, args=(options, sock), daemon=True) for _ in range(options.workers)]
    for p in pool:
        p.start()
    try:
        multiprocessing.connection.wait([p.sentinel for p in pool])
        print("A worker stopped; shutting down.", file=sys.stderr)
    except KeyboardInterrupt:
        pass
    for p in pool:
        p.terminate()
    for p in pool:
        p.join()


if __name__ == "__main__":
    main()
