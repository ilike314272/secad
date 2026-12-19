"""Load the compiled engine (libs/pg-mc) and run studies. Calls release the GIL."""
import ctypes
import os
import sys
from pathlib import Path

from . import study_pb2 as pb

ROOT = Path(__file__).resolve().parents[2]
OK, INVALID, CANCELLED, FAILED = range(4)


class EngineError(Exception):
    """The engine rejected or could not finish a study. `code` is INVALID, CANCELLED or FAILED."""

    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def _load():
    name = "pg_mc.dll" if sys.platform == "win32" else "pg_mc.so"
    override = os.environ.get("PG_ENGINE")
    found = [Path(override)] if override else [p / name for p in (ROOT / "build").glob("*/bin") if (p / name).exists()]
    if not found:
        raise FileNotFoundError("engine not built; run: cmake --preset clang && cmake --build --preset clang")
    lib = ctypes.CDLL(str(max(found, key=lambda p: p.stat().st_mtime)))
    out = [ctypes.POINTER(ctypes.c_void_p), ctypes.POINTER(ctypes.c_size_t)]
    lib.pgmc_run.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_int, ctypes.POINTER(ctypes.c_int32), *out]
    lib.pgmc_echo.argtypes = [ctypes.c_char_p, ctypes.c_size_t, *out]
    lib.pgmc_free.argtypes = [ctypes.c_void_p]
    lib.pgmc_free.restype = None
    return lib


_lib = _load()


def _call(function, data, *middle):
    out, size = ctypes.c_void_p(), ctypes.c_size_t()
    code = function(data, len(data), *middle, ctypes.byref(out), ctypes.byref(size))
    try:
        result = ctypes.string_at(out, size.value) if out else b"Not enough memory"
    finally:
        _lib.pgmc_free(out)
    if code != OK:
        raise EngineError(code, result.decode("utf-8", "replace"))
    return result


def run_bytes(study, threads=0, cancel=None):
    """Serialized Study in, serialized Result out. `cancel` is a ctypes.c_int32 that another thread may set to 1."""
    return _call(_lib.pgmc_run, study, threads, ctypes.byref(cancel) if cancel is not None else None)


def run(study, threads=0):
    return pb.Result.FromString(run_bytes(study.SerializeToString(), threads))


def echo(study):
    return _call(_lib.pgmc_echo, study)
