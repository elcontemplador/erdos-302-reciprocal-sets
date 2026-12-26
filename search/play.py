"""Generate witnesses by weighted greedy deletion and reverse insertion."""

import ctypes as C
from pathlib import Path

lib = C.CDLL(str(Path("tmp/greedy.dll").resolve()))
lib.getset.argtypes = [C.c_int, C.c_uint, C.c_uint, C.c_uint, C.c_void_p]
lib.getset.restype = C.c_int


def run(n, method, even, fall):
    b = bytearray(n + 1)
    count = lib.getset(n, method, even, fall, (C.c_ubyte * (n + 1)).from_buffer(b))
    if count < 0 or count != b.count(1):
        raise ValueError((n, count))
    return count, b
