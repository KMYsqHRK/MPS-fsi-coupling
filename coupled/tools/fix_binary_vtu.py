"""Repair binary (appended raw) VTU files written by MPS-Basic on Windows before the text-mode fix.

MPS-Basic opened the binary VTU file in text mode, so on Windows every 0x0A byte was written as
0x0D 0x0A. That shifts the appended-data offsets and ParaView cannot read the file.
The conversion is exactly reversed by replacing every CR LF of the file with LF.

Files are checked first (the byte count of the appended data must match the declared block sizes),
so already-correct files are left untouched.

usage:
  python fix_binary_vtu.py result/elastic_gate/fluid/vtu        # a directory (all *.vtu) or files
"""

import pathlib
import re
import struct
import sys


def appended_ok(data):
    """True if the appended raw data matches the block headers (UInt64 or UInt32 sizes)."""
    head_end = data.find(b"<AppendedData")
    if head_end < 0:
        return True  # ASCII VTU: nothing to repair
    header = data[:head_end].decode("utf-8", "replace")
    size_fmt, size_len = ("<Q", 8) if 'header_type="UInt64"' in header else ("<I", 4)
    offsets = sorted(int(o) for o in re.findall(r'offset="(\d+)"', header))
    start = data.find(b"_", head_end) + 1
    end = data.rfind(b"</AppendedData>")
    raw = data[start:end]
    pos = 0
    for o in offsets:
        if o != pos or pos + size_len > len(raw):
            return False
        (n,) = struct.unpack(size_fmt, raw[pos:pos + size_len])
        pos += size_len + n
    # after the last block only the line break written by the exporter may follow
    return raw[pos:].strip(b"\r\n") == b""


def main(paths):
    files = []
    for p in map(pathlib.Path, paths):
        files += sorted(p.glob("*.vtu")) if p.is_dir() else [p]
    fixed = ok = failed = 0
    for f in files:
        data = f.read_bytes()
        if appended_ok(data):
            ok += 1
            continue
        repaired = data.replace(b"\r\n", b"\n")
        if appended_ok(repaired):
            f.write_bytes(repaired)
            fixed += 1
        else:
            failed += 1
            print("cannot repair:", f)
    print("repaired %d, already valid %d, failed %d" % (fixed, ok, failed))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    main(sys.argv[1:])
