"""Exercise the experimental wrapper through the filesystem on the small A12 file."""
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


def check(binary, directory):
    def call(*args, fail=False):
        result = run([binary,*args], capture_output=True, text=True)
        if fail:
            assert result.returncode == 1 and result.stderr.startswith("archive error "), result
        else:
            assert result.returncode == 0, result

    root = Path(directory)
    source = Path("build/wave/pilot-245-3c8-a12/frontier_latest")
    original = source.read_bytes()
    for mode in ("copy","incoming","ring"):
        packed, restored = root/(mode+".ff"), root/(mode+".xnrf")
        call("pack",mode,source,packed)
        contents = packed.read_bytes()
        call("unpack",packed,restored)
        assert restored.read_bytes() == original
        # Neither path may overwrite even an empty destination.
        existing = root/(mode+".empty")
        existing.touch()
        call("pack",mode,source,existing,fail=True)
        call("unpack",packed,existing,fail=True)
        assert existing.read_bytes() == b""
        call("unpack",packed,restored,fail=True)
        assert restored.read_bytes() == original
        damaged, absent = root/(mode+".bad"), root/(mode+".absent")
        for data in (contents[:-8], contents[:27], b"", contents + b"\0"):
            damaged.write_bytes(data)
            call("unpack",damaged,absent,fail=True)
            assert not absent.exists()
        for pos in (0, 8, len(contents)//2, len(contents)-1):
            data = bytearray(contents)
            data[pos] ^= 1
            damaged.write_bytes(data)
            call("unpack",damaged,absent,fail=True)
            assert not absent.exists()
        damaged.write_bytes(original[:-8])
        call("pack",mode,damaged,absent,fail=True)
        assert not absent.exists()
        assert contents == packed.read_bytes() and original == source.read_bytes()
    print("Verified archive command-line round trips and rejection cases on A12")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without -O. Verification uses assertions.")
    executable = Path(sys.argv[1]).resolve()
    with TemporaryDirectory(dir=executable.parent) as scratch:
        check(executable, scratch)
