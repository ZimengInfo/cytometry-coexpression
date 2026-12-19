"""Compile a separately obtained, pinned schema for local gate replay."""
import argparse
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

# From the historical replay lock. No schema or descriptor is bundled.
SCHEMA = "cf8404adbdaff272d48faacbb29cf87e7b71070183d3ec17f1e00f2dff255726"
DESCRIPTOR = "643fc45a0d06fdee1435216fce277158a2c419a25f6c2618b10a1369ef308a8f"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--schema", required=True, type=Path, help="External GatingSet.proto file")
    parser.add_argument("--out", required=True, type=Path, help="New local gs_descriptor.bin path")
    args = parser.parse_args()
    raw = args.schema.read_bytes()
    if sha256(raw).hexdigest() != SCHEMA:
        parser.error("Schema mismatch. Check the upstream revision and preserve the original bytes.")
    if args.out.exists() or args.out.is_symlink() or not args.out.parent.is_dir():
        parser.error("Use a new file path in an existing private directory.")
    if version("grpcio-tools") != "1.75.1":
        parser.error("Run in the separate environment with grpcio-tools==1.75.1.")
    with TemporaryDirectory() as folder:
        root = Path(folder)
        (root / "GatingSet.proto").write_bytes(raw)
        subprocess.run([sys.executable, "-I", "-B", "-m", "grpc_tools.protoc", "-I.",
                        "--descriptor_set_out=gs_descriptor.bin", "GatingSet.proto"],
                       cwd=root, check=True)
        binary = (root / "gs_descriptor.bin").read_bytes()
    if sha256(binary).hexdigest() != DESCRIPTOR:
        parser.error("Descriptor mismatch. No file written.")
    with args.out.open("xb") as target:
        target.write(binary)
    print(f"Verified descriptor SHA-256 {DESCRIPTOR}")


if __name__ == "__main__":
    main()
