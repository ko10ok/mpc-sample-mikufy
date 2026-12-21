#!/usr/bin/env python3
"""Run the unmodified Linux SDK host in an existing WSL Ubuntu.

The SDK's Windows build uses POSIX getline and cannot compile with this bundled Zig compiler.
This keeps the test harness in the project's build folder; no system files are changed.
"""
from pathlib import Path
import os
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parents[3]
    proj = Path(__file__).resolve().parents[1]
    build = proj / "build" / "tool-tmp"
    build.mkdir(parents=True, exist_ok=True)
    plugin = build / "stage" / "VST" / "miku-fy-linux.so"
    (build / "stage" / "VST").mkdir(parents=True, exist_ok=True)
    src = root / "tools" / "host-sim" / "host_sim.cpp"
    host = build / "host_sim"
    wsl = os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "System32", "wsl.exe")
    def lunix(p):
        p = p.resolve()
        return "/mnt/" + p.drive.rstrip(":").lower() + p.as_posix()[2:]
    work = lunix(build)
    project = lunix(proj)
    sdk = lunix(root)
    host = lunix(build / 'host_sim')
    args = " ".join(c if c.replace("-", "").replace(".", "").replace("=", "").replace(":", "").replace("/", "").isalnum() else "'" + c + "'" for c in sys.argv[1:])
    command = (
        f"set -e; mkdir -p '{work}/tmp' '{work}/cache'; export TMPDIR='{work}/tmp'; "
        f"g++ -std=c++20 -O2 -fPIC -shared -I'{sdk}/framework' -I'{sdk}/plugins/Miku-fy/src' "
        f"'{sdk}/plugins/Miku-fy/src/MikuFy.cpp' -o '{work}/miku-fy-native-next.so' "
        f"2>'{work}/compile.log'; mv -f '{work}/miku-fy-native-next.so' '{work}/stage/VST/miku-fy-linux.so'; "
        f"if [ ! -x '{host}' ]; then "
        f"g++ -std=c++17 -O2 -I'{sdk}/framework' -I'{sdk}/tools/host-sim' '{lunix(src)}' -o '{host}'; fi; "
        f"cd '{work}'; unset MPC_PLUGIN_FOLDER; "
        f"TMPDIR='{work}/tmp' '{host}' './{plugin.relative_to(build).as_posix()}' {args}"
    )
    stage = build / "stage"
    (stage / "plugin.json").write_text('{"name":"Miku-fy","manufacturer":"ko10ok"}', encoding='utf8')
    (stage / "main.cpp").write_text((proj / "src" / "MikuFy.cpp").read_text(encoding='utf8'), encoding='utf8')
    for rel in ("framework", "src"):
        dst = stage / rel
        if rel == "src":
            dst.mkdir(parents=True, exist_ok=True)
            for f in (proj / "src").iterdir():
                if f.is_file() and f.suffix in (".h", ".cpp") and f.suffix == ".h" or f.name == "MikuFy.cpp":
                    (dst / f.name).write_bytes(f.read_bytes())
        else:
            dst.mkdir(parents=True, exist_ok=True)
            for f in dst.iterdir():
                if f.is_file() and f.name not in ("mpc_plugin.h", "mpc_resources.h", "mpc_vst2_abi.h", "mpc_mpe.h"):
                    f.unlink()
            for f in (root / rel).iterdir():
                if f.is_file() and f.suffix in (".h", ".hpp"): (dst / f.name).write_bytes(f.read_bytes())
            (dst / "dsp").mkdir(exist_ok=True)
            for f in (root / rel / "dsp").iterdir():
                if f.is_file() and f.suffix == ".h":
                    (dst / "dsp" / f.name).write_bytes(f.read_bytes())
    if (stage / "Content").exists():
        from shutil import rmtree
        rmtree(stage / "Content")
    from shutil import copytree
    copytree(proj / "Content", stage / "Content", dirs_exist_ok=True)
    sys.exit(subprocess.run([wsl, "-d", "Ubuntu-24.04", "--exec", "/bin/sh", "-c", command]).returncode)


if __name__ == "__main__":
    main()
