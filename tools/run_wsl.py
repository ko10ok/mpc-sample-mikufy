"""Run a named test action through stdin in WSL. Builds are direct, never copied.

Only plugin build storage and execution of the SDK host are involved.
"""
import os
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parents[3]
def linux(p):
    return "/mnt/" + p.drive.rstrip(":").lower() + p.as_posix()[2:]
wsl = os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "System32", "wsl.exe")
src = r'''
import sys, subprocess, os
from pathlib import Path
sdk = Path('/mnt/c/Users/ko10ok/apps/mpc-plugin-builder-sdk')
proj = sdk / 'plugins' / 'Miku-fy'
b = proj / 'build' / 'tool-tmp'
host = b / 'host_sim'
for d in (b / 'tmp', b / 'cache'):
    d.mkdir(exist_ok=True, parents=True)
env = dict(os.environ, MPC_PLUGIN_FOLDER=str(proj), TMPDIR=str(b / 'tmp'))
'''
print(sys.argv[1:], os.environ.get("MPC_PLUGIN_FOLDER"), subprocess.list2cmdline(sys.argv))
code = src + "\n" + sys.stdin.read()
p = subprocess.run([wsl, "-d", "Ubuntu-24.04", "--exec", "/usr/bin/python3", "-"], input=code, text=True)
sys.exit(p.returncode)
