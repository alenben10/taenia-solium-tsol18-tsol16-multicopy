#!/usr/bin/env python3
"""Is the production driver's lock (data/search/driver.lock) held by a live process?

Used by workflow/run_all.sh (refuses stages 03/07 while held) and workflow/repo_tools/rewrite_abs_paths.py
(refuses --apply in workflow/03_search|04_loci|07_run while held).

Checks, in order, all NON-INTRUSIVE first:
  1. /proc/locks lists a lock on the lock file's inode (device major:minor + inode)  -> held
  2. the pid file names a live process whose command line contains run_all_genomes   -> held
  3. only with --probe: flock(LOCK_SH|LOCK_NB) on a READ-ONLY descriptor; failure    -> held
     (released immediately; never an exclusive lock, never creates the file)
CLI: driver_guard.py LOCKFILE [PIDFILE] [--probe]  -> prints `held <reason>` (exit 3) or `free` (exit 0).
"""
from __future__ import annotations

import fcntl
import os
import sys


def _proc_locks_hold(path: str) -> str | None:
    try:
        st = os.stat(path)
    except OSError:
        return None
    want_inode = st.st_ino
    want_dev = (os.major(st.st_dev), os.minor(st.st_dev))
    try:
        with open("/proc/locks") as fh:
            lines = fh.read().splitlines()
    except OSError:
        return None
    for line in lines:
        parts = line.split()
        # "1: FLOCK  ADVISORY  WRITE 1132378 08:01:123456 0 EOF"  (blocked waiters carry "->")
        if "->" in parts:
            continue
        for tok in parts:
            if tok.count(":") == 2:
                maj, mnr, ino = tok.split(":")
                try:
                    if int(ino) == want_inode and (int(maj, 16), int(mnr, 16)) == want_dev:
                        pid = parts[4] if len(parts) > 4 else "?"
                        return f"/proc/locks: {parts[1]} {parts[3] if len(parts) > 3 else ''} lock by pid {pid}"
                except ValueError:
                    pass
    return None


def _pid_alive(pidfile: str | None) -> str | None:
    if not pidfile or not os.path.isfile(pidfile):
        return None
    try:
        pid = int(open(pidfile).read().strip() or "0")
    except (OSError, ValueError):
        return None
    if pid <= 0:
        return None
    try:
        cmd = open(f"/proc/{pid}/cmdline", "rb").read().replace(b"\0", b" ").decode(errors="replace")
    except OSError:
        return None
    if "run_all_genomes" in cmd:
        return f"pid {pid} alive: {cmd.strip()[:100]}"
    return None


def _probe(path: str) -> str | None:
    try:
        fd = os.open(path, os.O_RDONLY)
    except OSError:
        return None
    try:
        fcntl.flock(fd, fcntl.LOCK_SH | fcntl.LOCK_NB)
    except BlockingIOError:
        return "flock -n (shared, read-only fd) failed: lock held"
    finally:
        os.close(fd)  # closing releases a lock we may have taken
    return None


def lock_status(lockfile: str, pidfile: str | None = None, probe: bool = False) -> tuple[bool, str]:
    for fn in (lambda: _proc_locks_hold(lockfile), lambda: _pid_alive(pidfile)):
        why = fn()
        if why:
            return True, why
    if probe and os.path.exists(lockfile):
        why = _probe(lockfile)
        if why:
            return True, why
    return False, "free"


def main(argv=None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    probe = "--probe" in args
    args = [a for a in args if a != "--probe"]
    if not args:
        print(__doc__, file=sys.stderr)
        return 2
    held, why = lock_status(args[0], args[1] if len(args) > 1 else None, probe=probe)
    print(("held " + why) if held else "free")
    return 3 if held else 0


if __name__ == "__main__":
    sys.exit(main())
