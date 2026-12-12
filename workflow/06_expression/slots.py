#!/usr/bin/env python3
"""CPU-slot semaphore for the expression modules (06 and 13) on the shared workstation.

The expression work package may use at most N_SLOTS (4) CPU threads in total. Every job that
uses more than a trivial amount of CPU is started through this wrapper, which blocks until the
requested number of slots is free, runs the command under `nice -n 10`, and releases the slots
when the command exits (also on a crash or kill: the slots are flock()s held by this process and
inherited by the command, so they stay taken for as long as the command itself is alive).

    python3 workflow/06_expression/slots.py N [--tag NAME] -- command [args ...]

N = number of CPU threads the command (including piped helpers) will use, 1..4.
Use `bash -c '...'` as the command for pipelines. The exit status is that of the command.
`slots.py --status` lists the slots in use. Token files: data/rnaseq/.cpu_slots/slot{0..3}.
"""
import fcntl, os, random, subprocess, sys, time
from pathlib import Path

N_SLOTS = 4
ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "data/rnaseq/.cpu_slots"


def status():
    D.mkdir(parents=True, exist_ok=True)
    for i in range(N_SLOTS):
        p = D / f"slot{i}"
        p.touch(exist_ok=True)
        fd = os.open(p, os.O_RDWR)
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            print(f"slot{i}\tfree")
            fcntl.flock(fd, fcntl.LOCK_UN)
        except BlockingIOError:
            print(f"slot{i}\tBUSY\t{p.read_text().strip()}")
        os.close(fd)


def main():
    a = sys.argv[1:]
    if a and a[0] == "--status":
        return status()
    if "--" not in a:
        sys.exit(__doc__)
    k = a.index("--"); opts, cmd = a[:k], a[k + 1:]
    n = int(opts[0]); tag = opts[opts.index("--tag") + 1] if "--tag" in opts else cmd[0]
    if not (1 <= n <= N_SLOTS) or not cmd:
        sys.exit(f"N must be 1..{N_SLOTS} and a command is required")
    D.mkdir(parents=True, exist_ok=True)
    t0 = time.time(); held = []
    while True:
        held = []
        order = list(range(N_SLOTS)); random.shuffle(order)
        for i in order:
            p = D / f"slot{i}"; p.touch(exist_ok=True)
            fd = os.open(p, os.O_RDWR)
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB); held.append((fd, p))
            except BlockingIOError:
                os.close(fd)
            if len(held) == n:
                break
        if len(held) == n:
            break
        for fd, _ in held:           # all-or-nothing: never sit on a partial set
            fcntl.flock(fd, fcntl.LOCK_UN); os.close(fd)
        time.sleep(random.uniform(3, 12))
    waited = time.time() - t0
    for fd, p in held:
        os.ftruncate(fd, 0); os.pwrite(fd, f"pid={os.getpid()} n={n} tag={tag} since={time.strftime('%F %T')}\n".encode(), 0)
    if waited > 5:
        print(f"[slots] waited {waited:.0f}s for {n} slot(s): {tag}", file=sys.stderr)
    try:
        rc = subprocess.call(["nice", "-n", "10"] + cmd, pass_fds=[fd for fd, _ in held])  # children keep the locks if the wrapper is killed
    finally:
        for fd, p in held:
            os.ftruncate(fd, 0); fcntl.flock(fd, fcntl.LOCK_UN); os.close(fd)
    sys.exit(rc)


if __name__ == "__main__":
    main()
