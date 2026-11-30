#!/usr/bin/env python3
"""Q1167: judge the facts that test/mf6_trial/run.sh wrote. Usage: judge.py <work folder>.

Every isolation check is read beside its broken build: the same case with the body run in the parent itself
("inproc"). A check passes only if the forked run shows the expected value AND the broken build shows the other one,
so a check that cannot see the fault does not pass. Exit 0 = every row PASS.
"""
import os
import re
import sys

work = sys.argv[1]


def facts(label):
    """key=value pairs of every FACT line of one run; why=[...] and other bracketed values keep their spaces."""
    out = {}
    path = os.path.join(work, f"out_{label}.txt")
    if not os.path.exists(path):
        return out
    text = open(path, errors="replace").read()
    out["_text"] = text
    for line in text.splitlines():
        if not line.startswith("FACT "):
            continue
        for key, val in re.findall(r"(\w+)=\s*(\[[^\]]*\]|\S+)", line):
            out[key] = val[1:-1] if val.startswith("[") else val
    return out


def lines(name):
    path = os.path.join(work, name)
    if not os.path.exists(path):
        return None
    return open(path, errors="replace").read().splitlines()


def size(name):
    path = os.path.join(work, name)
    return os.path.getsize(path) if os.path.exists(path) else None


rows = []


def row(name, got, want, control_got=None, control_want=None):
    ok = got == want
    if control_want is not None:
        ok = ok and control_got == control_want
    ctl = "" if control_want is None else f" | broken build: got {control_got!r}, expected {control_want!r}"
    rows.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}: got {got!r}, expected {want!r}{ctl}")


f = {k: facts(k) for k in (
    "plain", "plain_inproc", "big", "repeat", "repeat_inproc", "write_open", "write_open_inproc", "new_file",
    "new_file_inproc", "new_open", "read_shared", "read_shared_inproc", "read_shared_noguard", "hang", "stop3", "threads", "empty", "fd_high")}

g = lambda label, key: f[label].get(key, "absent")

row("the vector comes back (1,000 values)", (g("plain", "ok"), g("plain", "nmatch")), ("T", "1000"))
row("a child's change does not reach the parent (counter)", g("plain", "counter"), "5",
    g("plain_inproc", "counter"), "6")
row("a vector larger than the pipe's buffer (300,000 values)", (g("big", "ok"), g("big", "nmatch")), ("T", "300000"))
row("200 trials leave the parent's state alone", (g("repeat", "counter"), g("repeat", "nmatch")), ("5", "1000"),
    (g("repeat_inproc", "counter"), g("repeat_inproc", "nmatch")), ("205", "0"))
row("200 trials leave no child behind", g("repeat", "children"), "")
wo, wi = lines("parent_out_write_open.txt"), lines("parent_out_write_open_inproc.txt")
row("a child's writes to a unit the parent holds do not reach its file", wo, ["PARENT-1", "PARENT-2"],
    None if wi is None else (len(wi), sum(x.startswith("CHILD-LINE") for x in wi)), (20002, 20000))
row("a child's print does not reach the parent's output", f["write_open"].get("_text", "").count("CHILD-PRINT"), 0,
    f["write_open_inproc"].get("_text", "").count("CHILD-PRINT"), 1)
row("a write to a new file ends the child by the file-size signal",
    (g("new_file", "ok"), g("new_file", "why"), size("child_new_new_file.txt")),
    ("F", "the trial child was ended by signal 25", 0),
    (g("new_file_inproc", "ok"), lines("child_new_new_file_inproc.txt")), ("T", ["CHILD-NEW"]))
row("KNOWN GAP, reported: creating an empty file is not stopped (the acceptance row reads it with strace)",
    (g("new_open", "ok"), size("child_new_new_open.txt")), ("T", 0))
row("a child's read of a unit the parent holds meets the end of the file and ends the child",
    (g("read_shared", "ok"), g("read_shared", "why").startswith("the trial child ended with status ")), ("F", True))
row("that read leaves the parent's place in the file (the parent then reads 50,000 lines, each in its place)",
    g("read_shared", "seq_ok"), "50000",
    (g("read_shared_inproc", "seq_ok"), g("read_shared_noguard", "ok"), g("read_shared_noguard", "seq_ok") not in ("50000", "absent")),
    ("0", "T", True))
hang_el = float(g("hang", "elapsed_s")) if g("hang", "elapsed_s") != "absent" else -1.0
row("a child that does not end is killed at the bound (2 s)",
    (g("hang", "ok"), g("hang", "why"), 2.0 <= hang_el < 4.0, g("hang", "children")),
    ("F", "the trial child did not finish within 2 s and was killed", True, ""))
row("a child that stops with a status is named", (g("stop3", "ok"), g("stop3", "why")),
    ("F", "the trial child ended with status 3"))
row("more than one thread is refused at the fork", (g("threads", "threads_before"), g("threads", "ok"), g("threads", "why")),
    ("4", "F", "the process holds 4 threads at a fork (exactly 1 is required; -1 = the count could not be read)"),
    (g("plain", "threads_before"), g("plain", "ok")), ("1", "T"))
row("an empty vector is refused", (g("empty", "ok"), g("empty", "why")), ("F", "an empty vector was asked of a trial"))
row("an open descriptor above the ones the child examines is refused", (g("fd_high", "ok"), g("fd_high", "why")),
    ("F", "descriptor 5000 is open; a trial needs every descriptor below 4096 (the child examines no other)"),
    g("plain", "ok"), "T")
row("the parent's limit on open files is lowered to what the child examines",
    (g("plain", "nofile_before"), g("plain", "nofile_after")), ("8192", "4096"),
    g("plain_inproc", "nofile_after"), "8192")

rc = lines("rc.txt") or []
print("exit codes: " + ", ".join(x[3:] for x in rc))
rep = g("repeat", "elapsed_s")
print(f"time of 200 trials of a 1,000-value vector in this small process: {rep} s")
print(f"RESULT: {sum(rows)} of {len(rows)} rows PASS")
sys.exit(0 if all(rows) else 1)
