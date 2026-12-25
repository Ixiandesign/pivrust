"""Gives the programs that are measured the processor first, and writes down what else the computer does.

Windows 11 runs programs without a window of their own on slow cores or at a low clock, which doubled the times here. And any other
program can take cores from them. This exempts every process that ROOT starts, directly or not, and every MATLAB started from now on, whose
workers do not belong to ROOT, from the first, and raises their priority, so that others get only the time that they leave. It changes no
other process.

    python full_speed.py ROOT LOG       until ROOT ends; ROOT is a process id of Windows
"""

import ctypes
import os
import sys
import time
from ctypes import wintypes

kernel = ctypes.WinDLL("kernel32", use_last_error=True)
QUERY, SET = 0x1000, 0x0200
POWER_THROTTLING = 4
# With 12 other busy threads pivrust got half of the processor at normal priority, took 7 % longer than alone above normal, and no longer at high
PRIORITY = {"normal": 0x20, "above": 0x8000, "high": 0x80}[os.environ.get("PRIORITY", "high")]


class Entry(ctypes.Structure):
    _fields_ = [
        ("size", wintypes.DWORD), ("usage", wintypes.DWORD), ("id", wintypes.DWORD), ("heap", ctypes.c_size_t), ("module", wintypes.DWORD),
        ("threads", wintypes.DWORD), ("parent", wintypes.DWORD), ("priority", wintypes.LONG), ("flags", wintypes.DWORD), ("name", wintypes.WCHAR * 260),
    ]


class Memory(ctypes.Structure):
    _fields_ = [("size", wintypes.DWORD), ("load", wintypes.DWORD)] + [(n, ctypes.c_uint64) for n in ("total", "free", "a", "b", "c", "d", "e")]


class Throttling(ctypes.Structure):
    _fields_ = [("version", wintypes.ULONG), ("control", wintypes.ULONG), ("state", wintypes.ULONG)]


kernel.CreateToolhelp32Snapshot.restype = kernel.OpenProcess.restype = wintypes.HANDLE
kernel.Process32FirstW.argtypes = kernel.Process32NextW.argtypes = [wintypes.HANDLE, ctypes.POINTER(Entry)]
kernel.CloseHandle.argtypes = [wintypes.HANDLE]
kernel.SetProcessInformation.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
kernel.SetPriorityClass.argtypes = [wintypes.HANDLE, wintypes.DWORD]
kernel.GetCurrentProcess.restype = wintypes.HANDLE
kernel.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(ctypes.c_uint64)] * 4


def processes():
    """Number, parent and name of every process."""
    shot, entry, found = kernel.CreateToolhelp32Snapshot(2, 0), Entry(size=ctypes.sizeof(Entry)), []
    more = kernel.Process32FirstW(shot, ctypes.byref(entry))
    while more:
        found.append((entry.id, entry.parent, entry.name.lower()))
        more = kernel.Process32NextW(shot, ctypes.byref(entry))
    kernel.CloseHandle(shot)
    return found


def used(handle):
    """Processor time in seconds."""
    times = [ctypes.c_uint64() for _ in range(4)]
    kernel.GetProcessTimes(handle, *map(ctypes.byref, times))
    return (times[2].value + times[3].value) / 1e7


def free():
    """Free memory in GB."""
    state = Memory(size=ctypes.sizeof(Memory))
    kernel.GlobalMemoryStatusEx(ctypes.byref(state))
    return state.free / 1e9


def busy():
    """Processor time in seconds of the whole computer."""
    idle, system, user = (ctypes.c_uint64() for _ in range(3))
    kernel.GetSystemTimes(*map(ctypes.byref, (idle, system, user)))
    return (system.value + user.value - idle.value) / 1e7


def main():
    root, log = int(sys.argv[1]), sys.argv[2]
    kernel.SetPriorityClass(kernel.GetCurrentProcess(), 0x80)
    before = {p for p, _, _ in processes()}
    # number to handle, name and the processor time so far, of the measured programs and of the others
    ours, others = {}, {}
    last, last_busy = time.time(), busy()
    while True:
        alive = processes()
        if not alive:
            # Windows gives no list while memory is short
            time.sleep(0.3)
            continue
        if root not in {p for p, _, _ in alive}:
            return
        # twice, for a child that is listed before its parent
        for p, parent, name in alive + alive:
            if p in ours or p == os.getpid():
                continue
            if p == root or parent in ours or (name == "matlab.exe" and p not in before):
                others.pop(p, None)
                handle = kernel.OpenProcess(QUERY | SET, False, p)
                ours[p] = [handle, name, 0.0]
                if handle:
                    kernel.SetProcessInformation(handle, POWER_THROTTLING, ctypes.byref(Throttling(1, 1, 0)), ctypes.sizeof(Throttling))
                    kernel.SetPriorityClass(handle, PRIORITY)
            elif p not in others:
                handle = kernel.OpenProcess(QUERY, False, p)
                others[p] = [handle, name, used(handle) if handle else 0.0]
        if time.time() - last > 10:
            now, all_ = time.time(), busy()
            spent = [], []
            for group, found in zip((ours, others), spent):
                for one in group.values():
                    if one[0]:
                        total = used(one[0])
                        found.append(((total - one[2]) / (now - last), one[1]))
                        one[2] = total
            mine = sum(s for s, _ in spent[0])
            most = ", ".join(f"{name} {s:.1f}" for s, name in sorted(spent[1], reverse=True)[:3] if s > 0.05)
            with open(log, "a") as out:
                out.write(f"{time.strftime('%H:%M:%S')} ours {mine:.1f} others {(all_ - last_busy) / (now - last) - mine:.1f} threads ({most}), {free():.1f} GB free\n")
            last, last_busy = now, all_
        time.sleep(0.3)


if __name__ == "__main__":
    main()
