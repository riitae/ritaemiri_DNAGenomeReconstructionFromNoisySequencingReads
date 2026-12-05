# Measure time and memory of every step of the program.

import resource
import sys
import time

import psutil


def peak_memory_mb():
    # Highest memory the program used so far (in MB).
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / 1024 / 1024 if sys.platform == "darwin" else peak / 1024   # Mac gives bytes, Linux KB


def current_memory_mb():
    return psutil.Process().memory_info().rss / 1024 / 1024


class StageTimer:
    # Use it like:  with timer("index"): ...
    # It saves the time and the memory after each step.
    def __init__(self):
        self.steps = {}
        self.start = time.perf_counter()

    def __call__(self, name):
        self.name = name
        return self

    def __enter__(self):
        self.t0 = time.perf_counter()
        return self

    def __exit__(self, *args):
        self.steps[self.name] = {
            "seconds": round(time.perf_counter() - self.t0, 3),
            "memory_mb": round(current_memory_mb(), 1),
        }

    def total_seconds(self):
        return round(time.perf_counter() - self.start, 3)