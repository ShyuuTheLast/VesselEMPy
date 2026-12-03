"""Resource reporting for saved-run tools and Unix experiment benchmarks."""
from contextlib import contextmanager
import sys
import threading
import time

import psutil


def peak_rss_gib():
    """Peak process RSS on Unix; current RSS where resource is unavailable."""
    try:
        import resource
    except ImportError:
        return psutil.Process().memory_info().rss / 1024**3
    value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return value / (1024**3 if sys.platform == "darwin" else 1024**2)


@contextmanager
def measured():
    """Aggregate process-tree RSS samples and completed-child CPU accounting."""
    import resource

    process = psutil.Process(); stop = threading.Event(); samples = []
    def sample():
        while not stop.is_set():
            rss = 0
            for child in [process] + process.children(recursive=True):
                try: rss += child.memory_info().rss
                except psutil.Error: pass
            samples.append(rss)
            stop.wait(.2)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = time.process_time(); wall = time.perf_counter()
    thread = threading.Thread(target=sample, daemon=True); thread.start()
    result = {}
    try:
        yield result
    finally:
        stop.set(); thread.join()
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        result.update(seconds=time.perf_counter()-wall,
            cpu_seconds=time.process_time()-cpu+after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
            peak_process_tree_rss_gib=max(samples, default=0)/1024**3)
        result['average_cpu_equivalents']=result['cpu_seconds']/result['seconds']
