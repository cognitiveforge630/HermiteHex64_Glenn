"""Progress for stages without measurable intermediate counts."""
from contextlib import contextmanager
from threading import Event, Thread
from time import perf_counter


@contextmanager
def timed(label, interval=10):
    start = perf_counter()
    stop = Event()

    def report():
        while not stop.wait(interval):
            print(f"{label} | {perf_counter()-start:.0f}s elapsed", flush=True)

    print(f"{label} | starting", flush=True)
    thread = Thread(target=report, daemon=True)
    thread.start()
    outcome = "interrupted or failed"
    try:
        yield
        outcome = "finished"
    finally:
        stop.set()
        thread.join()
        print(f"{label} | {outcome} in {perf_counter()-start:.1f}s", flush=True)
