"""A process pool that survives a killed worker.

When the system kills a `multiprocessing.Pool` worker (nearly always for memory),
the pool starts a new one but never learns that the dead one's task is gone, and
waits for its result forever. `imap_unordered` here runs tasks in a
`ProcessPoolExecutor`, which does notice: the tasks without a result run again with
half as many workers, so each has more memory. A task that kills a worker running
alone raises `WorkerKilled`.

Results come in no fixed order, and tasks must be independent: one whose worker
died may run twice, though its result is yielded once.
"""

from __future__ import annotations

import sys
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool
from functools import partial
from itertools import islice
from typing import Any, Callable, Iterable, Iterator, List, Tuple


class WorkerKilled(RuntimeError):
    """A task's worker was killed even with no other worker running."""


def _run_chunk(fn: Callable, items: list) -> list:
    return [fn(x) for x in items]


def _chunks(items: Iterable, size: int) -> Iterator[list]:
    it = iter(items)
    while True:
        part = list(islice(it, size))
        if not part:
            return
        yield part


def imap_unordered(fn: Callable, items: Iterable, workers: int,
                   initializer: Callable = None, initargs: Tuple = (),
                   chunksize: int = 1, what: str = "this step") -> Iterator[Any]:
    """Yield fn(item) for every item, as results come.

    Exceptions raised by fn itself are raised here, as a Pool does. At most four
    chunks per worker are handed out ahead, so finished results do not pile up.
    `what` names the step in the warning printed when a worker is killed.
    """
    source = _chunks(items, max(1, chunksize))
    retry: List[list] = []              # chunks whose worker died, run before new ones
    n = max(1, workers)
    exhausted = False
    while not exhausted or retry:
        lost: List[list] = []
        with ProcessPoolExecutor(n, initializer=initializer, initargs=initargs) as ex:
            running = {}
            broken = False
            while True:
                while not broken and len(running) < 4 * n:
                    part = retry.pop() if retry else next(source, None)
                    if part is None:
                        exhausted = True
                        break
                    try:
                        running[ex.submit(_run_chunk, fn, part)] = part
                    except BrokenProcessPool:
                        broken = True
                        lost.append(part)
                if not running:
                    break
                done, _ = wait(running, return_when=FIRST_COMPLETED)
                for fut in done:
                    part = running.pop(fut)
                    try:
                        results = fut.result()
                    except BrokenProcessPool:
                        broken = True
                        lost.append(part)
                        continue
                    del fut
                    yield from results
        if lost:
            if n == 1:
                raise WorkerKilled(f"{what}: a worker process was killed while running alone; "
                                   f"the machine or job is most likely out of memory")
            n = max(1, n // 2)
            retry.extend(lost)
            print(f"[WARN] {what}: a worker process was killed (out of memory?); repeating its "
                  f"unfinished tasks with {n} worker(s)", file=sys.stderr, flush=True)


def _numbered(fn: Callable, job: Tuple[int, Any]) -> Tuple[int, Any]:
    return job[0], fn(job[1])


def map_ordered(fn: Callable, items: Iterable, workers: int, **kwargs) -> list:
    """`imap_unordered`, with the results as a list in the order of `items`."""
    done = dict(imap_unordered(partial(_numbered, fn), enumerate(items), workers, **kwargs))
    return [done[i] for i in range(len(done))]
