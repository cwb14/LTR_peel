"""The worker pool must finish, or fail, when the system kills a worker."""
import os
import signal

import pytest

from ltr_peel.workers import WorkerKilled, imap_unordered, map_ordered

_OFFSET = 0


def _init(offset):
    global _OFFSET
    _OFFSET = offset


def _add(x):
    return x + _OFFSET


def _die_once(job):
    x, marker = job
    if x == 7 and not os.path.exists(marker):
        open(marker, "w").close()
        os.kill(os.getpid(), signal.SIGKILL)
    return x


def _always_die(x):
    os.kill(os.getpid(), signal.SIGKILL)


def _raise(x):
    raise ValueError("from the task")


@pytest.mark.parametrize("chunksize", [1, 8])
def test_every_item_once(chunksize):
    got = list(imap_unordered(_add, range(100), 3, _init, (10,), chunksize))
    assert sorted(got) == list(range(10, 110))


def test_no_items():
    assert list(imap_unordered(_add, [], 3)) == []


def test_killed_worker_loses_nothing(tmp_path, capsys):
    jobs = [(x, str(tmp_path / "killed")) for x in range(60)]
    assert sorted(imap_unordered(_die_once, jobs, 4, chunksize=4, what="step X")) == list(range(60))
    assert "step X: a worker process was killed" in capsys.readouterr().err


def test_a_task_that_always_kills_its_worker_fails():
    with pytest.raises(WorkerKilled):
        list(imap_unordered(_always_die, range(3), 4))


def test_exception_in_a_task_is_raised():
    with pytest.raises(ValueError, match="from the task"):
        list(imap_unordered(_raise, range(3), 2))


def test_map_ordered_keeps_the_order():
    assert map_ordered(_add, range(50), 3, initializer=_init, initargs=(1,),
                       chunksize=4) == list(range(1, 51))
