"""The helper tools LTR_peel fetches into --tools-dir, and what to say when it cannot.

detect, kmer2ltr and fastltr each clone a helper there on first use, and the
end-of-run clean-up removes a tools dir only when it holds nothing but those
helpers. Both facts live here because detect imports kmer2ltr and fastltr, so
neither of those can import them from detect.
"""

from __future__ import annotations

import os
import shutil
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator

# What the fetchers put at the top of a tools dir: detect's TEsorter2, TRF-mod and
# sdust (and minimap2 and miniprot, when they are not on PATH), kmer2ltr's Kmer2LTR
# and fastltr's FASTAN, which FastLTR is built inside.
HELPERS = frozenset({"TEsorter2", "TRF-mod", "sdust", "minimap2", "miniprot",
                     "Kmer2LTR", "FASTAN"})

# Fetching a helper is the one step that needs the internet, and compute nodes often
# have none.
OFFLINE_HINT = ("Offline? Run once with internet using --tools-dir DIR, then pass the same "
                "--tools-dir; or use the container.")

# A download in progress: `.fetch-*`, renamed once it is complete.
PARTIAL = ".fetch-"


@contextmanager
def fetching(dest: Path) -> Iterator[Path]:
    """Yield a path to download into, and make it `dest` when the block succeeds.

    A download cut off half-way then never looks like a finished one, which every later
    run would trip over. When another run finished the same download first, its copy stays.
    """
    dest = Path(dest)
    tmp = Path(tempfile.mkdtemp(prefix=PARTIAL, dir=dest.parent))
    try:
        yield tmp / dest.name
        try:
            os.rename(tmp / dest.name, dest)
        except OSError:
            if not dest.exists():
                raise
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
