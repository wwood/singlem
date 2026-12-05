import os
import sys

# Some steps iterate over Python sets (e.g. list(set(sequences))), whose order
# depends on Python's per-process string hash seed. Fixing the seed makes
# output reproducible between runs. A seed set by the user is left alone.
DEFAULT_PYTHONHASHSEED = '0'


def ensure_fixed_hash_seed():
    """Re-execute the current process with PYTHONHASHSEED set, unless it
    already is. Must be called before any work is done, since the process is
    replaced."""
    if os.environ.get('PYTHONHASHSEED') is not None:
        return
    os.environ['PYTHONHASHSEED'] = DEFAULT_PYTHONHASHSEED
    # sys.orig_argv (Python >= 3.10) is the full original command, including
    # interpreter options such as -m.
    argv = getattr(sys, 'orig_argv', None)
    if not argv:
        argv = [sys.executable] + sys.argv
    sys.stdout.flush()
    sys.stderr.flush()
    os.execv(sys.executable, [sys.executable] + list(argv[1:]))
