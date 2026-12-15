"""Which U-Probe the golden data comes from: the commit of the `uprobe/` sources of this checkout.

The reference is U-Probe main, the successor of 0.7.0 (the package still reports version 0.7.0),
so every VERSIONS file records the last commit that touched `uprobe/` next to the version.
"""
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent
#: Pull requests that separate the reference from the 0.7.0 tag.
FIXES = ('#57', '#58')


def commit():
    """Hash of the last commit that changed `uprobe/`; `+dirty` when the sources have local edits."""
    done = subprocess.run(['git', 'log', '-1', '--format=%H', '--', 'uprobe'], cwd=REPO, capture_output=True,
                          text=True, check=True)
    dirty = subprocess.run(['git', 'status', '--porcelain', '--', 'uprobe'], cwd=REPO, capture_output=True,
                           text=True, check=True).stdout.strip()
    return done.stdout.strip() + ('+dirty' if dirty else '')


def fields():
    """Entries for a VERSIONS.json."""
    return {'uprobe_commit': commit(), 'uprobe_ref': 'main, 0.7.0 with ' + ' and '.join(FIXES)}
