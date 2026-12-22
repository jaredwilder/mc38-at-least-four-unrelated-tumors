"""Conjecture 290: make the first commit of the public copy inside ITS OWN folder.

The public copy is a separate folder built by make_public_copy.py. This creates a git repository in that folder and
commits its files. It refuses any folder that already is, or sits inside, another git repository, so it cannot touch
the estate's working tree. It does not create a remote and does not push.
Usage: publish_public_copy.py <public copy dir> "<commit message>"
"""
import subprocess
import sys
from pathlib import Path

d, msg = Path(sys.argv[1]).resolve(), sys.argv[2]
if (d / ".git").exists():
    sys.exit("already a repository: %s" % d)
inside = subprocess.run(["git", "-C", str(d), "rev-parse", "--show-toplevel"], capture_output=True, text=True)
if inside.returncode == 0:
    sys.exit("refusing: %s is inside another repository (%s)" % (d, inside.stdout.strip()))
if not (d / "FILES-MANIFEST.json").exists() or not (d / "frozen" / "replay_certificate.txt").exists():
    sys.exit("refusing: this does not look like a checked public copy")


def git(*a):
    r = subprocess.run(["git", "-C", str(d)] + list(a), capture_output=True, text=True)
    if r.returncode:
        sys.exit("git %s failed: %s" % (a[0], r.stderr[-300:]))
    return r.stdout.strip()


git("init", "-q", "-b", "main")
git("add", ".gitattributes", "FILES-MANIFEST.json", "README.md", "code", "docs", "frozen")
git("-c", "user.name=Jared Wilder", "-c", "user.email=jaredwilder@users.noreply.github.com", "commit", "-q", "-m", msg)
print(git("log", "--oneline", "-1"))
print("files committed:", len(git("ls-files").split("\n")))
