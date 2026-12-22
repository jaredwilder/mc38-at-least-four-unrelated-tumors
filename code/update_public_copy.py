"""Conjecture 290: bring the public repository up to a freshly built public copy, as one new commit.

make_public_copy.py builds and checks a public copy in a new folder. This copies that folder's files over the local
clone of the public repository, removes from the index any tracked file the new build no longer has (history keeps
it), commits, and pushes to the clone's own origin. It refuses a clone whose origin is not the public repository and
a build that has no passing replay certificate. It never touches the estate's working tree.
Usage: update_public_copy.py <built copy dir> <public clone dir> "<commit message>" [--push]
"""
import shutil
import subprocess
import sys
from pathlib import Path

built, repo, msg = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), sys.argv[3]
PUBLIC = "github.com/jaredwilder/mc38-at-least-four-unrelated-tumors"


def git(*a):
    r = subprocess.run(["git", "-C", str(repo)] + list(a), capture_output=True, text=True)
    if r.returncode:
        sys.exit("git %s failed: %s" % (a[0], (r.stderr or r.stdout)[-400:]))
    return r.stdout.strip()


if PUBLIC not in git("remote", "get-url", "origin"):
    sys.exit("refusing: %s is not a clone of the public repository" % repo)
if Path(git("rev-parse", "--show-toplevel")).resolve() != repo:
    sys.exit("refusing: %s is not the top of its own repository" % repo)
cert = (built / "frozen" / "replay_certificate.txt").read_text(encoding="utf-8").split("\n")[1]
if ", 0 DIFF" not in cert:
    sys.exit("refusing: the build's replay does not pass: %s" % cert)
new = sorted(p.relative_to(built).as_posix() for p in built.rglob("*") if p.is_file() and ".git" not in p.parts)
for t in new:
    (repo / t).parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(built / t, repo / t)
gone = [t for t in git("ls-files").split("\n") if t and t not in set(new)]
for t in gone:
    git("rm", "-q", "--cached", t)
    print("no longer in the public copy (kept in history and on disk):", t)
for top in sorted({t.split("/")[0] for t in new}):
    git("add", top)
if not git("status", "--porcelain"):
    sys.exit("nothing changed")
git("-c", "user.name=Jared Wilder", "-c", "user.email=jaredwilder@users.noreply.github.com", "commit", "-q", "-m", msg)
print(git("log", "--oneline", "-1"))
print("files in the public copy: %d; replay: %s" % (len(git("ls-files").split("\n")), cert))
if "--push" in sys.argv:
    git("push", "-q", "origin", "main")
    print("pushed; origin main is", git("rev-parse", "--short", "origin/main"))
