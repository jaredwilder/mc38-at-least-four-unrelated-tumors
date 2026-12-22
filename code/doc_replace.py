"""Apply exact text replacements to a document, tolerant of line wrapping (any whitespace run matches any other).
Each old text must match exactly once or nothing is written.
Usage: doc_replace.py <document> <replacements.json>   (json: list of [old, new])"""
import json
import os
import re
import sys
import time

p = sys.argv[1]
s = open(p, encoding="utf-8").read()
pairs = json.load(open(sys.argv[2], encoding="utf-8"))
for old, new in pairs:
    rx = re.compile(r"\s+".join(re.escape(w) for w in old.split()))
    n = len(rx.findall(s))
    if n != 1:
        sys.exit("MATCHED %d TIMES (need 1): %s" % (n, old[:80]))
    s = rx.sub(lambda m: new, s, count=1)
tmp = p + ".tmp"
with open(tmp, "w", encoding="utf-8", newline="\n") as f:
    f.write(s)
for attempt in range(20):               # a document open in a viewer can refuse the swap for a moment on Windows
    try:
        os.replace(tmp, p)
        break
    except OSError:
        time.sleep(0.5)
else:
    sys.exit("could not replace %s; the new text is in %s" % (p, tmp))
print("replacements", len(pairs))
