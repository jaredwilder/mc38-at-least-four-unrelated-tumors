"""Replace the body of one section of a Markdown document with the contents of a text file.
The section runs from the line that equals <heading> to the next line starting with '#'. The heading itself stays.
The body must exist exactly once. Written through a temporary file, like doc_replace.py.
Usage: section_replace.py <document> "<heading line>" <new body file>
"""
import os
import sys
import time

doc, heading, body_file = sys.argv[1:4]
lines = open(doc, encoding="utf-8").read().split("\n")
starts = [i for i, ln in enumerate(lines) if ln.strip() == heading.strip()]
if len(starts) != 1:
    sys.exit("heading found %d times (need 1): %s" % (len(starts), heading))
a = starts[0]
b = next(i for i in range(a + 1, len(lines)) if lines[i].startswith("#"))
body = open(body_file, encoding="utf-8").read().strip("\n").split("\n")
new = lines[:a + 1] + [""] + body + [""] + lines[b:]
tmp = doc + ".tmp"
with open(tmp, "w", encoding="utf-8", newline="\n") as f:
    f.write("\n".join(new))
for attempt in range(20):
    try:
        os.replace(tmp, doc)
        break
    except OSError:
        time.sleep(0.5)
else:
    sys.exit("could not replace %s; the new text is in %s" % (doc, tmp))
print("section replaced: %d lines became %d" % (b - a - 1, len(body) + 2))
