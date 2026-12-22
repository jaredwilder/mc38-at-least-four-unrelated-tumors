import sys, glob, os, zipfile, re, html
# minimal xlsx reader, stdlib only
def read(f):
    z = zipfile.ZipFile(f)
    ss = []
    if "xl/sharedStrings.xml" in z.namelist():
        x = z.read("xl/sharedStrings.xml").decode("utf8")
        for si in re.findall(r"<si>(.*?)</si>", x, re.S):
            ss.append(html.unescape("".join(re.findall(r"<t[^>]*>(.*?)</t>", si, re.S))))
    out = {}
    for n in sorted(z.namelist()):
        if not n.startswith("xl/worksheets/sheet"): continue
        x = z.read(n).decode("utf8"); rows = []
        for r in re.findall(r"<row[^>]*>(.*?)</row>", x, re.S):
            cells = {}
            for ref, attrs, body in re.findall(r'<c r="([A-Z]+)\d+"([^>]*?)(?:/>|>(.*?)</c>)', r, re.S):
                v = re.search(r"<v>(.*?)</v>", body or "", re.S)
                val = v.group(1) if v else "".join(re.findall(r"<t[^>]*>(.*?)</t>", body or "", re.S))
                if 't="s"' in attrs and v: val = ss[int(val)]
                col = 0
                for ch in ref: col = col * 26 + ord(ch) - 64
                cells[col] = html.unescape(val)
            rows.append([cells.get(i, "") for i in range(1, max(cells) + 1)] if cells else [])
        out[n] = rows
    return out
if __name__ == "__main__":
    for f in sorted(glob.glob(os.path.join(sys.argv[1], "*.xlsx"))):
        for n, rows in read(f).items():
            print("==", os.path.basename(f), n, len(rows))
            for r in rows[:int(sys.argv[2])]: print("   ", [c[:26] for c in r][:18])
