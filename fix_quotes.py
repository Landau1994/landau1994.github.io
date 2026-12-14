p = r"source\_posts\Epigenome-track-plot.md"
text = open(p, "r", encoding="utf-8", newline="").read().replace("\r\n", "\n")
lines = text.split("\n")
in_fence = False
out = []
changed = 0
for l in lines:
    if l.startswith("```"):
        in_fence = not in_fence
        out.append(l)
        continue
    if in_fence:
        out.append(l)
        continue
    res = []
    open_q = True
    for ch in l:
        if ch == '"':
            res.append("\u201c" if open_q else "\u201d")
            open_q = not open_q
            changed += 1
        else:
            res.append(ch)
    out.append("".join(res))
new = "\n".join(out)
open(p, "w", encoding="utf-8", newline="\n").write(new)
print("replaced quotes:", changed)
