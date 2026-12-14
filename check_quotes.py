import io, re, sys
p = r"source\_posts\Epigenome-track-plot.md"
data = open(p, "rb").read()
print("CRLF:", data.count(b"\r\n"), "bare LF:", data.count(b"\n") - data.count(b"\r\n"))
text = data.decode("utf-8").replace("\r\n", "\n")
lines = text.split("\n")
in_fence = False
odd = []
for i, l in enumerate(lines, 1):
    if l.startswith("```"):
        in_fence = not in_fence
        continue
    if in_fence:
        continue
    n = l.count('"')
    if n % 2:
        odd.append((i, n, l))
print("odd lines:", len(odd))
for i, n, l in odd:
    print(i, n, repr(l)[:160])
