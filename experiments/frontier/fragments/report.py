"""Generate the self-contained HTML viewer and two static figures from CSV."""
import csv
import html
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "search-results/fragments"
TEAL = "#087266"
GOLD = "#b64c15"
INK = "#152f38"
MUTED = "#50666c"


def rows(name):
    with (ROOT / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def text(x, y, label, size=14, color=INK, anchor="start", weight=400):
    return (f'<text x="{x:g}" y="{y:g}" font-size="{size}" font-weight="{weight}" '
            f'text-anchor="{anchor}" fill="{color}">{html.escape(str(label))}</text>')


def line(x, y, x2, y2, color="#dce5e2", width=1):
    return (f'<path d="M{x:g},{y:g} L{x2:g},{y2:g}" fill="none" '
            f'stroke="{color}" stroke-width="{width}"/>')


def figure(title, items, height):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" role="img" viewBox="0 0 1120 {height}" '
            'font-family="system-ui, sans-serif">\n'
            f'<title>{html.escape(title)}</title>\n'
            '<rect width="100%" height="100%" fill="#fafffc" rx="14"/>\n'
            + "\n".join(items) + "\n</svg>\n")


def signals():
    items = []
    reuse = [(int(r["age"]), int(r["unrelated"])/int(r["events"]))
             for r in rows("E20.motifs") if r["method"] == "signed"]
    curves = [[(int(r["pinned_rows"]), int(r["zero"])/int(r["n"]))
               for r in rows(root + ".peel") if r["metric"] == "end" and r["population"] == "all"]
              for root in ("A", "B")]

    def graph(x, title, subtitle, lo, hi, ticks, xlabel, data):
        items.extend([text(x-38, 36, title, 21, weight=650), text(x-38, 63, subtitle, 14, MUTED)])
        x0, x1 = x+10, x+446
        xpos = lambda v: x0+(x1-x0)*(v-lo)/(hi-lo)
        ypos = lambda v: 290-v*190
        for y in (0, .25, .5, .75, 1):
            items.extend([line(x0, ypos(y), x1, ypos(y)),
                          text(x0-10, ypos(y)+5, f"{y:.0%}", 13, MUTED, "end")])
        for tick in ticks:
            items.append(text(xpos(tick), 313, tick, 14, MUTED, "middle"))
        items.append(text((x0+x1)/2, 338, xlabel, 14, INK, "middle"))
        for j, (points, label, color) in enumerate(data):
            path = " ".join(f"{xpos(t):.2f},{ypos(v):.2f}" for t, v in points)
            items.append(f'<polyline points="{path}" fill="none" stroke="{color}" '
                         'stroke-width="3" stroke-linejoin="round"/>')
            for t, v in points:
                items.append(f'<circle cx="{xpos(t):g}" cy="{ypos(v):g}" r="4.5" '
                             f'fill="{color}" stroke="#fff" stroke-width="1.25"/>')
            xkey = x0+16+j*125
            items.extend([line(xkey, 81, xkey+20, 81, color, 3), text(xkey+26, 86, label, 13, color)])

    graph(69, "Short changes recur in distant branches",
          "Same signed component in another subtree, across 797,500 forks",
          0, 24, [0, 4, 8, 12, 16, 20, 24], "Rows after the initial edit",
          [(reuse, "Even width 20", TEAL)])
    graph(625, "Known endpoints trigger local implications",
          "Fraction of 24-row trial records completely forced by the two ends",
          5, 16, [5, 7, 9, 11, 13, 15, 16], "Number of final rows supplied, in addition to the fixed past",
          [(curves[0], "Family A", TEAL), (curves[1], "Family B", GOLD)])
    items.append(line(558, 18, 558, 338))
    return figure("Edit recurrence and local propagation on stored even-20 records", items, 360)


def policies():
    out = {}
    islands = {(r["name"], r["policy"]): r for r in rows("islands")}
    for r in rows("complete"):
        k = r["policy"]
        if r["closure"] != "1" or not (k.startswith("old") or k in ("rows", "anywhere", "seal")):
            continue
        name = r["name"]
        p = out.setdefault(name, {"window": int(r["rolling"]), "live": int(r["live"])})
        p[k] = [int(r[v]) for v in ("binary", "max_open", "max_failed", "max_boundary", "pressure_choices")]
        p[k].append(int(islands[name, k]["max_retained"]))
    return out


def tradeoff(policy):
    e20 = next(v for k, v in policy.items() if k.endswith("2120"))
    items = [text(30, 35, "How many binary questions expose the complete even-20 ship?", 22, weight=650),
             text(30, 61, "Each order follows the same known answer and propagates the same cell implications.", 15, MUTED),
             text(259, 98, "Explicit questions", 16, TEAL, weight=650),
             text(701, 98, "Peak open equations", 16, GOLD, weight=650),
             text(1069, 98, "log scale", 13, MUTED, "end")]
    for i, (k, label) in enumerate([("rows", "Chronological"), ("old100", "Threshold 160"),
                                    ("old125", "Threshold 200"), ("old150", "Threshold 240"),
                                    ("old200", "Threshold 320"), ("anywhere", "Unrestricted repairs")]):
        y = 126+37*i
        if k == "old125":
            items.append(f'<rect x="18" y="{y-16}" width="1084" height="33" rx="4" fill="#e8f3ef"/>')
        count, peak = e20[k][:2]
        items.append(text(31, y+5, label, 16, weight=650 if k == "old125" else 400))
        for x, w, color, n in [(259, 315*count/9300, TEAL, count),
                               (701, 292*math.log(peak/100)/math.log(4600/100), GOLD, peak)]:
            items.extend([line(x, y, x+w, y, color, 4),
                          f'<circle cx="{x+w:g}" cy="{y}" r="6" fill="{color}"/>',
                          text(x+w+14, y+5, f"{n:,}", 15, color, weight=600)])
    items.extend([line(665, 82, 665, 325), text(31, 356,
                  "A threshold changes the next question. Implications can carry the count past it.", 14, MUTED)])
    return figure("Binary disclosures versus open equations for different period-8 trajectory orders", items, 379)


def corner(name):
    examples = (r for r in rows(name+".corners") if r["population"] == "lag")
    r = max(examples, key=lambda a: int(a["order"]))
    records = [[int(v) if v else None for v in row.values()] for row in rows(name+".corner_check")]
    return {"sites": [list(map(int, p.split("."))) for p in r["row.x"].split()],
            "end": list(map(int, r["origin_rows"].split()))[19:], "records": records}


def timeline():
    events = rows("E20.steps")
    return {"seed": list(map(int, events[0]["answers"].split())),
            "steps": [[int(r["open"]), int(r["broken"]), int(r["first"]), r["by_row"],
                       int(r["factor"]), list(map(int, r["clause"].split())),
                       list(map(int, r["answers"].split()))] for r in events[1:]]}


if __name__ == "__main__":
    policy = policies()
    data = {"policies": policy, "timeline": timeline(), "cases": {s: corner(s) for s in ("A", "B")}}
    template = (HERE/"view.html").read_text()
    signal = signals()
    (ROOT/"signals.svg").write_text(signal)
    (ROOT/"tradeoff.svg").write_text(tradeoff(policy))
    page = template.replace("@@SIGNALS@@", signal).replace(
        "@@DATA@@", json.dumps(data, separators=(",", ":")).replace("<", "\\u003c"))
    (ROOT/"viewer.html").write_text(page)
    print("Generated the offline viewer and both charts")
