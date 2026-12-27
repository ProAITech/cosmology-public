#!/usr/bin/env python3
"""Build the website from papers/*/README.md, site/papers.json and site/control.json.

    python3 site/build.py [--papers papers] [--out _site]

site/control.json is the switchboard: the whole site on or off, and each section and paper on show or hidden.
A word it does not know stops the build, so a typing slip never publishes or hides anything by accident: the
site that is already online stays as it was.  A hidden paper is left out of the pages, the chart, the feed and
the site map.  Python's standard library only.  GitHub runs this on every push (.github/workflows/site.yml).
"""
import argparse
import html
import json
import pathlib
import re
import shutil

SITE = pathlib.Path(__file__).resolve().parent
BASE = "https://proaitech.github.io/cosmology-public"
REPO = "https://github.com/ProAITech/cosmology-public"
NAME = "A Cosmology Inquiry"
CC = "https://creativecommons.org/licenses/by-nc-nd/4.0/"   # the papers and figures; the code is under LICENSE
TAGLINE = "Big claims about the universe, tested against public data by rules fixed before looking."
SECTIONS = ("sky", "claimed_and_measured", "questions", "still_open", "method")
MONTHS = {m: i + 1 for i, m in enumerate("January February March April May June July August September October November December".split())}
esc = lambda t: html.escape(t, quote=True)


# ---------- the switchboard ----------
def control(papers):
    c = json.loads((SITE / "control.json").read_text(encoding="utf-8"))
    if c.get("site") not in ("on", "off"):
        raise SystemExit('control.json: "site" must be "on" or "off"')
    for kind, known in (("sections", SECTIONS), ("papers", papers)):
        got = c.get(kind, {})
        if set(got) != set(known):
            raise SystemExit(f"control.json: {kind} must list exactly {sorted(known)}; differs at {sorted(set(got) ^ set(known))}")
        for k, v in got.items():
            if v not in ("show", "hide"):
                raise SystemExit(f'control.json: {kind}.{k} must be "show" or "hide", not {v!r}')
    return c


# ---------- Markdown, as the papers use it ----------
def inline(t, refs=0):
    keep = []

    def stash(h):
        keep.append(h)
        return f"\x00{len(keep) - 1}\x00"

    t = re.sub(r"`([^`]+)`", lambda m: stash(f"<code>{esc(m.group(1))}</code>"), t)
    t = re.sub(r"\[([^\]]+)\]\(([^)\s]+)\)", lambda m: stash(f'<a href="{esc(m.group(2))}">{esc(m.group(1))}</a>'), t)
    t = re.sub(r"https?://[^\s)<]+[^\s)<.,;]", lambda m: stash(f'<a href="{esc(m.group(0))}">{esc(m.group(0))}</a>'), t)
    t = re.sub(r"arXiv:(\d{4}\.\d{4,5}|[a-z-]+/\d{7})", lambda m: stash(f'<a href="https://arxiv.org/abs/{m.group(1)}">arXiv:{m.group(1)}</a>'), t)
    t = re.sub(r"doi:(10\.\S+[^\s.,;])", lambda m: stash(f'<a href="https://doi.org/{esc(m.group(1))}">doi:{esc(m.group(1))}</a>'), t)
    t = esc(t)
    if refs:
        def cite(m):
            n = [int(x) for x in re.findall(r"\d+", m.group(1))]
            if any(x < 1 or x > refs for x in n):
                return m.group(0)
            return "[" + re.sub(r"\d+", lambda d: f'<a class="cite" href="#ref-{d.group(0)}">{d.group(0)}</a>', m.group(1)) + "]"
        t = re.sub(r"\[(\d+(?:\s*[,–]\s*\d+)*)\]", cite, t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"(?<![\w*])\*(?=\S)([^*]+?)(?<=\S)\*(?![\w*])", r"<em>\1</em>", t)   # not the star of a symbol such as f*
    t = t.replace("M☉", "M⊙")
    t = re.sub(r"(?<=[\w)⊙])\^\(([^()]+)\)|(?<=[\w)⊙])\^([−-]?\d+(?:\.\d+)?|[A-Za-zα-ω])", lambda m: f"<sup>{m.group(1) or m.group(2)}</sup>", t)   # M500^0.86, e^(−t/τ)
    t = re.sub(r"(?<![A-Za-z_.&;])([A-Za-zα-ωΑ-Ωṽ]{1,2}²?)_([A-Za-z0-9]{1,7})(?![A-Za-z0-9_]|\.[a-z])", r"\1<sub>\2</sub>", t)   # τ_X, n_e
    t = t.replace("M⊙", "M<sub>⊙</sub>")
    for _ in range(2):
        t = re.sub(r"\x00(\d+)\x00", lambda m: keep[int(m.group(1))], t)
    return t


def slug(t):
    return re.sub(r"[^a-z0-9]+", "-", t.lower()).strip("-") or "part"


def markdown(md):
    """returns (html, [(level, text, id)]); the body only, without the title block"""
    head, _, tail = md.partition("\n## References")
    nref = len(re.findall(r"^\d+\. ", tail, re.M))
    out, toc, L, i, in_refs = [], [], md.split("\n"), 0, False
    para = []

    def flush():
        if para:
            t = " ".join(para)
            out.append(f'<p class="caption">{inline(t[1:-1] if t.count("*") == 2 else t, nref)}</p>'
                       if re.match(r"\*(Figure|Table) ", t) and t.endswith("*") else f"<p>{inline(t, nref)}</p>")
            para.clear()

    while i < len(L):
        ln = L[i]
        if not ln.strip():
            flush()
        elif m := re.match(r"(#{2,3}) (.+)", ln):
            flush()
            lv, t = len(m.group(1)), m.group(2).strip()
            in_refs = t == "References"
            toc.append((lv, t, slug(t)))
            out.append(f'<h{lv} id="{slug(t)}">{inline(t)}</h{lv}>')
        elif m := re.match(r"!\[([^\]]*)\]\(([^)]+)\)", ln):
            flush()
            cap = ""
            j = i + 1
            while j < len(L) and not L[j].strip():
                j += 1
            if j < len(L) and L[j].startswith("*Figure"):
                block = []
                while j < len(L) and L[j].strip():
                    block.append(L[j])
                    j += 1
                t = " ".join(block)
                cap = f"<figcaption>{inline(t[1:-1], nref)}</figcaption>"
                i = j - 1
            src = esc(pathlib.Path(m.group(2)).name)
            out.append(f'<figure><div class="plate" tabindex="0" role="group" aria-label="{esc(m.group(1))}, scrolls sideways on small screens">'
                       f'<a href="{src}" title="Open the figure on its own"><img src="{src}" alt="{esc(m.group(1))}: see the caption"></a></div>{cap}</figure>')
        elif ln.startswith("|"):
            flush()
            rows = []
            while i < len(L) and L[i].startswith("|"):
                rows.append([c.strip().replace("\x01", "|") for c in L[i].strip().replace("\\|", "\x01").strip("|").split("|")])
                i += 1
            i -= 1
            if any(len(r) != len(rows[0]) for r in rows):
                raise SystemExit(f"table with uneven rows near: {rows[0]}")
            body = [r for r in rows[1:] if not all(re.fullmatch(r":?-+:?", c) for c in r)]
            out.append('<div class="table" tabindex="0" role="group" aria-label="Table, scrolls sideways on small screens"><table><thead><tr>'
                       + "".join(f"<th>{inline(c, nref)}</th>" for c in rows[0]) + "</tr></thead><tbody>"
                       + "".join("<tr>" + "".join(f"<td>{inline(c, nref)}</td>" for c in r) + "</tr>" for r in body) + "</tbody></table></div>")
        elif re.match(r"(- |\d+\. )", ln):
            flush()
            ordered = ln[0].isdigit()
            items = []
            while i < len(L) and re.match(r"\d+\. " if ordered else r"- ", L[i]):
                items.append(re.sub(r"^(\d+\.|-) ", "", L[i]))
                i += 1
            i -= 1
            li = "".join(f'<li id="ref-{n}">{inline(x)}</li>' if in_refs else f"<li>{inline(x, nref)}</li>" for n, x in enumerate(items, 1))
            tag = "ol" if ordered else "ul"
            out.append(f'<{tag}{" class=refs" if in_refs else ""}>{li}</{tag}>')
        elif ln.startswith("  "):
            flush()
            out.append(f'<p class="equation">{inline(ln.strip(), nref)}</p>')
        else:
            para.append(ln.strip())
        i += 1
    flush()
    return "\n".join(out), toc


# ---------- pages ----------
def page(title, body, root, desc, cls="", extra="", path="", index=True):
    robots = "" if index else '<meta name="robots" content="noindex">\n'
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)}</title>
<meta name="description" content="{esc(desc)}">
{robots}<link rel="canonical" href="{BASE}/{path}">
<meta property="og:title" content="{esc(title)}">
<meta property="og:description" content="{esc(desc)}">
<meta property="og:type" content="website">
<meta property="og:url" content="{BASE}/{path}">
<meta property="og:image" content="{BASE}/assets/card.jpg">
<meta name="twitter:card" content="summary_large_image">
<link rel="icon" href="{root}assets/icon.svg" type="image/svg+xml">
<link rel="preload" href="{root}fonts/STIX2Text-Regular.woff2" as="font" type="font/woff2" crossorigin>
<link rel="stylesheet" href="{root}style.css">
<link rel="alternate" type="application/atom+xml" title="{NAME}" href="{root}feed.xml">
{extra}</head>
<body class="{cls}">
{body}
</body>
</html>
"""


def masthead(root, method, questions):
    qs = f'<a href="{root}#questions">Questions</a>' if questions else ""
    m = f'<a href="{root}method/">How we work</a>' if method else ""
    return f"""<a class="skip" href="#main">Skip to the content</a>
<header class="masthead"><a class="name" href="{root}">{NAME}</a><nav aria-label="Site">{qs}{m}<a href="{REPO}">Code and data</a></nav></header>"""


def footer(root):
    return f"""<footer class="foot"><div>
<p><strong>A Pro AI Technology project.</strong> Papers by Tony Tong, who chooses the questions and answers for the results. The work is done with an AI system, Claude, which searches the literature, writes and runs the analysis and drafts the text.</p>
<p>Found a mistake? Please <a href="{REPO}/issues">open an issue</a>. Follow new papers and changes through the <a href="{root}feed.xml">feed</a>.</p>
<p class="small">Sky data: a random sample of <a href="https://doi.org/10.25919/pbv3-we20">SPICE-RACS DR2</a>, CSIRO, <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>. Type: STIX Two and Hanken Grotesk. This site sets no cookies and counts no visits. © 2026 Pro AI Technology, LLC. Papers and figures: <a href="{CC}">CC BY-NC-ND 4.0</a>. Code: <a href="{REPO}/blob/main/LICENSE">MITNC-1.0</a>.</p>
</div></footer>"""


def chart(papers, shown):
    lo, hi = -0.5, 1.25
    x = lambda v: f"{100 * (v - lo) / (hi - lo):.2f}%"
    rows, table = [], []
    for k in shown:
        for n, r in enumerate(papers[k].get("chart", [])):
            label = r["label"] or papers[k]["chart"][0]["label"]
            name = f'<a href="papers/{k}/">{esc(r["label"])}</a>' if r["label"] else ""
            rows.append(f'<div class="row{"" if r["label"] else " again"}"><div class="what">{name}<span>{esc(r["sub"])}</span></div>'
                        f'<div class="track" aria-hidden="true"><i class="zero" style="left:{x(0)}"></i><i class="one" style="left:{x(1)}"></i>'
                        f'<i class="bar" style="left:{x(r["lo"])};right:calc(100% - {x(r["hi"])})"></i><i class="dot" style="left:{x(r["v"])}"></i><i class="ring" style="left:{x(1)}"></i></div>'
                        f'<div class="num"><b>{esc(r["measured"])}</b><span>{esc(r.get("word", "claimed"))} {esc(r["claimed"])}</span></div></div>')
            table.append(f'<tr><th scope="row">{esc(label)} ({esc(r["sub"])})</th><td>{esc(r["claimed"])}</td><td>{esc(r["measured"])}</td><td>{num(r["v"])} ({num(r["lo"])} to {num(r["hi"])})</td></tr>')
    if not rows:
        return ""
    return f"""<section class="claims wrap" id="claims" aria-labelledby="claims-h">
<h2 id="claims-h">What was claimed, and what the sky said</h2>
<p class="lead">Each row is one claim put to a fresh test. The hollow ring is the size of the effect as it was reported, or, for the halo clouds, what one cloud’s reported field would give if all had it. The solid dot is what we measured, with its 68% range. If a claim held up, the dot would sit on the ring.</p>
<div class="chart"><div class="row axis" aria-hidden="true"><div class="what"></div><div class="track"><span style="left:{x(0)}">nothing there</span><span style="left:{x(1)}">as claimed</span></div><div class="num"></div></div>
{"".join(rows)}</div>
<details><summary>See these as a table</summary><div class="table"><table><thead><tr><th>Claim</th><th>Claimed</th><th>Measured</th><th>Measured ÷ claimed</th></tr></thead><tbody>{"".join(table)}</tbody></table></div></details>
</section>"""


def num(v):
    return f"{v + 0:.2f}".replace("-", "−") if abs(v) >= 0.005 else "0.00"


def home(data, shown, c, titles):
    papers, on = data["papers"], {s for s in SECTIONS if c["sections"][s] == "show"}
    pins = ([["Giant Arc", 215.4, 38.4, "papers/giant-arc/"]] if "giant-arc" in shown else []) + [
            ["Magellanic Clouds", 70.0, -70.5, ""], ["Centre of our galaxy", 266.4, -28.9, ""], ["Gas lit by the star Zeta Ophiuchi", 249.3, -10.6, ""], ["Hidden from this telescope", 60.0, 72.0, ""]]
    sky = f"""<p class="skycap" id="skycap"><strong>The sky’s magnetic fields, seen from Earth.</strong> Each dot is a distant radio source. Its colour shows which way the field between us and it points: <span class="nb"><span class="key to"></span>orange towards us</span>, <span class="nb"><span class="key away"></span>blue away from us</span>.</p>
<div class="globe" id="globe"><canvas id="sky" tabindex="0" role="img" aria-describedby="skycap" aria-label="A turning globe of the sky, drawn from 90,000 measured radio sources"></canvas><div id="pins"></div><img id="poster" src="assets/sky.jpg" alt="The sky drawn from 90,000 radio sources, coloured by the direction of the magnetic field" hidden>
<noscript><img src="assets/sky.jpg" alt="The sky drawn from 90,000 radio sources, coloured by the direction of the magnetic field"></noscript></div>
<div class="legend"><p id="readout">Drag to turn the sky.</p><button id="spin" type="button" hidden>Pause</button></div>""" if "sky" in on else ""
    n = len(shown)
    tz = [papers[k]["tease"] for k in shown if "tease" in papers[k]]
    tease = " ".join(tz) + (" Each has been reported by serious researchers. " if len(tz) > 1 else " It was reported by serious researchers. ") if tz else ""
    reads = {2: "Two", 3: "Three", 4: "Four"}.get(sum(k in shown for k in ("cluster-field", "faraday-growth", "cgm-faraday", "hvc-faraday")))
    intro = f"""<div class="intro"><h1>Is that what the sky really says?</h1>
<p class="lead">{tease}We write down what would count as an answer, then look, and publish what we find either way.</p>
{f'<p><a class="go" href="#questions">See the {n} questions</a></p>' if "questions" in on and n else ""}</div>"""
    note = ("<p class=\"skynote wrap\">Every point is a real radio source, 90,000 of the 333,174 usable ones in SPICE-RACS DR2. Magnetic fields along the way twist the source’s light, "
            f"and the direction of the twist gives the colour. The large patches are mostly the Milky Way’s own field, which we look out through.{f' {reads} of the papers here read their answers from this map.' if reads else ''}</p>") if sky else ""
    out = [masthead("", "method" in on, bool("questions" in on and shown)), f'<main id="main"><section class="hero{"" if sky else " plain"}">{intro}<div class="skybox">{sky}</div></section>{note}']
    if "claimed_and_measured" in on:
        out.append(chart(papers, shown))
    if "questions" in on and shown:
        out.append('<section class="questions wrap" id="questions" aria-label="The questions">')
        for g, h, sub in (("claims", "Claims we put to the test", "Each was published by someone else. We tested it on data the claim had not used, or by a check it had not faced."),
                          ("fields", "Magnetism we measured", "The universe is threaded with magnetic fields. How strong they are, and where they came from, is still being worked out.")):
            ks = [k for k in shown if papers[k]["group"] == g]
            if not ks:
                continue
            out.append(f'<h2>{h}</h2><p class="lead">{sub}</p>')
            for k in ks:
                p = papers[k]
                nt = len(p["tests"])
                out.append(f'<article class="q"><h3><a href="papers/{k}/">{esc(p["question"])}</a></h3><div><p class="answer">{esc(p["answer"])}</p><p>{esc(p["finding"])}</p>'
                           f'<p class="small">{state(p) + " · " if state(p) else ""}{nt} test{"s" if nt > 1 else ""}</p></div></article>')
        out.append("</section>")
    if "still_open" in on:
        ks = [o for o in data["still_open"] if o["paper"] in shown]
        if ks:
            out.append('<section class="open"><div class="wrap"><h2>Still open</h2><p class="lead">Some of the best questions are the ones the data could not settle.</p><dl>'
                       + "".join(f'<div><dt>{esc(o["q"])}</dt><dd>{esc(o["why"])} <a href="papers/{o["paper"]}/">Read the paper</a></dd></div>' for o in ks) + "</dl></div></section>")
    if "method" in on:
        out.append("""<section class="steps wrap"><h2>How an investigation runs</h2><ol>
<li><h3>Ask</h3><p>Pick a claim that could be wrong, and data that could show it.</p></li>
<li><h3>Fix the rule</h3><p>Write down the measurement, the comparison and what will count as yes, no or undecided. Date it.</p></li>
<li><h3>Look</h3><p>Only then open the data. Anything noticed afterwards is labelled as afterwards.</p></li>
<li><h3>Say what the sky said</h3><p>Publish the answer either way, with the code, the numbers and the mistakes.</p></li></ol>
<p><a class="go" href="method/">More on how we work</a></p></section>""")
    out.append("</main>" + footer(""))
    if sky:
        out.append(f'<script id="pin-data" type="application/json">{json.dumps(pins)}</script><script src="sky.js" defer></script>')
    return page(NAME, "\n".join(out), "", TAGLINE, "home")


def state(p):
    if p.get("journal"):
        return f'Published: {esc(p["journal"])}'
    if p.get("arxiv"):
        return f'Preprint, <a href="https://arxiv.org/abs/{esc(p["arxiv"])}">arXiv:{esc(p["arxiv"])}</a>'
    return ""  # no label or version number on the site (the author's choice, 26 December 2026); the PDFs keep theirs


def iso(d):
    a, m, y = d.split()
    return f"{y}-{MONTHS[m]:02d}-{int(a):02d}"


def paper(key, p, md, versions, method, questions):
    title = re.match(r"# (.+)", md).group(1).strip()
    body_md = md[md.index("\n## Abstract"):]
    body, toc = markdown(body_md)
    date, year = versions[-1][0], versions[-1][0].split()[-1]
    url = f"{BASE}/papers/{key}/"
    cite = f"Tong, T. ({year}). {title}. Pro AI Technology, {date}. {url}"
    bib = (f"@misc{{tong{year}{key.replace('-', '')},\n  author      = {{Tong, Tony}},\n  title       = {{{{{title}}}}},\n  howpublished = {{Pro AI Technology}},\n"
           f"  note        = {{{date}}},\n  year        = {{{year}}},\n  url         = {{{url}}}\n}}")
    # two dates: when the text was first drafted (papers.json) and when this version was made
    dates, first = f'<span class="nb">{esc(date)}</span>', ""
    if p.get("drafted"):
        iso(p["drafted"])  # stops the build on a mistyped date
        dates = f'First drafted <span class="nb">{esc(p["drafted"])}</span>, updated {dates}'
        first = f'<li>First draft, {esc(p["drafted"])}.</li>'
    tests = "".join(f'<tr><td>{esc(n)}</td><td>{esc(q)}</td><td>{esc(o)}</td><td><a href="{REPO}/{"blob" if pathlib.Path(c).suffix else "tree"}/main/{esc(c)}">code</a></td></tr>' for n, q, o, c in p["tests"])
    contents = "".join(f'<li><a href="#{i}">{esc(t)}</a></li>' for lv, t, i in toc if lv == 2)
    meta = (f'<meta name="citation_title" content="{esc(title)}">\n<meta name="citation_author" content="Tong, Tony">\n<meta name="citation_publication_date" content="{iso(date).replace("-", "/")}">\n'
            f'<meta name="citation_technical_report_institution" content="Pro AI Technology">\n<meta name="citation_public_url" content="{url}">\n<link rel="license" href="{CC}">\n')
    b = f"""{masthead("../../", method, questions)}
<main id="main"><div class="band"><div class="wrap"><p class="ask">{esc(p["question"])}</p><h1>{re.sub(r"[Pp]re-registered", lambda m: f'<span class="nb">{m.group(0)}</span>', inline(title))}</h1>
<p class="by">Tony Tong, Pro AI Technology{". " + state(p) if state(p) else ""}<br>{dates}</p><p class="answer">{esc(p["answer"])}</p><p class="lead">{esc(p["finding"])}</p></div></div>
<div class="sheet"><div class="wrap cols"><nav class="contents" aria-label="Contents"><h2>In this paper</h2><ol>{contents}<li><a href="#record">Tests, code and citation</a></li></ol></nav>
<article class="text">{body}
<section id="record" class="record"><h2>Tests, code and citation</h2>
<h3>Tests behind this paper</h3><div class="table"><table><thead><tr><th>Entry</th><th>Question</th><th>Outcome</th><th></th></tr></thead><tbody>{tests}</tbody></table></div>
<h3>Run it yourself</h3><p><code>{esc(p["rerun"])}</code></p><p>The inputs are public catalogues. <a href="{REPO}/blob/main/DATA.md">DATA.md</a> gives each file’s source, size and checksum.</p>
<h3>Changes</h3><ul>{"".join(f"<li>{esc(d)}. {esc(t)}</li>" for d, t in reversed(versions))}{first}</ul>
<h3>Cite this paper</h3><p>{esc(cite)}</p><pre id="bib" tabindex="0">{esc(bib)}</pre><button type="button" id="copy">Copy BibTeX</button><span id="copied" role="status"></span>
<h3>Licence</h3><p>© {year} Pro AI Technology, LLC. The text and figures of this paper are under <a href="{CC}">CC BY-NC-ND 4.0</a>: share them with credit, unchanged and not for commercial use. The code has <a href="{REPO}#licence">its own licence</a>.</p>
<p>Read the plain-text source <a href="{REPO}/blob/main/papers/{key}/README.md">on GitHub</a>, or <a href="{REPO}/issues">report a mistake</a>.</p></section></article></div></div></main>
{footer("../../")}
<script>document.getElementById('copy').addEventListener('click',function(){{var p=document.getElementById('bib'),s=document.getElementById('copied');navigator.clipboard.writeText(p.textContent).then(function(){{s.textContent='Copied'}},function(){{getSelection().selectAllChildren(p);s.textContent='Selected: press Ctrl or Cmd and C'}})}});</script>"""
    return title, page(f"{title} | {NAME}", b, "../../", p["finding"], "paper", meta, f"papers/{key}/"), body


METHOD = f"""<div class="band"><div class="wrap"><h1>How we work</h1><p class="lead">It is easy to find a pattern in the sky after you have seen it. Most of what follows is there to stop us fooling ourselves.</p></div></div>
<div class="sheet"><div class="wrap"><article class="text">
<h2>The rule comes first</h2><p>Before a test runs, its measurement, its comparison and its decision levels are written down with a date. The decision is then read off, not argued for. A test can also end undecided, and many do. The dated records are kept in a private repository and are available on request; each paper says what was fixed in advance.</p>
<h2>Chance is measured, not assumed</h2><p>To learn how often luck alone would give the same result, we repeat the measurement where the effect cannot be: on the same sky with the clusters turned to other places, or with the redshifts shuffled among the sources. A result is judged by how far it stands clear of those.</p>
<p>That distance is given in σ, one typical chance wobble. At 1σ or 2σ, luck is a fair explanation. At 3σ it would take several hundred tries for chance to do the same, and at 5σ more than a million.</p>
<h2>What came after is marked</h2><p>Checks thought of once the answer is known are useful, but they are weaker evidence. The papers label them as made after the result.</p>
<h2>Negative answers are published</h2><p>Most of the claims tested here did not show up. That is reported as plainly as a detection, with the size of effect the data can rule out.</p>
<h2>An AI system does much of the work</h2><p>Claude, made by Anthropic, searches the literature, writes and runs the analysis code, makes the figures and drafts the text. It also writes each test’s decision rule. Tony Tong chooses the questions, directs the work and takes responsibility for it. The AI system is not an author, because it cannot take responsibility. Anthropic took no part. In the papers the author calls the system Kristy AI Birkeland, after Kristian Birkeland, who explained the northern lights.</p>
<h2>Where each paper stands</h2><p>The papers are public here and not yet on arXiv or in a journal, unless the line under the title says so: <strong>Preprint</strong> means also posted on arXiv, and <strong>Published</strong> means accepted by a journal after peer review. Each paper’s declaration of AI use says whether the author has finished reviewing it.</p><p>Each paper keeps one address for good. When it changes, the date under its title moves on and the change is listed at the end of the paper.</p>
<h2>Check us</h2><p>The <a href="{REPO}">code, results and data list</a> are public, and several papers can be rerun with one command. If you find a mistake, please <a href="{REPO}/issues">open an issue</a>.</p>
</article></div></div>"""


def build(papers_dir, out):
    data = json.loads((SITE / "papers.json").read_text(encoding="utf-8"))
    papers = data["papers"]
    c = control(papers)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    (out / ".nojekyll").write_text("")
    for d in ("fonts", "assets"):
        shutil.copytree(SITE / d, out / d)
    shutil.copy(SITE / "style.css", out)
    if c["site"] == "off":
        b = f'<main class="closed"><h1>{NAME}</h1><p class="lead">{esc(c["closed_message"])}</p></main>'
        for f in ("index.html", "404.html"):
            (out / f).write_text(page(NAME, b, "/cosmology-public/" if f[0] == "4" else "", NAME, "home", index=False).replace(f'<link rel="alternate" type="application/atom+xml" title="{NAME}" href="{"/cosmology-public/" if f[0] == "4" else ""}feed.xml">\n', ""), encoding="utf-8")
        shutil.rmtree(out / "assets")
        (out / "assets").mkdir()
        shutil.copy(SITE / "assets" / "icon.svg", out / "assets")
        print("site is OFF: only the closing page was built")
        return
    shown = [k for k in papers if c["papers"][k] == "show"]
    method = c["sections"]["method"] == "show"
    questions = c["sections"]["questions"] == "show" and bool(shown)
    shutil.copy(SITE / "sky.js", out)
    titles, entries, urls = {}, [], [""]
    for k in shown:
        src = papers_dir / k
        md = (src / "README.md").read_text(encoding="utf-8")
        ver = data["versions"].get(k, data["versions"]["default"])
        d = out / "papers" / k
        d.mkdir(parents=True)
        titles[k], doc, _ = paper(k, papers[k], md, ver, method, questions)
        (d / "index.html").write_text(doc, encoding="utf-8")
        for f in src.glob("*.svg"):
            shutil.copy(f, d)
        urls.append(f"papers/{k}/")
        entries.append((iso(ver[-1][0]), k, titles[k], f'{papers[k]["answer"]}. {papers[k]["finding"]}'))
    (out / "index.html").write_text(home(data, shown, c, titles), encoding="utf-8")
    if method:
        (out / "method").mkdir()
        (out / "method" / "index.html").write_text(page(f"How we work | {NAME}", masthead("../", True, questions) + f'<main id="main">{METHOD}</main>' + footer("../"), "../",
                                                        "How the tests are fixed in advance, run and reported.", "paper", path="method/"), encoding="utf-8")
        urls.append("method/")
    r404 = "/cosmology-public/"
    (out / "404.html").write_text(page(f"Not found | {NAME}", masthead(r404, method, questions) + f'<main id="main" class="closed"><h1>Empty sky</h1><p class="lead">There is no page at this address. <a href="{r404}">Go to the front page</a>.</p></main>', r404, "Page not found.", "home", index=False), encoding="utf-8")
    entries.sort(reverse=True)
    (out / "feed.xml").write_text('<?xml version="1.0" encoding="utf-8"?>\n<feed xmlns="http://www.w3.org/2005/Atom">'
                                  f'<title>{NAME}</title><id>{BASE}/</id><link href="{BASE}/"/><link rel="self" href="{BASE}/feed.xml"/><updated>{(entries or [("2026-12-25",)])[0][0]}T00:00:00Z</updated><author><name>Tony Tong</name></author>'
                                  + "".join(f'<entry><title>{esc(t)}</title><id>{BASE}/papers/{k}/</id><link href="{BASE}/papers/{k}/"/><updated>{d}T00:00:00Z</updated><summary>{esc(s)}</summary></entry>' for d, k, t, s in entries)
                                  + "</feed>\n", encoding="utf-8")
    (out / "sitemap.xml").write_text('<?xml version="1.0" encoding="utf-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">' + "".join(f"<url><loc>{BASE}/{u}</loc></url>" for u in urls) + "</urlset>\n", encoding="utf-8")
    hidden = [k for k in papers if k not in shown] + [s for s in SECTIONS if c["sections"][s] == "hide"]
    print(f"site is ON: {len(shown)} papers;", "hidden: " + ", ".join(hidden) if hidden else "nothing hidden")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--papers", default="papers")
    ap.add_argument("--out", default="_site")
    a = ap.parse_args()
    build(pathlib.Path(a.papers), pathlib.Path(a.out))
