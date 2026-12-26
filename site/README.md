# The website

https://proaitech.github.io/cosmology-public/ is built from this folder and `papers/`. GitHub rebuilds it a minute or two after any change to either.

## Turning things on and off

Edit [`control.json`](control.json) on GitHub (the pencil icon), then commit.

| To do this | Change |
|---|---|
| Close the whole site | `"site": "on"` to `"off"`. Visitors see only the closing message, which you can also edit there. |
| Hide a paper | its line under `papers` from `"show"` to `"hide"`. It leaves the pages, the chart, the globe, the feed and the site map. |
| Hide a part of the front page | its line under `sections`. `method` also removes the page "How we work". |

If a word is mistyped the build stops with a message under the Actions tab, and the site that is already online stays as it was.

**What the switches do not do.** This repository is public, so a hidden paper can still be read in `papers/` and in the history. Anything that must stay private should not be put here at all. To take the site down completely, use Settings, then Pages, then Unpublish site.

## Adding or updating a paper

1. Put its text in `papers/<key>/README.md` with its figures beside it.
2. Give it a record in [`papers.json`](papers.json): question, answer, finding, tests, how to rerun it, and `drafted`, the date of its first draft. When a paper goes on arXiv add `"arxiv": "2601.01234"`; when a journal accepts it add `"journal": "name, volume, page"`.
3. For a new version, add a line under `versions`, for example `"giant-arc": [["25 December 2026", "First public version."], ["3 January 2027", "What changed."]]`.
4. Add the key to `control.json`.

To look at it first: `python3 site/build.py`, then open a local server in `_site`.

## Files

`build.py` makes the pages (Python's standard library only). `style.css` and `sky.js` are the look and the turning sky. `assets/sky.bin` holds 90,000 random sources of the SPICE-RACS DR2 catalogue (Thomson et al. 2026, CSIRO, CC BY 4.0), five bytes each: right ascension, sine of declination, and rotation measure compressed to one byte; `make_sky.py` writes it. The fonts are STIX Two Text and Hanken Grotesk, under the SIL Open Font License (`fonts/OFL-*.txt`). The licence shown on each paper, CC BY-NC-ND 4.0, is set once at the top of `build.py`.
