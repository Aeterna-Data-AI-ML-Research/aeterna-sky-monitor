"""Render public dashboard articles from the canonical discovery records."""

import argparse
from html import escape
from pathlib import Path
import posixpath
import re
from urllib.parse import urlsplit

from markdown_it import MarkdownIt


ROOT = Path(__file__).resolve().parents[1]
RECORDS = Path("docs/discoveries/variable-stars")
GITHUB_ORG = "https://github.com/Aeterna-Data-AI-ML-Research"
ARTICLES = {
    "wfi01-820": ("WFI01-820", "card_WFI01_820.png"),
    "wfi09-184508": ("WFI09-184508", "card_WFI09_184508.png"),
    "wfi09-212287": ("WFI09-212287", "card_WFI09_212287.png"),
    "lmc-1272": ("LMC-1272", "card_LMC_1272.png"),
    "wfi09-180283": ("WFI09-180283", "map.svg"),
    "wfi09-2986": ("WFI09-2986", "sprint12_alternation.svg"),
}
ILLUSTRATIONS = {
    "wfi01-820": "Blue-white star with luminous arcs around it",
    "wfi09-184508": "Luminous white star with bright arcs against a crowded star field",
    "wfi09-212287": "Blue-white star with a smaller golden point of light in the background",
    "lmc-1272": "Orange star with a textured surface against a dense star field",
}
FINDER_CENTERS = {
    "wfi09-184508": ("51.32033%", "48.38291%"),
    "wfi09-212287": ("51.78886%", "45.21807%"),
    "lmc-1272": ("50.11853%", "50.16024%"),
    "wfi09-2986": ("49.97236%", "49.90840%"),
}


def report_url(href, source, embedded_reports):
    url = urlsplit(href)
    if not url.path or url.scheme or url.netloc:
        return href

    target = Path(posixpath.normpath((source.parent / url.path).as_posix()))
    if target in embedded_reports:
        return "#" + (url.fragment or "manuscript")
    if target.parent == source.parent / "files":
        if not (ROOT / target).is_file():
            raise FileNotFoundError(target)
        return "../../../" + target.as_posix()
    return f"github:{target.as_posix()}" + (
        f"#{url.fragment}" if url.fragment else ""
    )


def render_markdown(markdown, source, embedded_reports, section_id=None):
    tokens = markdown.parse((ROOT / source).read_text(encoding="utf-8"))
    for index, token in enumerate(tokens):
        if token.type == "heading_open":
            level = int(token.tag[1])
            if level == 1 and section_id:
                token.attrSet("id", section_id)
            else:
                title = tokens[index + 1].content.lower()
                token.attrSet("id", re.sub(r"[^\w\s-]", "", title).replace(" ", "-"))
            if section_id:
                token.tag = tokens[index + 2].tag = f"h{level + 1}"
        elif token.type == "inline":
            for child in token.children:
                if child.type == "link_open":
                    href = report_url(child.attrGet("href"), source, embedded_reports)
                    if href.startswith("github:"):
                        child.attrSet("data-github", href.removeprefix("github:"))
                        href = GITHUB_ORG
                    child.attrSet("href", href)
                elif child.type == "image":
                    href = report_url(child.attrGet("src"), source, embedded_reports)
                    if href.startswith("github:"):
                        raise ValueError(f"embedded image is outside article files: {href}")
                    child.attrSet("src", href)
        elif token.type == "th_open":
            token.attrSet("scope", "col")

    # The page template owns the source title. Embedded reports retain their headings.
    if not section_id:
        if tokens[0].tag != "h1":
            raise ValueError(f"{source} must begin with its title")
        tokens = tokens[3:]
    return markdown.renderer.render(tokens, markdown.options, {})


def render_article_media(slug, name, source, reports):
    if slug == "wfi09-180283":
        return """<div class="article-media article-media-pair" id="closer-look">
        <figure class="article-media-figure">
          <img src="../../images/wfi09-180283-finder.png" width="960" height="540" alt="A teal ring marks WFI09-180283 in a Roman F146 exposure">
          <figcaption><span>Roman WFI09 / F146 · Native pixels</span><a href="../../images/lmc-five-sources.png">Sky map ↗</a></figcaption>
        </figure>
        <figure class="article-media-figure">
          <img src="../../images/wfi09-180283-illustration.jpg" width="1672" height="941" alt="Illustration of a silvery blue star with a luminous rim">
          <figcaption>AI illustration · Stellar color and appearance are uncertain</figcaption>
        </figure>
      </div>"""
    if slug == "wfi09-2986":
        finder = report_url("files/finder.png", source, reports)
        phased = report_url("files/phased_images.png", source, reports)
        x, y = FINDER_CENTERS[slug]
        return f"""<div class="article-media article-media-pair" id="closer-look">
        <figure class="article-media-figure" id="wfi09-2986-finder">
          <div class="source-finder">
            <img src="{finder}" width="960" height="540" alt="Calibrated Roman F146 crop with WFI09-2986 at the center">
            <a class="source-finder-link" href="#discovery-card" aria-label="See the WFI09-2986 light curve" style="--finder-x: {x}; --finder-y: {y}">
              <span class="source-finder-ring" aria-hidden="true"></span>
              <span class="source-finder-tag">WFI09-2986 <span aria-hidden="true">→</span></span>
            </a>
          </div>
          <figcaption><span>Roman WFI09 / F146 · Native pixels</span><a href="../../sky-map/">Sky map ↗</a></figcaption>
        </figure>
        <figure class="article-media-figure">
          <a href="{phased}"><img src="{phased}" width="2224" height="616" alt="Phased native-pixel stamps of WFI09-2986 at the static, 4.2 h, 8.4 h and 2.1 h components"></a>
          <figcaption>Combined 522-visit phased pixels · Sprint 13</figcaption>
        </figure>
      </div>"""
    marker_style = ""
    if slug == "wfi01-820":
        poster = "../../images/wfi01-820-illustration.jpg"
        animation = "../../images/wfi01-820-illustration.gif"
        finder_image = "../../images/wfi01-820-finder.png"
        finder_alt = "Calibrated Roman near-infrared image showing source 820 and surrounding stars in the Large Magellanic Cloud"
        finder_label = "Roman WFI01 / F146 finder"
    else:
        poster = report_url("files/illustration.jpg", source, reports)
        animation = report_url("files/illustration.gif", source, reports)
        finder_image = report_url("files/finder.png", source, reports)
        finder_alt = f"Calibrated Roman near-infrared finder stack showing {name} and surrounding stars in the Large Magellanic Cloud"
        finder_label = "Roman WFI09 / F146 finder stack"
        x, y = FINDER_CENTERS[slug]
        marker_style = f' style="--finder-x: {x}; --finder-y: {y}"'
    finder = f"""
        <figure class="article-media-figure" id="{slug}-finder">
          <div class="source-finder">
            <img src="{finder_image}" width="960" height="540" loading="lazy" alt="{escape(finder_alt)}">
            <a class="source-finder-link" href="#discovery-card" aria-label="See the {name} discovery card"{marker_style}>
              <span class="source-finder-ring" aria-hidden="true"></span>
              <span class="source-finder-tag">{name} <span aria-hidden="true">→</span></span>
            </a>
          </div>
          <figcaption><span>{finder_label}</span><a href="{finder_image}">Full image <span aria-hidden="true">↗</span></a></figcaption>
        </figure>"""
    description = escape(f"Artist’s illustration of {name}. {ILLUSTRATIONS[slug]}.")
    return f"""<div class="article-media article-media-pair" id="closer-look">{finder}
        <figure class="article-media-figure" id="illustration">
          <img id="illustration-image" src="{poster}" data-animation-src="{animation}" alt="{description}" width="2720" height="1530" loading="lazy">
          <figcaption>
            <span>Artist’s illustration of {name}</span>
            <span role="status"></span>
            <button class="source-animation-control" type="button" aria-controls="illustration-image" hidden>Play animation</button>
          </figcaption>
        </figure>
      </div>"""


def render_article(markdown, slug, name, card):
    source = RECORDS / slug / "README.md"
    manuscript_name = "MANUSCRIPT_ROMAN_WFI01_SOURCE_820.md" if slug == "wfi01-820" else "MANUSCRIPT.md"
    manuscript = source.with_name(manuscript_name)
    reports = (manuscript,)
    body = render_markdown(markdown, source, reports)
    manuscript_html = render_markdown(markdown, manuscript, reports, "manuscript")
    image = "../../../" + (source.parent / "files" / card).as_posix()
    alt = f"Finder images, difference map, and photometry for {name}"
    width, height = 3720, 3420
    if slug == "wfi09-180283":
        alt = "Phased difference images of WFI09-180283 and period weights under different pixel masks"
        width, height = 1040, 826
    if slug == "wfi09-2986":
        alt = "WFI09-2986 F146 light curve and alternating-minima test on 522 visits"
        width, height = 980, 730
    if slug == "wfi01-820":
        alt = "Calibrated Roman F146 finder image and phase-folded 1.59-hour light curve for WFI01-820"
        width, height = 1440, 1600
    media = render_article_media(slug, name, source, reports)
    return f"""<!doctype html>
<!-- Generated by scripts/render_dashboard_articles.py. Edit the source Markdown. -->
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{name} · Aeterna Sky Monitor</title>
  <link rel="icon" href="../../favicon.svg" type="image/svg+xml">
  <link rel="stylesheet" href="../../dashboard.css">
  <link rel="stylesheet" href="../../roman-theme.css">
  <link rel="stylesheet" href="../../article.css">
  <script src="../../repository.js" defer></script>
  <script src="../../finder-animation.js" defer></script>
</head>
<body class="roman-site">
  <a class="skip" href="#article">Skip to article</a>
  <header class="mast"><div class="mast-inner">
    <a class="brand" href="../../"><span class="aperture" aria-hidden="true"></span>Aeterna Sky Monitor</a>
    <nav class="site-links" aria-label="Main navigation">
      <a href="../../#framework">Framework</a>
      <a href="../../#discoveries">Candidates</a>
      <a href="../../#research-notes">Notes</a>
      <a href="../../#dashboard">Dashboard</a>
      <a class="repo" href="{GITHUB_ORG}" data-github="">GitHub <span aria-hidden="true">↗</span></a>
    </nav>
  </div></header>
  <main class="article-page" id="article" tabindex="-1">
    <p class="article-back"><a href="../../#discoveries">← Campaign 1 · Large Magellanic Cloud</a></p>
    <article aria-labelledby="article-title">
      <header class="article-head">
        <h1 id="article-title">{name}</h1>
        <nav class="article-contents" aria-label="Article sections">
          <a href="#closer-look">Closer look</a>
          <a href="#discovery-card">Discovery card</a>
          <a href="#manuscript">Manuscript</a>
          <a href="#files">Files</a>
        </nav>
      </header>
      {media}
      <div class="article-summary">
        <div class="article-summary-copy">
          {body.rstrip()}
        </div>
        <figure class="article-figure" id="discovery-card">
          <a href="{image}"><img src="{image}" alt="{escape(alt)}" width="{width}" height="{height}" loading="lazy"></a>
          <figcaption><a href="{image}">Open the full-resolution discovery card <span aria-hidden="true">↗</span></a></figcaption>
        </figure>
      </div>
      <section class="article-report" aria-labelledby="manuscript">
{manuscript_html}</section>
    </article>
    <footer class="site-foot"><a href="../../#discoveries">← All candidates</a></footer>
  </main>
</body>
</html>
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    output = parser.parse_args().output
    markdown = MarkdownIt("commonmark", {"html": False}).enable("table")
    markdown.renderer.rules["table_open"] = lambda *_: (
        '<div class="article-table" role="region" aria-label="Measurements" tabindex="0">\n<table>\n'
    )
    markdown.renderer.rules["table_close"] = lambda *_: "</table>\n</div>\n"
    for slug, (name, card) in ARTICLES.items():
        destination = output / slug / "index.html"
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(render_article(markdown, slug, name, card), encoding="utf-8")


if __name__ == "__main__":
    main()
