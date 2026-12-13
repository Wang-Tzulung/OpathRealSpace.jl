"""Check the standalone docs or the full VitePress site before publication."""
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin, urlsplit, unquote
import sys

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else "docs/site/.vitepress/dist").resolve()
BASE = "/Opath-docs/" if (ROOT / "frontend").is_dir() else "/"


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.ids, self.links, self.toggle = set(), [], []
        self.lang = None
        self.feed(path.read_text(encoding="utf-8"))

    def handle_starttag(self, tag, attrs):
        attr = dict(attrs)
        if tag == "html":
            self.lang = attr["lang"]
        if "id" in attr:
            self.ids.add(attr["id"])
        if "lang-toggle" in attr.get("class", "").split():
            self.toggle.append(attr["href"])
        for key in ("href", "src"):
            if tag in ("a", "link", "script", "img") and attr.get(key):
                self.links.append(attr[key])


def check():
    pages = {f: Page(f) for f in ROOT.rglob("*.html")}
    assert ROOT / "index.html" in pages
    for path, page in pages.items():
        rel = path.relative_to(ROOT).as_posix()
        for link in page.links:
            url = urlsplit(urljoin(BASE + rel, link))
            if url.netloc or url.scheme:
                continue
            assert url.path.startswith(BASE), (rel, link)
            target = (ROOT / unquote(url.path[len(BASE):])).resolve()
            if target.is_dir():
                target /= "index.html"
            assert ROOT in target.parents and target.is_file(), (rel, link)
            if url.fragment and target in pages:
                assert unquote(url.fragment) in pages[target].ids, (rel, link)
    for lang, other in (("en", "zh"), ("zh", "en")):
        folder = ROOT / "realspace" / lang
        paths = sorted(folder.rglob("index.html"))
        assert len(paths) == 7
        for path in paths:
            page = pages[path]
            suffix = path.relative_to(folder)
            sibling = ROOT / "realspace" / other / suffix
            assert page.lang.startswith(lang), path
            assert page.ids == pages[sibling].ids, path
            assert page.toggle == [BASE + sibling.relative_to(ROOT).as_posix()[:-10]], path
        api = pages[folder / "reference/api/index.html"]
        assert len([key for key in api.ids if key.startswith("OpathRealSpace.")]) == 19
    print(f"Validated {len(pages)} HTML files, local URLs, anchors and RealSpace translations.")


if __name__ == "__main__":
    check()
