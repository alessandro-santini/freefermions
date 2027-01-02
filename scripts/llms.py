"""
Write the documentation as plain Markdown for language models (https://llmstxt.org).

Run it in the root of the repository after `zensical build`. In `site/` it adds `llms.txt`, a list of the
pages, `llms-full.txt`, all of them in one file, `llms-api.txt`, the conventions and a short reference of
the API, and `index.md` next to each `index.html`. The text comes from `docs/` in the order of `mkdocs.yml`, and the API from the docstrings of `src/`. It stops with an
error if a link is broken, or if the API is not that of the website.
"""

import re
import sys
import textwrap
import tomllib
from pathlib import Path

import griffe
import yaml

DOCS, SITE = Path("docs"), Path("site")
CONFIG = yaml.safe_load(Path("mkdocs.yml").read_text(encoding="utf-8"))
PROJECT = tomllib.loads(Path("pyproject.toml").read_text(encoding="utf-8"))["project"]
CITATION = yaml.safe_load(Path("CITATION.cff").read_text(encoding="utf-8"))
URL = CONFIG["site_url"]
PACKAGE = griffe.load("freefermions", search_paths=["src"], docstring_parser="numpy")

CODE = re.compile(r"(^```.*?^```[^\n]*$|`[^`\n]+`)", re.M | re.S)
FIRST_SENTENCE = re.compile(r".*?(?:\.(?=\s+[A-Z])|\Z)", re.S)
SITE_IDS = {}  # the page of each object of the API, by its full name
for html in sorted(SITE.glob("api/**/index.html")):
    for name in re.findall(r'<h\d[^>]* id="?(freefermions\.[\w.]+)', html.read_text("utf-8")):
        SITE_IDS[name] = f"{html.parent.relative_to(SITE).as_posix()}/#{name}"


def outside_code(function, text):
    """Apply the function to the text, but not to the code in it."""
    parts = CODE.split(text)
    return "".join(part if i % 2 else function(part) for i, part in enumerate(parts))


# ---------- API ----------
def get(name):
    obj = PACKAGE[name.removeprefix("freefermions.")]
    return obj.final_target if obj.is_alias else obj


def item(element, description):
    name = f"`{element.name}`" if getattr(element, "name", None) else ""
    kind = f"`{element.annotation}`" if element.annotation else ""
    default = getattr(element, "default", None)
    head = ", ".join(x for x in (name, kind, default and f"default `{default}`") if x)
    return textwrap.indent(f"{head}: {description.strip()}", "  ").replace("  ", "- ", 1)


def docstring(obj, short=False):
    """The docstring in Markdown. If short, only its first paragraph and the attributes."""
    blocks = []
    for section in obj.docstring.parsed if obj.docstring else []:
        kind, value = section.kind.value, section.value
        if short and kind not in ("text", "attributes"):
            continue
        if kind == "text":
            if not short:
                blocks.append(value)
            elif not blocks:
                blocks.append(value.split("\n\n")[0])
        elif kind == "examples":
            code = [text if k.value == "text" else f"```python\n{text}\n```" for k, text in value]
            blocks.append("\n\n".join(["**Examples**", *code]))
        elif kind == "admonition":
            blocks.append(f"**{section.title or value.kind.title()}**\n\n{value.description}")
        elif isinstance(value, list):  # parameters, returns, attributes, raises, warns
            lines = [
                item(
                    element,
                    FIRST_SENTENCE.match(element.description)[0] if short else element.description,
                )
                for element in value
            ]
            blocks.append(f"**{section.title or kind.title()}**\n\n" + "\n".join(lines))
        else:
            sys.exit(f"{obj.path}: unknown section of a docstring: {kind}")
    return "\n\n".join(blocks)


def api(name, members, short=False, level=2):
    """The signature and the docstring of an object, and of its public members."""
    obj = get(name)
    text = f"{'#' * level} {name}\n\n"
    if obj.is_function or obj.is_class:
        decorator = "@classmethod\n" if "classmethod" in obj.labels else ""
        text += f"```python\n{decorator}{obj.signature()}\n```\n\n"
    text += docstring(obj, short) + "\n\n"
    for key, member in obj.members.items():
        if key in members if members else f"{name}.{key}" in SITE_IDS:
            assert not member.is_alias, member.path
            text += api(f"{name}.{key}", None, short, level + 1)
    return text


def directive(match, short):
    members = re.search(r"members: \[(.*)\]", match[2] or "")
    return api(match[1], members and members[1].split(", "), short)


# ---------- Pages ----------
def page_url(path):
    """guide/index.md -> guide/, guide/magic.md -> guide/magic/"""
    return re.sub(r"(^|/)index/$", r"\1", path.removesuffix(".md") + "/")


def link(path):
    """Replace the relative links of a page, and the references to the API, with the URL on the website."""

    def relative(match):
        target, _, anchor = match[1].partition("#")
        if re.match(r"\w+:", match[1]):
            return match[0]
        full = (
            (DOCS / path).parent.joinpath(target).resolve() if target else (DOCS / path).resolve()
        )
        target = page_url(full.relative_to(DOCS.resolve()).as_posix())
        return f"]({URL}{target}{anchor and '#' + anchor})"

    def reference(match):
        return f"]({URL}{SITE_IDS[match[1]]})"

    return lambda text: re.sub(
        r"\]\[(freefermions\.[\w.]+)\]", reference, re.sub(r"\]\(([^)\s]+)\)", relative, text)
    )


def clean(text):
    """Without the HTML and the syntax of MkDocs. Of a figure only the description remains."""
    text = re.sub(r"!\[[^]]*\]\([^)]*#only-dark\)(\{[^}]*\})?\n?", "", text)
    text = re.sub(r"!\[(?:png|svg)?\]\([^)]*\)\n?", "", text)
    text = re.sub(r"!\[([^]]+)\]\([^)]*\)(\{[^}]*\})?", r"*Figure: \1.*", text)
    return re.sub(r"</?details[^>]*>|<summary[^>]*>", "", text.replace("</summary>", ":"))


def admonition(match):
    body = textwrap.dedent(match[3]).strip()
    return (
        textwrap.indent(f"**{match[1].title()}: {match[2]}**\n\n{body}", "> ", lambda _: True)
        + "\n\n"
    )


def page(path, short=False):
    """Title, description and Markdown of a page of docs/, with the docstrings or their short form."""
    source = (DOCS / path).read_text(encoding="utf-8")
    meta, text = {}, source
    if source.startswith("---\n"):
        header, text = source[4:].split("\n---\n", 1)
        meta = yaml.safe_load(header)
    text = re.sub(r'^!!! (\w+) "(.*)"\n((?:    .*\n|\n)+)', admonition, text, flags=re.M)
    title, text = re.match(r"\s*# ([^\n]*)\n(.*)", text, re.S).groups()
    if path == "index.md":
        title = CONFIG["site_name"]  # a logo on the website
    text = re.sub(
        r"^::: (\S+)\n((?:    .*\n)*)", lambda m: directive(m, short), text + "\n", flags=re.M
    )
    text = outside_code(link(path), outside_code(clean, text))
    text = outside_code(lambda part: re.sub(r"\n{3,}", "\n\n", part), text).strip()
    description = meta.get("description", CONFIG["site_description"])
    markdown = f"# {title}\n\n> {description}\n\nSource: {URL}{page_url(path)}\n\n{text}\n"
    return title, description, markdown


def paths(nav):
    for entry in nav:
        for value in entry.values():
            yield from [value] if isinstance(value, str) else paths(value)


def main():
    about = (
        f"- Version {PROJECT['version']}, for Python {PROJECT['requires-python']}: "
        f"`pip install {PROJECT['name']}`. The documentation is that of the branch `main`, "
        f"which can be ahead of this version: see the [changelog]({CONFIG['repo_url']}/blob/main/CHANGELOG.md).\n"
        f"- License: [{PROJECT['license']}]({CONFIG['repo_url']}/blob/main/LICENSE).\n"
        f"- To cite it: https://doi.org/{CITATION['doi']}.\n"
        f"- Source code: {CONFIG['repo_url']}.\n"
    )
    head = f"# {CONFIG['site_name']}\n\n> {CONFIG['site_description']}\n\n{about}"

    full = head
    sections = {"Pages": ""}  # the pages that are in no section of the menu
    for entry in CONFIG["nav"]:
        ((section, value),) = entry.items()
        section = section if isinstance(value, list) else "Pages"
        for path in paths([entry]):
            title, description, markdown = page(path)
            (SITE / page_url(path) / "index.md").write_text(markdown, encoding="utf-8")
            line = f"- [{title}]({URL}{page_url(path)}index.md): {description}\n"
            sections[section] = sections.get(section, "") + line
            full += f"\n---\n\n{markdown}"
    api_pages = next(list(paths([entry])) for entry in CONFIG["nav"] if "API" in entry)
    short = head + "".join(
        f"\n---\n\n{page(path, short=True)[2]}" for path in ["guide/conventions.md", *api_pages]
    )
    sections["Pages"] += (
        f"- [llms-api.txt]({URL}llms-api.txt): The conventions, and the signature and a short description "
        "of each class and function, in one file.\n"
    )
    sections["Pages"] += f"- [llms-full.txt]({URL}llms-full.txt): All the pages in one file.\n"
    llms = head + "".join(f"\n## {section}\n\n{lines}" for section, lines in sections.items())
    (SITE / "llms.txt").write_text(llms, encoding="utf-8")
    (SITE / "llms-api.txt").write_text(short, encoding="utf-8")
    (SITE / "llms-full.txt").write_text(full, encoding="utf-8")

    errors = [
        f"not in {file}: {name}"
        for file, text in {"llms-api.txt": short, "llms-full.txt": full}.items()
        for name in SITE_IDS
        if f"# {name}\n" not in text
    ]
    for target, anchor in sorted(
        set(re.findall(rf"\]\({re.escape(URL)}([^)#]*)(?:#([^)]*))?\)", llms + short + full))
    ):
        file = SITE / target / ("index.html" if target.endswith("/") or not target else "")
        if not file.is_file() or (
            anchor and not re.search(rf'id="?{re.escape(anchor)}[" >]', file.read_text("utf-8"))
        ):
            errors.append(f"broken link: {target}#{anchor}")
    if errors or not SITE_IDS:
        sys.exit("\n".join(errors) or "no API in site/: run zensical build first")
    print(
        f"llms-api.txt: {len(short.encode()) // 1000} kB, llms-full.txt: {len(full.encode()) // 1000} kB, "
        f"{len(SITE_IDS)} objects of the API"
    )


if __name__ == "__main__":
    main()
