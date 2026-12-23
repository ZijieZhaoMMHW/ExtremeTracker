"""Generate MATLAB pages from the Julia prose and executable MATLAB sections."""
import argparse
import base64
from pathlib import Path
import re

import nbformat

from build_notebooks import read_cells

NOTEBOOKS = Path(__file__).resolve().parent
GUIDES = NOTEBOOKS.parent / "examples" / "matlab"
FIGURE = re.compile(r'emit_figure\(fig,\s*"([0-9]{2}_\w+)"\)')
SAVE = re.compile(r"style\.save\(gcf,'([0-9]{2}_\w+)'\);")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def render(source, script):
    cells = read_cells(source)
    chunks = re.split(r"(?m)^%% (.+)\n", script.read_text())
    headings, sections = chunks[1::2], chunks[2::2]
    require(not chunks[0].strip() and len(cells) == 2 * len(sections) + 1,
            f"Unexpected number of sections in {script.name}")
    parts = []
    for i, (heading, section) in enumerate(zip(headings, sections)):
        prose, code = cells[2*i:2*i+2]
        require(prose.cell_type == "markdown" and code.cell_type == "code",
                f"Expected alternating cells in {source.name}")
        text = prose.source
        require(f"## {heading}" in text.splitlines(), f"Unmatched heading in {script.name}: {heading}")
        if i == 0:
            title, body = text.split("\n\n", 1)
            parts.extend([title, f"[MATLAB index](README.md) · [Run the full script](code/{script.name}) · "
                          f"[Julia notebook](../../notebooks/{source.stem}.ipynb)", body])
        else:
            parts.append(text)
        parts.append("```matlab\n" + section.strip() + "\n```")
        names = FIGURE.findall(code.source)
        require(names == SAVE.findall(section), f"Different plots in {script.name}: {heading}")
        for name in names:
            parts.append(f"![{heading.split('. ',1)[-1]}](figures/{name}.png)")
    require(cells[-1].cell_type == "markdown", f"Missing summary in {source.name}")
    parts.append(cells[-1].source)
    return "\n\n".join(parts).replace("](animations/", "](../../notebooks/animations/") + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify prose, code and figure pairing without writing.")
    check = parser.parse_args().check
    count = 0
    for source in sorted(NOTEBOOKS.glob("[0-9][0-9]_*.jl")):
        script, = (GUIDES / "code").glob(f"walk_{source.name[:2]}_*.m")
        page = GUIDES / (script.stem.removeprefix("walk_") + ".md")
        text = render(source, script)
        if check:
            require(page.read_text() == text, f"Rebuild {page.name}")
            data = nbformat.read(source.with_suffix(".ipynb"), as_version=4)
            require([(c.cell_type,c.source) for c in data.cells] ==
                    [(c.cell_type,c.source) for c in read_cells(source)], f"Rebuild {source.stem}.ipynb")
            nbformat.validate(data)
            for cell in data.cells:
                if cell.cell_type != "code":
                    continue
                require(cell.execution_count is not None and not any(
                    o.output_type == "error" for o in cell.outputs), f"Execute {source.stem}.ipynb")
                expected = FIGURE.findall(cell.source)
                images = [o.data["image/png"] for o in cell.outputs if "image/png" in o.get("data", {})]
                require(len(images) == len(expected), f"Check plots in {source.stem}, cell {cell.execution_count}")
                for name, image in zip(expected, images):
                    require(base64.b64decode(image) == (NOTEBOOKS / "figures" / f"{name}.png").read_bytes(),
                            f"Re-export notebook figure {name}")
            for name in SAVE.findall(script.read_text()):
                for folder in (GUIDES, NOTEBOOKS):
                    require((folder / "figures" / f"{name}.png").is_file(), f"Missing figure {name} in {folder}")
        else:
            page.write_text(text)
        count += 1
    print(f"{'Checked' if check else 'Built'} {count} paired walkthroughs")


if __name__ == "__main__":
    main()
