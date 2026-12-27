"""Build the versioned static site in a new directory, without network access."""
from pathlib import Path
import shutil
import sys
import re

root = Path(__file__).resolve().parents[1]
site = Path(sys.argv[1] if len(sys.argv) > 1 else "_site").resolve()
version = re.search(r'^version: "([^"]+)"', (root / "CITATION.cff").read_text(), re.M)[1]
project = "https://github.com/RobMaaskant/CAESAR-OpenCBFM"
tag = "v" + version
site.mkdir(parents=True, exist_ok=False)


def copy(source, dest):
    if source.is_symlink() or not source.resolve().is_relative_to(root):
        raise ValueError(source)
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, dest)


for src in (root / "docs").iterdir():
    if src.suffix in {".js", ".css", ".png", ".pdf", ".html"}:
        copy(src, site / src.name)
for pattern in ("examples/*/*.m", "examples/*/*.mat", "validation/plots/*.png",
                "validation/EMBRACE-comparison.csv", "validation/LOFAR-convergence.csv",
                "validation/dense_loops.mat", "validation/plate_meshes.mat",
                "validation/reproduction/timings.csv", "validation/reproduction/differences.csv"):
    for src in root.glob(pattern):
        copy(src, site / src.relative_to(root))
for name in ("index.html", "projects.js", "app.js"):
    f = site / name
    body = f.read_text(encoding="utf-8")
    for link in ("../START_HERE.md", "../prompts/README.md", "../validation/DENSE_LOOPS.md", "API.md"):
        target = (root / "docs" / link).resolve().relative_to(root).as_posix()
        body = body.replace('href="' + link + '"', f'href="{project}/blob/{tag}/{target}"')
    body = body.replace("../examples/", "examples/").replace("../validation/", "validation/")
    body = body.replace("/archive/refs/heads/main.zip", f"/releases/download/{tag}/CAESAR-OpenCBFM-{version}.zip")
    f.write_text(body, encoding="utf-8")
html = (site / "index.html").read_text(encoding="utf-8")
for link in re.findall(r'(?:src|href)="([^"]+)"', html):
    if link.startswith("#"):
        if len(link) > 1 and f'id="{link[1:]}"' not in html:
            raise ValueError(link)
    elif link not in (project, "https://doi.org/10.6100/IR674892") and not link.startswith(project + "/") and not (site / link.split("#", 1)[0]).is_file():
        raise ValueError(link)
assert f"/releases/download/{tag}/" in html
(site / ".nojekyll").touch()
print(tag, sum(p.is_file() for p in site.rglob("*")), "site files")
