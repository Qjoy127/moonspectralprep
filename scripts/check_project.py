"""Read-only conservative production line inventory and documentation gate."""
import json
import re
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]
counts = {}
for path in sorted(root.glob("*.mbt")):
    if "test" in path.name or "generated" in path.name:
        continue
    # Excludes blanks, comments, marker lines, tests, examples and generated code.
    counts[path.name] = sum(bool(line.strip()) and not line.lstrip().startswith("//") for line in path.read_text(encoding="utf-8").splitlines())
assert sum(counts.values()) >= 1500, counts
for required in ["README.md", "LICENSE", "docs/architecture.md", "docs/validation.md", "docs/references.md", "docs/competition/duplicate-check.md", "pkg.generated.mbti"]:
    assert (root / required).is_file(), required
text = (root / "README.md").read_text(encoding="utf-8")
interface = (root / "pkg.generated.mbti").read_text(encoding="utf-8")
assert re.search(r"(?m)^type Spectrum$", interface), "Spectrum must remain opaque"
for accessor in ("axis", "values"):
    assert f"pub fn Spectrum::{accessor}(Self) -> Array[Double]" in interface
for model in ("Pipeline", "Polynomial", "ScatterModel"):
    definition = re.search(rf"(?ms)^pub struct {model} \{{(.*?)^\}}", interface)
    assert definition, f"missing interface for {model}"
    assert "Array[" not in definition.group(1), f"mutable array exposed by {model}"
assert len(re.findall(r"[\u3400-\u9fff]", text)) > 500
for label, path in re.findall(r"\[([^\]]+)\]\(([^)]+)\)", text):
    if not path.startswith(("https://", "http://", "#")):
        assert (root / path.split("#")[0]).is_file(), (label, path)
print(json.dumps({"production_nonblank_noncomment_lines": sum(counts.values()), "files": counts}, indent=2))
