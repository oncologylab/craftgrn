"""Include the repository's shared/ data (model registry, motifs, schema, example) in sdist and wheel."""

from pathlib import Path

from hatchling.builders.hooks.plugin.interface import BuildHookInterface


class CustomBuildHook(BuildHookInterface):
    def initialize(self, version, build_data):  # type: ignore[no-untyped-def]
        root = Path(self.root)
        src = root.parent / "shared"  # repository checkout
        if not src.is_dir():
            src = root / "_shared"  # unpacked sdist
        if not src.is_dir():
            raise RuntimeError("craftgrn build: shared data folder not found")
        dest = "_shared" if self.target_name == "sdist" else "craftgrn/_shared"
        build_data["force_include"][str(src)] = dest
