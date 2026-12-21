import os
from pathlib import Path
import shutil
import stat
from setuptools import setup

try:
    from wheel.bdist_wheel import bdist_wheel as _bdist_wheel

    class PlatformBdistWheel(_bdist_wheel):
        def finalize_options(self):
            super().finalize_options()
            if os.environ.get("CRUCIBLE_BUNDLE_BIN"):
                self.root_is_pure = False

    cmdclass = {"bdist_wheel": PlatformBdistWheel}
except ImportError:
    cmdclass = {}

HERE = Path(__file__).resolve().parent
BIN_DIR = HERE / "crucible_fea" / "bin"
BUNDLED = BIN_DIR / "crucible"

bundle_src = os.environ.get("CRUCIBLE_BUNDLE_BIN", "").strip()
package_data = {}
if bundle_src:
    src_path = Path(bundle_src)
    if not src_path.is_file():
        raise FileNotFoundError(f"CRUCIBLE_BUNDLE_BIN not found: {src_path}")
    BIN_DIR.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src_path, BUNDLED)
    mode = BUNDLED.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH
    BUNDLED.chmod(mode)
    package_data = {"crucible_fea": ["bin/*"]}
elif BUNDLED.exists():
    package_data = {"crucible_fea": ["bin/*"]}

setup(
    package_data=package_data,
    cmdclass=cmdclass,
)
