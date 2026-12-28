"""Compile the Swift frontend and package the bundled Python worker."""
import os
from pathlib import Path
import platform
import plistlib
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
BUILD = ROOT / "build"
DIST = ROOT / "dist"
VERSION = "1.5.0"


def run(*command, env=None):
    subprocess.run(command, cwd=ROOT, check=True, env=env)


def main():
    if sys.platform != "darwin" or platform.machine() != "arm64":
        raise SystemExit("Build Survey Atlas on macOS using an arm64 Python.")

    BUILD.mkdir(exist_ok=True)
    module_cache = BUILD / "swift-modules"
    executable = BUILD / "SurveyAtlas"
    iconset = BUILD / "Atlas.iconset"
    icon = BUILD / "Atlas.icns"

    run(
        "xcrun", "swiftc", "-parse-as-library", "-O",
        "-target", "arm64-apple-macosx14.0",
        "-module-cache-path", module_cache,
        ROOT / "macos" / "Atlas.swift", "-o", executable,
    )
    run("xcrun", "swift", "-module-cache-path", module_cache, ROOT / "macos" / "Icon.swift", iconset)
    run("iconutil", "-c", "icns", iconset, "-o", icon)
    worker_env = os.environ.copy()
    worker_env.pop("PYTHONPATH", None)
    worker_env["PYINSTALLER_CONFIG_DIR"] = str(BUILD / "pyinstaller-cache")
    run(
        sys.executable, "-m", "PyInstaller", "--noconfirm",
        "--workpath", BUILD / "pyinstaller",
        "--distpath", BUILD / "runtime",
        ROOT / "SurveyWorker.spec",
        env=worker_env,
    )

    app = DIST / "Survey Atlas.app"
    contents = app / "Contents"
    macos = contents / "MacOS"
    resources = contents / "Resources"
    for folder in (macos, resources):
        folder.mkdir(parents=True, exist_ok=True)

    info = {
        "CFBundleName": "Survey Atlas",
        "CFBundleDisplayName": "Survey Atlas",
        "CFBundleIdentifier": "ca.mocadb.SurveyAtlas",
        "CFBundleExecutable": "SurveyAtlas",
        "CFBundlePackageType": "APPL",
        "CFBundleIconFile": "Atlas.icns",
        "CFBundleVersion": "10",
        "CFBundleURLTypes": [{"CFBundleTypeRole": "Viewer", "CFBundleURLName": "ca.mocadb.SurveyAtlas.oid",
                              "CFBundleURLSchemes": ["x-moca-survey-atlas"]}],
        "CFBundleShortVersionString": VERSION,
        "NSHighResolutionCapable": True,
        "NSPrincipalClass": "NSApplication",
        "LSMinimumSystemVersion": "14.0",
        "NSDocumentsFolderUsageDescription": (
            "Read existing registered survey images and their sky coordinates from the Vetting cache."
        ),
    }
    (contents / "Info.plist").write_bytes(plistlib.dumps(info))
    shutil.copy2(executable, macos / "SurveyAtlas")
    shutil.copy2(icon, resources / "Atlas.icns")
    run(
        "rsync", "-a", "--delete",
        str(BUILD / "runtime" / "SurveyWorker") + "/",
        str(resources / "SurveyWorker") + "/",
    )
    run("codesign", "--force", "--sign", "-", "--timestamp=none", app)
    run("codesign", "--verify", "--deep", "--strict", app)
    print(app, flush=True)


if __name__ == "__main__":
    main()
