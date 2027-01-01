"""Install this fresh checkout and keep verified local ZIP snapshots of both inputs."""
import argparse
from pathlib import Path
import shutil
import stat
import subprocess
from zipfile import ZipFile, ZIP_STORED


def inventory(root):
    result = {}
    def visit(item):
        info = item.lstat()
        if item.is_symlink() or getattr(info, "st_file_attributes", 0) & stat.FILE_ATTRIBUTE_REPARSE_POINT:
            raise ValueError(f"Review linked path before migration: {item}")
        if item.is_dir():
            for child in item.iterdir():
                visit(child)
        elif not item.is_file():
            raise ValueError(f"Unsupported file: {item}")
        else:
            result[item] = (info.st_size, info.st_mtime_ns)
    visit(root)
    if not result:
        raise ValueError(f"No files in {root}")
    return result


def install(stage, source, target):
    backup = target.with_name(target.name + ".before-regularization")
    archive = stage / "local-archive"
    if archive.exists() or backup.exists() or stage.parent != target.parent:
        raise ValueError("Use a fresh sibling checkout and an unused backup name")
    if (target / ".git").is_file() or (target / ".git/worktrees").exists():
        raise ValueError("Linked worktree detected. Leave its Git paths unchanged.")
    for a, b in ((source, target), (source, stage), (target, stage)):
        if a == b or a in b.parents or b in a.parents:
            raise ValueError("Workspace paths overlap")
    inputs = {p: inventory(p) for p in (target, source)}
    size = sum(s for files in inputs.values() for s, _ in files.values())
    print(f"Archiving {size / 2**30:.2f} GiB. Keep both workspaces idle.", flush=True)
    if shutil.disk_usage(stage).free < size + 1024**3:
        raise OSError("Insufficient space for local snapshots")
    archive.mkdir()
    for root, files in inputs.items():
        path = archive / (root.name + ".zip")
        with ZipFile(path, "x", compression=ZIP_STORED, allowZip64=True) as z:
            for item in files:
                z.write(item, item.relative_to(root).as_posix())
        with ZipFile(path) as z:
            if len(z.infolist()) != len(files) or z.testzip() is not None:
                raise ValueError(f"Archive verification failed: {path}")
        print("Verified", path.name, flush=True)
    for root, files in inputs.items():
        if inventory(root) != files:
            raise ValueError(f"Source changed during copy: {root}")
    target.rename(backup)
    try:
        stage.rename(target)
    except BaseException:
        backup.rename(target)
        raise
    print("Active checkout:", target, "\nOriginal folders:", source, backup)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    stage = Path(__file__).resolve().parent
    if stage == Path.cwd() or stage in Path.cwd().parents:
        parser.error("Run from the parent of the staged checkout")
    if subprocess.check_output(["git", "-C", str(stage), "status", "--porcelain"]):
        parser.error("Expected a clean staging checkout")
    if not args.source.is_dir() or not args.target.is_dir():
        parser.error("Both workspace directories must already exist")
    install(stage, args.source.absolute(), args.target.absolute())
