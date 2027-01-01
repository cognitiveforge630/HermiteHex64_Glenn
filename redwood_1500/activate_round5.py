"""Activate staged source only after the live Round 4 runner has finished."""
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    "compare.py": ("02A1F9F9FF554C8FB910A774AABD9399503C3F9AE048F3FC7922D92FB6ECAE6B",
                   "D09518F87259CA5D59BBEF8B07BA9EA7F9E738C4539BDF1F0A5D4436E27A2B83"),
    "shear_average.py": ("9AF8D3EF32E1BDDF833F3D5847BAFF5DFC2EFF16FD0652FCDDAF08FA5790F3AF",
                         "3DFDE39AD88ACC903AF94E7FB1DE2252FFB84786942D2DCACDC46D6C646F08E6"),
    "test_hex64.py": ("6FC2FE40EDDB3F069DFE2D62E57562D440AA9C5A4844994F21E36D4E1903EAC4",
                      "20F13E8816F25838ACA19D517588CA6DCA7C8E28F413F40EB9FDC65FC5543A8B"),
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest().upper()


def activate():
    patched_test = "FDBA28AD216BA5CF5EB0D951BC1D58590000A8FE4D4E0C0CACB6EA60E5109A2F"
    if all(digest(HERE / name) == new or (name == "test_hex64.py" and
           digest(HERE / name) == patched_test) for name, (_, new) in FILES.items()):
        print("Round 5 already active")
        return
    live = HERE / "results" / "round3-d1wi4b7x"
    if live.exists() and (any(live.glob("D[123].npz")) or any(live.glob(".compare-*"))):
        raise SystemExit("Round 4 working files still present. No changes made.")
    if digest(HERE / "tensor_audit.py") != "A901A03E22AA781B0D2B81C2FEA372D68EEDDB88F0F8E71C9095AC589816FF31":
        raise SystemExit("Unexpected tensor implementation. No changes made.")
    changes = []
    for name, (old, new) in FILES.items():
        target, staged = HERE / name, HERE / (name + ".pending")
        backup = HERE / (name + ".round4")
        if (backup.exists() or target.is_symlink() or staged.is_symlink()
                or digest(target) != old or digest(staged) != new):
            raise SystemExit(f"Unexpected file or backup for {name}. No changes made.")
        compile(staged.read_bytes(), name, "exec")
        changes.append((target, staged, backup))
    installed = []
    try:
        for target, staged, backup in changes:
            with backup.open("xb") as stream:
                stream.write(target.read_bytes())
            staged.replace(target)
            installed.append((target, staged, backup))
    except BaseException:
        for target, staged, backup in reversed(installed):
            target.replace(staged)
            backup.replace(target)
        raise
    print("Round 5 active. Prior sources preserved with .round4 suffix.")


if __name__ == "__main__":
    activate()
