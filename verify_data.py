from hashlib import sha256
from pathlib import Path
root=Path(__file__).resolve().parent
rows=(root/"SHA256SUMS.txt").read_text(encoding="utf8").splitlines()
for row in rows:
    digest,name=row.split("  ",1)
    path=root/name
    if not path.exists() or sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError(name)
print("Verified",len(rows),"files.")
