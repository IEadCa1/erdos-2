"""Verify the distributed text, code, witnesses, source and PDF checksums."""
from pathlib import Path
from hashlib import sha256

root=Path(__file__).resolve().parent
count=0
for row in (root/'SHA256SUMS').read_text(encoding='ascii').splitlines():
    digest,name=row.split('  ',1)
    p=(root/name).resolve()
    if root not in p.parents or sha256(p.read_bytes()).hexdigest()!=digest:
        raise ArithmeticError("file mismatch: "+name)
    count+=1
print("Verified",count,"distributed files")
