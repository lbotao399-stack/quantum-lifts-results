"""Emit the integer 239-by-5 nullspace certificate in solver order."""
from base64 import b64decode
from hashlib import sha256
from pathlib import Path
import json, lzma, sys

def kernel():
    here=Path(__file__).resolve().parent
    encoded=b''.join((here/('kernel-%d.xz.b64'%i)).read_bytes() for i in (1,2))
    data=lzma.decompress(b64decode(encoded))
    digest=json.loads((here/'receipt.json').read_text())['sha256']['kernel.txt']
    assert sha256(data).hexdigest()==digest
    rows=data.splitlines()
    assert len(rows)==239 and all(len(row.split())==5 for row in rows)
    return data

if __name__=='__main__':
    sys.stdout.buffer.write(kernel())
