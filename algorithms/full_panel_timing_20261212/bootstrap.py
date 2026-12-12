"""Rehydrate reference source code from immutable public objects or a local mirror."""
from pathlib import Path
import io,json,hashlib,tarfile,subprocess,sys

HERE=Path(__file__).resolve().parent
def sha(data):return hashlib.sha256(data).hexdigest()

def install(folder,mirror=None):
    d=json.loads((HERE/'sources.json').read_bytes())
    dest=Path(folder).resolve()
    dest.mkdir(exist_ok=False,parents=True)
    def material(name,commit):
        if mirror: return (Path(mirror)/name).read_bytes()
        assert 'private' not in name.lower() and 'highly_innovative' not in name.lower()
        return subprocess.check_output(['git','show',commit+':'+name],cwd=HERE.parents[1])
    raw=material(d['archive'],d['archive_commit'])
    assert sha(raw)==d['archive_sha256']
    # Only the listed code suffixes are extracted. No original run output.
    with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as tf:
        for m in tf:
            n=Path(m.name)
            if not m.isfile() or n.suffix not in {'.py','.cpp','.hpp','.h'}:continue
            assert n.parts[:2]==('sources','algorithms') and '..' not in n.parts
            rel='/'.join(n.parts[1:])
            assert rel in d['code_sha256']
            p=dest/rel
            p.parent.mkdir(parents=True,exist_ok=True)
            p.write_bytes(tf.extractfile(m).read())
    for rel,fingerprint in d['code_sha256'].items():
        p=dest/rel
        if not p.exists():
            if '/native_inputs/' in rel:
                p.parent.mkdir(parents=True,exist_ok=True)
                original=d['native_inputs'][rel]
                p.write_bytes((dest/original).read_bytes())
            else:
                pin=d['factor_commit'] if '/taylor_hooks/' in rel else d['pin']
                p.parent.mkdir(parents=True,exist_ok=True)
                p.write_bytes(material(rel,pin))
        assert sha(p.read_bytes())==fingerprint,(rel,'source')
    # The only two adapter changes concern resolution of Git dependency files.
    # Their complete source lists and hashes were verified above.
    ad=dest/'algorithms/autonomous_sp3_20261204/bootstrap.py'
    s=ad.read_text()
    s=s[:s.index('def git(')]+'''def git(repo,*args):
    assert args[:2]==("ls-tree","-r") and args[2] in (RUNTIME,SOURCE)
    candidate=repo/args[3]
    paths=sorted(candidate.rglob("*")) if candidate.is_dir() else [candidate]
    rows=[]
    for p in paths:
        if not p.is_file() or p.suffix not in CODE:continue
        b=p.read_bytes()
        h=hashlib.sha1(b"blob "+str(len(b)).encode()+bytes([0])+b).hexdigest()
        rows.append("100644 blob "+h+"\\t"+str(p.relative_to(repo))+"\\n")
    return "".join(rows).encode()


'''+s[s.index('def materialize('):]
    ad.write_text(s)
    ad=dest/'algorithms/native_solver_20261204/public_inputs.py'
    s=ad.read_text()
    # Do not copy the mixed archive into the run. Stage the same source bytes.
    s=s[:s.index('    raw = git_bytes(')]+'''    manifest=[]
    for subdir in ("dual_singlets_20261118","su3_independent_prime_20261118"):
        for source in sorted((ROOT/"algorithms"/subdir).rglob("*")):
            if source.suffix not in CODE_SUFFIXES or not source.is_file():continue
            path=str(source.relative_to(ROOT))
            is_factor=path.startswith(FACTOR_ROOT+"/")
            if is_factor:assert path[len(FACTOR_ROOT)+1:] in FACTOR_FILES
            data=source.read_bytes()
            target=destination/path
            target.parent.mkdir(parents=True,exist_ok=True)
            target.write_bytes(data)
            row=dict(path=path,sha256=hashlib.sha256(data).hexdigest(),origin_commit=FACTOR_PIN if is_factor else REVIEW_PIN)
            if not is_factor: row["origin_archive"]=ARCHIVE_PATH
            manifest.append(row)
'''+s[s.index('    assert all(p.suffix'):];ad.write_text(s)
    for rel,expected in d['adapted'].items():
        assert sha((dest/rel).read_bytes())==expected
    return dest

if __name__=='__main__':install(*sys.argv[1:])
