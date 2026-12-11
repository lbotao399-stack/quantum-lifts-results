"""Preserve a finished interrupted workspace without changing its receipts.

This is archival code, not a mathematical trial stage. It performs no
cochain, character, rank, representative or differential calculation.
"""
import argparse
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import shutil
import stat
import tarfile


def digest(raw):
    return sha256(raw).hexdigest()


def package(source,output):
    source=source.resolve();output=output.resolve()
    if source==output or source in output.parents:
        raise ValueError("The archival destination must be outside the original workspace")
    state=json.loads((source/"TRIAL.json").read_bytes())
    if state["status"]!="finished":
        raise ValueError("Preserve only the original finished workspace")
    snapshot=output/"workspace"
    output.mkdir(parents=True,exist_ok=True)
    snapshot.mkdir(exist_ok=True)
    entries=[]
    paths=[source]+sorted(source.rglob("*"),key=lambda path:path.relative_to(source).as_posix())
    raw_files={}
    for path in paths:
        relative=Path("workspace")/path.relative_to(source)
        metadata=path.lstat()
        mode=stat.S_IMODE(metadata.st_mode)
        record=dict(path=relative.as_posix(),mode=mode,original_mtime_ns=metadata.st_mtime_ns)
        destination=output/relative
        if stat.S_ISDIR(metadata.st_mode):
            destination.mkdir(parents=True,exist_ok=True)
            record.update(type="directory",bytes=0)
        elif stat.S_ISREG(metadata.st_mode):
            raw=path.read_bytes()
            raw_files[relative.as_posix()]=raw
            destination.parent.mkdir(parents=True,exist_ok=True)
            if destination.exists() and destination.read_bytes()!=raw:
                raise ValueError("An existing preserved receipt differs: "+relative.as_posix())
            destination.write_bytes(raw)
            record.update(type="file",bytes=len(raw),sha256=digest(raw))
        else:
            raise ValueError("An unexpected nonregular workspace entry requires explicit archival review: "+str(path))
        entries.append(record)
    archive_buffer=io.BytesIO()
    with tarfile.open(fileobj=archive_buffer,mode="w",format=tarfile.USTAR_FORMAT) as archive:
        for record in entries:
            member=tarfile.TarInfo(record["path"])
            member.uid=member.gid=0
            member.uname=member.gname=""
            member.mtime=0
            member.mode=record["mode"]
            if record["type"]=="directory":
                member.type=tarfile.DIRTYPE
                member.size=0
                archive.addfile(member)
            else:
                member.size=record["bytes"]
                archive.addfile(member,io.BytesIO(raw_files[record["path"]]))
    plain=archive_buffer.getvalue()
    compressed=io.BytesIO()
    with gzip.GzipFile(fileobj=compressed,filename="",mode="wb",compresslevel=9,mtime=0) as stream:
        stream.write(plain)
    packed=compressed.getvalue()
    archive_path=output/"workspace.tar.gz"
    archive_path.write_bytes(packed)
    # Byte-for-byte archival verification; this does not replay any computation.
    with tarfile.open(fileobj=io.BytesIO(packed),mode="r:gz") as archive:
        members=archive.getmembers()
        if [member.name.rstrip("/") for member in members]!=[row["path"].rstrip("/") for row in entries]:
            raise ArithmeticError("The complete archival path inventory differs")
        for member,record in zip(members,entries,strict=True):
            if record["type"]=="file":
                raw=archive.extractfile(member).read()
                if len(raw)!=record["bytes"] or digest(raw)!=record["sha256"]:
                    raise ArithmeticError("An archived original receipt differs")
    for path in paths:
        if path.is_file():
            name=(Path("workspace")/path.relative_to(source)).as_posix()
            if path.read_bytes()!=raw_files[name]:
                raise ArithmeticError("The original workspace changed during archival preservation")
    manifest=dict(schema="complete-interrupted-trial-archive-v1",
        original_workspace=str(source),original_receipts_preserved_verbatim=True,
        archive=dict(path=archive_path.name,bytes=len(packed),sha256=digest(packed),
                     uncompressed_tar_bytes=len(plain),uncompressed_tar_sha256=digest(plain),
                     format="USTAR then gzip level9; sorted complete paths; uid/gid0; empty owner names; tar and gzip timestamps0; original file modes retained"),
        inventory=entries,file_count=len(raw_files),
        original_snapshot_file_bytes=sum(len(raw) for raw in raw_files.values()),
        original_trial_json_sha256=digest((source/"TRIAL.json").read_bytes()),
        original_status=dict(status=state["status"],resource_compliant=state["resource_compliant"],
            elapsed_wall_ns=state["elapsed_wall_ns"],
            cpu_seconds_charged_upper_bound=state["cpu_seconds_charged_upper_bound"],
            source_files_unchanged=state["source_files_unchanged"],
            artifacts_unchanged=state["artifacts_unchanged"],
            stages=[dict(stage=row["stage"],identifier=row["identifier"],status=row["status"],
                         accepted=row["accepted"],exit_code=row.get("exit_code")) for row in state["stages"]]),
        interruption_provenance="The controller-session interruption and exit130 are the operator's separately supplied account; no absent worker exit status or discovery run_receipt is synthesized.",
        external_interaction_log="Supplied separately by the root operator; it is not part of the original workspace snapshot and is not invented here.",
        verification="Every original regular file appears exactly once in the archive, all bytes/hashes match, empty directories are retained, and the original workspace is unchanged.",
        score_claim=0,cohomology_claim="None")
    (output/"MANIFEST.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return manifest


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=package(args.source,args.out)
    print(json.dumps({key:result[key] for key in ("file_count","original_snapshot_file_bytes","archive","original_status")},indent=2))
