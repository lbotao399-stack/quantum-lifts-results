"""Build a fresh source-only tree and task-independent shared libraries.

This preparation does not select or compute a discovery task.  A separate
post-freeze task file must be added to the manifest by the trial controller.
"""
import argparse
from hashlib import sha256
import json
from importlib import metadata,util
from pathlib import Path
import site
import shutil
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
GENERIC=("characters.py","disclose_task.py","edge_coefficients.py","highest_frame.py","lower_cartan.py",
         "native_coefficients.py","native_pure.py","pure_trace_edges.cpp","review_cartan.py",
         "review_frame.py","review_lower.py","run_trial.py","search_cycle.py","symmetry_kernel.py",
         "trace_coefficients_native.cpp","CARTAN_IMAGE_THEOREM.md","STABLE_PURE_DOTTED_PROOF.md",
         "NOVELTY_REGISTRY_REVIEW.md","registry-review.json","REGISTRATION.json","EXPOSURES.json",
         "prepare_source.py","resource_envelope.py","envelope_control.py")
EXTERNAL=("algorithms/su_full_jet_census_20261206/cochain_dimensions.py",
          "algorithms/su_full_jet_census_20261206/frontier.py",
          "algorithms/su_full_jet_census_20261206/review_cochain_dimensions.py",
          "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/src/exact_dims.py")


def digest(path):return sha256(path.read_bytes()).hexdigest()


def prepare(destination):
    if destination.exists():
        raise ValueError("The isolated generic-source destination must not already exist")
    destination.mkdir(parents=True)
    paths=[HERE/name for name in GENERIC]+[ROOT/name for name in EXTERNAL]
    sources={}
    for source in paths:
        relative=source.relative_to(ROOT)
        target=destination/relative
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(source,target)
        sources[str(relative)]=digest(target)
    local=destination/HERE.relative_to(ROOT)
    compiled=local/"compiled";compiled.mkdir()
    builds=[]
    for name in ("trace_coefficients_native","pure_trace_edges"):
        source=local/(name+".cpp");target=compiled/(name+".so")
        command=["c++","-O3","-std=c++17","-shared","-fPIC",str(source),"-o",str(target)]
        subprocess.run(command,check=True)
        sources[str(target.relative_to(destination))]=digest(target)
        builds.append(dict(source=str(source.relative_to(destination)),source_sha256=digest(source),
                           output=str(target.relative_to(destination)),output_sha256=digest(target),
                           command=command))
    dependencies={}
    for module,distribution in (("numpy","numpy"),("scipy","scipy"),("flint","python-flint"),("psutil","psutil")):
        origin=Path(util.find_spec(module).origin).resolve()
        dependencies[module]=dict(distribution=distribution,version=metadata.version(distribution),
                                  module_origin=str(origin),module_origin_sha256=digest(origin))
    manifest=dict(schema="source-only-native-discovery-freeze-v1",sources=sources,
                  dependency_roots=[str(Path(site.getusersitepackages()).resolve())],
                  dependency_versions=dependencies,task_selected=False,builds=builds,
                  forbidden_inputs="No control frame, known representative, archived rank, answer, or private material is copied.")
    (destination/"SOURCE_MANIFEST.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return dict(destination=str(destination),files=len(sources),source_manifest_sha256=digest(destination/"SOURCE_MANIFEST.json"),builds=builds)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination",type=Path,required=True)
    parser.add_argument("--receipt",type=Path,required=True)
    args=parser.parse_args()
    args.receipt.write_text(json.dumps(prepare(args.destination.resolve()),indent=2)+"\n")
