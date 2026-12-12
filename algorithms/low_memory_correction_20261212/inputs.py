"""Extract only frozen inputs from an existing repository. With no arguments, check a staged copy."""
from pathlib import Path
import subprocess,hashlib,sys,json,re,os
native='c778cd7c3ceb72ad8082d791b2aee5f0df082164'
cost='65b036868ae6519dc291f2a1d9dd02ee98650314'
g2='7ea4af6b5b5eb9c03697defd141163959522082e'
def get(commit,path,digest):
    path=Path(path)
    if len(sys.argv)==2 and not path.exists():
        data=subprocess.check_output(['git','-C',sys.argv[1],'show',commit+':'+path.as_posix()])
        if hashlib.sha256(data).hexdigest()!=digest:raise ValueError(str(path))
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('xb') as f:f.write(data)
    data=path.read_bytes()
    if hashlib.sha256(data).hexdigest()!=digest:raise ValueError(str(path))
    return data

def verify():
    base=Path("algorithms/su3_independent_prime_20261118")
    sources=json.loads(get(native,base/"SOURCE_MANIFEST.json",'3cd48eea41430f6cd08449f651f729db8125417ce04b1d6b8dbd6f4b77867149'))
    required=[]
    for path,digest in sources.items():
        p=Path(path)
        if path.startswith('runtime/work/cluster-next-v2.nosync/') and not path.endswith('/full/__init__.py'):
            pass
        elif path.startswith('runtime/work/sp3-native.nosync/') and p.name in (
            'sp_environment.py','full_extremal.py','su_trace_adapter_v1.py','su_quantum_integer_v1.cpp',
            'su_quantum_integer_v1.py','su_trace_canonical_v1.hpp','su3_correction_profiles_v1.json',
            'su3_second_correction_profiles_v1.json','su3_second_quantum_profiles_v1.json'):
            pass
        elif re.fullmatch(r'(first_basis/profile|second_basis/shard0/sources)\d+/independent_seeds\.pkl',path):
            pass
        elif path in ('quantum_source/Q1.json.gz','quantum_source/Q2.json.gz'):
            pass
        else:continue
        get(native,base/p,digest)
        required.append(path)
    get(native,'algorithms/dual_singlets_20261118/taylor_hooks/su3_bmn_sources/dmk_o330_hw.json.gz',
        '4851566419959aff9d78eb78fcf09c48c84fed4d534fd9a4a1da59651000ebe3')
    get(native,'data/N4_SU3_j30_independent_residuals_20261118.json',
        'ebac8b013044e79a3b7bf246555b2c68d3207f2798a580a8f0059b4c0845beb9')
    get(native,'data/N4_SU3_j30_original_stages_p1000033.zip',
        'd46e9a0091c1b4fd423921e4ae22c71fa04e61b652eec7f2ce3b37aa119a87a0')
    get(native,'data/N4_SU3_j30_solution_receipts_20261118.zip',
        'b4b4e1df18bfa3666d5c0f9b09443d06e0087a41a78fcb742078f8e378a9557e')
    get(cost,'algorithms/su3_coupled_rank_20261205/data/native-stages/discovered-50.json.gz',
        '751791d291b78f8afd86961dddd67fc92683bb523afbaa233a42b3d017b46fc6')
    get(cost,'algorithms/su3_coupled_rank_20261205/data/native-stages/full-costs.json.gz',
        '32a18d2dededf602f4606822cf777854b944ea4a6b56cca60f4225769c871015')
    get(g2,'algorithms/bmn_level_census_20261205/data/two-impurity-trials.json',
        '4ff32ca15c680b284f5b107887b270057f996e7d55563de56594a3de129c2bfb')
    get(g2,'algorithms/bmn_level_census_20261205/data/two-impurity-review.json',
        '621401866e34f18fcbe1f5772c00df35005a613c0525866b47bb10edcc3ccdd1')
    get(g2,'algorithms/bmn_level_census_20261205/data/two-impurity-certificates.zip',
        'd84c7ae13fade6c92d6c8842f3616c9a7d4a0a4ee394c3998990f9599dd22263')
    get('ae346eb4a24fba9eb35ad193c67580d78b3f87b7','algorithms/bmn_level_census_20261205/two_impurity_native.cpp',
        'c00f8b015eba101c343d2623e922932661d8b8d4a365cb214cb5459acfdf2ecc')
    return len(required)
if __name__=='__main__':print(verify(),'files under SOURCE_MANIFEST.json plus 10 additional frozen inputs')
