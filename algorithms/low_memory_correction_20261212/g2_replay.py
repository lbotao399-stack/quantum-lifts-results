"""Fresh correctness-only replay of all exceptional outputs after the SU(3) solve."""
from controls import exceptional,sha
from pathlib import Path
import json,subprocess,zipfile,os,sys
pin='ae346eb4a24fba9eb35ad193c67580d78b3f87b7'
folder=Path('algorithms/bmn_level_census_20261205')
def run():
    output=Path('g2-replay')
    output.mkdir()
    cpp=folder/'two_impurity_native.cpp'
    trial=json.loads((folder/'data/two-impurity-trials.json').read_bytes())
    assert trial['source_commit']==pin and sha(cpp.read_bytes())==trial['scientific_sources'][cpp.name]
    program=output/'native'
    subprocess.run(['g++','-O3','-std=c++17',str(cpp),'-o',str(program)],check=True)
    results=output/'G2'
    subprocess.run([str(program),'G2',str(results),'18','22','26','30'],check=True)
    checks=exceptional()['G2']
    with zipfile.ZipFile(folder/'data/two-impurity-certificates.zip') as z:
        for name,archive in [('answer','answer'),('certificate','native')]:
            buf=(results/(name+'.json')).read_bytes()
            assert buf==z.read('G2/'+archive+'.json')
            assert sha(buf)==checks['sha256'][archive]
    rows=json.loads((results/'answer.json').read_bytes())['rows']
    return dict(source=pin,sha256=sha(cpp.read_bytes()),columns=len(rows),rows=rows,
                answer_sha256=checks['sha256']['answer'],certificate_sha256=checks['sha256']['native'])
if __name__=='__main__':
    result=run()
    print(json.dumps(result,sort_keys=True,indent=2))
