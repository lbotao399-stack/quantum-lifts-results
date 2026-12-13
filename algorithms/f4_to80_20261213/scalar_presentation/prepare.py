"""Export the complete cube frame and exact scalar transfer evaluations."""
import argparse
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import shutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--colour', type=Path, required=True)
    args = parser.parse_args()
    frame = json.loads(args.frame.read_text())
    assert frame['total_native_words'] == len(frame['nodes']) == 22100
    assert frame['cube_dimensions'] == [1,324,1274,1053,19448]
    assert len(frame['wedge_coordinates']) == 104
    args.output.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(args.colour, args.output/'colour.dat')
    with (args.output/'cube-frame.dat').open('w') as stream:
        print(len(frame['nodes']),file=stream)
        for row in frame['nodes']:
            print(row['branch'],row['parent'],row['root'],*row['weight'],file=stream)
        print(len(frame['wedge_coordinates']),file=stream)
        for row in frame['wedge_coordinates']:
            print(row['square_branch'],row['colour'],len(row['terms']),
                  *[value for pair in row['terms'] for value in pair],file=stream)
    native_path = ROOT/'algorithms/f4_seventh_extension_20261212/prepare.py'
    spec = importlib.util.spec_from_file_location('scalar_character_native',native_path)
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    types = native.character()
    assert len(types) == 53 and sum(types.values()) == 202
    records = [{'weight':list(weight),'copies':copies} for weight,copies in sorted(types.items())]
    with (args.output/'scalar-types.dat').open('w') as stream:
        print(len(records),file=stream)
        for row in records:
            print(*row['weight'],row['copies'],file=stream)
    receipt = {'frame_sha256':sha256(args.frame.read_bytes()).hexdigest(),
               'colour_sha256':sha256(args.colour.read_bytes()).hexdigest(),
               'scalar_types':records,'cube_types':frame['cube_types'],
               'square_types':frame['square_types'],
               'lowest_cube_vectors':frame['lowest_cube_vectors'],
               'lowest_square_vectors':frame['lowest_square_vectors'],
               'score_claim':0}
    (args.output/'scalar-preparation.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({'types':53,'copies':202,'native_frame_columns':22100,'complete_transfer_inputs':104}))


if __name__ == '__main__':
    main()
