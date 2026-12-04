"""Verify every lowering/return anticommutator on all 127 relevant open letters."""
from pathlib import Path
import json
import sys
import time

HERE=Path(__file__).resolve().parent
REPO=HERE/'certificate_audit/repo'
for directory in sorted({str(p.parent) for p in REPO.rglob('*.py')}):
    sys.path.append(directory)

import mixed_incoming  # Initializes the pinned native package paths.
from fortuity.full.letters import letters_up_to
from so8_level24_descendant import check_letter
from sp3_omega_substitutions import STEPS


def main():
    before=time.monotonic()
    alphabet=letters_up_to(3,3)
    assert len(alphabet)==127
    rows=[]
    for increase in (False,True):
        for spin,flavour in sorted(set(STEPS)):
            for letter in alphabet:
                check_letter(letter,spin,flavour,increase)
            rows.append({'increase':increase,'spin':spin,'flavour':flavour,
                         'letters_checked':len(alphabet),'open_word_residual_terms':0})
    assert len(rows)==8
    result={'field':'Z','source_commit':'9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
        'identity':'Q0 T + T Q0 = 0 for each odd lowering or return derivation',
        'word_space':'ordered matrix words before trace cyclicity or finite-colour identities',
        'operators':len(rows),'letters_per_operator':len(alphabet),
        'exact_anticommutators_checked':len(rows)*len(alphabet),
        'rows':rows,'elapsed_seconds':time.monotonic()-before}
    (HERE/'chain_map_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
