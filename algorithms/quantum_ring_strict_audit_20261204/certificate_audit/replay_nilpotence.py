"""Check native Q0 squared before cyclicity or finite-colour reduction."""
from replay_formal import HERE
from collections import Counter
import json
from fortuity.full.letters import Q_letter, is_ferm, letters_up_to

def raw_action(word):
    result=Counter()
    odd=0
    for i,letter in enumerate(word):
        for coefficient,left,right in Q_letter(letter):
            result[word[:i]+(left,right)+word[i+1:]]+=(-1)**odd*coefficient
        odd+=is_ferm(letter)
    return {w:c for w,c in result.items() if c}

letters=letters_up_to(3,3)
for letter in letters:
    residual=Counter()
    for word,coefficient in raw_action((letter,)).items():
        for target,value in raw_action(word).items():
            residual[target]+=coefficient*value
    assert not any(residual.values()),letter
out={
    'scope':'Exact free associative matrix-word Q0 squared, before trace canonicalization, on every admissible Taylor letter with a,b<=3. The graded derivation property then extends nilpotence to all words in the audited charge sectors.',
    'source_commit':'9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
    'letters_checked':len(letters),
    'nonzero_residual_coefficients':0,
    'uses_finite_field':False,
}
(HERE/'nilpotence_fresh_receipt.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
