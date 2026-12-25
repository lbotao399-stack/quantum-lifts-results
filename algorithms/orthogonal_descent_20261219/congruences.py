"""Check all 56 specializations of the five congruence identities."""
from fractions import Fraction as F
from first_image import read
from flint import fmpq_mat


def check():
    # The columns are rows 1,9,18,29,38,45,54,55 respectively.
    ward = fmpq_mat([
        [1,0,0,-2,0,0,4,0],
        [-1,0,0,0,-2,0,-4,0],
        [0,0,3,0,3,-2,0,0],
        [0,0,0,0,0,1,1,2],
        [0,1,0,-1,1,2,8,0]])
    assert ward.rank()==5
    freedom = -fmpq_mat([r[3:] for r in ward.tolist()]).inv()*fmpq_mat([r[:3] for r in ward.tolist()])
    v = fmpq_mat([[1,0,0],[0,1,0],[0,0,1]]+freedom.tolist()).tolist()
    packet = read('complete-relation-image.json.gz')
    predicted = []
    for j,row in enumerate(packet['rows']):
        spec = row['specification']
        d = spec['indices']
        missing = [3-sum(spec[k]) for k in ('plus','minus') if len(spec[k])==2]
        if j<45:
            h,k = missing+d
            s = (-1)**sum(missing)
            inv = int(h==k==0)+2*int(h+k==3)
            scale = F(s*inv,-2 if j<9 else 1)
        elif j<54:
            scale = int(d[0]==d[1])
        else:
            scale = 1
        t = j//9 if j<54 else j-48
        predicted.append([scale*F(str(x)) for x in v[t]])
    assert predicted==[list(map(F,w)) for w in packet['every_row_weights']]
    assert len(predicted)==56
    print('Five independent identities on eight copies. All 56 row weights agree.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    check()
