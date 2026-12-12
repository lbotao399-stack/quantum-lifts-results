"""Restore any user-selected joint correction in the original zero-based free-coordinate order."""
from restore import *
def joint(parameters):
    parameters=np.asarray(parameters)
    assert parameters.shape==(27492,) and parameters.dtype.kind in ('i','u')
    assert np.all((parameters>=0)&(parameters<P))
    stages=[chart(j) for j in range(50)]
    free,coeff=solution(stages,z,[parameters])
    assert np.array_equal(coeff[0,free],parameters)
    for j,record in enumerate(ledger()):
        order=1+(j>=13)
        t=record['manifest']['target']
        r=record['rank']
        ids=np.fromfile(B/f'step-{j}.plan',dtype='<i4')[3+r:]
        assert not stream_sum(B/f'{order}-{t}.values',coeff[:,ids],r).any()
    return coeff[0,:z].astype('<u4')
if __name__=='__main__':
    boundary,out=sys.argv[1:]
    vector=joint(np.load(boundary,allow_pickle=False))
    with Path(out).open('xb') as f:np.save(f,vector,allow_pickle=False)
    print(digest(vector))
