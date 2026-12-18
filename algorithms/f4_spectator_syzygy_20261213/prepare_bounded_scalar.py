"""Authenticated scalar Ward retry: no unbounded polynomial memoization.

The parent workflow authenticates the complete RHS receipt, then extracts
only the metadata consumed by scalar_incidence_affine.native_rows.
All native rows and the original polynomial comparisons remain intact.
"""
import sys
from pathlib import Path
import bounded_scalar_affine as bounded
import standard_monomials as sm

def main():
    assert __debug__
    assert len(sys.argv)==3
    # Install before importing the native row producer, which binds these
    # function objects with from-imports.
    bounded.bound(expansion=256,straighten=2048,det=1024)
    import scalar_incidence_affine as scalar
    original=scalar.native_rows
    def rows(rec):
        result=original(rec)
        for name,cap in [('expansion',256),('straighten',2048),('det',1024)]:
            f=getattr(sm,name)
            info=f.cache_info()
            assert info.maxsize==cap and info.currsize<=cap
            print('WARD_POLYNOMIAL_CACHE',name,info,flush=True)
            f.cache_clear()
        return result
    scalar.native_rows=rows
    scalar.prepare(Path(sys.argv[1]),Path(sys.argv[2]))

if __name__=='__main__':
    main()
