import review,generate
for d in [3,5,7,9,11,13]:
 for m in generate.partitions(d):
    assert generate.multiplicity(m)==int(all(v%2 for v in m)),m
    if all(v%2 for v in m):
        ex,op=generate.operator(m)
        v,w=review.check_operator(list(m),ex,list(op.items()))
        assert w==generate.probe(m,op)
print('synthetic algebra through total degree 13 passed')
